#!/usr/bin/env python3
"""Write a digest of the changes merged to Galacticus master over the past week.

The merges made to master in the requested window are collected from git (the
pull request title and number, the commits each one brought in, and the files
it touched), and Claude is asked to summarize them for Galacticus developers and
users, grouped by subsystem, with changes that alter model results or break
parameter files called out first. The digest is written as GitHub-flavored
Markdown, and optionally posted to a Slack workflow webhook.

Usage:

  ./scripts/aux/weeklyDigest.py [--days 7] [--until DATE] [--output digest.md]
                                [--dry-run] [--model MODEL] [--effort LEVEL]

With --dry-run the collected history and the prompt are written out and no API
request is made (so no credential is needed). Otherwise the Anthropic SDK finds
its credential in the environment: in CI, through Workload Identity Federation
(ANTHROPIC_FEDERATION_RULE_ID, ANTHROPIC_ORGANIZATION_ID and
ANTHROPIC_IDENTITY_TOKEN_FILE; see .github/workflows/weeklyDigest.yml), or
locally from ANTHROPIC_API_KEY or an `ant auth login` profile. If
SLACK_WEBHOOK_WEEKLYDIGEST_URL is
set, the digest is also posted there, as the variables "report", "start" and
"end" of a Slack workflow (as scripts/aux/slocReport.py does for its report).
"""

import argparse
import json
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timedelta, timezone

DEFAULT_MODEL      = "claude-opus-5-5"
DEFAULT_EFFORT     = "medium"
# Per-commit and total limits on the history sent to the model. A typical week
# is well under the total; these exist so that an unusual week (a large import,
# or a merge of a long-lived branch) cannot produce an unexpectedly costly
# request. Whatever is trimmed is reported on stderr and noted in the prompt.
MAX_BODY_CHARS     = 2000
MAX_FILES_LISTED   = 40
MAX_HISTORY_CHARS  = 400000
# The largest Slack message to post, in characters, and the pause between successive posts, in seconds. Slack does not
# document the size limit on a message built from workflow variables, so this is kept well below Slack's 4,000
# character guidance for message text; it can be changed with the SLACK_DIGEST_MESSAGE_CHARS environment variable.
SLACK_MESSAGE_CHARS = int(os.environ.get("SLACK_DIGEST_MESSAGE_CHARS", "3000"))
SLACK_POST_INTERVAL = 5
# Prices (USD per million tokens) used only for the cost estimate printed at
# the end; they do not affect the request.
PRICES             = {
    "claude-opus-5-5":   (4.00, 20.00),
    "claude-sonnet-5-5": (2.00, 10.00),
    "claude-haiku-5-5":  (0.10,  0.50),
}

SYSTEM_PROMPT = """\
You write the weekly digest of changes merged to the master branch of Galacticus, a semi-analytic model of galaxy \
formation written in Fortran with a Python build and analysis system. The readers are astrophysicists who develop or \
use Galacticus: they know the physics well, and want to know quickly what changed that matters to them.

You are given, for each pull request merged in the week, its number, title, the commit messages it contained, and the \
files it changed. Write the digest from that information only. Do not invent details, motivations, or results that the \
commit messages do not state, and do not guess at the effect of a change on model outputs unless a commit message \
states it.

Structure the digest as GitHub-flavored Markdown:

1. A level-2 heading "Galacticus weekly digest: START to END" (the dates are given below), then a two or three \
sentence overview of the week.
2. "Changes that affect results or parameter files": every change that alters model results (physics fixes, changed \
defaults, numerical fixes that change outputs), every breaking change, and every pull request that registers a \
parameter migration (these are flagged in the input). Say what a user has to do, if anything. Omit the section if \
there are none.
3. Then one section per subsystem with changes, using level-3 headings chosen from the content (for example: halo \
structure and dark matter; merger trees; galaxy physics; numerics and infrastructure; analyses and outputs; build, CI \
and tooling; documentation; tests). Each entry is one bullet of one or two sentences, ending with a link to its pull \
request, written as [#N](URL).
4. Group routine maintenance (bot commits, dependency updates, formatting) into a single short bullet at the end.

Keep it concise: a reader should be able to read the whole digest in two minutes. Use US English spelling. Name \
classes and parameters in backticks exactly as they appear in the input."""


def git(*args):
    """Run a git command and return its standard output."""
    result = subprocess.run(["git", *args], capture_output=True, text=True)
    if result.returncode != 0:
        print(f"Error: git {' '.join(args)} failed: {result.stderr.strip()}", file=sys.stderr)
        raise SystemExit(1)
    return result.stdout


def strip_trailers(text):
    """Remove attribution trailers (Co-Authored-By, Claude-Session, Signed-off-by), which carry nothing for a digest."""
    lines = [line for line in text.splitlines()
             if not re.match(r"^\s*(Co-Authored-By|Claude-Session|Signed-off-by):", line, re.IGNORECASE)]
    return "\n".join(lines).strip()


def truncate(text, limit):
    """Truncate text to a limit, marking where it was cut."""
    if len(text) <= limit:
        return text, False
    return text[:limit].rstrip() + "\n[... truncated]", True


def collect_changes(ref, since, until):
    """Collect the changes made on the first-parent history of a ref within a time window.

    Each first-parent commit is one entry: for a pull request merge, the entry carries the PR number and title, and the
    commits brought in by the merge; for a commit made directly to the branch, it carries that commit alone."""
    log     = git("log", "--first-parent", f"--since={since.isoformat()}", f"--until={until.isoformat()}",
                  "--format=%H%x00%P%x00%cI%x00%s%x00%b%x1e", ref)
    changes = []
    for record in log.split("\x1e"):
        record = record.strip("\n")
        if not record:
            continue
        sha, parents, date, subject, body = record.split("\x00")
        parents = parents.split()
        entry   = {"sha": sha, "date": date, "subject": subject, "body": strip_trailers(body), "pr": None, "commits": []}
        match   = re.match(r"Merge pull request #(\d+) from (\S+)", subject)
        if match and len(parents) == 2:
            entry["pr"]     = int(match.group(1))
            entry["branch"] = match.group(2)
            # The PR title is the first line of the merge body.
            entry["title"]  = entry["body"].splitlines()[0] if entry["body"] else match.group(2)
            commits         = git("log", "--no-merges", "--format=%s%x00%b%x1e", f"{parents[0]}..{parents[1]}")
            for commit in commits.split("\x1e"):
                commit = commit.strip("\n")
                if not commit:
                    continue
                commit_subject, commit_body = commit.split("\x00")
                entry["commits"].append({"subject": commit_subject, "body": strip_trailers(commit_body)})
            base = parents[0]
        else:
            entry["title"] = subject
            base           = parents[0] if parents else None
        if base:
            files = git("diff", "--name-only", base, sha).split()
        else:
            files = git("show", "--name-only", "--format=", sha).split()
        entry["files"]   = files
        texts            = [entry["subject"], entry["body"]] + [c["subject"] + "\n" + c["body"] for c in entry["commits"]]
        entry["breaking"]  = any(re.match(r"^\w+(\([^)]*\))?!:", t) or "BREAKING CHANGE" in t for t in texts)
        entry["migration"] = "scripts/aux/migrations.xml" in files
        changes.append(entry)
    # Oldest first reads more naturally in the prompt.
    changes.reverse()
    return changes


def format_history(changes, repository):
    """Format the collected changes as plain text for the prompt, applying the size limits."""
    blocks    = []
    truncated = 0
    for entry in changes:
        lines = []
        if entry["pr"] is not None:
            lines.append(f"PR #{entry['pr']}: {entry['title']}")
            lines.append(f"URL: https://github.com/{repository}/pull/{entry['pr']}")
        else:
            lines.append(f"Direct commit {entry['sha'][:10]}: {entry['title']}")
            lines.append(f"URL: https://github.com/{repository}/commit/{entry['sha']}")
        lines.append(f"Merged: {entry['date']}")
        flags = []
        if entry["breaking"]:
            flags.append("BREAKING CHANGE")
        if entry["migration"]:
            flags.append("registers a parameter migration (scripts/aux/migrations.xml)")
        if flags:
            lines.append("Flags: " + "; ".join(flags))
        if entry["pr"] is None and entry["body"]:
            body, cut = truncate(entry["body"], MAX_BODY_CHARS)
            truncated += cut
            lines.append("Message:\n" + body)
        for commit in entry["commits"]:
            body, cut = truncate(commit["body"], MAX_BODY_CHARS)
            truncated += cut
            lines.append(f"- Commit: {commit['subject']}")
            if body:
                lines.append("  " + body.replace("\n", "\n  "))
        files = entry["files"]
        shown = ", ".join(files[:MAX_FILES_LISTED])
        if len(files) > MAX_FILES_LISTED:
            shown += f", and {len(files) - MAX_FILES_LISTED} more"
        lines.append(f"Files changed ({len(files)}): {shown}")
        blocks.append("\n".join(lines))
    history = "\n\n".join(blocks)
    if truncated:
        print(f"Note: {truncated} commit message(s) were truncated to {MAX_BODY_CHARS} characters.", file=sys.stderr)
    if len(history) > MAX_HISTORY_CHARS:
        print(f"Warning: the history is {len(history)} characters; only the first {MAX_HISTORY_CHARS} are sent.",
              file=sys.stderr)
        history = history[:MAX_HISTORY_CHARS] + "\n\n[... the remaining history was truncated]"
    return history


def build_prompt(history, start, end, count):
    """Build the user message for the digest request."""
    return (f"START: {start}\nEND: {end}\n"
            f"Number of merges and direct commits: {count}\n\n"
            f"The history follows, oldest first.\n\n<history>\n{history}\n</history>")


def request_digest(prompt, model, effort):
    """Ask Claude for the digest, and return its text and the usage of the request."""
    # Imported here so that --dry-run, and the tests, do not need the SDK.
    import anthropic

    client = anthropic.Anthropic()
    try:
        with client.beta.messages.stream(
                model         =model,
                max_tokens    =32000,
                system        =SYSTEM_PROMPT,
                output_config ={"effort": effort},
                # If a safety classifier declines the request, re-run it on a fallback model chosen by the API.
                betas         =["server-side-fallback-2026-07-01"],
                fallbacks     ="default",
                messages      =[{"role": "user", "content": prompt}],
        ) as stream:
            message = stream.get_final_message()
    except anthropic.AuthenticationError as e:
        print(f"Error: the Anthropic API rejected the credential: {e.message}", file=sys.stderr)
        raise SystemExit(1)
    except anthropic.RateLimitError as e:
        print(f"Error: rate limited by the Anthropic API: {e.message}", file=sys.stderr)
        raise SystemExit(1)
    except anthropic.APIStatusError as e:
        print(f"Error: the Anthropic API returned HTTP {e.status_code}: {e.message}", file=sys.stderr)
        raise SystemExit(1)
    except anthropic.APIConnectionError as e:
        print(f"Error: could not reach the Anthropic API: {e}", file=sys.stderr)
        raise SystemExit(1)
    if message.stop_reason == "refusal":
        print("Error: the request was declined (stop_reason: refusal).", file=sys.stderr)
        raise SystemExit(1)
    text = "".join(block.text for block in message.content if block.type == "text").strip()
    if message.stop_reason == "max_tokens":
        print("Warning: the digest reached max_tokens and may be incomplete.", file=sys.stderr)
    if not text:
        print(f"Error: the response contained no text (stop_reason: {message.stop_reason}).", file=sys.stderr)
        raise SystemExit(1)
    return text, message.usage, message.model


def report_usage(usage, model):
    """Print the token usage of the request and an estimate of its cost."""
    tokens_in  = usage.input_tokens + (usage.cache_creation_input_tokens or 0) + (usage.cache_read_input_tokens or 0)
    tokens_out = usage.output_tokens
    line       = f"Usage ({model}): {tokens_in} input tokens, {tokens_out} output tokens"
    if model in PRICES:
        price_in, price_out = PRICES[model]
        line += f"; estimated cost ${(tokens_in * price_in + tokens_out * price_out) / 1.0e6:.2f}"
    print(line, file=sys.stderr)


def markdown_to_slack_line(line):
    """Convert one line of the GitHub-flavored Markdown of the digest to Slack mrkdwn."""
    heading = re.match(r"^#{1,6}\s+(.*)$", line)
    if heading:
        line = "*" + heading.group(1).strip().replace("**", "") + "*"
    else:
        line = re.sub(r"\*\*(.+?)\*\*", r"*\1*", line)
        line = re.sub(r"^(\s*)[-*]\s+", "\\1\u2022 ", line)
    return re.sub(r"\[([^\]]+)\]\((https?://[^)\s]+)\)", r"<\2|\1>", line)


def markdown_to_slack(text):
    """Convert the GitHub-flavored Markdown of the digest to Slack mrkdwn."""
    return "\n".join(markdown_to_slack_line(line) for line in text.splitlines())


def split_for_slack(text, limit):
    """Convert the digest to Slack mrkdwn, split into messages of at most `limit` characters.

    Messages are split before a heading where possible, else between lines; only a single line longer than the limit
    is itself cut."""
    sections = []
    for line in text.splitlines():
        converted = markdown_to_slack_line(line)
        if re.match(r"^#{1,6}\s", line) or not sections:
            sections.append([converted])
        else:
            sections[-1].append(converted)
    pieces = []
    for section in sections:
        block = "\n".join(section).strip("\n")
        if not block:
            continue
        if len(block) <= limit:
            pieces.append(block)
            continue
        for line in section:
            while len(line) > limit:
                pieces.append(line[:limit])
                line = line[limit:]
            pieces.append(line)
    messages = []
    for piece in pieces:
        if messages and len(messages[-1]) + 2 + len(piece) <= limit:
            messages[-1] += ("\n\n" if re.match(r"^\*", piece) else "\n") + piece
        else:
            messages.append(piece)
    return [message.strip("\n") for message in messages if message.strip()]


def post_to_slack(url, payload, max_retries=4):
    """Post a payload to a Slack workflow webhook, retrying transient failures."""
    data  = json.dumps(payload).encode("utf-8")
    delay = 1
    for attempt in range(1, max_retries + 1):
        request = urllib.request.Request(url, data=data, headers={"Content-type": "application/json"}, method="POST")
        try:
            with urllib.request.urlopen(request, timeout=10) as response:
                if 200 <= response.getcode() < 300:
                    return
                transient = response.getcode() == 429 or response.getcode() >= 500
                print(f"Slack webhook returned HTTP {response.getcode()} (attempt {attempt}).", file=sys.stderr)
        except urllib.error.HTTPError as e:
            transient = e.code == 429 or e.code >= 500
            print(f"Slack webhook HTTPError {e.code} (attempt {attempt}).", file=sys.stderr)
        except urllib.error.URLError as e:
            transient = True
            print(f"Slack webhook URLError (attempt {attempt}): {e}", file=sys.stderr)
        if not transient or attempt == max_retries:
            print("Error: failed to post the digest to Slack.", file=sys.stderr)
            raise SystemExit(1)
        time.sleep(delay)
        delay *= 2


def parse_date(text):
    """Parse an ISO date or date-time, taken as UTC if it has no time zone."""
    value = datetime.fromisoformat(text)
    if value.tzinfo is None:
        value = value.replace(tzinfo=timezone.utc)
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description="Write a digest of the changes merged to master over the past week.")
    parser.add_argument("--ref",    default="origin/master", help="branch whose first-parent history is summarized")
    parser.add_argument("--days",   type=float, default=7.0, help="length of the window, in days")
    parser.add_argument("--until",  type=parse_date, default=None, help="end of the window (default: now)")
    parser.add_argument("--output", default="weeklyDigest.md", help="file to write the digest to")
    parser.add_argument("--model",  default=DEFAULT_MODEL)
    parser.add_argument("--effort", default=DEFAULT_EFFORT, choices=["low", "medium", "high", "xhigh", "max"])
    parser.add_argument("--dry-run", action="store_true", help="write the prompt instead of requesting a digest")
    args = parser.parse_args(argv)

    repository = os.environ.get("GITHUB_REPOSITORY", "galacticusorg/galacticus")
    until      = args.until or datetime.now(timezone.utc)
    since      = until - timedelta(days=args.days)
    start, end = since.date().isoformat(), until.date().isoformat()
    changes    = collect_changes(args.ref, since, until)
    print(f"Found {len(changes)} merge(s) and direct commit(s) on {args.ref} from {start} to {end}.", file=sys.stderr)

    if not changes:
        digest = f"## Galacticus weekly digest: {start} to {end}\n\nNothing was merged to master this week.\n"
    else:
        prompt = build_prompt(format_history(changes, repository), start, end, len(changes))
        if args.dry_run:
            with open(args.output, "w") as f:
                f.write("SYSTEM PROMPT:\n\n" + SYSTEM_PROMPT + "\n\nUSER MESSAGE:\n\n" + prompt + "\n")
            print(f"Dry run: wrote the prompt ({len(prompt)} characters) to {args.output}.", file=sys.stderr)
            return
        text, usage, model = request_digest(prompt, args.model, args.effort)
        report_usage(usage, model)
        digest = text + "\n"

    with open(args.output, "w") as f:
        f.write(digest)
    print(f"Wrote the digest to {args.output}.", file=sys.stderr)

    slack_url = os.environ.get("SLACK_WEBHOOK_WEEKLYDIGEST_URL")
    if slack_url and not args.dry_run:
        # A Slack workflow limits the size of a message built from its variables, so post the digest as a sequence of
        # messages, each of which runs the workflow once. Leave room for the part label and the link to the full digest.
        messages = split_for_slack(digest, SLACK_MESSAGE_CHARS - 200)
        run_url  = None
        if os.environ.get("GITHUB_RUN_ID"):
            run_url = (f"{os.environ.get('GITHUB_SERVER_URL', 'https://github.com')}/{repository}"
                       f"/actions/runs/{os.environ['GITHUB_RUN_ID']}")
        for index, message in enumerate(messages, start=1):
            if len(messages) > 1:
                message = f"({index}/{len(messages)}) {message}"
            if index == len(messages) and run_url:
                message += f"\n\n<{run_url}|Full digest in the workflow run>"
            post_to_slack(slack_url, {"report": message, "start": start, "end": end})
            if index < len(messages):
                # Space the posts out so that the workflow runs, and so the messages, arrive in order.
                time.sleep(SLACK_POST_INTERVAL)
        print(f"Posted the digest to Slack in {len(messages)} message(s).", file=sys.stderr)


if __name__ == "__main__":
    main()
