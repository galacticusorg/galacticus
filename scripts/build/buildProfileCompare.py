#!/usr/bin/env python3
# Compare the build of a pull request with the build of master it was made on, and write the comparison as a comment.
# Andrew Benson (26-November-2026)
#
# Reads the summary of the pull request's build (written by `buildProfiler.py --summary`) and the build history of
# master (`buildProfileHistory.json`, as published on the project's GitHub Pages site), finds the build of master to
# compare against (that of the commit the pull request was merged onto, or failing that the latest build of master
# recorded), and writes a Markdown comment giving their totals side by side, and the tasks whose duration or peak
# memory changed most. Uses only the standard library.
import argparse
import json
import sys

HISTORY_SCHEMA = 1
REPOSITORY_URL = "https://github.com/galacticusorg/galacticus"
HISTORY_URL    = "https://galacticusorg.github.io/galacticus/dev/bench/meta/buildProfileHistory.html"

# Changes smaller than these are not reported: timings of CI builds vary from run to run.
DURATION_CHANGE_MINIMUM = (2.0, 0.20)                 # seconds, and fraction of the duration in master
MEMORY_CHANGE_MINIMUM   = (100 * 1024, 0.10)          # kilobytes, and fraction of the peak memory in master
TOTAL_CHANGE_NOTABLE    = 0.05                        # fraction: changes of the totals beyond this are marked
NEW_TASK_DURATION       = 5.0                         # seconds: summaries record every task taking at least this long...
TRACKED_MAXIMUM         = 100                         # ...unless their list of tasks is full (see `build_summary`)


def find_baseline(history, base_sha, jobs=None):
    """Return `(build, exact)`: the build of master to compare with, and whether it is the build of `base_sha` itself.
    Only builds measured in full (not those imported from old pages) are considered, and, if `jobs` is given, only
    those made with the same number of jobs. Returns `(None, False)` if there is none."""
    builds = [
        build for build in history.get('builds', [])
        if not build.get('approximate') and (jobs is None or build.get('jobs') in (None, jobs))
    ]
    for build in reversed(builds):
        if base_sha and build.get('commit') == base_sha:
            return build, True
    return (builds[-1], False) if builds else (None, False)


def task_index(summary):
    """Return the tasks recorded in a summary, keyed by `(name, kind)`, as dictionaries of their columns."""
    columns = summary.get('taskColumns') or ['name', 'kind', 'duration', 'cost', 'memoryKB']
    return {(row[0], row[1]): dict(zip(columns, row)) for row in summary.get('taskList') or []}


def compare(master, pr, rows=10):
    """Compare two build summaries. Returns a dictionary holding `totals` (a list of `(label, master, pr, unit)`),
    `durations` and `memories` (the tasks recorded in both whose duration or peak memory changed by more than the
    minimum changes above, largest changes first, at most `rows` of each), and `appeared` and `disappeared` (the tasks
    taking at least `NEW_TASK_DURATION` seconds in one build which were not recorded in the other, and so took less
    than that there, or were not run; this is judged only where the other build's list of tasks is not full, so
    that it holds every task of at least `NEW_TASK_DURATION` seconds)."""
    def mean_running(summary):
        return summary['taskSeconds'] / summary['wallTime'] if summary.get('taskSeconds') and summary.get('wallTime') else None
    totals = [
        ("Build time",              master.get('wallTime'),      pr.get('wallTime'),      'time'  ),
        ("Critical path",           master.get('criticalPath'),  pr.get('criticalPath'),  'time'  ),
        ("Peak memory (estimated)", master.get('memoryPeakKB'),  pr.get('memoryPeakKB'),  'memory'),
        ("Mean tasks running",      mean_running(master),        mean_running(pr),        'number'),
        ("One task running",        master.get('soloSeconds'),   pr.get('soloSeconds'),   'time'  ),
        ("Tasks",                   master.get('tasks'),         pr.get('tasks'),         'count' ),
    ]
    totals = [total for total in totals if total[1] is not None and total[2] is not None]
    before = task_index(master)
    after  = task_index(pr)
    durations = []
    memories  = []
    for key in before.keys() & after.keys():
        old, new = before[key], after[key]
        change   = new['duration'] - old['duration']
        if abs(change) >= max(DURATION_CHANGE_MINIMUM[0], DURATION_CHANGE_MINIMUM[1] * old['duration']):
            durations.append((key, old['duration'], new['duration']))
        if old['memoryKB'] > 0 and new['memoryKB'] > 0:
            change = new['memoryKB'] - old['memoryKB']
            if abs(change) >= max(MEMORY_CHANGE_MINIMUM[0], MEMORY_CHANGE_MINIMUM[1] * old['memoryKB']):
                memories.append((key, old['memoryKB'], new['memoryKB']))
    durations.sort(key=lambda entry: abs(entry[2] - entry[1]), reverse=True)
    memories .sort(key=lambda entry: abs(entry[2] - entry[1]), reverse=True)
    appeared    = sorted(((key, after [key]['duration']) for key in after .keys() - before.keys()
                          if after [key]['duration'] >= NEW_TASK_DURATION), key=lambda entry: entry[1], reverse=True
                         ) if len(before) < TRACKED_MAXIMUM else []
    disappeared = sorted(((key, before[key]['duration']) for key in before.keys() - after .keys()
                          if before[key]['duration'] >= NEW_TASK_DURATION), key=lambda entry: entry[1], reverse=True
                         ) if len(after ) < TRACKED_MAXIMUM else []
    return {'totals': totals, 'durations': durations[:rows], 'memories': memories[:rows],
            'appeared': appeared[:rows], 'disappeared': disappeared[:rows]}


def format_value(value, unit):
    if unit == 'time':
        return f"{value / 60:.1f} min" if value >= 600 else f"{value:.0f} s"
    if unit == 'memory':
        return f"{value / 1024 / 1024:.2f} GB"
    if unit == 'number':
        return f"{value:.2f}"
    return f"{value:,}"


def format_change(old, new, unit):
    """Return the change from `old` to `new`, as a signed difference and percentage, in bold if it is notable."""
    if unit == 'memory':
        difference = f"{(new - old) / 1024:+,.0f} MB"
    elif unit == 'time':
        difference = f"{new - old:+.0f} s"
    elif unit == 'number':
        difference = f"{new - old:+.2f}"
    else:
        difference = f"{new - old:+,}"
    if not old:
        return difference
    fraction = (new - old) / old
    text     = f"{difference} ({100.0 * fraction:+.1f}%)"
    return f"**{text}**" if abs(fraction) >= TOTAL_CHANGE_NOTABLE else text


def code(text):
    """Return text as inline code in Markdown (with any backticks replaced, since task names come from file names)."""
    return "`" + str(text).replace("`", "'") + "`"


def render_comment(master, pr, exact, comparison, base_sha=None, pr_commit=None, run_url=None):
    """Return the comment, in Markdown."""
    lines = ["### Build profile", ""]
    if master is None:
        lines.append("No build of master measured in full" + (f" at `-j{pr['jobs']}`" if pr.get('jobs') else "") + " has been "
                     "recorded in the [build history](" + HISTORY_URL + ") yet (builds imported from old profile pages are only "
                     "approximate), so there is nothing to compare this build with.")
        if run_url:
            lines += ["", f"The full profile of this build is in the `build-profile` artifact of [this run]({run_url})."]
        return "\n".join(lines) + "\n"
    master_commit = master.get('commit') or ''
    master_link   = f"[{code(master_commit[:10])}]({REPOSITORY_URL}/commit/{master_commit})" if master_commit else "an unknown commit"
    if master.get('runUrl'):
        master_link += f" ([run]({master['runUrl']}))"
    if exact:
        lines.append(f"This build compared with the build of master it was merged onto, {master_link}.")
    else:
        lines.append(f"This build compared with the latest build of master recorded, {master_link} of {master.get('date', '')[:10]}"
                     + (f": the commit this pull request was merged onto ({code(base_sha[:10])}) has no record yet." if base_sha else "."))
    if master.get('jobs') and pr.get('jobs') and master['jobs'] != pr['jobs']:
        lines.append(f"Note that master was built with `-j{master['jobs']}`, and this build with `-j{pr['jobs']}`.")
    master_compiler = (master.get('details') or {}).get('Compiler')
    pr_compiler     = (pr    .get('details') or {}).get('Compiler')
    if master_compiler and pr_compiler and master_compiler != pr_compiler:
        lines.append(f"The compiler differs: {code(master_compiler)} for master, {code(pr_compiler)} here.")
    lines += ["", "| | master | this pull request | change |", "|---|---:|---:|---:|"]
    for label, old, new, unit in comparison['totals']:
        lines.append(f"| {label} | {format_value(old, unit)} | {format_value(new, unit)} | {format_change(old, new, unit)} |")
    lines += ["", f"Changes of more than {100 * TOTAL_CHANGE_NOTABLE:.0f}% are in bold. CI timings vary by a few percent from run to "
                  "run, so small changes may be noise."]

    def task_table(title, entries, unit, note):
        if not entries:
            return []
        table = ["", f"<details><summary>{title} ({len(entries)})</summary>", "", note, "",
                 "| Task | Kind | master | this pull request | change |", "|---|---|---:|---:|---:|"]
        for (name, kind), old, new in entries:
            table.append(f"| {code(name)} | {kind} | {format_value(old, unit)} | {format_value(new, unit)} | {format_change(old, new, unit)} |")
        return table + ["", "</details>"]
    lines += task_table("Tasks whose duration changed most", [(key, old, new) for key, old, new in comparison['durations']], 'time',
                        f"Tasks recorded in both builds whose duration changed by {DURATION_CHANGE_MINIMUM[0]:g} s and "
                        f"{100 * DURATION_CHANGE_MINIMUM[1]:.0f}% or more.")
    lines += task_table("Tasks whose peak memory changed most", comparison['memories'], 'memory',
                        f"Tasks recorded in both builds whose peak memory changed by {MEMORY_CHANGE_MINIMUM[0] // 1024} MB and "
                        f"{100 * MEMORY_CHANGE_MINIMUM[1]:.0f}% or more.")
    for title, entries, note in (
            ("Tasks taking longer than before", comparison['appeared'],
             f"Tasks of {NEW_TASK_DURATION:g} s or more here which master's build did not record, so took less than "
             f"{NEW_TASK_DURATION:g} s there, or are new."),
            ("Tasks taking less time than before", comparison['disappeared'],
             f"Tasks of {NEW_TASK_DURATION:g} s or more in master's build which this build did not record, so took less "
             f"than {NEW_TASK_DURATION:g} s here, or are gone.")):
        if entries:
            lines += ["", f"<details><summary>{title} ({len(entries)})</summary>", "", note, "",
                      "| Task | Kind | Duration |", "|---|---|---:|"]
            lines += [f"| {code(name)} | {kind} | {duration:.0f} s |" for (name, kind), duration in entries]
            lines += ["", "</details>"]
    lines.append("")
    links = []
    if run_url:
        links.append(f"The full profile of this build is in the `build-profile` artifact of [this run]({run_url})")
    links.append(f"the history of master's builds is [here]({HISTORY_URL})")
    lines.append("; ".join(links) + ".")
    if pr_commit:
        lines += ["", f"<sub>Built from {code(pr_commit[:10])}.</sub>"]
    return "\n".join(lines) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description="Compare the build of a pull request with the build of master it was made on.")
    parser.add_argument('historyFile', help="Path to the build history of master (`buildProfileHistory.json`); may be missing")
    parser.add_argument('summaryFile', help="Path to the summary of the pull request's build (`buildProfiler.py --summary`)")
    parser.add_argument('commentFile', help="Path to which to write the comment (Markdown)")
    parser.add_argument('--baseSha',  default=None, help="The commit of master which the pull request was merged onto")
    parser.add_argument('--prCommit', default=None, help="The head commit of the pull request")
    parser.add_argument('--runUrl',   default=None, help="The URL of the CI run which made the pull request's build")
    args = parser.parse_args(argv)

    with open(args.summaryFile) as f:
        pr = json.load(f)
    try:
        with open(args.historyFile) as f:
            history = json.load(f)
    except (OSError, json.JSONDecodeError) as error:
        print(f"No usable build history ({error}); writing a comment without a comparison.", file=sys.stderr)
        history = {'schema': HISTORY_SCHEMA, 'builds': []}
    if history.get('schema') != HISTORY_SCHEMA:
        print(f"Unsupported build history schema: {history.get('schema')}", file=sys.stderr)
        history = {'schema': HISTORY_SCHEMA, 'builds': []}
    master, exact = find_baseline(history, args.baseSha, pr.get('jobs'))
    comparison    = compare(master, pr) if master else None
    with open(args.commentFile, 'w') as f:
        f.write(render_comment(master, pr, exact, comparison, args.baseSha, args.prCommit, args.runUrl))


if __name__ == "__main__":
    main()
