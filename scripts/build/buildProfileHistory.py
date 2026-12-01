#!/usr/bin/env python3
# Add the summary of a build (written by `buildProfiler.py --summary`) to the build history.
# Andrew Benson (26-November-2026)
#
# The history is a JSON file holding `{"schema": 1, "builds": [<summary>, ...]}`, with builds in order of date. It is
# published, beside `buildProfileHistory.html` which displays it, on the project's GitHub Pages site, and updated by the
# CI/CD workflow on each build of master. A summary of a commit already in the history replaces it (so a re-run of a
# build does not appear twice), and only the most recent `--maximum` builds are kept, to bound the size of the file.
# Uses only the standard library, since it runs from a temporary copy while the gh-pages branch is checked out.
import argparse
import json
import os
import sys
from datetime import datetime

HISTORY_SCHEMA = 1


def add_build(history, summary, maximum):
    """Return the history (a dictionary as described above) with the summary of a build added."""
    builds = [build for build in history.get('builds', []) if summary.get('commit') is None or build.get('commit') != summary['commit']]
    builds.append(summary)
    builds.sort(key=lambda build: datetime.fromisoformat(build['date']))
    return {'schema': HISTORY_SCHEMA, 'builds': builds[-maximum:] if maximum > 0 else builds}


def main():
    parser = argparse.ArgumentParser(description="Add the summary of a build to the build history.")
    parser.add_argument('historyFile', help="Path to the history file (created if it does not exist)")
    parser.add_argument('summaryFile', help="Path to the summary of the build, as written by `buildProfiler.py --summary`")
    parser.add_argument('--maximum', type=int, default=1000, help="The greatest number of builds to keep (0 for no limit)")
    args = parser.parse_args()

    with open(args.summaryFile) as f:
        summary = json.load(f)
    history = {'schema': HISTORY_SCHEMA, 'builds': []}
    if os.path.exists(args.historyFile):
        with open(args.historyFile) as f:
            history = json.load(f)
        if history.get('schema') != HISTORY_SCHEMA:
            print(f"Unsupported build history schema: {history.get('schema')}", file=sys.stderr)
            raise SystemExit(1)
    history = add_build(history, summary, args.maximum)
    # Write to a temporary file and move it into place, so that an interrupted write can not corrupt the history.
    temporary = args.historyFile + '.new'
    with open(temporary, 'w') as f:
        json.dump(history, f, separators=(',', ':'))
    os.replace(temporary, args.historyFile)
    count = len(history['builds'])
    print(f"Build history now holds {count} build{'' if count == 1 else 's'}.")


if __name__ == "__main__":
    main()
