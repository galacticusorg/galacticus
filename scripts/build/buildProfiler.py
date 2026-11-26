#!/usr/bin/env python3
import argparse
import heapq
import html
import json
import math
import re
import sys
from datetime import datetime, timezone

# Parse profiling information from a build log file.
# Andrew Benson (21-June-2021)

# Generates a web page reporting how the time and memory of a build were spent: a zoomable timeline of the
# tasks run (packed into lanes), with the number of tasks running and their summed memory against the
# build's job and memory limits, and tables of the costliest and most memory-hungry tasks.

# One task record, as written by `profiler.sh` (the SHELL of `make BUILDPROFILE=yes` builds):
#   ++Task: {<start>|<stop>|<maxRSS kB, or -1>} '<command>'
# Start and stop times are RFC 3339 (with a space between date and time), with microseconds where
# the producer's `date` supports them, and whole seconds otherwise. Older logs omit the maxRSS field.
TASK_PATTERN = re.compile(r"^\+\+Task: \{([\s\d\+\-:\.]+)\|([\s\d\+\-:\.]+)(?:\|(-?\d+))?\} '(.*)")

# Patterns used to give tasks short, human-readable names. Recipe lines are logged as make passed
# them to its shell: variables are expanded, but shell substitutions (`$source`, backticks) are not.
_BUILD_PATH = re.compile(r"^(?:\./)?work/build[^/\s]*/")
_SCRIPT     = re.compile(r"^(?:\./)?scripts/build/(\w+)\.py(?:\s+(.*))?$", re.S)
_OUTPUT     = re.compile(r"\s-o\s+(\S+)")
_COMPILE    = re.compile(r"\s-c\s")
# The object-file recipe begins by naming its diagnostics file (`diag=<object>.o.diag.$$`). Logs
# written before `profiler.sh` joined multi-line commands into one line hold only this first line.
_OBJECT     = re.compile(r"^diag=(\S+\.o)\.diag\.")
_COMPILER   = re.compile(r"(?:^|[\s;])(?:\S*/)?(?:gfortran|gcc|g\+\+|cc|c\+\+|clang|clang\+\+|mpif90|mpicc|mpicxx)(?:-\d+)?\s")


def strip_build_path(path):
    """Remove quotes, and the build directory (e.g. `./work/build/`, `./work/buildMPI/`), from a path."""
    return _BUILD_PATH.sub("", path.strip("'\""))


def strip_source_path(path):
    """Remove the source directory (`source/` or `./source/`) from the start of a path."""
    return path.removeprefix("./").removeprefix("source/")


def describe_command(command):
    """Return a short name, and a kind, for the command of a build task.

    The kind is `preprocess`, `compile` or `link`; the name of the build script run (e.g.
    `sourceDigests` for `scripts/build/sourceDigests.py`); or `other`. A compile or link is
    recognized by its compiler and named by its output (`-o`), so commands which begin with shell
    variable assignments are named by what they build. The object-file recipe is recognized by its
    diagnostics file, which it names first.
    """
    command = command.strip()
    if command.endswith("'"):
        command = command[:-1].rstrip()
    obj = _OBJECT.match(command)
    if obj:
        return strip_build_path(obj.group(1)), "compile"
    script = _SCRIPT.match(command)
    if script:
        name      = script.group(1)
        arguments = [argument.strip("'\"") for argument in (script.group(2) or "").split()]
        if name == "preprocess" and arguments:
            return strip_source_path(arguments[0]), "preprocess"
        # Name the task by its first argument that looks like a source file or build product, or
        # otherwise by the script itself.
        for argument in arguments:
            if argument.startswith(("./work/", "work/", "./source/", "source/")) or argument.endswith((".exe", ".o", ".d", ".F90")):
                return strip_source_path(strip_build_path(argument)), name
        return name, name
    if _COMPILER.search(command + " "):
        output = _OUTPUT.search(command)
        target = strip_build_path(output.group(1)) if output else None
        if _COMPILE.search(command + " "):
            return (target if target else command[:80]), "compile"
        if target:
            return target, "link"
    return command[:80], "other"


def parse_task_line(line):
    """Parse one `++Task:` line of a build log, returning a dictionary describing the task, or None for any other line."""
    m = TASK_PATTERN.match(line)
    if not m:
        return None
    command = m.group(4).rstrip()
    if command.endswith("'"):
        command = command[:-1]
    name, kind = describe_command(command)
    # Peak resident set size of the task, in kilobytes. The profiler reports -1 (or, in older
    # build logs, omits the field entirely) when memory usage could not be measured.
    memory_str = m.group(3)
    return {
        'command':   command,
        'name':      name,
        'kind':      kind,
        'startTime': datetime.fromisoformat(m.group(1).strip()),
        'endTime':   datetime.fromisoformat(m.group(2).strip()),
        'memoryKB':  int(memory_str) if memory_str is not None else -1,
    }


def analyze_tasks(tasks):
    """Compute the concurrency, cost and memory profile of a build from all of its tasks.

    Times are measured in seconds from the start of the earliest task, and each task is taken to run
    over the half-open interval [start, end). Sets, for every task, `start` and `end` (times, in
    seconds) and `cost`: the integral over the task's run of 1/N(t), where N(t) is the number of
    tasks running at time t. The costs of all tasks sum to the time during which any task was
    running, so a task's cost is its share of the build's wall time. Returns a dictionary holding:

    `wallTime`
        the time from the start of the earliest task to the end of the latest;
    `steps`
        the profile of the build, as a list of `(time, running, memoryKB)` tuples, each giving the
        number of tasks running, and the sum of their peak resident set sizes, from that time until
        the time of the next tuple;
    `memoryPeakKB`, `memoryPeakTime`
        the largest sum of peak resident set sizes of tasks running together, and when it occurred
        (an upper bound on the memory in use, since the tasks' peaks need not coincide; tasks whose
        memory was not measured contribute nothing);
    `runningMaximum`
        the largest number of tasks running together.
    """
    time_origin = min(task['startTime'] for task in tasks)
    events      = []
    for task in tasks:
        task['start'] = (task['startTime'] - time_origin).total_seconds()
        task['end']   = (task['endTime']   - time_origin).total_seconds()
        memory        = max(task['memoryKB'], 0)
        # A task which ends at the time another starts does not overlap it, so at equal times ends
        # (sorting as 0) are processed before starts (sorting as 1).
        events.append((task['start'], 1, +1, +memory))
        events.append((task['end'  ], 0, -1, -memory))
    events.sort(key=lambda event: (event[0], event[1]))
    # Sweep through the events, building the step profile, and the cumulative integral of 1/N(t),
    # from which the cost of each task is the difference of its values at the task's end and start.
    steps            = []
    cumulative       = {}
    running          = 0
    memory           = 0
    integral         = 0.0
    time_previous    = 0.0
    memory_peak      = 0
    memory_peak_time = 0.0
    running_maximum  = 0
    for time, _, change_running, change_memory in events:
        if running > 0:
            integral += (time - time_previous) / running
        cumulative[time] = integral
        running         += change_running
        memory          += change_memory
        time_previous    = time
        if steps and steps[-1][0] == time:
            steps[-1] = (time, running, memory)
        else:
            steps.append((time, running, memory))
        if memory > memory_peak:
            memory_peak      = memory
            memory_peak_time = time
        running_maximum = max(running_maximum, running)
    for task in tasks:
        task['cost'] = cumulative[task['end']] - cumulative[task['start']]
    return {
        'wallTime':       max(task['end'] for task in tasks),
        'steps':          steps,
        'memoryPeakKB':   memory_peak,
        'memoryPeakTime': memory_peak_time,
        'runningMaximum': running_maximum,
    }


def assign_lanes(tasks):
    """Pack tasks into lanes, such that no two tasks in a lane overlap, using as few lanes as possible.

    Tasks are taken in order of start time, each into the lowest-numbered lane that is free when it starts
    (a lane is free at the time its last task ends). The number of lanes used is then the greatest number of
    the tasks running together. Sets `lane` for every task, and returns the number of lanes.
    """
    free    = []  # Heap of lanes which are free.
    active  = []  # Heap of (end time, lane) of the tasks running.
    lanes   = 0
    for task in sorted(tasks, key=lambda task: (task['start'], task['end'])):
        while active and active[0][0] <= task['start']:
            heapq.heappush(free, heapq.heappop(active)[1])
        if free:
            lane = heapq.heappop(free)
        else:
            lane   = lanes
            lanes += 1
        task['lane'] = lane
        heapq.heappush(active, (task['end'], lane))
    return lanes


def bin_profile(steps, wall_time, bins=4000):
    """Reduce the step profile of the build to bins of equal width.

    Returns a dictionary holding the bin `width` (in seconds), and for each bin the mean (`runningMean`) and
    greatest (`runningMaximum`) number of tasks running, and the greatest summed memory (`memoryMaximumKB`), so
    that the peaks of the build survive the reduction.
    """
    width            = max(wall_time / bins, 0.05)
    count            = max(int(math.ceil(wall_time / width)), 1)
    running_mean     = [0.0] * count
    running_maximum  = [0]   * count
    memory_maximum   = [0]   * count
    for (time, running, memory), (time_next, _, _) in zip(steps, steps[1:]):
        if time_next <= time:
            continue
        first = min(int(time      / width), count - 1)
        last  = min(int(time_next / width), count - 1)
        # A step ending exactly on a bin boundary does not reach into the next bin.
        if last > first and time_next <= last * width:
            last -= 1
        for i in range(first, last + 1):
            overlap = min(time_next, (i + 1) * width) - max(time, i * width)
            running_mean[i]   += running * max(overlap, 0.0) / width
            running_maximum[i] = max(running_maximum[i], running)
            memory_maximum [i] = max(memory_maximum [i], memory )
    return {
        'width':           width,
        'runningMean':     [round(value, 3) for value in running_mean],
        'runningMaximum':  running_maximum,
        'memoryMaximumKB': memory_maximum,
    }


# Kinds of task, as drawn in the timeline. Build scripts other than the preprocessor are drawn as one kind.
KINDS_DRAWN = ('compile', 'link', 'preprocess', 'script', 'other')


def drawn_kind(kind):
    """Return the kind under which a task of the given kind is drawn in the timeline."""
    return kind if kind in KINDS_DRAWN else 'script'


def timeline_data(tasks, profile, durationMinimum, jobs=None, memoryLimitGB=None, drawMinimum=0.05, commandMinimum=1.0):
    """Assemble the data for the report's timeline.

    The timeline draws every task other than those of kind `other` shorter than `drawMinimum` seconds (most of a
    build's tasks, which are trivial shell commands; they are still counted in the profiles of running tasks and
    memory, which are found from all tasks). Full commands are included for tasks of at least `commandMinimum`
    seconds, to keep the report small.
    """
    drawn = [task for task in tasks if task['kind'] != 'other' or task['end'] - task['start'] >= drawMinimum]
    lanes = assign_lanes(drawn)
    names = sorted({task['name'] for task in drawn})
    index = {name: i for i, name in enumerate(names)}
    rows  = []
    commands = {}
    costliest = max(tasks, key=lambda task: task['cost'])
    for task in sorted(drawn, key=lambda task: task['start']):
        if task['end'] - task['start'] >= commandMinimum:
            commands[len(rows)] = task['command'][:2000]
        rows.append([
            round(task['start'], 3),
            round(task['end'] - task['start'], 3),
            task['lane'],
            KINDS_DRAWN.index(drawn_kind(task['kind'])),
            index[task['name']],
            task['memoryKB'],
            round(task['cost'], 3),
        ])
    return {
        'wallTime':        round(profile['wallTime'], 3),
        'jobs':            jobs,
        'memoryLimitKB':   memoryLimitGB * 1024 * 1024 if memoryLimitGB else None,
        'memoryPeakKB':    profile['memoryPeakKB'],
        'memoryPeakTime':  round(profile['memoryPeakTime'], 3),
        'lanes':           lanes,
        'kinds':           KINDS_DRAWN,
        'names':           names,
        'columns':         ['start', 'duration', 'lane', 'kind', 'name', 'memoryKB', 'cost'],
        'tasks':           rows,
        'commands':        commands,
        'costliest':       costliest['name'],
        'tasksTotal':      len(tasks),
        'tasksDrawn':      len(drawn),
        'drawMinimum':     drawMinimum,
        'durationMinimum': durationMinimum,
        'profile':         bin_profile(profile['steps'], profile['wallTime']),
    }


# Version of the build summary record (see `build_summary`), to be incremented on any incompatible change.
SUMMARY_SCHEMA = 1


def build_summary(tasks, profile, commit=None, runUrl=None, jobs=None, memoryLimitGB=None, tracked=100):
    """Return a compact summary of a build, as recorded in the build history (see `buildProfileHistory.py`).

    The summary holds the build's totals, the number, task-seconds and cost of its tasks of each kind, and the
    duration, cost and peak memory of the tasks worth following from build to build: those of 5 s or more, those of
    1 GB or more, and the 30 costliest, up to `tracked` tasks in all (costliest first).
    """
    kinds = {}
    for task in tasks:
        kind = kinds.setdefault(drawn_kind(task['kind']), {'tasks': 0, 'taskSeconds': 0.0, 'cost': 0.0})
        kind['tasks']       += 1
        kind['taskSeconds'] += task['end'] - task['start']
        kind['cost']        += task['cost']
    by_cost  = sorted(tasks, key=lambda task: task['cost'], reverse=True)
    selected = [
        task for i, task in enumerate(by_cost)
        if i < 30 or task['end'] - task['start'] >= 5.0 or task['memoryKB'] >= 1024 * 1024
    ][:tracked]
    return {
        'schema':         SUMMARY_SCHEMA,
        'source':         'ci' if runUrl else 'local',
        'commit':         commit,
        'date':           min(task['startTime'] for task in tasks).astimezone(timezone.utc).isoformat(timespec='seconds'),
        'runUrl':         runUrl,
        'jobs':           jobs,
        'memoryLimitKB':  int(memoryLimitGB * 1024 * 1024) if memoryLimitGB else None,
        'wallTime':       round(profile['wallTime'], 2),
        'taskSeconds':    round(sum(task['end'] - task['start'] for task in tasks), 2),
        'tasks':          len(tasks),
        'runningMaximum': profile['runningMaximum'],
        'memoryPeakKB':   profile['memoryPeakKB'],
        'kinds':          {
            name: {'tasks': kind['tasks'], 'taskSeconds': round(kind['taskSeconds'], 2), 'cost': round(kind['cost'], 2)}
            for name, kind in sorted(kinds.items())
        },
        'taskColumns':    ['name', 'kind', 'duration', 'cost', 'memoryKB'],
        'taskList':       [
            [task['name'], task['kind'], round(task['end'] - task['start'], 2), round(task['cost'], 2), task['memoryKB']]
            for task in selected
        ],
    }


def format_memory(kilobytes):
    """Return a human-readable memory size, or 'n/a' if the size is unknown."""
    if kilobytes is None or kilobytes < 0:
        return "n/a"
    return f"{kilobytes / 1024.0:.1f} MB"


def script_json(data):
    """Serialize data as JSON for inclusion in a script element, escaping `<` so that no string can close it."""
    return json.dumps(data, separators=(',', ':')).replace('<', '\\u003c')


def main():
    parser = argparse.ArgumentParser(description="Parse profiling information from a build log file.")
    parser.add_argument('buildLogFile',  help="Path to the build log file")
    parser.add_argument('profileFile',   help="Path to the output HTML profile file")
    parser.add_argument('--durationMinimum', type=float, default=1,
                        help="The shortest duration task (in seconds) to list in the report's tables")
    parser.add_argument('--jobs', type=int, default=None,
                        help="The number of parallel make jobs (`-j`) of the build, drawn as a limit in the report")
    parser.add_argument('--memoryLimit', type=float, default=None,
                        help="The memory (in GB) of the machine which ran the build, drawn as a limit in the report")
    parser.add_argument('--summary', default=None,
                        help="Path to which to write a summary of the build (JSON), for the build history")
    parser.add_argument('--commit', default=None,
                        help="The commit (hash) built, shown in the report and recorded in the summary")
    parser.add_argument('--runUrl', default=None,
                        help="The URL of the CI run which made the build, linked from the report and recorded in the summary")
    args = parser.parse_args()

    # Parse profiling information from the file. All tasks are kept: concurrency, cost, memory and the
    # wall time are found from all of them, and the minimum duration applies only to what is listed.
    with open(args.buildLogFile) as f:
        tasks = [task for task in map(parse_task_line, f) if task is not None]
    if not tasks:
        print("No tasks found in build log.", file=sys.stderr)
        raise SystemExit(1)

    # Determine whether any memory usage information is available.
    memory_available = any(task['memoryKB'] > 0 for task in tasks)

    profile      = analyze_tasks(tasks)
    wall_time    = profile['wallTime']
    task_seconds = sum(task['end'] - task['start'] for task in tasks)
    tasks_listed = [task for task in tasks if task['end'] - task['start'] >= args.durationMinimum]
    cost_listed  = sum(task['cost'] for task in tasks_listed)
    data         = timeline_data(tasks, profile, args.durationMinimum, args.jobs, args.memoryLimit)

    # Summary statistics.
    summary = [
        ("Build time",       f"{wall_time:.0f} s"),
        ("Tasks",            f"{len(tasks)}"),
        ("Mean running",     f"{task_seconds / max(wall_time, 1.0e-6):.2f}"
                             + (f" of {args.jobs} jobs" if args.jobs else "")),
        ("Most running",     f"{profile['runningMaximum']}"),
    ]
    if memory_available:
        summary.append(("Peak memory (est.)", f"{profile['memoryPeakKB'] / 1024 / 1024:.1f} GB"
                        + (f" of {args.memoryLimit:g} GB" if args.memoryLimit else "")))
    summary.append(("Costliest task", f"{data['costliest']}"))

    # Tables of the tasks listed, by cost and by peak memory.
    def table(rows, columns):
        header = "".join(f"<th>{html.escape(column)}</th>" for column in columns)
        body   = "".join("<tr>" + "".join(f"<td>{html.escape(str(cell))}</td>" for cell in row) + "</tr>\n" for row in rows)
        return f"<table><thead><tr>{header}</tr></thead><tbody>\n{body}</tbody></table>"
    table_cost = table(
        [
            (task['name'], task['kind'], f"{task['end'] - task['start']:.1f}", f"{task['cost']:.1f}",
             f"{100.0 * task['cost'] / max(wall_time, 1.0e-6):.2f}%", format_memory(task['memoryKB']))
            for task in sorted(tasks_listed, key=lambda task: task['cost'], reverse=True)
        ],
        ("Task", "Kind", "Duration (s)", "Cost (s)", "Share of build", "Peak memory"),
    )
    table_memory = table(
        [
            (task['name'], task['kind'], format_memory(task['memoryKB']))
            for task in sorted(tasks, key=lambda task: task['memoryKB'], reverse=True)[:25]
        ],
        ("Task", "Kind", "Peak memory"),
    ) if memory_available else "<p>No memory measurements are available.</p>"

    if args.summary:
        with open(args.summary, 'w') as out:
            json.dump(build_summary(tasks, profile, args.commit, args.runUrl, args.jobs, args.memoryLimit), out,
                      separators=(',', ':'))

    # The context of the build: when, what, and where.
    context = [f"Built {min(task['startTime'] for task in tasks).strftime('%Y-%m-%d %H:%M %Z').strip()}"]
    if args.commit:
        commit = html.escape(args.commit)
        context.append(f"from commit <a href=\"{REPOSITORY_URL}/commit/{commit}\"><code>{commit[:10]}</code></a>")
    if args.runUrl:
        context.append(f"in <a href=\"{html.escape(args.runUrl)}\">this CI run</a>")
    context = " ".join(context) + f". <a href=\"{HISTORY_URL}\">Build history</a>."

    page = PAGE_TEMPLATE
    page = page.replace("@CONTEXT@", context)
    page = page.replace("@SUMMARY@", "".join(
        f"<div class=\"stat\"><div class=\"label\">{html.escape(label)}</div><div class=\"value\">{html.escape(value)}</div></div>"
        for label, value in summary
    ))
    page = page.replace("@LISTED@", html.escape(
        f"The {len(tasks_listed)} tasks which ran for {args.durationMinimum:g} s or longer, "
        f"with {100.0 * cost_listed / max(wall_time, 1.0e-6):.1f}% of the build's cost. "
        f"A task's cost is its share of the build's wall time: the integral, over its run, of 1/N, "
        f"where N is the number of tasks running."
    ))
    page = page.replace("@TABLE_COST@",   table_cost  )
    page = page.replace("@TABLE_MEMORY@", table_memory)
    page = page.replace("@DATA@",         script_json(data))
    with open(args.profileFile, 'w') as out:
        out.write(page)


# The repository, and the build history page on its GitHub Pages site.
REPOSITORY_URL = "https://github.com/galacticusorg/galacticus"
HISTORY_URL    = "https://galacticusorg.github.io/galacticus/dev/bench/meta/buildProfileHistory.html"

# The report page. The timeline is drawn on a canvas by the script below (no external libraries are needed).
PAGE_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Galacticus Build Profile</title>
<style>
 :root {
  --bg: #ffffff; --fg: #1f2328; --muted: #656d76; --grid: #d8dee4; --panel: #f6f8fa; --limit: #cf222e;
  --compile: #0072b2; --link: #d55e00; --preprocess: #009e73; --script: #cc79a7; --other: #8c959f;
  --running: #0072b2; --memory: #e69f00;
 }
 @media (prefers-color-scheme: dark) {
  :root {
   --bg: #0d1117; --fg: #e6edf3; --muted: #8d96a0; --grid: #30363d; --panel: #161b22; --limit: #ff7b72;
   --compile: #56b4e9; --link: #e69f00; --preprocess: #2fc49a; --script: #e08cc0; --other: #6e7681;
   --running: #56b4e9; --memory: #f0c050;
  }
 }
 body { margin: 0; padding: 16px; background: var(--bg); color: var(--fg); font: 14px/1.45 system-ui, -apple-system, "Segoe UI", sans-serif; }
 h1 { font-size: 20px; margin: 0 0 12px; }
 h2 { font-size: 16px; margin: 24px 0 8px; }
 .stats { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 16px; }
 .stat { background: var(--panel); border: 1px solid var(--grid); border-radius: 6px; padding: 6px 12px; min-width: 7em; }
 .stat .label { color: var(--muted); font-size: 12px; }
 .stat .value { font-size: 16px; font-variant-numeric: tabular-nums; }
 .controls { display: flex; flex-wrap: wrap; align-items: center; gap: 12px; margin-bottom: 6px; color: var(--muted); font-size: 12px; }
 .legend span { display: inline-flex; align-items: center; gap: 4px; margin-right: 10px; }
 .legend i { display: inline-block; width: 12px; height: 12px; border-radius: 2px; }
 button { font: inherit; color: var(--fg); background: var(--panel); border: 1px solid var(--grid); border-radius: 6px; padding: 2px 10px; cursor: pointer; }
 #timeline-box { position: relative; }
 canvas { display: block; width: 100%; cursor: crosshair; touch-action: none; }
 #tooltip { position: absolute; pointer-events: none; display: none; max-width: 36em; background: var(--panel); border: 1px solid var(--grid);
            border-radius: 6px; padding: 6px 8px; font-size: 12px; box-shadow: 0 2px 8px rgba(0,0,0,0.2); white-space: normal; z-index: 1; }
 #tooltip .name { font-weight: 600; word-break: break-all; }
 #tooltip .command { color: var(--muted); font-family: ui-monospace, monospace; font-size: 11px; word-break: break-all; margin-top: 4px; max-height: 8em; overflow: hidden; }
 .note { color: var(--muted); font-size: 12px; }
 a { color: var(--compile); }
 .table-box { overflow-x: auto; }
 table { border-collapse: collapse; font-variant-numeric: tabular-nums; }
 th, td { text-align: left; padding: 3px 10px; border-bottom: 1px solid var(--grid); white-space: nowrap; }
 th { color: var(--muted); font-weight: 600; }
</style>
</head>
<body>
<h1>Galacticus build profile</h1>
<p class="note">@CONTEXT@</p>
<div class="stats">@SUMMARY@</div>

<h2>Timeline</h2>
<div class="controls">
 <span class="legend" id="legend"></span>
 <button id="reset" type="button">Reset zoom</button>
 <span>Scroll to zoom, drag to pan, double-click to reset. The address records the view shown.</span>
</div>
<div id="timeline-box"><canvas id="timeline"></canvas><div id="tooltip"></div></div>
<p class="note" id="timeline-note"></p>

<h2>Costliest tasks</h2>
<p class="note">@LISTED@</p>
<div class="table-box">@TABLE_COST@</div>

<h2>Most memory-hungry tasks</h2>
<p class="note">Peak resident set size of each task, as measured by GNU <code>time</code>. For a link with <code>-flto=jobserver</code> this is the largest single process, not the sum of its parallel jobs.</p>
<div class="table-box">@TABLE_MEMORY@</div>

<script id="profile-data" type="application/json">@DATA@</script>
<script>
(function () {
 "use strict";
 const data    = JSON.parse(document.getElementById("profile-data").textContent);
 const canvas  = document.getElementById("timeline");
 const tooltip = document.getElementById("tooltip");
 const context = canvas.getContext("2d");
 const COLUMN  = {}; data.columns.forEach((name, i) => COLUMN[name] = i);
 const tasks   = data.tasks;
 const prof    = data.profile;
 const GB      = 1024 * 1024;

 // Layout, in CSS pixels.
 const LEFT = 64, RIGHT = 12, PANEL = 90, GAP = 14, AXIS = 22, LANE = 14;
 const top = { running: 4 };
 top.memory = top.running + PANEL + GAP;
 top.lanes  = top.memory  + PANEL + GAP;
 const height = top.lanes + Math.max(data.lanes, 1) * LANE + AXIS;

 // Tasks of each lane, in order of start time, for finding the task under the pointer.
 const lanes = [];
 for (let i = 0; i < data.lanes; i++) lanes.push([]);
 tasks.forEach((task, i) => lanes[task[COLUMN.lane]].push(i));

 let view  = { start: 0, end: Math.max(data.wallTime, 1e-3) };
 let hover = null;
 let width = 0;

 function css(name) { return getComputedStyle(document.documentElement).getPropertyValue("--" + name).trim(); }
 function x(time)   { return LEFT + (time - view.start) / (view.end - view.start) * (width - LEFT - RIGHT); }
 function time(px)  { return view.start + (px - LEFT) / (width - LEFT - RIGHT) * (view.end - view.start); }
 function formatTime(seconds) {
  if (seconds < 60) return seconds.toFixed(seconds < 10 ? 2 : 1) + " s";
  const minutes = Math.floor(seconds / 60);
  return minutes + ":" + String(Math.floor(seconds - 60 * minutes)).padStart(2, "0");
 }

 // Choose a tick spacing giving roughly one tick per 100 px.
 function ticks() {
  const span  = view.end - view.start;
  const steps = [0.1, 0.2, 0.5, 1, 2, 5, 10, 15, 30, 60, 120, 300, 600, 900, 1800, 3600];
  const want  = span / Math.max((width - LEFT - RIGHT) / 100, 1);
  const step  = steps.find(s => s >= want) || steps[steps.length - 1];
  const list  = [];
  for (let t = Math.ceil(view.start / step) * step; t <= view.end; t += step) list.push(t);
  return list;
 }

 // Draw a step profile from the binned data, for the bins in view. Where bins are narrower than a pixel, the
 // greatest value of those in each pixel is drawn, so that peaks are kept at any zoom.
 function stepPath(values, scale, panelTop) {
  const base  = panelTop + PANEL;
  const first = Math.max(Math.floor(view.start / prof.width), 0);
  const last  = Math.min(Math.ceil(view.end / prof.width), values.length - 1);
  const path  = new Path2D();
  let group   = null;
  const flush = () => {
   path.lineTo(group.x0, base - group.value * scale);
   path.lineTo(group.x1, base - group.value * scale);
  };
  path.moveTo(x(first * prof.width), base);
  for (let i = first; i <= last; i++) {
   const x0 = x(i * prof.width), x1 = x((i + 1) * prof.width);
   if (group && Math.floor(x0) === Math.floor(group.x0)) {
    group.value = Math.max(group.value, values[i]); group.x1 = x1;
   } else {
    if (group) flush();
    group = { x0: x0, x1: x1, value: values[i] };
   }
  }
  if (group) { flush(); path.lineTo(group.x1, base); }
  return path;
 }

 function panel(panelTop, title, maximum, limit, unit, values, color, outline) {
  const scale = PANEL / maximum;
  context.fillStyle = css("muted");
  context.font = "11px system-ui, sans-serif";
  context.textAlign = "right"; context.textBaseline = "middle";
  // Horizontal grid lines.
  const step = niceStep(maximum / 3);
  context.strokeStyle = css("grid"); context.lineWidth = 1;
  for (let v = 0; v <= maximum + 1e-9; v += step) {
   const y = Math.round(panelTop + PANEL - v * scale) + 0.5;
   context.beginPath(); context.moveTo(LEFT, y); context.lineTo(width - RIGHT, y); context.stroke();
   context.fillText(formatValue(v) + unit, LEFT - 6, y);
  }
  context.save();
  context.beginPath(); context.rect(LEFT, panelTop - 2, width - LEFT - RIGHT, PANEL + 2); context.clip();
  context.globalAlpha = 0.55; context.fillStyle = color;
  context.fill(stepPath(values, scale, panelTop));
  context.globalAlpha = 1;
  if (outline) {
   context.strokeStyle = color; context.lineWidth = 1;
   context.stroke(stepPath(outline, scale, panelTop));
  }
  if (limit) {
   const y = Math.round(panelTop + PANEL - limit * scale) + 0.5;
   context.strokeStyle = css("limit"); context.setLineDash([5, 4]); context.lineWidth = 1.5;
   context.beginPath(); context.moveTo(LEFT, y); context.lineTo(width - RIGHT, y); context.stroke();
   context.setLineDash([]);
  }
  context.restore();
  if (limit) {
   const y = Math.round(panelTop + PANEL - limit * scale);
   context.fillStyle = css("limit"); context.textAlign = "right"; context.textBaseline = "bottom";
   context.fillText("limit " + formatValue(limit) + unit, width - RIGHT - 2, y - 2);
  }
  context.save();
  context.translate(12, panelTop + PANEL / 2); context.rotate(-Math.PI / 2);
  context.textAlign = "center"; context.fillStyle = css("fg"); context.fillText(title, 0, 0);
  context.restore();
 }
 function niceStep(raw) {
  const power = Math.pow(10, Math.floor(Math.log10(Math.max(raw, 1e-9))));
  for (const m of [1, 2, 5, 10]) if (m * power >= raw) return m * power;
  return 10 * power;
 }
 function formatValue(v) { return Number.isInteger(v) ? String(v) : v.toFixed(1); }

 function draw() {
  const ratio = window.devicePixelRatio || 1;
  width = canvas.clientWidth;
  canvas.width  = Math.round(width  * ratio);
  canvas.height = Math.round(height * ratio);
  canvas.style.height = height + "px";
  context.setTransform(ratio, 0, 0, ratio, 0, 0);
  context.clearRect(0, 0, width, height);

  // Running tasks: the mean in each bin (filled) and the greatest (line), against the job limit.
  const runningMaximum = Math.max(data.jobs || 0, ...prof.runningMaximum) * 1.1;
  panel(top.running, "Running", runningMaximum, data.jobs, "", prof.runningMean, css("running"), prof.runningMaximum);
  // Summed peak memory of running tasks, in GB, against the machine's memory.
  const memoryGB = prof.memoryMaximumKB.map(v => v / GB);
  const memoryMaximum = Math.max(data.memoryLimitKB ? data.memoryLimitKB / GB : 0, ...memoryGB, 0.1) * 1.1;
  panel(top.memory, "Memory", memoryMaximum, data.memoryLimitKB ? data.memoryLimitKB / GB : null, " GB", memoryGB, css("memory"), null);

  // Lanes of tasks.
  const colors = data.kinds.map(kind => css(kind));
  context.save();
  context.beginPath(); context.rect(LEFT, top.lanes, width - LEFT - RIGHT, data.lanes * LANE); context.clip();
  context.fillStyle = css("panel"); context.fillRect(LEFT, top.lanes, width - LEFT - RIGHT, data.lanes * LANE);
  for (let lane = 0; lane < data.lanes; lane++) {
   for (const i of lanes[lane]) {
    const task = tasks[i], start = task[COLUMN.start], end = start + task[COLUMN.duration];
    if (end < view.start || start > view.end) continue;
    const x0 = x(start), x1 = x(end);
    context.fillStyle = colors[task[COLUMN.kind]];
    context.fillRect(x0, top.lanes + lane * LANE + 1, Math.max(x1 - x0, 1), LANE - 2);
   }
  }
  if (hover && hover.task !== null) {
   const task = tasks[hover.task], start = task[COLUMN.start];
   context.strokeStyle = css("fg"); context.lineWidth = 1.5;
   context.strokeRect(x(start), top.lanes + task[COLUMN.lane] * LANE + 0.5, Math.max(x(start + task[COLUMN.duration]) - x(start), 1), LANE - 1);
  }
  context.restore();
  context.fillStyle = css("muted"); context.textAlign = "right"; context.textBaseline = "middle";
  context.save();
  context.translate(12, top.lanes + data.lanes * LANE / 2); context.rotate(-Math.PI / 2);
  context.textAlign = "center"; context.fillStyle = css("fg"); context.fillText("Tasks", 0, 0);
  context.restore();

  // Time axis, with grid lines through all panels.
  context.textAlign = "center"; context.textBaseline = "top"; context.fillStyle = css("muted");
  const axisTop = top.lanes + data.lanes * LANE;
  for (const t of ticks()) {
   const px = Math.round(x(t)) + 0.5;
   context.strokeStyle = css("grid"); context.globalAlpha = 0.6;
   context.beginPath(); context.moveTo(px, top.running); context.lineTo(px, axisTop); context.stroke();
   context.globalAlpha = 1;
   context.fillText(formatTime(t), px, axisTop + 5);
  }
  // Pointer position.
  if (hover) {
   const px = Math.round(x(hover.time)) + 0.5;
   context.strokeStyle = css("fg"); context.globalAlpha = 0.5;
   context.beginPath(); context.moveTo(px, top.running); context.lineTo(px, axisTop); context.stroke();
   context.globalAlpha = 1;
  }
 }

 // Find the task under the pointer, if any.
 function taskAt(t, y) {
  if (y < top.lanes || y >= top.lanes + data.lanes * LANE) return null;
  const list = lanes[Math.floor((y - top.lanes) / LANE)];
  // Allow a margin of two pixels, so that very short tasks can be found.
  const margin = 2 * (view.end - view.start) / (width - LEFT - RIGHT);
  let low = 0, high = list.length - 1, found = null;
  while (low <= high) {
   const middle = (low + high) >> 1, task = tasks[list[middle]];
   if (task[COLUMN.start] - margin <= t) { found = middle; low = middle + 1; } else { high = middle - 1; }
  }
  if (found === null) return null;
  const task = tasks[list[found]];
  return t <= task[COLUMN.start] + task[COLUMN.duration] + margin ? list[found] : null;
 }

 function showTooltip(event) {
  tooltip.replaceChildren();
  const add = (text, cls) => { const div = document.createElement("div"); if (cls) div.className = cls; div.textContent = text; tooltip.appendChild(div); };
  if (hover.task !== null) {
   const task = tasks[hover.task], start = task[COLUMN.start], duration = task[COLUMN.duration];
   add(data.names[task[COLUMN.name]], "name");
   add(data.kinds[task[COLUMN.kind]] + ": " + formatTime(start) + " to " + formatTime(start + duration) + " (" + duration.toFixed(2) + " s)");
   add("Cost " + task[COLUMN.cost].toFixed(2) + " s" + (task[COLUMN.memoryKB] > 0 ? ", peak memory " + (task[COLUMN.memoryKB] / 1024).toFixed(0) + " MB" : ""));
   if (data.commands[hover.task]) add(data.commands[hover.task], "command");
  } else {
   const bin = Math.min(Math.max(Math.floor(hover.time / prof.width), 0), prof.runningMean.length - 1);
   add(formatTime(hover.time), "name");
   add("Running: " + prof.runningMean[bin].toFixed(2) + " mean, " + prof.runningMaximum[bin] + " at most");
   add("Memory: " + (prof.memoryMaximumKB[bin] / GB).toFixed(2) + " GB at most");
  }
  tooltip.style.display = "block";
  const box = canvas.parentElement.getBoundingClientRect();
  let left = event.clientX - box.left + 14, topPx = event.clientY - box.top + 14;
  if (left + tooltip.offsetWidth > box.width) left = Math.max(event.clientX - box.left - tooltip.offsetWidth - 14, 0);
  tooltip.style.left = left + "px"; tooltip.style.top = topPx + "px";
 }

 // Interaction: zoom with the wheel about the pointer, pan by dragging, reset by double-click.
 let drag = null;
 function clampView(start, end) {
  const span = Math.min(Math.max(end - start, 0.05), data.wallTime);
  start = Math.min(Math.max(start, 0), data.wallTime - span);
  view = { start: start, end: start + span };
 }
 // The view is recorded in the page's URL (as `#<start>-<end>`, in seconds), so that it can be linked to.
 function viewFromHash() {
  const match = /^#(\d+(?:\.\d*)?)-(\d+(?:\.\d*)?)$/.exec(window.location.hash);
  if (match) clampView(parseFloat(match[1]), parseFloat(match[2])); else clampView(0, data.wallTime);
 }
 let hashTimer = null;
 function recordView() {
  clearTimeout(hashTimer);
  hashTimer = setTimeout(() => {
   const whole = view.start <= 0 && view.end >= data.wallTime;
   history.replaceState(null, "", whole ? window.location.pathname + window.location.search
                                        : "#" + view.start.toFixed(2) + "-" + view.end.toFixed(2));
  }, 250);
 }
 window.addEventListener("hashchange", () => { viewFromHash(); draw(); });
 canvas.addEventListener("wheel", event => {
  event.preventDefault();
  const rect = canvas.getBoundingClientRect(), t = time(event.clientX - rect.left);
  const factor = Math.exp(event.deltaY * 0.002);
  clampView(t - (t - view.start) * factor, t + (view.end - t) * factor);
  recordView();
  draw();
 }, { passive: false });
 canvas.addEventListener("pointerdown", event => { drag = { x: event.clientX, view: view }; canvas.setPointerCapture(event.pointerId); });
 canvas.addEventListener("pointerup",   () => { drag = null; });
 canvas.addEventListener("pointermove", event => {
  const rect = canvas.getBoundingClientRect(), px = event.clientX - rect.left, py = event.clientY - rect.top;
  if (drag) {
   const shift = (event.clientX - drag.x) / (width - LEFT - RIGHT) * (drag.view.end - drag.view.start);
   clampView(drag.view.start - shift, drag.view.end - shift);
   recordView();
  }
  if (px < LEFT || px > width - RIGHT) { hover = null; tooltip.style.display = "none"; draw(); return; }
  const t = time(px);
  hover = { time: t, task: taskAt(t, py) };
  draw();
  if (!drag) showTooltip(event); else tooltip.style.display = "none";
 });
 canvas.addEventListener("pointerleave", () => { hover = null; tooltip.style.display = "none"; draw(); });
 canvas.addEventListener("dblclick", () => { clampView(0, data.wallTime); recordView(); draw(); });
 document.getElementById("reset").addEventListener("click", () => { clampView(0, data.wallTime); recordView(); draw(); });
 window.addEventListener("resize", draw);
 window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", draw);

 // Legend and notes.
 const legend = document.getElementById("legend");
 data.kinds.forEach(kind => {
  const span = document.createElement("span"), swatch = document.createElement("i");
  swatch.style.background = css(kind); span.append(swatch, kind); legend.appendChild(span);
 });
 const limits = [];
 if (data.jobs)          limits.push("the job limit (" + data.jobs + ")");
 if (data.memoryLimitKB) limits.push("the machine's memory (" + (data.memoryLimitKB / GB).toFixed(0) + " GB)");
 document.getElementById("timeline-note").textContent =
  "Running: the mean number of tasks running (filled) and the most (line)" +
  (limits.length ? "; dashed lines show " + limits.join(" and ") : "") + ". " +
  "Memory: the sum of the peak memory of the tasks running (an upper bound). " +
  "Tasks are packed into lanes. " + data.tasksDrawn + " of " + data.tasksTotal + " tasks are drawn: shell commands (kind \"other\") " +
  "shorter than " + data.drawMinimum + " s are not, but are counted in the profiles above them.";
 viewFromHash();
 draw();
})();
</script>
</body>
</html>
"""


if __name__ == "__main__":
    main()
