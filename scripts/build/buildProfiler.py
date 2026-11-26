#!/usr/bin/env python3
import argparse
import colorsys
import html
import json
import math
import re
import sys
from datetime import datetime

# Parse profiling information from a build log file.
# Andrew Benson (21-June-2021)

# Generates an HTML representation of the tasks being performed during each second of compilation.

# A color bar is shown next to each task indicating the period over which it was running.

# The color of the bar changes from red to green to indicate the number of simultaneous tasks
# running, such that red indicates regions where build parallelism is minimal.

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


def mean_running_per_second(steps, wall_time):
    """Return the time-averaged number of tasks running during each whole second of the build."""
    seconds = max(int(math.ceil(wall_time)), 1)
    means   = [0.0] * seconds
    for (time, running, _), (time_next, _, _) in zip(steps, steps[1:]):
        # Spread this step over the seconds it covers.
        while time < time_next:
            second   = min(int(time), seconds - 1)
            boundary = min(float(second + 1), time_next)
            means[second] += running * (boundary - time)
            time = boundary
    return means


def gradient_color(fraction, gradient):
    """Interpolate a color along a gradient and return a CSS hex string."""
    fracs = gradient['fraction']
    # Linear interpolation between the two control points.
    t = (fraction - fracs[0]) / (fracs[1] - fracs[0]) if fracs[1] != fracs[0] else 0.0
    t = max(0.0, min(1.0, t))
    hue = gradient['hue'][0]        + t * (gradient['hue'][1]        - gradient['hue'][0])
    sat = gradient['saturation'][0] + t * (gradient['saturation'][1] - gradient['saturation'][0])
    val = gradient['value'][0]      + t * (gradient['value'][1]      - gradient['value'][0])
    # colorsys uses hue in [0, 1]; convert from degrees.
    r, g, b = colorsys.hsv_to_rgb(hue / 360.0, sat, val)
    r = int(round(r * 255))
    g = int(round(g * 255))
    b = int(round(b * 255))
    a = 255
    return f"#{r:02x}{g:02x}{b:02x}{a:02x}"


def format_memory(kilobytes):
    """Return a human-readable memory size, or 'n/a' if the size is unknown."""
    if kilobytes is None or kilobytes < 0:
        return "n/a"
    return f"{kilobytes / 1024.0:.1f} MB"


def main():
    parser = argparse.ArgumentParser(description="Parse profiling information from a build log file.")
    parser.add_argument('buildLogFile',  help="Path to the build log file")
    parser.add_argument('profileFile',   help="Path to the output HTML profile file")
    parser.add_argument('--durationMinimum', type=float, default=1,
                        help="The shortest duration task (in seconds) to include in the profile")
    args = parser.parse_args()

    # Parse profiling information from the file. All tasks are kept: concurrency, cost, memory and the
    # wall time are found from all of them, and the minimum duration applies only to what is shown.
    with open(args.buildLogFile) as f:
        tasks = [task for task in map(parse_task_line, f) if task is not None]
    if not tasks:
        print("No tasks found in build log.", file=sys.stderr)
        raise SystemExit(1)
    for task in tasks:
        task['description'] = f"{task['name']} ({task['kind']})"

    # Determine whether any memory usage information is available.
    memory_available = any(task['memoryKB'] > 0 for task in tasks)

    profile          = analyze_tasks(tasks)
    wall_time        = profile['wallTime']
    memory_peak      = profile['memoryPeakKB']
    memory_peak_time = profile['memoryPeakTime']
    task_seconds     = sum(task['end'] - task['start'] for task in tasks)

    # Select the tasks to show, and mark the costliest of them.
    tasks_shown  = [task for task in tasks if task['end'] - task['start'] >= args.durationMinimum]
    cost_shown   = sum(task['cost'] for task in tasks_shown)
    for task in tasks_shown:
        task['isMaximumCost'] = False
    if tasks_shown:
        max(tasks_shown, key=lambda task: task['cost'])['isMaximumCost'] = True

    # Mean number of tasks running in each second of the build, to color the chart.
    running_mean         = mean_running_per_second(profile['steps'], wall_time)
    running_mean_maximum = max(max(running_mean), 1.0)
    time_maximum         = len(running_mean) - 1

    # Create output.
    gradient = {
        'fraction':   [0.0,   1.0],
        'hue':        [0.0, 120.0],
        'saturation': [1.0,   1.0],
        'value':      [1.0,   1.0],
    }

    with open(args.profileFile, 'w') as out:
        out.write("<html>\n")
        out.write(" <head>\n")
        out.write(" <title>Galacticus Build Profile</title>\n")
        out.write("  <style>\n")
        out.write("   body { font:16px Calibri;}\n")
        out.write("   td, th {\n")
        out.write("           margin: 0;\n")
        out.write("           border: 1px;\n")
        out.write("           height: 1em;\n")
        out.write("           white-space: nowrap;\n")
        out.write("           border-top-width: 0px;\n")
        out.write("           width: 1px;\n")
        out.write("          }\n")
        out.write("   div {\n")
        out.write("        width: 500px;\n")
        out.write("        overflow-x: scroll;\n")
        out.write("        margin-left: 22em;\n")
        out.write("        overflow-y: visible;\n")
        out.write("        padding-bottom: 1px;\n")
        out.write("       }\n")
        out.write("   .headcol {\n")
        out.write("             position: absolute;\n")
        out.write("             width: 0em;\n")
        out.write("             left: 0;\n")
        out.write("             top: auto;\n")
        out.write("             border-top-width: 1px;\n")
        out.write("             margin-top: -1px;\n")
        out.write("            }\n")
        out.write("   .headcolbold {\n")
        out.write("             position: absolute;\n")
        out.write("             width: 0em;\n")
        out.write("             left: 0;\n")
        out.write("             top: auto;\n")
        out.write("             border-top-width: 1px;\n")
        out.write("             margin-top: -1px;\n")
        out.write("             color: red;\n")
        out.write("            }\n")
        out.write("  </style>\n")
        out.write(" </head>\n")

        # Table of build profile.
        out.write("<body>\n")
        out.write(
            f"Total build time = {wall_time:.0f} seconds, over {len(tasks)} tasks "
            f"({task_seconds:.0f} task-seconds: a mean of {task_seconds / max(wall_time, 1.0e-6):.2f} tasks "
            f"running, and at most {profile['runningMaximum']})<p>\n"
        )
        if memory_available:
            out.write(
                f"Estimated peak memory usage = {format_memory(memory_peak)} "
                f"(at {memory_peak_time:.0f} seconds; the sum of the peak memory of all tasks running "
                f"together, so an upper bound)<p>\n"
            )
        out.write(
            f"Build profile (the {len(tasks_shown)} tasks which ran for {args.durationMinimum} seconds or longer, "
            f"with {100.0 * cost_shown / max(wall_time, 1.0e-6):5.2f}% of the total cost; the other "
            f"{len(tasks) - len(tasks_shown)} tasks are not shown)<br>\n"
        )
        out.write("<div>\n")
        out.write("<table id=\"chart\" style=\"border-spacing: 0; border-collapse: separate; border-top: 1px\">\n")
        out.write("</table>\n")
        out.write("</div><p>\n")

        # Table of task costs.
        tasks_ordered = sorted(tasks_shown, key=lambda t: t['cost'], reverse=True)
        out.write("Task costs (ordered)<br>\n")
        out.write("<table>\n")
        out.write("<tr><th>Task</th><th>Cost</th><th></th><th>Peak memory</th></tr>\n")
        for task in tasks_ordered:
            out.write(
                f"<tr><td>{html.escape(task['description'])}</td>"
                f"<td>{task['cost']:7.2f}</td>"
                f"<td>({100.0 * task['cost'] / max(wall_time, 1.0e-6):5.2f}%)</td>"
                f"<td>{format_memory(task['memoryKB'])}</td></tr>\n"
            )
        out.write("</table>\n")

        # Table of task memory usage, ordered from most to least memory-hungry.
        if memory_available:
            tasks_by_memory = sorted(tasks_shown, key=lambda t: t['memoryKB'], reverse=True)
            out.write("<p>Task peak memory (ordered)<br>\n")
            out.write("<table>\n")
            out.write("<tr><th>Task</th><th>Peak memory</th></tr>\n")
            for task in tasks_by_memory:
                out.write(
                    f"<tr><td>{html.escape(task['description'])}</td>"
                    f"<td>{format_memory(task['memoryKB'])}</td></tr>\n"
                )
            out.write("</table>\n")
        # One color per second of the build, shared across all task rows, from the mean number of tasks
        # running in that second.
        colors = [
            gradient_color(running / running_mean_maximum, gradient)
            for running in running_mean
        ]
        # Descriptions are inserted into the chart as HTML, so are escaped here. `<` is also escaped
        # in the JSON, so that no description can close the script element.
        chart_tasks = [
            {
                'description':   html.escape(task['description']),
                'isMaximumCost': task['isMaximumCost'],
                'start':         min(int(task['start']), time_maximum),
                'end':           min(max(int(math.ceil(task['end'])) - 1, int(task['start'])), time_maximum),
            }
            for task in tasks_shown
        ]
        out.write("  <script type=\"text/javascript\">\n")
        out.write(f"   var colors = {json.dumps(colors)};\n")
        out.write(f"   var tasks = {json.dumps(chart_tasks).replace('<', chr(92) + 'u003c')};\n")
        out.write("   function makeChart() {\n")
        out.write("    var rows = [];\n")
        out.write("    for (var t of tasks) {\n")
        out.write("     var cls = t.isMaximumCost ? 'headcolbold' : 'headcol';\n")
        out.write("     var row = '<tr><th class=\"' + cls + '\">' + t.description + '</th>';\n")
        out.write("     for (var i = 0; i < t.start; i++) row += '<td/>';\n")
        out.write("     for (var i = t.start; i <= t.end; i++) {\n")
        out.write("      row += '<td style=\"background: ' + colors[i] + '\"/>';\n")
        out.write("     }\n")
        out.write("     row += '</tr>';\n")
        out.write("     rows.push(row);\n")
        out.write("    }\n")
        out.write("    document.getElementById('chart').innerHTML = rows.join('');\n")
        out.write("   }\n")
        out.write("   window.onload = makeChart;\n")
        out.write("  </script>\n")
        out.write("</body>\n")
        out.write("</html>\n")


if __name__ == "__main__":
    main()
