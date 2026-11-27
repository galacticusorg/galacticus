#!/usr/bin/env python3
import argparse
import heapq
import html
import json
import math
import os
import re
import sys
from datetime import datetime, timezone

# Parse profiling information from a build log file.
# Andrew Benson (21-June-2021)

# Generates a web page reporting how the time and memory of a build were spent: a zoomable timeline of the
# tasks run (packed into lanes), with the number of tasks running and their summed memory against the
# build's job and memory limits; what limited the build (the critical path, found from make's database, simulated
# build times at other numbers of jobs, and the tasks which ran alone); the cost of each source directory; and tables
# of the costliest and most memory-hungry tasks.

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
_SCRIPT_RUN = re.compile(r"(?:^|[\s;&|(])((?:\./)?scripts/build/\w+\.py(?:\s+[^;&|)]*)?)")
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
    # A build script run after some shell set-up (e.g. `sourceDigests.py`, run after a test of make's flags).
    script = _SCRIPT_RUN.search(command)
    if script:
        return describe_command(script.group(1))
    return command[:80], "other"


def task_output(command):
    """Return the file which a build task makes (relative to the current directory), if it can be found from the
    task's command: the object of a compile, the output (`-o`) of a compile or link, or the output of the
    preprocessor. Returns None otherwise."""
    command = command.strip()
    obj = _OBJECT.match(command)
    if obj:
        return normalize_path(obj.group(1))
    script = _SCRIPT.match(command)
    if script:
        arguments = (script.group(2) or "").split()
        return normalize_path(arguments[1]) if script.group(1) == "preprocess" and len(arguments) > 1 else None
    if _COMPILER.search(command + " "):
        output = _OUTPUT.search(command)
        if output:
            return normalize_path(output.group(1))
    return None


def normalize_path(path):
    """Remove quotes, and any leading `./`, from a path, to match the names of targets in make's database."""
    path = path.strip().strip("'\"")
    while path.startswith("./"):
        path = path[2:]
    return path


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
    start      = datetime.fromisoformat(m.group(1).strip())
    end        = datetime.fromisoformat(m.group(2).strip())
    # Logs written by an older `profiler.sh` with the `date` of uutils coreutils have some stop times
    # before their start times (by up to a second); such a task is taken to have taken no time.
    return {
        'command':   command,
        'name':      name,
        'kind':      kind,
        'startTime': start,
        'endTime':   max(end, start),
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
    critical = []
    costliest = max(tasks, key=lambda task: task['cost'])
    for task in sorted(drawn, key=lambda task: task['start']):
        if task['end'] - task['start'] >= commandMinimum:
            commands[len(rows)] = task['command'][:2000]
        if task.get('critical'):
            critical.append(len(rows))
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
        'critical':        critical,
        'costliest':       costliest['name'],
        'tasksTotal':      len(tasks),
        'tasksDrawn':      len(drawn),
        'drawMinimum':     drawMinimum,
        'durationMinimum': durationMinimum,
        'profile':         bin_profile(profile['steps'], profile['wallTime']),
    }


def solo_times(tasks, jobs=None):
    """Find how much of the build ran below the job limit, and which tasks ran alone.

    Sets, for every task, `solo`: the time for which it was the only task running. Returns a dictionary holding
    `soloSeconds`, the time for which a single task ran; and, if `jobs` is given, `underfilledSeconds`, the time for
    which fewer than `jobs` tasks (but at least one) ran, and `idleSlotSeconds`, the integral of the number of job
    slots left unused over the build. Requires `start` and `end` to have been set (by `analyze_tasks`).
    """
    events = []
    for i, task in enumerate(tasks):
        task['solo'] = 0.0
        if task['end'] > task['start']:  # A task of no duration is never running (and its end would sort first).
            events.append((task['start'], 1, i))
            events.append((task['end'  ], 0, i))
    events.sort()
    active        = set()
    time_previous = 0.0
    solo          = 0.0
    underfilled   = 0.0
    idle          = 0.0
    for time, starting, i in events:
        span = time - time_previous
        if len(active) == 1:
            solo += span
            tasks[next(iter(active))]['solo'] += span
        if jobs and 0 < len(active) < jobs:
            underfilled += span
        if jobs:
            idle += max(jobs - len(active), 0) * span
        if starting:
            active.add(i)
        else:
            active.discard(i)
        time_previous = time
    result = {'soloSeconds': solo}
    if jobs:
        result['underfilledSeconds'] = underfilled
        result['idleSlotSeconds'   ] = idle
    return result


def source_directory(task):
    """Return the source directory of a compile or preprocessing task (e.g. `output/analyses`), or None."""
    if task['kind'] not in ('compile', 'preprocess'):
        return None
    directory = task['name'].rpartition('/')[0]
    return directory if directory else '(top level)'


def directory_costs(tasks):
    """Return the number, task-seconds and cost of compile and preprocessing tasks in each top-level source directory,
    and in each of their subdirectories, as a list (costliest first) of dictionaries, each holding `directory`,
    `tasks`, `taskSeconds`, `cost`, and `subdirectories` (a similar list)."""
    totals = {}
    for task in tasks:
        directory = source_directory(task)
        if directory is None:
            continue
        top   = directory.split('/')[0]
        entry = totals.setdefault(top, {'directory': top, 'tasks': 0, 'taskSeconds': 0.0, 'cost': 0.0, 'subdirectories': {}})
        sub   = entry['subdirectories'].setdefault(directory, {'directory': directory, 'tasks': 0, 'taskSeconds': 0.0, 'cost': 0.0})
        for record in (entry, sub):
            record['tasks']       += 1
            record['taskSeconds'] += task['end'] - task['start']
            record['cost']        += task['cost']
    result = sorted(totals.values(), key=lambda entry: entry['cost'], reverse=True)
    for entry in result:
        entry['subdirectories'] = sorted(entry['subdirectories'].values(), key=lambda sub: sub['cost'], reverse=True)
    return result


# Dependencies between build tasks, found from make's database (`make -pq <target>`). Lines of the database which set
# a variable (including target-specific variables), and lines of recipes, are told apart from rules by these.
_ASSIGNMENT  = re.compile(r"^\s*\S+\s*(?::{1,3}|\+|\?|!)?=")
_RULE        = re.compile(r"^([^:=#\t][^:=#]*?)\s*::?(?!=)(.*)$")
_SECTIONS    = ('Variables', 'Files', 'Implicit Rules', 'Directories', 'VPATH Search Paths', 'Pattern-specific Variable Values')
_SCRIPT_NAME = re.compile(r"scripts/build/(\w+)\.py")


def parse_make_database(lines):
    """Parse make's database, as printed by `make -pq <target>`.

    Returns a dictionary holding `rules` (each explicit target's prerequisites, including order-only ones), `patterns`
    (a list of `(targetPattern, prerequisitePatterns)` for the pattern rules), `scripts` (for each build script named
    in a recipe, the explicit targets whose recipes name it), and `makefiles` (the makefiles read, from
    `MAKEFILE_LIST`). Where make printed its database more than once (as it does when it restarts after remaking a
    makefile), the rules are merged.
    """
    rules     = {}
    patterns  = []
    scripts   = {}
    makefiles = []
    section   = None
    current   = []
    for line in lines:
        line = line.rstrip('\n')
        if line.startswith('# ') and line[2:] in _SECTIONS:
            section = line[2:]
            current = []
            continue
        if section == 'Variables':
            if line.startswith('MAKEFILE_LIST :='):
                makefiles = [normalize_path(path) for path in line.split(':=', 1)[1].split()]
            continue
        if section not in ('Files', 'Implicit Rules'):
            continue
        if line.startswith('\t'):
            for name in _SCRIPT_NAME.findall(line):
                for target in current:
                    if '%' not in target:
                        scripts.setdefault(name, set()).add(target)
            continue
        if not line:
            current = []
            continue
        if line.startswith('#'):
            continue
        rule = _RULE.match(line)
        if not rule or _ASSIGNMENT.match(rule.group(2)):
            continue
        current       = [normalize_path(target) for target in rule.group(1).split()]
        prerequisites = [normalize_path(path) for path in rule.group(2).replace('|', ' ').split()]
        for target in current:
            if '%' in target:
                patterns.append((target, prerequisites))
            else:
                rules.setdefault(target, set()).update(prerequisites)
    return {'rules': rules, 'patterns': patterns, 'scripts': scripts, 'makefiles': makefiles}


def dependency_graph(tasks, database, root='.'):
    """Build the graph of dependencies between the tasks of a build, from make's database.

    Each node of the graph is a target made by one or more tasks: a compile or link by its output, the preprocessor
    by its output, a build script by the targets whose recipes run it. A link's recipe also runs build scripts, and
    compiles some objects of its own (e.g. `Galacticus.parameters.o`), whose tasks are counted as part of it. The
    prerequisites of a node are found from its explicit rules and from pattern rules (taking those pattern
    prerequisites which are themselves targets), and for an executable from the objects listed in its `.d` file
    (read from below `root`). The dependencies of a node are the nearest nodes among its prerequisites, found by
    following prerequisites which no task makes (e.g. module files, made as a side effect of a compile).

    The build starts by remaking the makefiles which make reads (e.g. `Makefile_Module_Dependencies`), and then
    restarts: tasks which started before all of those were remade form the "prelude", and are not part of the
    graph. Returns a dictionary holding `nodes` (for each node, a dictionary of its `tasks`, `duration` (the sum of its
    tasks' durations), `start` (the earliest start of its tasks) and `dependencies`), `restart` (the time at which the
    prelude ended), and `tasksMapped` (the number of tasks which make a node, or are in the prelude).
    """
    rules     = database['rules']
    producers = {}
    def add(target, task):
        producers.setdefault(target, []).append(task)
        task['target'] = target
    for task in tasks:
        task.pop('target', None)
        output = task_output(task['command'])
        if output is not None:
            add(output, task)
        elif task['kind'] in database['scripts']:
            for target in sorted(database['scripts'][task['kind']]):
                add(target, task)
    # Tasks run by an executable's recipe: scripts naming the executable, and compiles of objects named for it which
    # are not targets of their own.
    executables = {target for target in rules if target.endswith('.exe')}
    for task in tasks:
        if 'target' in task:
            continue
        if _SCRIPT_RUN.search(task['command']):
            for argument in task['command'].split():
                if normalize_path(argument) in executables:
                    add(normalize_path(argument), task)
                    break
    for output in list(producers):
        if output in rules or output in executables:
            continue
        base = output.rpartition('/')[2]
        for executable in executables:
            if base.startswith(executable[:-4] + '.'):
                for task in producers.pop(output):
                    add(executable, task)
                break
    # The objects of each executable, listed in its `.d` file.
    extra = {}
    for executable in executables:
        for prerequisite in rules[executable]:
            if prerequisite.endswith('/' + executable[:-4] + '.d'):
                try:
                    with open(os.path.join(root, prerequisite)) as f:
                        extra[executable] = {normalize_path(line) for line in f if line.strip()}
                except OSError:
                    pass
    patterns = [(target.partition('%')[0], target.partition('%')[2], prerequisites) for target, prerequisites in database['patterns']]
    def prerequisites_of(node):
        result = set(rules.get(node, ())) | extra.get(node, set())
        for prefix, suffix, pattern_prerequisites in patterns:
            if node.startswith(prefix) and node.endswith(suffix) and len(node) >= len(prefix) + len(suffix):
                stem = node[len(prefix):len(node) - len(suffix)]
                for prerequisite in pattern_prerequisites:
                    candidate = prerequisite.replace('%', stem)
                    if candidate in producers or candidate in rules:
                        result.add(candidate)
        result.discard(node)
        return result
    # The prelude: until the makefiles which make reads have been remade.
    makefiles = [makefile for makefile in database['makefiles'] if makefile in producers]
    restart   = max((task['end'] for makefile in makefiles for task in producers[makefile]), default=0.0)
    # Nearest nodes among the prerequisites of each node. For each target which no task makes, the nearest nodes
    # through it are found once, by an iterative depth-first search (a prerequisite which would close a cycle
    # contributes nothing).
    passing = {}
    def resolve(target):
        if target in producers:
            return {target}
        if target in passing:
            return passing[target]
        path  = {target}
        stack = [(target, iter(prerequisites_of(target)), set())]
        while stack:
            current, prerequisites, found = stack[-1]
            descended = False
            for prerequisite in prerequisites:
                if prerequisite in producers:
                    found.add(prerequisite)
                elif prerequisite in passing:
                    found |= passing[prerequisite]
                elif prerequisite not in path:
                    path.add(prerequisite)
                    stack.append((prerequisite, iter(prerequisites_of(prerequisite)), set()))
                    descended = True
                    break
            if descended:
                continue
            stack.pop()
            path.discard(current)
            passing[current] = found
            if stack:
                stack[-1][2].update(found)
        return passing[target]
    def nearest(node):
        result = set()
        for prerequisite in prerequisites_of(node):
            result |= resolve(prerequisite)
        return result
    nodes = {}
    for node, node_tasks in producers.items():
        start = min(task['start'] for task in node_tasks)
        if start < restart:
            continue
        nodes[node] = {
            'tasks':    node_tasks,
            'duration': sum(task['end'] - task['start'] for task in node_tasks),
            'start':    start,
        }
    for node in nodes:
        nodes[node]['dependencies'] = {dependency for dependency in nearest(node) if dependency in nodes and dependency != node}
    prelude = sum(1 for task in tasks if task['start'] < restart)
    mapped  = sum(1 for task in tasks if task['start'] >= restart and task.get('target') in nodes)
    return {'nodes': nodes, 'restart': restart, 'tasksMapped': prelude + mapped}


def _topological_order(nodes):
    """Return the nodes of a dependency graph in an order in which each follows its dependencies (ignoring any
    dependency which would close a cycle)."""
    users  = {node: [] for node in nodes}
    count  = {node: len(nodes[node]['dependencies']) for node in nodes}
    for node in nodes:
        for dependency in nodes[node]['dependencies']:
            users[dependency].append(node)
    order = []
    ready = sorted((node for node in nodes if count[node] == 0), key=lambda node: nodes[node]['start'])
    while ready:
        node = ready.pop()
        order.append(node)
        for user in users[node]:
            count[user] -= 1
            if count[user] == 0:
                ready.append(user)
    if len(order) < len(nodes):  # A cycle: append the remaining nodes in order of their start.
        placed = set(order)
        order.extend(sorted((node for node in nodes if node not in placed), key=lambda node: nodes[node]['start']))
    return order, users


def critical_path(graph):
    """Return the critical path of a build: the longest chain of dependent tasks, measured by their durations, which
    sets the shortest time in which the build could finish however many jobs ran at once. Returns a dictionary holding
    `length` (in seconds, from the start of the build: the prelude, then the chain) and `chain` (the nodes of the
    chain, in order)."""
    nodes      = graph['nodes']
    order, _   = _topological_order(nodes)
    finish     = {}
    previous   = {}
    for node in order:
        before = max(nodes[node]['dependencies'], key=lambda dependency: finish.get(dependency, 0.0), default=None)
        start  = max(graph['restart'], finish.get(before, 0.0) if before else 0.0)
        finish  [node] = start + nodes[node]['duration']
        previous[node] = before
    if not finish:
        return {'length': graph['restart'], 'chain': []}
    node  = max(finish, key=finish.get)
    chain = []
    while node is not None:
        chain.append(node)
        node = previous[node]
    return {'length': max(finish.values()), 'chain': chain[::-1]}


def simulate_schedule(graph, jobs, priority='make', memoryLimitKB=None):
    """Simulate the build of the graph's tasks with `jobs` jobs at once, taking tasks to last as long as they did, and
    to use as much memory as they did, in the build profiled. Of the tasks ready to run, those which started first in
    the build profiled are run first (`priority='make'`, approximating make's order), or those with the longest chain
    of tasks depending on them (`priority='critical'`). The prelude is taken to last as it did.

    With `memoryLimitKB`, a task is started only if the summed peak memory of the tasks running, with it, stays within
    that limit (a task needing more than the limit by itself runs alone), and the next task which fits is started in
    its place, as a memory-aware scheduler would (make is not one). Returns a dictionary holding `time`, the time at
    which the build would finish, and `memoryPeakKB`, the greatest summed peak memory of tasks running together.
    """
    nodes         = graph['nodes']
    order, users  = _topological_order(nodes)
    if priority == 'critical':
        remaining = {}
        for node in reversed(order):
            remaining[node] = nodes[node]['duration'] + max((remaining[user] for user in users[node]), default=0.0)
        rank = {node: -remaining[node] for node in nodes}
    else:
        rank = {node: nodes[node]['start'] for node in nodes}
    memory  = {node: max((max(task['memoryKB'], 0) for task in nodes[node]['tasks']), default=0) for node in nodes}
    count   = {node: len(nodes[node]['dependencies']) for node in nodes}
    ready   = [(rank[node], node) for node in nodes if count[node] == 0]
    heapq.heapify(ready)
    running = []
    now     = graph['restart']
    used    = 0
    peak    = 0
    while ready or running:
        skipped = []
        while ready and len(running) < jobs:
            entry = heapq.heappop(ready)
            node  = entry[1]
            if memoryLimitKB and running and used + memory[node] > memoryLimitKB:
                skipped.append(entry)
                continue
            heapq.heappush(running, (now + nodes[node]['duration'], node))
            used += memory[node]
            peak  = max(peak, used)
        for entry in skipped:
            heapq.heappush(ready, entry)
        now, node = heapq.heappop(running)
        used -= memory[node]
        for user in users[node]:
            count[user] -= 1
            if count[user] == 0:
                heapq.heappush(ready, (rank[user], user))
    return {'time': now, 'memoryPeakKB': peak}


def bottlenecks(tasks, database, jobs=None, root='.', simulated=(1, 2, 4, 8, 16), memoryLimitKB=None):
    """Return the critical path of a build, and simulated build times (and peak memories) at various numbers of jobs,
    from make's database (see `dependency_graph`); with `memoryLimitKB`, also the build times were tasks held back to
    keep within that memory. The tasks on the critical path are marked by setting `critical` on them."""
    graph = dependency_graph(tasks, database, root)
    path  = critical_path(graph)
    for node in path['chain']:
        for task in graph['nodes'][node]['tasks']:
            task['critical'] = True
    counts    = sorted(set(simulated) | ({jobs} if jobs else set()))
    schedules = []
    for n in counts:
        make     = simulate_schedule(graph, n, 'make')
        schedule = {
            'jobs':         n,
            'make':         make['time'],
            'memoryPeakKB': make['memoryPeakKB'],
            'critical':     simulate_schedule(graph, n, 'critical')['time'],
        }
        if memoryLimitKB:
            limited = simulate_schedule(graph, n, 'make', memoryLimitKB)
            schedule['limited']             = limited['time']
            schedule['limitedMemoryPeakKB'] = limited['memoryPeakKB']
        schedules.append(schedule)
    return {
        'restart':       graph['restart'],
        'length':        path['length'],
        'chain':         [
            {'node': node, 'duration': graph['nodes'][node]['duration'], 'start': graph['nodes'][node]['start']}
            for node in path['chain']
        ],
        'nodes':         len(graph['nodes']),
        'tasksMapped':   graph['tasksMapped'],
        'memoryLimitKB': memoryLimitKB,
        'simulated':     schedules,
    }


# Version of the build summary record (see `build_summary`), to be incremented on any incompatible change.
SUMMARY_SCHEMA = 1


def build_summary(tasks, profile, commit=None, runUrl=None, jobs=None, memoryLimitGB=None, tracked=100, solo=None,
                  directories=None, bottleneck=None, details=None):
    """Return a compact summary of a build, as recorded in the build history (see `buildProfileHistory.py`).

    The summary holds the build's totals, the number, task-seconds and cost of its tasks of each kind, and the
    duration, cost and peak memory of the tasks worth following from build to build: those of 5 s or more, those of
    1 GB or more, and the 30 costliest, up to `tracked` tasks in all (costliest first). Where given, it also holds the
    time for which a single task ran, and the job slots left unused (from `solo_times`), the cost of each top-level
    source directory (from `directory_costs`), the length of the critical path (from `bottlenecks`), and details of how
    the build was made (from `build_details`).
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
        'soloSeconds':     round(solo['soloSeconds'], 2) if solo else None,
        'idleSlotSeconds': round(solo['idleSlotSeconds'], 2) if solo and 'idleSlotSeconds' in solo else None,
        'criticalPath':    round(bottleneck['length'], 2) if bottleneck else None,
        'details':         dict(details) if details else None,
        'directoryColumns': ['directory', 'tasks', 'taskSeconds', 'cost'],
        'directories':     [
            [entry['directory'], entry['tasks'], round(entry['taskSeconds'], 2), round(entry['cost'], 2)]
            for entry in directories
        ] if directories is not None else None,
    }


def format_memory(kilobytes):
    """Return a human-readable memory size, or 'n/a' if the size is unknown."""
    if kilobytes is None or kilobytes < 0:
        return "n/a"
    return f"{kilobytes / 1024.0:.1f} MB"


def script_json(data):
    """Serialize data as JSON for inclusion in a script element, escaping `<` so that no string can close it."""
    return json.dumps(data, separators=(',', ':')).replace('<', '\\u003c')


_COMPILE_SEGMENT = re.compile(r"(?:^|[\s;])((?:\S*/)?(?:gfortran|mpif90)(?:-\d+)?)\s+-c\s+(.*)$")
_LINK_SEGMENT    = re.compile(r"(?:^|[\s;])((?:\S*/)?(?:gfortran|mpif90)(?:-\d+)?)\s+(.*)$")


def _flags(arguments):
    """Return the options among a compiler's arguments, leaving out the search paths, libraries, preprocessor
    definitions, and the output file, which describe where things are rather than how the code is built."""
    flags = []
    skip  = False
    for argument in arguments:
        if skip:
            skip = False
            continue
        if argument in ('-o', '-J', '-I', '-L', '-fintrinsic-modules-path', '-isystem', '-include'):
            skip = True
            continue
        if argument.startswith('-') and argument != '-c' and not argument.startswith(('-I', '-J', '-L', '-l', '-D')):
            flags.append(argument)
    return flags


def build_details(tasks, details=()):
    """Return details of how the build was made, as a list of `(label, value)`: the Fortran compiler, the options
    given to every Fortran compile of an object, and the further options given to the link of the executable (all
    found from the tasks' commands), followed by the `(label, value)` pairs given in `details` (which replace any
    found from the tasks with the same label)."""
    found     = []
    compiler  = None
    common    = None
    for task in tasks:
        # Only the object-file recipe, whose compile can be found in it once its lines are joined (logs written before
        # they were joined hold only its first line), not the compiles which probe the configuration.
        if task['kind'] != 'compile' or not _OBJECT.match(task['command']):
            continue
        for segment in task['command'].split(';'):
            match = _COMPILE_SEGMENT.search(segment.split('>')[0])
            if match and '.o' in segment:
                compiler = compiler or match.group(1)
                flags    = _flags(match.group(2).split())
                common   = flags if common is None else [flag for flag in common if flag in flags]
                break
    links = [task for task in tasks if task['kind'] == 'link' and task['name'].endswith('.exe')]
    link_flags = None
    if links:
        link = max(links, key=lambda task: task['endTime'] - task['startTime'])
        for segment in link['command'].split(';'):
            match = _LINK_SEGMENT.search(segment.split('>')[0])
            if match:
                link_flags = [flag for flag in _flags(match.group(2).split()) if flag not in (common or [])]
                break
    if compiler:
        found.append(("Compiler", compiler))
    if common is not None:
        found.append(("Fortran options", " ".join(dict.fromkeys(common))))
    if common is not None and link_flags is not None:
        found.append(("Link options", " ".join(dict.fromkeys(link_flags)) or "(none further)"))
    given = dict(details)
    return [(label, given.pop(label, value)) for label, value in found] + list(given.items())


class Raw(str):
    """A table cell holding HTML, which `html_table` does not escape."""


def html_table(rows, columns, row_classes=None):
    """Return an HTML table of the given rows (cells are escaped, unless `Raw`), with an optional class for each row."""
    header = "".join(f"<th>{html.escape(column)}</th>" for column in columns)
    body   = []
    for i, row in enumerate(rows):
        cls   = row_classes[i] if row_classes and row_classes[i] else None
        cells = "".join(f"<td>{cell if isinstance(cell, Raw) else html.escape(str(cell))}</td>" for cell in row)
        body.append((f"<tr class=\"{cls}\">" if cls else "<tr>") + cells + "</tr>\n")
    return f"<table><thead><tr>{header}</tr></thead><tbody>\n{''.join(body)}</tbody></table>"


def bar(fraction):
    """Return a horizontal bar (as a `Raw` table cell) showing a fraction."""
    return Raw(f"<span class=\"bar\" style=\"width:{max(min(fraction, 1.0), 0.0) * 12:.2f}em\"></span>")


def bottleneck_html(bottleneck, solo, tasks, wall_time, jobs):
    """Return the HTML of the report's section on what limited the build: the critical path (if make's database was
    given), simulated build times, and the time for which the build ran below its job limit."""
    parts = []
    percent = lambda seconds: f"{100.0 * seconds / max(wall_time, 1.0e-6):.0f}%"
    if bottleneck:
        chain = bottleneck['chain']
        parts.append(
            f"<p>The <b>critical path</b>, the longest chain of tasks each of which needs the one before, takes "
            f"<b>{bottleneck['length']:.0f} s</b> ({percent(bottleneck['length'])} of this build): with tasks taking as long "
            f"as they did here, no number of jobs could build faster. It begins with the prelude, in which make remakes "
            f"the makefiles it reads and restarts ({bottleneck['restart']:.1f} s here), and then passes through "
            f"{len(chain)} tasks. Check <i>Show the critical path</i> above to outline them on the timeline.</p>")
        rows   = []
        limit  = bottleneck.get('memoryLimitKB')
        gb     = lambda kilobytes: f"{kilobytes / 1024 / 1024:.1f}"
        for entry in bottleneck['simulated']:
            measured = f"{wall_time:.0f}" if jobs and entry['jobs'] == jobs else ""
            row      = [entry['jobs'], f"{entry['make']:.0f}", gb(entry['memoryPeakKB']), f"{entry['critical']:.0f}"]
            if limit:
                row.append(f"{entry['limited']:.0f}")
            rows.append(tuple(row + [measured]))
        columns = ["Jobs", "Make's order (s)", "Peak memory (GB)", "Critical path first (s)"]
        if limit:
            columns.append(f"Within {gb(limit)} GB (s)")
        parts.append("<div class=\"table-box\">" + html_table(rows, tuple(columns + ["Measured (s)"])) + "</div>")
        parts.append(
            f"<p class=\"note\">Build times simulated from the dependencies among the {bottleneck['nodes']} targets made by "
            f"{bottleneck['tasksMapped']} of the build's {len(tasks)} tasks (the rest, mostly short shell commands, are left "
            f"out), with each task taking as long as it did here. <i>Make's order</i> runs the tasks which are ready in the "
            f"order in which make started them here; <i>critical path first</i> runs first those with the longest chain of "
            f"tasks after them. <i>Peak memory</i> is the greatest summed peak memory of the tasks running together in "
            f"make's order (an upper bound, as on the timeline): make does not limit memory, so a build at that number of "
            f"jobs could need this much. "
            + (f"<i>Within {gb(limit)} GB</i> holds tasks back to keep the memory of those running within the machine's "
               f"memory, as a memory-aware scheduler would. " if limit else "")
            + f"The simulation assumes a free core for each job, so more jobs than the machine has cores will not be as fast "
            f"as shown. The link (with <code>-flto=jobserver</code>) shares the job slots with its own parallel "
            f"jobs, so its time would change with the number of jobs; it is kept as measured.</p>")
        rows    = []
        classes = []
        earliest = bottleneck['restart']
        for entry in chain:
            delay = entry['start'] - earliest
            rows.append((entry['node'], f"{entry['duration']:.2f}", f"{earliest:.1f}", f"{entry['start']:.1f}", f"{delay:.1f}"))
            classes.append(None if entry['duration'] >= 1.0 else "muted")
            earliest += entry['duration']
        parts.append(
            f"<details><summary>The {len(chain)} tasks of the critical path</summary>"
            f"<p class=\"note\">In order. <i>Could start</i> is when a task could have started had every task before it "
            f"on the path started as soon as it could; <i>Delay</i> is how much later it started here, waiting for a free "
            f"job.</p><div class=\"table-box\">"
            + html_table(rows, ("Target", "Duration (s)", "Could start (s)", "Started (s)", "Delay (s)"), classes)
            + "</div></details>")
    else:
        parts.append(
            "<p class=\"note\">The critical path is found from make's database: after the build, run "
            "<code>make -pq Galacticus.exe &gt; makeDatabase.txt</code> in the same directory, and pass "
            "<code>--makeDatabase makeDatabase.txt</code>.</p>")
    under = ""
    if jobs and 'underfilledSeconds' in solo:
        under = (f" Fewer than {jobs} tasks ran for {solo['underfilledSeconds']:.0f} s "
                 f"({percent(solo['underfilledSeconds'])}), leaving {100.0 * solo['idleSlotSeconds'] / max(jobs * wall_time, 1.0e-6):.0f}% "
                 f"of the job slots unused.")
    parts.append(f"<p>A single task ran for <b>{solo['soloSeconds']:.0f} s</b> ({percent(solo['soloSeconds'])} of the build).{under} "
                 f"The tasks which ran alone longest:</p>")
    alone = [task for task in sorted(tasks, key=lambda task: task['solo'], reverse=True) if task['solo'] >= 0.5][:10]
    parts.append("<div class=\"table-box\">" + html_table(
        [(task['name'], task['kind'], f"{task['solo']:.1f}", f"{task['end'] - task['start']:.1f}") for task in alone],
        ("Task", "Kind", "Ran alone (s)", "Duration (s)")) + "</div>")
    return "\n".join(parts)


def directory_html(directories, wall_time, top=15, subdirectories=3):
    """Return the HTML of the report's table of the cost of compiling (and preprocessing) each source directory."""
    if not directories:
        return "<p class=\"note\">No compile tasks were found.</p>"
    largest = max(entry['cost'] for entry in directories)
    rows    = []
    classes = []
    for entry in directories[:top]:
        rows.append((entry['directory'], entry['tasks'], f"{entry['taskSeconds']:.0f}", f"{entry['cost']:.1f}",
                     f"{100.0 * entry['cost'] / max(wall_time, 1.0e-6):.1f}%", bar(entry['cost'] / largest)))
        classes.append(None)
        if len(entry['subdirectories']) > 1:
            for sub in entry['subdirectories'][:subdirectories]:
                rows.append((Raw("&nbsp;&nbsp;" + html.escape(sub['directory'])), sub['tasks'], f"{sub['taskSeconds']:.0f}",
                             f"{sub['cost']:.1f}", f"{100.0 * sub['cost'] / max(wall_time, 1.0e-6):.1f}%", bar(sub['cost'] / largest)))
                classes.append("muted")
    rest = directories[top:]
    if rest:
        cost = sum(entry['cost'] for entry in rest)
        rows.append((Raw(f"<span class=\"muted\">{len(rest)} more directories</span>"), sum(entry['tasks'] for entry in rest),
                     f"{sum(entry['taskSeconds'] for entry in rest):.0f}", f"{cost:.1f}",
                     f"{100.0 * cost / max(wall_time, 1.0e-6):.1f}%", ""))
        classes.append(None)
    return "<div class=\"table-box\">" + html_table(rows, ("Directory", "Tasks", "Task-seconds", "Cost (s)", "Share of build", ""), classes) + "</div>"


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
    parser.add_argument('--makeDatabase', default=None,
                        help="Path to make's database for the build (the output of `make -pq <target>`, run in the same "
                             "directory as the build once it is done), from which to find the critical path")
    parser.add_argument('--detail', action='append', default=[], metavar='LABEL=VALUE',
                        help="A detail of how the build was made (e.g. `Runner=ubuntu-latest`), shown in the report and "
                             "recorded in the summary; may be given more than once")
    args = parser.parse_args()
    for detail in args.detail:
        if '=' not in detail:
            parser.error(f"--detail expects LABEL=VALUE, not '{detail}'")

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
    solo         = solo_times(tasks, args.jobs)
    directories  = directory_costs(tasks)
    bottleneck   = None
    if args.makeDatabase:
        with open(args.makeDatabase, errors='replace') as f:
            bottleneck = bottlenecks(tasks, parse_make_database(f), args.jobs,
                                     memoryLimitKB=int(args.memoryLimit * 1024 * 1024) if args.memoryLimit else None)
    data         = timeline_data(tasks, profile, args.durationMinimum, args.jobs, args.memoryLimit)
    details      = build_details(tasks, [tuple(detail.split('=', 1)) for detail in args.detail])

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
    if bottleneck:
        summary.append(("Critical path", f"{bottleneck['length']:.0f} s"))
    summary.append(("One task running", f"{solo['soloSeconds']:.0f} s"))
    summary.append(("Costliest task", f"{data['costliest']}"))

    # Tables of the tasks listed, by cost (with the shorter tasks of each kind gathered into one row) and by peak memory.
    table = html_table
    shorter = {}
    for task in tasks:
        if task['end'] - task['start'] < args.durationMinimum:
            entry = shorter.setdefault(task['kind'], [0, 0.0, 0.0])
            entry[0] += 1
            entry[1] += task['end'] - task['start']
            entry[2] += task['cost']
    table_cost = table(
        [
            (task['name'], task['kind'], f"{task['end'] - task['start']:.1f}", f"{task['cost']:.1f}",
             f"{100.0 * task['cost'] / max(wall_time, 1.0e-6):.2f}%", format_memory(task['memoryKB']))
            for task in sorted(tasks_listed, key=lambda task: task['cost'], reverse=True)
        ] + [
            (Raw(f"<span class=\"muted\">{count} shorter tasks</span>"), kind, f"{seconds:.1f}", f"{cost:.1f}",
             f"{100.0 * cost / max(wall_time, 1.0e-6):.2f}%", "")
            for kind, (count, seconds, cost) in sorted(shorter.items(), key=lambda item: item[1][2], reverse=True)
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
            json.dump(build_summary(tasks, profile, args.commit, args.runUrl, args.jobs, args.memoryLimit, solo=solo,
                                    directories=directories, bottleneck=bottleneck, details=details), out, separators=(',', ':'))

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
    page = page.replace("@DETAILS@", "".join(
        f"<dt>{html.escape(label)}</dt><dd>{html.escape(value)}</dd>" for label, value in details))
    page = page.replace("@SUMMARY@", "".join(
        f"<div class=\"stat\"><div class=\"label\">{html.escape(label)}</div><div class=\"value\">{html.escape(value)}</div></div>"
        for label, value in summary
    ))
    page = page.replace("@LISTED@", html.escape(
        f"The {len(tasks_listed)} tasks which ran for {args.durationMinimum:g} s or longer, "
        f"with {100.0 * cost_listed / max(wall_time, 1.0e-6):.1f}% of the build's cost, then the shorter tasks of each kind. "
        f"A task's cost is its share of the build's wall time: the integral, over its run, of 1/N, "
        f"where N is the number of tasks running."
    ))
    page = page.replace("@TABLE_COST@",   table_cost  )
    page = page.replace("@TABLE_MEMORY@", table_memory)
    page = page.replace("@BOTTLENECKS@",  bottleneck_html(bottleneck, solo, tasks, wall_time, args.jobs))
    page = page.replace("@DIRECTORIES@",  directory_html(directories, wall_time))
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
 #timeline-box, #scatter-box { position: relative; }
 canvas { display: block; width: 100%; cursor: crosshair; touch-action: none; }
 .tooltip { position: absolute; pointer-events: none; display: none; max-width: 36em; background: var(--panel); border: 1px solid var(--grid);
            border-radius: 6px; padding: 6px 8px; font-size: 12px; box-shadow: 0 2px 8px rgba(0,0,0,0.2); white-space: normal; z-index: 1; }
 .tooltip .name { font-weight: 600; word-break: break-all; }
 .tooltip .command { color: var(--muted); font-family: ui-monospace, monospace; font-size: 11px; word-break: break-all; margin-top: 4px; max-height: 8em; overflow: hidden; }
 .note { color: var(--muted); font-size: 12px; }
 a { color: var(--compile); }
 .table-box { overflow-x: auto; }
 table { border-collapse: collapse; font-variant-numeric: tabular-nums; }
 th, td { text-align: left; padding: 3px 10px; border-bottom: 1px solid var(--grid); white-space: nowrap; }
 th { color: var(--muted); font-weight: 600; }
 tr.muted td, .muted { color: var(--muted); }
 .bar { display: inline-block; height: 10px; background: var(--compile); border-radius: 2px; vertical-align: middle; }
 details { margin: 8px 0; }
 dl.details { display: grid; grid-template-columns: max-content 1fr; gap: 2px 12px; margin: 0 0 12px; font-size: 12px; }
 dl.details dt { color: var(--muted); }
 dl.details dd { margin: 0; font-family: ui-monospace, monospace; word-break: break-word; }
 summary { cursor: pointer; }
 label { display: inline-flex; align-items: center; gap: 4px; }
</style>
</head>
<body>
<h1>Galacticus build profile</h1>
<p class="note">@CONTEXT@</p>
<dl class="details">@DETAILS@</dl>
<div class="stats">@SUMMARY@</div>

<h2>Timeline</h2>
<div class="controls">
 <span class="legend" id="legend"></span>
 <button id="reset" type="button">Reset zoom</button>
 <label id="critical-box" hidden><input type="checkbox" id="critical"> Show the critical path</label>
 <span>Scroll to zoom, drag to pan, double-click to reset. The address records the view shown.</span>
</div>
<div id="timeline-box"><canvas id="timeline"></canvas><div class="tooltip" id="tooltip"></div></div>
<p class="note" id="timeline-note"></p>

<h2>Memory and duration</h2>
<div id="scatter-box"><canvas id="scatter"></canvas><div class="tooltip" id="scatter-tooltip"></div></div>
<p class="note" id="scatter-note"></p>

<h2>Bottlenecks</h2>
@BOTTLENECKS@

<h2>Cost by source directory</h2>
<p class="note">The compile and preprocessing tasks of each top-level source directory, with its costliest subdirectories (each counting only the files directly in it).</p>
@DIRECTORIES@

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
 let showCritical = false;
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
  if (showCritical) {
   context.strokeStyle = css("limit"); context.lineWidth = 1.5;
   for (const i of data.critical) {
    const task = tasks[i], start = task[COLUMN.start], end = start + task[COLUMN.duration];
    if (end < view.start || start > view.end) continue;
    context.strokeRect(x(start), top.lanes + task[COLUMN.lane] * LANE + 0.5, Math.max(x(end) - x(start), 1), LANE - 1);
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
   describeTask(tooltip, hover.task);
  } else {
   const bin = Math.min(Math.max(Math.floor(hover.time / prof.width), 0), prof.runningMean.length - 1);
   add(formatTime(hover.time), "name");
   add("Running: " + prof.runningMean[bin].toFixed(2) + " mean, " + prof.runningMaximum[bin] + " at most");
   add("Memory: " + (prof.memoryMaximumKB[bin] / GB).toFixed(2) + " GB at most");
  }
  placeTooltip(tooltip, canvas, event);
 }
 // Fill a tooltip with the details of a task.
 function describeTask(element, i) {
  element.replaceChildren();
  const add = (text, cls) => { const div = document.createElement("div"); if (cls) div.className = cls; div.textContent = text; element.appendChild(div); };
  const task = tasks[i], start = task[COLUMN.start], duration = task[COLUMN.duration];
  add(data.names[task[COLUMN.name]], "name");
  add(data.kinds[task[COLUMN.kind]] + ": " + formatTime(start) + " to " + formatTime(start + duration) + " (" + duration.toFixed(2) + " s)");
  add("Cost " + task[COLUMN.cost].toFixed(2) + " s" + (task[COLUMN.memoryKB] > 0 ? ", peak memory " + (task[COLUMN.memoryKB] / 1024).toFixed(0) + " MB" : ""));
  if (data.commands[i]) add(data.commands[i], "command");
 }
 // Show a tooltip beside the pointer, within the box holding the canvas.
 function placeTooltip(element, target, event) {
  element.style.display = "block";
  const box = target.parentElement.getBoundingClientRect();
  let left = event.clientX - box.left + 14, topPx = event.clientY - box.top + 14;
  if (left + element.offsetWidth > box.width) left = Math.max(event.clientX - box.left - element.offsetWidth - 14, 0);
  element.style.left = left + "px"; element.style.top = topPx + "px";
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

 // A scatter plot of the peak memory of tasks against their duration (on a logarithmic axis), for those whose memory
 // was measured. Clicking a task shows it on the timeline.
 const scatter        = document.getElementById("scatter");
 const scatterContext = scatter.getContext("2d");
 const scatterTip     = document.getElementById("scatter-tooltip");
 const SCATTER        = { left: 64, right: 12, top: 8, bottom: 34, height: 320 };
 const measured       = [];
 tasks.forEach((task, i) => { if (task[COLUMN.memoryKB] > 0) measured.push(i); });
 const perJobKB       = data.jobs && data.memoryLimitKB ? data.memoryLimitKB / data.jobs : null;
 const durationLow    = Math.max(Math.min(...measured.map(i => tasks[i][COLUMN.duration]), 1), 0.01);
 const durationHigh   = Math.max(...measured.map(i => tasks[i][COLUMN.duration]), 1);
 const scatterAxes    = {
  x0: Math.log10(durationLow) - 0.1, x1: Math.log10(durationHigh) + 0.1,
  y1: Math.max(...measured.map(i => tasks[i][COLUMN.memoryKB] / GB), perJobKB ? perJobKB / GB : 0, 0.1) * 1.05
 };
 let scatterWidth = 0, scatterHover = null;
 function scatterX(duration) {
  return SCATTER.left + (Math.log10(Math.max(duration, durationLow)) - scatterAxes.x0) / (scatterAxes.x1 - scatterAxes.x0) * (scatterWidth - SCATTER.left - SCATTER.right);
 }
 function scatterY(memoryGB) {
  return SCATTER.top + (1 - memoryGB / scatterAxes.y1) * (SCATTER.height - SCATTER.top - SCATTER.bottom);
 }
 function drawScatter() {
  const ratio = window.devicePixelRatio || 1;
  scatterWidth = scatter.clientWidth;
  scatter.width  = Math.round(scatterWidth * ratio);
  scatter.height = Math.round(SCATTER.height * ratio);
  scatter.style.height = SCATTER.height + "px";
  const c = scatterContext;
  c.setTransform(ratio, 0, 0, ratio, 0, 0);
  c.clearRect(0, 0, scatterWidth, SCATTER.height);
  const bottom = SCATTER.height - SCATTER.bottom;
  c.font = "11px system-ui, sans-serif"; c.lineWidth = 1;
  // Axes: decades of duration, and steps of memory.
  c.fillStyle = css("panel"); c.fillRect(SCATTER.left, SCATTER.top, scatterWidth - SCATTER.left - SCATTER.right, bottom - SCATTER.top);
  c.textAlign = "center"; c.textBaseline = "top";
  for (let power = Math.ceil(scatterAxes.x0); power <= scatterAxes.x1; power++) {
   const px = Math.round(scatterX(Math.pow(10, power))) + 0.5;
   c.strokeStyle = css("grid"); c.beginPath(); c.moveTo(px, SCATTER.top); c.lineTo(px, bottom); c.stroke();
   c.fillStyle = css("muted"); c.fillText(String(Number(Math.pow(10, power).toPrecision(1))) + " s", px, bottom + 4);
  }
  c.fillText("Duration", (SCATTER.left + scatterWidth - SCATTER.right) / 2, bottom + 18);
  c.textAlign = "right"; c.textBaseline = "middle";
  const step = niceStep(scatterAxes.y1 / 4);
  for (let v = 0; v <= scatterAxes.y1 + 1e-9; v += step) {
   const py = Math.round(scatterY(v)) + 0.5;
   c.strokeStyle = css("grid"); c.beginPath(); c.moveTo(SCATTER.left, py); c.lineTo(scatterWidth - SCATTER.right, py); c.stroke();
   c.fillStyle = css("muted"); c.fillText(formatValue(v) + " GB", SCATTER.left - 6, py);
  }
  c.save();
  c.translate(12, (SCATTER.top + bottom) / 2); c.rotate(-Math.PI / 2);
  c.textAlign = "center"; c.fillStyle = css("fg"); c.fillText("Peak memory", 0, 0);
  c.restore();
  // The memory per job: tasks above it could not all run at once at the job limit.
  if (perJobKB) {
   const py = Math.round(scatterY(perJobKB / GB)) + 0.5;
   c.strokeStyle = css("limit"); c.setLineDash([5, 4]); c.lineWidth = 1.5;
   c.beginPath(); c.moveTo(SCATTER.left, py); c.lineTo(scatterWidth - SCATTER.right, py); c.stroke();
   c.setLineDash([]); c.lineWidth = 1;
   c.fillStyle = css("limit"); c.textAlign = "right"; c.textBaseline = "bottom";
   c.fillText("memory per job (" + formatValue(+(perJobKB / GB).toFixed(1)) + " GB)", scatterWidth - SCATTER.right - 2, py - 2);
  }
  // The tasks, with those of kind "other" first, so that the others are drawn over them.
  const colors = data.kinds.map(kind => css(kind));
  const order  = measured.slice().sort((a, b) => (data.kinds[tasks[b][COLUMN.kind]] === "other") - (data.kinds[tasks[a][COLUMN.kind]] === "other"));
  c.globalAlpha = 0.7;
  for (const i of order) {
   const task = tasks[i];
   c.fillStyle = colors[task[COLUMN.kind]];
   c.beginPath(); c.arc(scatterX(task[COLUMN.duration]), scatterY(task[COLUMN.memoryKB] / GB), 2.5, 0, 2 * Math.PI); c.fill();
  }
  c.globalAlpha = 1;
  if (scatterHover !== null) {
   const task = tasks[scatterHover];
   c.strokeStyle = css("fg"); c.lineWidth = 1.5;
   c.beginPath(); c.arc(scatterX(task[COLUMN.duration]), scatterY(task[COLUMN.memoryKB] / GB), 5, 0, 2 * Math.PI); c.stroke();
  }
 }
 function scatterTaskAt(px, py) {
  let best = null, distance = 36;  // Within 6 pixels.
  for (const i of measured) {
   const dx = scatterX(tasks[i][COLUMN.duration]) - px, dy = scatterY(tasks[i][COLUMN.memoryKB] / GB) - py;
   if (dx * dx + dy * dy < distance) { distance = dx * dx + dy * dy; best = i; }
  }
  return best;
 }
 scatter.addEventListener("pointermove", event => {
  const rect = scatter.getBoundingClientRect();
  scatterHover = scatterTaskAt(event.clientX - rect.left, event.clientY - rect.top);
  drawScatter();
  if (scatterHover === null) { scatterTip.style.display = "none"; return; }
  describeTask(scatterTip, scatterHover);
  scatterTip.append(Object.assign(document.createElement("div"), { textContent: "Click to show it on the timeline." }));
  placeTooltip(scatterTip, scatter, event);
 });
 scatter.addEventListener("pointerleave", () => { scatterHover = null; scatterTip.style.display = "none"; drawScatter(); });
 scatter.addEventListener("click", () => {
  if (scatterHover === null) return;
  const task = tasks[scatterHover], start = task[COLUMN.start], duration = task[COLUMN.duration];
  clampView(start - Math.max(duration, 1), start + duration + Math.max(duration, 1));
  hover = { time: start + duration / 2, task: scatterHover };
  recordView(); draw();
  canvas.scrollIntoView({ behavior: "smooth", block: "center" });
 });
 window.addEventListener("resize", drawScatter);
 window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", drawScatter);
 document.getElementById("scatter-note").textContent = measured.length
  ? "Each of the " + measured.length + " tasks drawn on the timeline whose memory was measured, colored by kind. " +
    (perJobKB ? "Tasks above the dashed line need more than an equal share of the machine's memory between the jobs, so " +
                "could not all run at once at the job limit. " : "") + "Hover over a task for its details; click it to show it on the timeline."
  : "No memory measurements are available.";
 if (measured.length) drawScatter(); else scatter.hidden = true;

 // The critical path, if it was found.
 if (data.critical.length) {
  const box = document.getElementById("critical");
  document.getElementById("critical-box").hidden = false;
  box.addEventListener("change", () => { showCritical = box.checked; draw(); });
 }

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
