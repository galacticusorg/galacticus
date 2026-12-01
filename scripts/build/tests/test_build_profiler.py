"""Unit tests for buildProfiler.py: parsing of `++Task:` records, and the names and kinds given to tasks.

The commands below are the shapes of real recipe lines from `make BUILDPROFILE=yes` build logs: make
expands variables, but not shell substitutions, before passing a recipe line to its shell.
"""

import os
import subprocess
import sys
from datetime import datetime, timedelta, timezone

import pytest

_REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, os.pardir)
sys.path.insert(0, os.path.join(_REPO, 'scripts', 'build'))
import buildProfiler  # noqa: E402

# The object-file recipe, as it appears in a log in which `profiler.sh` joined it into one line.
_OBJECT_RECIPE = (
    "diag=./work/build/nodes/operators/_class.o.diag.$$; source=./work/build/nodes/operators/_class.p.F90; "
    "rm -f ./work/build/nodes/operators/_class.pc.F90; if [ \"yes\" = \"yes\" ]; then "
    "./scripts/build/consolidateUses.py ./work/build/nodes/operators/_class.p.F90 ./work/build/nodes/operators/_class.pc.F90 "
    "--moduleDependencies ./work/build/Makefile_Module_Dependencies && source=./work/build/nodes/operators/_class.pc.F90; "
    "fi; gfortran-16 -c $source -o ./work/build/nodes/operators/_class.o -ffree-line-length-none -O3 > $diag 2>&1; "
    "compileStatus=$?; ./scripts/build/postprocess.py ./work/build/nodes/operators/_class.p.F90 < $diag"
)


@pytest.mark.parametrize('command, name, kind', [
    # The object-file recipe, joined into one line, and as only its first line (older logs).
    (_OBJECT_RECIPE,                                                               'nodes/operators/_class.o', 'compile'),
    ("diag=./work/build/objects/nodes/_class.o.diag.$$; \\",                       'objects/nodes/_class.o',   'compile'),
    ("diag=./work/buildMPI/tasks/_class.o.diag.$$; \\",                            'tasks/_class.o',           'compile'),
    # Other compiles, with versioned and unversioned compilers.
    ("gfortran-16 -c source/external/FFTW/fftw3_config.F90 -o ./work/build/FFTW3_config.o -ffree-line-length-none",
                                                                                   'FFTW3_config.o',           'compile'),
    ("gcc -c source/system/flock_config.c -o ./work/build/OFD_config.o -O3",       'OFD_config.o',             'compile'),
    ("g++-16 -c source/external/Qhull/qhull_config.cpp -o ./work/build/QHull_config.o -I/usr/include",
                                                                                   'QHull_config.o',           'compile'),
    # The link of an executable. Its fifth token is an object, which the old classifier reported as a compile.
    ("gfortran `cat ./work/build/Galacticus.d` ./work/build/Galacticus.parameters.o ./work/build/Galacticus.md5s.o "
     "-o Galacticus.exe -O3 -flto=jobserver > ./work/build/Galacticus.link.diag 2>&1; \\",
                                                                                   'Galacticus.exe',           'link'),
    ("gcc-16 source/system/proc_config.c -o ./work/build/proc_config -O3",         'proc_config',              'link'),
    # Build scripts.
    ("./scripts/build/preprocess.py ./source/objects/nodes/_class.F90 ./work/build/objects/nodes/_class.p.F90",
                                                                                   'objects/nodes/_class.F90', 'preprocess'),
    ("./scripts/build/preprocess.py source/tasks/_class.F90 ./work/build/tasks/_class.p.F90",
                                                                                   'tasks/_class.F90',         'preprocess'),
    ("./scripts/build/sourceDigests.py `pwd` ./work/build/Galacticus.exe yes",    'Galacticus.exe',           'sourceDigests'),
    ("./scripts/build/useDependencies.py `pwd`",                                   'useDependencies',          'useDependencies'),
    # A build script run after some shell set-up.
    ("if echo \"-j4\" | grep -q -E -- ' -j1( |$)'; then useLocks=no; else useLocks=yes; fi; "
     "./scripts/build/sourceDigests.py `pwd` Galacticus.exe $useLocks",            'Galacticus.exe',           'sourceDigests'),
    # Anything else.
    ("mkdir -p ./work/build ./work/build/moduleBuild",                             'mkdir -p ./work/build ./work/build/moduleBuild', 'other'),
])
def test_describe_command(command, name, kind):
    assert buildProfiler.describe_command(command) == (name, kind)


@pytest.mark.parametrize('stamp', [
    '2026-11-26 12:05:27-08:00',          # whole seconds (`date --rfc-3339=seconds`)
    '2026-11-26 12:05:27.311296-08:00',   # microseconds
])
def test_parse_task_line(stamp):
    task = buildProfiler.parse_task_line(f"++Task: {{{stamp}|{stamp}|683984}} 'diag=./work/build/a/b.o.diag.$$; \\\n")
    assert task['name']     == 'a/b.o'
    assert task['kind']     == 'compile'
    assert task['memoryKB'] == 683984
    assert task['startTime'] == task['endTime']


def test_parse_task_line_fractional_duration():
    task = buildProfiler.parse_task_line(
        "++Task: {2026-11-26 12:04:25.125541-08:00|2026-11-26 12:04:25.338176-08:00|8020} 'sleep 0.2'\n")
    assert (task['endTime'] - task['startTime']).total_seconds() == pytest.approx(0.212635)
    assert task['command'] == 'sleep 0.2'


def test_parse_task_line_without_memory():
    # Older logs omit the peak memory field.
    task = buildProfiler.parse_task_line("++Task: {2026-11-26 12:05:27-08:00|2026-11-26 12:05:28-08:00} 'true'\n")
    assert task['memoryKB'] == -1


def test_parse_task_line_stop_before_start():
    # A stop time before the start time (from a `date` which drops leading zeros of `%6N`) is taken as no time at all.
    task = buildProfiler.parse_task_line("++Task: {2026-11-26 12:00:00.930484-08:00|2026-11-26 12:00:00.122598-08:00|10} 'true'")
    assert task['endTime'] == task['startTime']


def test_parse_other_lines():
    assert buildProfiler.parse_task_line("source=./work/build/a/b.p.F90; \\\n") is None


def _task(start, end, memory=-1, name='task'):
    """A task running from `start` to `end` seconds (after an arbitrary origin), with the given peak memory in kB."""
    origin = datetime(2026, 11, 26, 12, 0, 0, tzinfo=timezone.utc)
    return {
        'name': name, 'kind': 'other', 'command': name, 'memoryKB': memory,
        'startTime': origin + timedelta(seconds=start),
        'endTime':   origin + timedelta(seconds=end),
    }


def test_concurrency_counts_short_tasks():
    # A long task overlapped for half of its run by many short tasks, two at a time: during that half three tasks run,
    # so the long task's cost is 50/1 + 50/3. A filter on duration must not change this, so it is applied after.
    long  = _task(0, 100, name='long')
    short = [_task(50 + i, 51 + i) for i in range(50)] + [_task(50 + i, 51 + i) for i in range(50)]
    profile = buildProfiler.analyze_tasks([long] + short)
    assert long['cost'] == pytest.approx(50 + 50 / 3)
    assert profile['runningMaximum'] == 3
    assert profile['wallTime']       == pytest.approx(100)


def test_costs_sum_to_busy_time():
    # Costs share out the time during which any task runs: here 0-10 and 20-30, with an idle gap between.
    tasks   = [_task(0, 10), _task(5, 10), _task(2, 7), _task(20, 30), _task(25, 26)]
    profile = buildProfiler.analyze_tasks(tasks)
    assert sum(task['cost'] for task in tasks) == pytest.approx(20)
    assert profile['wallTime'] == pytest.approx(30)


def test_adjacent_tasks_do_not_overlap():
    # A task which starts as another ends does not run beside it.
    tasks   = [_task(0, 1, memory=100), _task(1, 2, memory=200), _task(2, 3, memory=300)]
    profile = buildProfiler.analyze_tasks(tasks)
    assert profile['runningMaximum'] == 1
    assert profile['memoryPeakKB']   == 300
    assert all(task['cost'] == pytest.approx(1) for task in tasks)


def test_memory_peak_includes_short_tasks():
    # The peak is the sum over all tasks running together, including those too short to be shown.
    tasks   = [_task(0, 100, memory=1000), _task(40.0, 40.5, memory=500), _task(40.2, 40.3, memory=250), _task(60, 61, memory=-1)]
    profile = buildProfiler.analyze_tasks(tasks)
    assert profile['memoryPeakKB']   == 1750
    assert profile['memoryPeakTime'] == pytest.approx(40.2)


def test_whole_second_times():
    # Logs with whole-second times give tasks of zero duration, which run beside nothing and cost nothing.
    tasks   = [_task(0, 0), _task(0, 2), _task(1, 1)]
    profile = buildProfiler.analyze_tasks(tasks)
    assert [task['cost'] for task in tasks] == pytest.approx([0, 2, 0])
    assert profile['runningMaximum'] == 1


def test_assign_lanes():
    # Tasks are packed into as few lanes as the greatest number running together, and no lane holds overlapping tasks.
    tasks = [_task(0, 10), _task(1, 3), _task(3, 5), _task(2, 4), _task(10, 12), _task(4.5, 6)]
    buildProfiler.analyze_tasks(tasks)
    lanes = buildProfiler.assign_lanes(tasks)
    assert lanes == 3
    for lane in range(lanes):
        members = sorted((task for task in tasks if task['lane'] == lane), key=lambda task: task['start'])
        assert all(earlier['end'] <= later['start'] for earlier, later in zip(members, members[1:]))
    # A task starting as another ends reuses its lane.
    assert tasks[4]['lane'] == tasks[0]['lane']


def test_bin_profile_keeps_peaks():
    # A brief burst of memory and concurrency, much shorter than a bin, must survive binning.
    tasks   = [_task(0, 100, memory=1000), _task(50.00, 50.01, memory=5000), _task(50.00, 50.01, memory=5000)]
    profile = buildProfiler.analyze_tasks(tasks)
    binned  = buildProfiler.bin_profile(profile['steps'], profile['wallTime'], bins=10)
    assert binned['width'] == pytest.approx(10)
    assert max(binned['memoryMaximumKB']) == 11000
    assert max(binned['runningMaximum'])  == 3
    # Means are time-weighted: the burst adds only 2 x 0.01 s to its 10 s bin.
    assert binned['runningMean'][5] == pytest.approx(1.002)
    assert binned['runningMean'][0] == pytest.approx(1.0)


def test_timeline_data_selection():
    # Short shell commands are not drawn; everything else is, and commands are included only for longer tasks.
    tasks = [_task(0, 5, name='long'), _task(1, 1.01, name='tiny')]
    tasks.append(dict(_task(2, 2.01, name='tinyCompile'), kind='compile'))
    tasks.append(dict(_task(3, 3.5, name='script'), kind='sourceDigests'))
    profile = buildProfiler.analyze_tasks(tasks)
    data    = buildProfiler.timeline_data(tasks, profile, 20, jobs=4, memoryLimitGB=16)
    drawn   = {data['names'][row[data['columns'].index('name')]]: row for row in data['tasks']}
    assert set(drawn) == {'long', 'tinyCompile', 'script'}
    assert data['kinds'][drawn['script'][data['columns'].index('kind')]] == 'script'
    assert list(data['commands'].values()) == ['long']
    assert data['memoryLimitKB'] == 16 * 1024 * 1024
    assert data['tasksTotal'] == 4 and data['tasksDrawn'] == 3


def test_report_counts_all_tasks(tmp_path):
    # End to end: the report's totals come from all tasks, not only those long enough to be listed; and task names
    # and commands are escaped, both in the page and in its embedded data.
    def line(task, command):
        return f"++Task: {{{task['startTime'].isoformat(' ')}|{task['endTime'].isoformat(' ')}|{task['memoryKB']}}} '{command}'"
    lines = [line(_task(0, 30, memory=1000), 'true </script><b>x</b> & y')]
    lines += [line(_task(10 + i, 11 + i, memory=500), 'echo') for i in range(20)]
    lines += [line(_task(40, 41), 'true')]
    log = tmp_path / 'build.log'
    log.write_text('\n'.join(lines) + '\n')
    report = tmp_path / 'profile.html'
    subprocess.run([sys.executable, buildProfiler.__file__, str(log), str(report), '--durationMinimum', '20', '--jobs', '4'],
                   check=True)
    text = report.read_text()
    assert '<div class="value">41 s</div>'     in text
    assert '<div class="value">22</div>'       in text
    # The long task's cost: 10 s alone, 20 s beside one short task, 0 s further alone.
    assert '<td>20.0</td>'                     in text
    # Escaping: no raw markup from the command reaches the page.
    assert '<b>x</b>'  not in text
    assert text.count('</script>') == 2
    assert '&lt;b&gt;x&lt;/b&gt; &amp; y'      in text


def test_build_summary():
    # The summary's totals, per-kind sums and tracked tasks; its date is the build's start, in UTC.
    tasks  = [dict(_task(0, 100, memory=2 * 1024 * 1024, name='big.o'), kind='compile')]
    tasks += [dict(_task(i, i + 0.01, memory=1000, name=f'small{i}.o'), kind='compile') for i in range(40)]
    tasks += [_task(50, 51, name='mkdir'), dict(_task(100, 160, name='Galacticus.exe'), kind='link')]
    tasks += [dict(_task(1, 2, name='a/b.o'), kind='sourceDigests')]
    profile = buildProfiler.analyze_tasks(tasks)
    summary = buildProfiler.build_summary(tasks, profile, commit='abc', runUrl='https://example/run', jobs=4, memoryLimitGB=16)
    assert summary['schema'] == 1 and summary['source'] == 'ci' and summary['commit'] == 'abc'
    assert summary['date'] == '2026-11-26T12:00:00+00:00'
    assert summary['wallTime'] == pytest.approx(160)
    assert summary['tasks'] == 44
    assert set(summary['kinds']) == {'compile', 'link', 'other', 'script'}
    assert summary['kinds']['compile']['tasks'] == 41
    assert sum(kind['cost'] for kind in summary['kinds'].values()) == pytest.approx(160, abs=0.1)
    names = [row[0] for row in summary['taskList']]
    # The costliest tasks come first; all tasks are within the 30 costliest, or long, or large, so 30 are tracked here.
    assert names[:2] == ['big.o', 'Galacticus.exe']
    assert len(names) == 30
    row = dict(zip(summary['taskColumns'], summary['taskList'][0]))
    assert row == {'name': 'big.o', 'kind': 'compile', 'duration': 100, 'cost': pytest.approx(row['cost']), 'memoryKB': 2 * 1024 * 1024}


@pytest.mark.parametrize('command, output', [
    (_OBJECT_RECIPE,                                                                         'work/build/nodes/operators/_class.o'),
    ("./scripts/build/preprocess.py ./source/tasks/_class.F90 ./work/build/tasks/_class.p.F90", 'work/build/tasks/_class.p.F90'),
    ("gfortran `cat ./work/build/Galacticus.d` -o Galacticus.exe -O3",                        'Galacticus.exe'),
    ("./scripts/build/useDependencies.py `pwd`",                                               None),
    ("mkdir -p ./work/build",                                                                  None),
])
def test_task_output(command, output):
    assert buildProfiler.task_output(command) == output


def test_solo_times():
    # A task of no duration (whose end would sort before its start) must not count as running ever after.
    tasks = [_task(0, 10, name='a'), _task(5, 20, name='b'), _task(12, 12, name='empty'), _task(30, 31, name='c')]
    buildProfiler.analyze_tasks(tasks)
    solo = buildProfiler.solo_times(tasks, jobs=2)
    assert [task['solo'] for task in tasks] == pytest.approx([5, 10, 0, 1])
    assert solo['soloSeconds']        == pytest.approx(16)
    assert solo['underfilledSeconds'] == pytest.approx(16)
    # Unused slots: 1 for 16 s with one task running, 2 for the 10 s with none.
    assert solo['idleSlotSeconds']    == pytest.approx(16 + 20)


def test_directory_costs():
    tasks  = [dict(_task(0, 10, name='nodes/a/x.o'), kind='compile'), dict(_task(0, 10, name='nodes/y.o'), kind='compile')]
    tasks += [dict(_task(10, 12, name='nodes/a/x.F90'), kind='preprocess'), dict(_task(12, 13, name='Galacticus.o'), kind='compile')]
    tasks += [dict(_task(0, 13, name='Galacticus.exe'), kind='link')]
    buildProfiler.analyze_tasks(tasks)
    directories = buildProfiler.directory_costs(tasks)
    assert [entry['directory'] for entry in directories] == ['nodes', '(top level)']
    assert directories[0]['tasks'] == 3 and directories[0]['taskSeconds'] == pytest.approx(22)
    assert [sub['directory'] for sub in directories[0]['subdirectories']] == ['nodes/a', 'nodes']


# A make database, in the form printed by `make -pq`, for a build of three objects (b uses a module of a, c uses both)
# and an executable. It holds a variable which looks like a rule, a target-specific variable, pattern rules, an
# order-only prerequisite, and a second printing of the database (as after make restarts) adding a prerequisite.
_MAKE_DATABASE = """\
# Variables

MAKEFILE_LIST := Makefile work/build/Makefile_Deps
FOO = a: b

# Implicit Rules

work/build/%.o: work/build/%.p.F90 work/build/%.d
#  recipe to execute (from 'Makefile', line 1):
\tdiag=$@.diag.$$$$; gfortran -c $< -o $@

work/build/%.p.F90: source/%.F90
\t./scripts/build/preprocess.py $< $@

# Files

work/build/Makefile_Deps: scripts/build/moduleDependencies.py
#  recipe to execute (from 'Makefile', line 2):
\t./scripts/build/moduleDependencies.py `pwd`

work/build/a.mod: work/build/a.o

work/build/b.o: work/build/a.mod Makefile
work/build/b.o: CFLAGS := -O3

work/build/b.mod: work/build/b.o

work/build/c.o: work/build/a.mod

Galacticus.exe: work/build/Galacticus.d | work/build/c.o
\t$(call LINK_EXECUTABLE,Galacticus,Galacticus)

# Directories

# Files

work/build/c.o: work/build/b.mod
"""


def _build_tasks():
    """The tasks of a build of the make database above: the makefile is remade (0-2 s), then the three sources are
    preprocessed (2-3 s), then a, b and c compiled in turn (3-20 s), then the executable linked (20-32 s, including
    the build scripts and compiles its recipe runs)."""
    def task(start, end, command):
        return dict(_task(start, end, name=command), command=command,
                    **dict(zip(('name', 'kind'), buildProfiler.describe_command(command))))
    tasks  = [task(0, 2, "./scripts/build/moduleDependencies.py `pwd`")]
    tasks += [task(2, 3, f"./scripts/build/preprocess.py ./source/{x}.F90 ./work/build/{x}.p.F90") for x in 'abc']
    tasks += [task(start, end, f"diag=./work/build/{x}.o.diag.$$; gfortran -c ./work/build/{x}.p.F90 -o ./work/build/{x}.o")
              for x, start, end in (('a', 3, 13), ('b', 13, 18), ('c', 18, 20))]
    tasks += [task(20, 21, "if true; then useLocks=no; fi; ./scripts/build/sourceDigests.py `pwd` Galacticus.exe $useLocks")]
    tasks += [task(21, 22, "gfortran -c ./work/build/Galacticus.parameters.F90 -o ./work/build/Galacticus.parameters.o")]
    tasks += [task(22, 32, "gfortran `cat ./work/build/Galacticus.d` ./work/build/Galacticus.parameters.o -o Galacticus.exe")]
    tasks += [task(5, 5.01, "true")]
    buildProfiler.analyze_tasks(tasks)
    return tasks


def test_parse_make_database():
    database = buildProfiler.parse_make_database(_MAKE_DATABASE.splitlines(True))
    rules    = database['rules']
    assert database['makefiles'] == ['Makefile', 'work/build/Makefile_Deps']
    assert rules['work/build/b.o'] == {'work/build/a.mod', 'Makefile'}
    assert rules['work/build/c.o'] == {'work/build/a.mod', 'work/build/b.mod'}
    assert rules['Galacticus.exe'] == {'work/build/Galacticus.d', 'work/build/c.o'}
    assert 'FOO' not in rules and 'CFLAGS' not in rules
    assert ('work/build/%.o', ['work/build/%.p.F90', 'work/build/%.d']) in database['patterns']
    assert database['scripts'] == {'moduleDependencies': {'work/build/Makefile_Deps'}}


def test_bottlenecks(tmp_path, monkeypatch):
    (tmp_path / 'work' / 'build').mkdir(parents=True)
    (tmp_path / 'work' / 'build' / 'Galacticus.d').write_text('./work/build/a.o\n./work/build/b.o\n./work/build/c.o\n')
    tasks    = _build_tasks()
    database = buildProfiler.parse_make_database(_MAKE_DATABASE.splitlines(True))
    result   = buildProfiler.bottlenecks(tasks, database, jobs=2, root=str(tmp_path), simulated=(1, 16))
    assert result['restart'] == pytest.approx(2)
    # The chain: a preprocessed source, then a, b and c compiled, then the link with its recipe's other tasks.
    assert [entry['node'] for entry in result['chain']] == [
        'work/build/a.p.F90', 'work/build/a.o', 'work/build/b.o', 'work/build/c.o', 'Galacticus.exe']
    assert result['chain'][-1]['duration'] == pytest.approx(12)
    assert result['length'] == pytest.approx(32)
    # Every task but the trivial `true` makes a target, or is in the prelude.
    assert result['tasksMapped'] == len(tasks) - 1
    simulated = {entry['jobs']: entry for entry in result['simulated']}
    assert 'limited' not in simulated[1]
    assert simulated[1 ]['make'] == pytest.approx(2 + 3 + 17 + 12)
    assert simulated[2 ]['make'] == pytest.approx(32)
    assert simulated[16]['critical'] == pytest.approx(32)
    assert [task['name'] for task in tasks if task.get('critical')] == [
        'a.F90', 'a.o', 'b.o', 'c.o', 'Galacticus.exe', 'Galacticus.parameters.o', 'Galacticus.exe']
    # The report's section on bottlenecks names the critical path's length.
    buildProfiler.solo_times(tasks, 2)
    assert '<b>32 s</b>' in buildProfiler.bottleneck_html(result, buildProfiler.solo_times(tasks, 2), tasks, 32, 2)
    # With a memory limit, the simulation is also made within it, and the report says so.
    result = buildProfiler.bottlenecks(tasks, database, jobs=2, root=str(tmp_path), simulated=(1,), memoryLimitKB=1024 * 1024)
    assert 'limited' in result['simulated'][0]
    assert 'Within 1.0 GB' in buildProfiler.bottleneck_html(result, buildProfiler.solo_times(tasks, 2), tasks, 32, 2)


def test_build_details():
    # The compiler, the options common to every Fortran compile of an object (leaving out paths and definitions), and
    # the link's further options are found from the commands; a detail given with the same label replaces one found.
    def task(command, kind):
        return dict(_task(0, 1, name=command), command=command, kind=kind,
                    name=buildProfiler.describe_command(command)[0])
    tasks = [
        task(_OBJECT_RECIPE, 'compile'),
        task(_OBJECT_RECIPE.replace('nodes/operators', 'tasks').replace('-O3', '-O3 -g -I./work/build -DX=1 -fintrinsic-modules-path /opt/mod'), 'compile'),
        task("gfortran-16 `cat ./work/build/Galacticus.d` -o Galacticus.exe -ffree-line-length-none -O3 -flto=jobserver "
             "-static -L/opt/lib -lgsl > ./work/build/Galacticus.link.diag 2>&1", 'link'),
    ]
    details = buildProfiler.build_details(tasks)
    assert details == [("Compiler", "gfortran-16"), ("Fortran options", "-ffree-line-length-none -O3"),
                       ("Link options", "-flto=jobserver -static")]
    details = buildProfiler.build_details(tasks, [("Compiler", "GNU Fortran 16.0.1"), ("Runner", "ubuntu-latest")])
    assert details[0] == ("Compiler", "GNU Fortran 16.0.1") and details[-1] == ("Runner", "ubuntu-latest")


def test_simulate_schedule_memory_limit():
    # Two independent tasks of 6 GB each, then one which needs both: at two jobs they run together (12 GB), unless held
    # to 8 GB, when they run in turn. A task needing more than the limit by itself still runs (alone).
    GB = 1024 * 1024
    def node(duration, memory, dependencies=()):
        return {'tasks': [{'memoryKB': memory}], 'duration': duration, 'start': 0.0, 'dependencies': set(dependencies)}
    graph = {'restart': 1.0, 'nodes': {'a': node(10, 6 * GB), 'b': node(10, 6 * GB), 'c': node(5, 20 * GB, ('a', 'b'))}}
    free    = buildProfiler.simulate_schedule(graph, 2)
    limited = buildProfiler.simulate_schedule(graph, 2, memoryLimitKB=8 * GB)
    assert free    == {'time': pytest.approx(16), 'memoryPeakKB': 20 * GB}
    assert limited == {'time': pytest.approx(26), 'memoryPeakKB': 20 * GB}
    small = {'restart': 0.0, 'nodes': {'a': node(10, 6 * GB), 'b': node(10, 6 * GB), 'd': node(1, 1 * GB)}}
    # Held back by memory, the next task which fits is started in its place.
    assert buildProfiler.simulate_schedule(small, 2, memoryLimitKB=8 * GB) == {'time': pytest.approx(20), 'memoryPeakKB': 7 * GB}
