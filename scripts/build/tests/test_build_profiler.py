"""Unit tests for buildProfiler.py: parsing of `++Task:` records, and the names and kinds given to tasks.

The commands below are the shapes of real recipe lines from `make BUILDPROFILE=yes` build logs: make
expands variables, but not shell substitutions, before passing a recipe line to its shell.
"""

import os
import sys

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


def test_parse_other_lines():
    assert buildProfiler.parse_task_line("source=./work/build/a/b.p.F90; \\\n") is None
