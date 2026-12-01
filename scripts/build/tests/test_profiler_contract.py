"""Integration tests for the `++Task:` contract between profiler.sh
(producer, the SHELL wrapper of `BUILDPROFILE=yes`
builds) and buildProfiler.py (consumer, the report generator) — an
undocumented-by-code format pair where neither side knows the other exists.

Also pins profiler.sh's exit-status propagation: as make's SHELL it must
forward the wrapped command's status, or make cannot detect any failed
recipe during a profiled build.
"""

import os
import subprocess
import sys

import pytest

_REPO      = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          os.pardir, os.pardir, os.pardir)
_PROFILER  = os.path.join(_REPO, 'scripts', 'build', 'profiler.sh')
_REPORTER  = os.path.join(_REPO, 'scripts', 'build', 'buildProfiler.py')

sys.path.insert(0, os.path.join(_REPO, 'scripts', 'build'))
import buildProfiler  # noqa: E402

# The consumer's parse regex.
_TASK_RE = buildProfiler.TASK_PATTERN

# profiler.sh uses GNU `date --rfc-3339=seconds`; skip where unsupported
# (e.g. BSD date on macOS).
_HAVE_GNU_DATE = subprocess.run(
    ['date', '--rfc-3339=seconds'], capture_output=True).returncode == 0

pytestmark = pytest.mark.skipif(
    not _HAVE_GNU_DATE, reason='requires GNU date (--rfc-3339)')


def _run(command):
    """Invoke profiler.sh the way make does: `$(SHELL) -c '<command>'`."""
    return subprocess.run([_PROFILER, '-c', command],
                          capture_output=True, text=True)


def test_task_line_parses_with_consumer_regex():
    result = _run('true')
    task_lines = [l for l in result.stdout.splitlines()
                  if l.startswith('++Task:')]
    assert len(task_lines) == 1
    m = _TASK_RE.match(task_lines[0])
    assert m, f'consumer regex rejected: {task_lines[0]!r}'
    assert m.group(4) == "true'"          # command, with closing quote
    assert int(m.group(3)) >= -1          # maxRSS in kB, or -1 sentinel


def test_exit_status_propagated():
    assert _run('true').returncode == 0
    assert _run('false').returncode == 1
    assert _run('exit 7').returncode == 7


def test_command_output_passes_through():
    result = _run('echo recipe-output')
    assert 'recipe-output' in result.stdout


def test_report_generated_from_task_lines(tmp_path):
    # End-to-end: a profiler-produced log renders to an HTML report.
    log = tmp_path / 'build.log'
    log.write_text(_run('sleep 0').stdout)
    html = tmp_path / 'profile.html'
    result = subprocess.run(
        [sys.executable, _REPORTER, str(log), str(html),
         '--durationMinimum', '0'],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert html.exists() and html.stat().st_size > 0


def _task_line(result):
    task_lines = [l for l in result.stdout.splitlines() if l.startswith('++Task:')]
    assert len(task_lines) == 1
    return task_lines[0]


def test_task_times_have_subsecond_resolution():
    # GNU date supports `%N`, so times are reported to the microsecond.
    task = buildProfiler.parse_task_line(_task_line(_run('sleep 0.1')))
    duration = (task['endTime'] - task['startTime']).total_seconds()
    assert 0.1 <= duration < 1.0
    assert task['startTime'].microsecond != 0 or task['endTime'].microsecond != 0


def test_times_cut_to_microseconds_keep_leading_zeros(tmp_path):
    # The time is asked for in nanoseconds and cut to microseconds by profiler.sh, keeping leading zeros (the `%6N` of
    # uutils' `date` drops them, putting some stop times before their start times). A stand-in `date` gives a time
    # 1.467383 ms after a whole second.
    fake = tmp_path / 'date'
    fake.write_text('#!/bin/sh\ncase "$1" in *%N*) echo "2026-11-26 12:00:00.001467383-08:00" ;; *) exit 1 ;; esac\n')
    fake.chmod(0o755)
    result = subprocess.run([_PROFILER, '-c', 'true'], capture_output=True, text=True,
                            env=dict(os.environ, PATH=f"{tmp_path}{os.pathsep}{os.environ['PATH']}"))
    assert _task_line(result).startswith("++Task: {2026-11-26 12:00:00.001467-08:00|2026-11-26 12:00:00.001467-08:00|")


def test_multiline_command_reported_on_one_line():
    # A recipe line continued with `\` reaches the shell with its newlines; its record must still be a
    # single line, holding the whole command, without the continuation backslashes.
    result = _run('a=1; \\\n echo "value $a"; \\\n echo "a \\\\n b"')
    assert 'value 1' in result.stdout
    line = _task_line(result)
    task = buildProfiler.parse_task_line(line)
    assert task['command'] == 'a=1;  echo "value $a";  echo "a \\\\n b"'


def test_memory_measured_for_failed_command():
    # GNU `time` writes a "Command exited with non-zero status" line before its measurement.
    gnu_time = os.access('/usr/bin/time', os.X_OK) and subprocess.run(
        ['/usr/bin/time', '-f', '%M', '-o', os.devnull, 'true'], capture_output=True).returncode == 0
    if not gnu_time:
        pytest.skip('GNU time is unavailable')
    result = _run('exit 3')
    assert result.returncode == 3
    task = buildProfiler.parse_task_line(_task_line(result))
    assert task['memoryKB'] > 0
