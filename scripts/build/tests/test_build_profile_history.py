"""Unit tests for buildProfileHistory.py, which adds build summaries to the build history."""

import json
import os
import subprocess
import sys

_REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, os.pardir)
sys.path.insert(0, os.path.join(_REPO, 'scripts', 'build'))
import buildProfileHistory  # noqa: E402


def _build(commit, date):
    return {'schema': 1, 'commit': commit, 'date': date, 'wallTime': 1.0}


def test_add_build_orders_by_date():
    # Builds are kept in order of date, compared as times, not as strings (offsets may differ).
    history = {'schema': 1, 'builds': [_build('a', '2026-11-26T10:00:00+00:00'), _build('c', '2026-11-26T12:00:00+00:00')]}
    history = buildProfileHistory.add_build(history, _build('b', '2026-11-26T03:00:00-08:00'), 100)
    assert [build['commit'] for build in history['builds']] == ['a', 'b', 'c']


def test_add_build_replaces_same_commit():
    history = {'schema': 1, 'builds': [_build('a', '2026-11-26T10:00:00+00:00')]}
    rerun   = dict(_build('a', '2026-11-26T11:00:00+00:00'), wallTime=2.0)
    history = buildProfileHistory.add_build(history, rerun, 100)
    assert history['builds'] == [rerun]


def test_add_build_keeps_most_recent():
    history = {'schema': 1, 'builds': [_build(str(i), f'2026-11-{10 + i:02d}T00:00:00+00:00') for i in range(5)]}
    history = buildProfileHistory.add_build(history, _build('new', '2026-11-20T00:00:00+00:00'), 3)
    assert [build['commit'] for build in history['builds']] == ['3', '4', 'new']


def test_command_line(tmp_path):
    # The history is created when it does not exist, then added to; an unknown schema is refused.
    history = tmp_path / 'history.json'
    summary = tmp_path / 'summary.json'
    script  = os.path.join(_REPO, 'scripts', 'build', 'buildProfileHistory.py')
    for commit, date in (('a', '2026-11-26T10:00:00+00:00'), ('b', '2026-11-26T11:00:00+00:00')):
        summary.write_text(json.dumps(_build(commit, date)))
        subprocess.run([sys.executable, script, str(history), str(summary)], check=True, capture_output=True)
    assert [build['commit'] for build in json.loads(history.read_text())['builds']] == ['a', 'b']
    history.write_text(json.dumps({'schema': 99, 'builds': []}))
    result = subprocess.run([sys.executable, script, str(history), str(summary)], capture_output=True, text=True)
    assert result.returncode == 1 and 'schema' in result.stderr
