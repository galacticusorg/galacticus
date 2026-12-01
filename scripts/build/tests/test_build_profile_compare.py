"""Unit tests for buildProfileCompare.py: the choice of master's build to compare with, and the comparison."""

import json
import os
import sys

_REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, os.pardir)
sys.path.insert(0, os.path.join(_REPO, 'scripts', 'build'))
import buildProfileCompare  # noqa: E402

GB = 1024 * 1024


def _summary(commit, wall_time=1000.0, tasks=(), approximate=False, jobs=4, **extra):
    summary = {
        'schema': 1, 'commit': commit, 'date': '2026-11-26T12:00:00+00:00', 'jobs': jobs, 'wallTime': wall_time,
        'taskSeconds': 3 * wall_time, 'tasks': 40000, 'memoryPeakKB': 6 * GB, 'criticalPath': 600.0, 'soloSeconds': 300.0,
        'taskColumns': ['name', 'kind', 'duration', 'cost', 'memoryKB'], 'taskList': [list(task) for task in tasks],
    }
    if approximate:
        summary['approximate'] = True
    summary.update(extra)
    return summary


def test_find_baseline():
    history = {'schema': 1, 'builds': [_summary('a'), _summary('b'), _summary('c', approximate=True), _summary('d', jobs=2)]}
    # The build of the base commit itself; else the latest build measured in full, with the same number of jobs.
    assert buildProfileCompare.find_baseline(history, 'a', 4) == (history['builds'][0], True)
    assert buildProfileCompare.find_baseline(history, 'z', 4) == (history['builds'][1], False)
    assert buildProfileCompare.find_baseline(history, 'c', 4) == (history['builds'][1], False)
    assert buildProfileCompare.find_baseline({'builds': []}, 'a', 4) == (None, False)


def test_compare():
    master = _summary('a', 1000, [('slow.o', 'compile', 10.0, 5.0, 1 * GB), ('steady.o', 'compile', 10.0, 5.0, 1 * GB),
                                  ('noise.o', 'compile', 10.0, 5.0, 1 * GB), ('gone.o', 'compile', 8.0, 4.0, 100)])
    pr     = _summary('b', 1100, [('slow.o', 'compile', 20.0, 9.0, 2 * GB), ('steady.o', 'compile', 10.5, 5.0, 1 * GB),
                                  ('noise.o', 'compile', 11.5, 5.0, int(1.05 * GB)), ('new.o', 'compile', 6.0, 3.0, 100)])
    comparison = buildProfileCompare.compare(master, pr)
    totals = {label: (old, new) for label, old, new, unit in comparison['totals']}
    assert totals['Build time'] == (1000, 1100)
    # Only changes beyond both the absolute and relative minimums are reported (noise.o: +1.5 s, +5%).
    assert [entry[0][0] for entry in comparison['durations']] == ['slow.o']
    assert [entry[0][0] for entry in comparison['memories' ]] == ['slow.o']
    assert comparison['appeared']    == [(('new.o',  'compile'), 6.0)]
    assert comparison['disappeared'] == [(('gone.o', 'compile'), 8.0)]
    # A full list of tasks may have left out tasks of 5 s or more, so tasks are not then judged new.
    full = _summary('a', 1000, [(f't{i}.o', 'compile', 6.0, 1.0, 100) for i in range(buildProfileCompare.TRACKED_MAXIMUM)])
    assert buildProfileCompare.compare(full, pr)['appeared'] == []


def test_command_line(tmp_path):
    master = _summary('a' * 40, 1000, [('slow.o', 'compile', 10.0, 5.0, GB)], runUrl='https://example/run/1')
    pr     = _summary('b' * 40, 1200, [('slow`x.o', 'compile', 30.0, 5.0, GB)])
    (tmp_path / 'history.json').write_text(json.dumps({'schema': 1, 'builds': [master]}))
    (tmp_path / 'pr.json').write_text(json.dumps(pr))
    buildProfileCompare.main([str(tmp_path / 'history.json'), str(tmp_path / 'pr.json'), str(tmp_path / 'comment.md'),
                              '--baseSha', 'a' * 40, '--runUrl', 'https://example/run/2'])
    comment = (tmp_path / 'comment.md').read_text()
    assert 'merged onto' in comment
    assert '| Build time | 16.7 min | 20.0 min | **+200 s (+20.0%)** |' in comment
    # Backticks in task names can not break out of their code spans.
    assert "`slow'x.o`" in comment
    # Without a history, the comment says so.
    buildProfileCompare.main([str(tmp_path / 'missing.json'), str(tmp_path / 'pr.json'), str(tmp_path / 'comment.md')])
    assert 'nothing to compare' in (tmp_path / 'comment.md').read_text()
