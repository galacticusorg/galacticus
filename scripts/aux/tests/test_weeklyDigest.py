"""Tests for scripts/aux/weeklyDigest.py.

The digest is only as good as the history it is given, so these tests pin the
git side of the script on a throwaway repository: a pull request merge is
recognized and carries its title and the commits it brought in, direct commits
are kept, breaking changes and parameter migrations are flagged, attribution
trailers are dropped, and the window excludes older history. They also check the
Markdown-to-Slack conversion. No request is made to the Anthropic API.
"""

import importlib.util
import os
import subprocess
from datetime import datetime, timedelta, timezone

import pytest

_SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'weeklyDigest.py')


def _load():
    spec   = importlib.util.spec_from_file_location('weeklyDigest', _SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


digest = _load()


def _git(repo, *args, date=None):
    env = dict(os.environ,
               GIT_AUTHOR_NAME='Test', GIT_AUTHOR_EMAIL='test@example.com',
               GIT_COMMITTER_NAME='Test', GIT_COMMITTER_EMAIL='test@example.com')
    if date:
        env['GIT_AUTHOR_DATE']    = date
        env['GIT_COMMITTER_DATE'] = date
    subprocess.run(['git', '-C', repo, '-c', 'core.hooksPath=/dev/null', *args],
                   check=True, capture_output=True, env=env)


def _commit(repo, path, message, date):
    full = os.path.join(repo, path)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, 'a') as f:
        f.write(message + '\n')
    _git(repo, 'add', path)
    _git(repo, 'commit', '-m', message, date=date)


@pytest.fixture
def repository(tmp_path):
    repo = str(tmp_path)
    now  = datetime.now(timezone.utc)
    old  = (now - timedelta(days=30)).isoformat()
    new  = (now - timedelta(days=2)).isoformat()
    _git(repo, 'init', '-q', '-b', 'master')
    _commit(repo, 'README', 'chore: an old commit outside the window', old)
    # A pull request with a breaking change that registers a parameter migration.
    _git(repo, 'checkout', '-q', '-b', 'feature')
    _commit(repo, 'source/a.F90', 'feat(a)!: change the default of `aParameter`\n\n'
                                  'BREAKING CHANGE: aParameter now defaults to 2.\n\n'
                                  'Co-Authored-By: Someone <someone@example.com>', new)
    _commit(repo, 'scripts/aux/migrations.xml', 'fix(parameters): register the aParameter migration', new)
    _git(repo, 'checkout', '-q', 'master')
    _git(repo, 'merge', '--no-ff', '-q', 'feature', '-m',
         'Merge pull request #42 from org/feature\n\nfeat(a)!: change the default of aParameter', date=new)
    # A direct commit to master.
    _commit(repo, 'docs/b.rst', 'docs(b): describe b', new)
    return repo


def test_collect_changes(repository):
    now     = datetime.now(timezone.utc)
    cwd     = os.getcwd()
    os.chdir(repository)
    try:
        changes = digest.collect_changes('master', now - timedelta(days=7), now)
    finally:
        os.chdir(cwd)
    assert len(changes) == 2
    merge, direct = changes
    assert merge['pr'] == 42
    assert merge['title'] == 'feat(a)!: change the default of aParameter'
    assert [c['subject'] for c in merge['commits']] == [
        'fix(parameters): register the aParameter migration',
        'feat(a)!: change the default of `aParameter`',
    ]
    assert merge['breaking'] and merge['migration']
    assert sorted(merge['files']) == ['scripts/aux/migrations.xml', 'source/a.F90']
    assert all('Co-Authored-By' not in c['body'] for c in merge['commits'])
    assert direct['pr'] is None
    assert direct['title'] == 'docs(b): describe b'
    assert not direct['breaking'] and not direct['migration']
    history = digest.format_history(changes, 'org/repo')
    assert 'https://github.com/org/repo/pull/42' in history
    assert 'Flags: BREAKING CHANGE; registers a parameter migration' in history


def test_empty_window(repository, tmp_path):
    output = str(tmp_path / 'digest.md')
    cwd    = os.getcwd()
    os.chdir(repository)
    try:
        # A window that ends before any of the history: no API request is needed.
        digest.main(['--ref', 'master', '--until', '2000-01-01', '--output', output])
    finally:
        os.chdir(cwd)
    with open(output) as f:
        assert 'Nothing was merged to master this week.' in f.read()


def test_markdown_to_slack():
    text = ('## Galacticus weekly digest\n'
            '### **Merger trees**\n'
            '- Fixed **the** walker. [#12](https://github.com/org/repo/pull/12)')
    assert digest.markdown_to_slack(text).splitlines() == [
        '*Galacticus weekly digest*',
        '*Merger trees*',
        '• Fixed *the* walker. <https://github.com/org/repo/pull/12|#12>',
    ]


def test_split_for_slack():
    sections = []
    for i in range(6):
        bullets = '\n'.join(f'- Change {i}.{j} described at some length. [#{j}](https://github.com/org/repo/pull/{j})'
                            for j in range(8))
        sections.append(f'### Section {i}\n{bullets}')
    text     = '## Galacticus weekly digest\n\nAn overview.\n\n' + '\n\n'.join(sections)
    limit    = 1000
    messages = digest.split_for_slack(text, limit)
    assert len(messages) > 1
    assert all(len(message) <= limit for message in messages)
    # Nothing is lost or reordered: the messages together hold every converted line, in order.
    expected = [line for line in digest.markdown_to_slack(text).splitlines() if line.strip()]
    actual   = [line for message in messages for line in message.splitlines() if line.strip()]
    assert actual == expected
    # Sections short enough to fit are never split across messages.
    for i in range(6):
        holders = [m for m in messages if f'Change {i}.' in m]
        assert len(holders) == 1 and f'*Section {i}*' in holders[0]


def test_split_for_slack_long_line():
    messages = digest.split_for_slack('x' * 2500, 1000)
    assert [len(m) for m in messages] == [1000, 1000, 500]
