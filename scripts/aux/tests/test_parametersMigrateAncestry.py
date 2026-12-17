"""Tests for `git_ancestry` in scripts/aux/parametersMigrate.py.

`git_ancestry(revision, HEAD)` selects the commits whose migrations a parameter file last modified at `revision` still needs.
It must include a migration committed on a branch that split from master *before* `revision` and was merged *after* it: such a
commit does not descend from `revision` (only the merge commit does), so `git rev-list --ancestry-path` omitted it, and the
migration was silently skipped while the file was restamped as up to date. This happens whenever a pull request waits while master
moves on, as the pull requests of a rollup do. The cases below build a small throwaway repository and check that

  * such a commit is included,
  * commits already in the history of `revision` are excluded, and
  * a linear history is returned oldest first.
"""

import importlib.util
import os
import subprocess
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
_PYTHON = os.path.join(_HERE, os.pardir, os.pardir, os.pardir, 'python')
_SCRIPT = os.path.join(_HERE, os.pardir, 'parametersMigrate.py')


def _load():
    """Import `parametersMigrate.py` as a module (it executes nothing at import time beyond its definitions)."""
    if _PYTHON not in sys.path:
        sys.path.insert(0, _PYTHON)
    spec = importlib.util.spec_from_file_location('parametersMigrate', _SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


migrate = _load()


def _git(root, *arguments):
    # No hooks, and a fixed identity, so that the throwaway repository is unaffected by any local git configuration.
    return subprocess.run(
        ['git', '-C', str(root), '-c', 'core.hooksPath=/dev/null', '-c', 'user.name=Test', '-c', 'user.email=test@example.com',
         '-c', 'commit.gpgSign=false', *arguments],
        capture_output=True, text=True, check=True).stdout.strip()


def _commit(root, message):
    # A file per commit, so that the branches merge without conflict.
    with open(os.path.join(root, message + '.txt'), 'w') as file:
        file.write(message + '\n')
    _git(root, 'add', message + '.txt')
    _git(root, 'commit', '-q', '-m', message)
    return _git(root, 'rev-parse', 'HEAD')


@pytest.fixture
def repository(tmp_path, monkeypatch):
    """A repository in which a branch splits from master, master moves on (to `revision`), and the branch is then merged:

        base --- revision --------- merge (HEAD)
           \\                       /
            migration -------------

    `git_ancestry` runs git in the current directory, so that is the repository.
    """
    root = tmp_path / 'repository'
    root.mkdir()
    _git(root, 'init', '-q', '--template=', '-b', 'master')
    commits = {}
    commits['base'] = _commit(root, 'base')
    _git(root, 'checkout', '-q', '-b', 'feature')
    commits['migration'] = _commit(root, 'migration')
    _git(root, 'checkout', '-q', 'master')
    commits['revision'] = _commit(root, 'revision')
    _git(root, 'merge', '-q', '--no-ff', '--no-edit', 'feature')
    commits['merge'] = _git(root, 'rev-parse', 'HEAD')
    monkeypatch.chdir(root)
    return commits


def test_migration_from_a_branch_older_than_the_revision_is_included(repository):
    ancestry = migrate.git_ancestry(repository['revision'], repository['merge'])
    assert repository['migration'] in ancestry
    assert repository['merge'] in ancestry


def test_commits_already_in_the_history_of_the_revision_are_excluded(repository):
    ancestry = migrate.git_ancestry(repository['revision'], repository['merge'])
    assert repository['base'] not in ancestry
    assert repository['revision'] not in ancestry


def test_a_file_stamped_on_the_branch_gets_only_what_master_added(repository):
    # A file stamped at the branch's migration commit has had that migration, but not master's `revision` commit.
    ancestry = migrate.git_ancestry(repository['migration'], repository['merge'])
    assert repository['migration'] not in ancestry
    assert repository['revision'] in ancestry


def test_linear_history_is_oldest_first(repository):
    ancestry = migrate.git_ancestry(repository['base'], repository['merge'])
    assert ancestry.index(repository['revision']) < ancestry.index(repository['merge'])
    assert ancestry.index(repository['migration']) < ancestry.index(repository['merge'])
    assert ancestry[-1] == repository['merge']
