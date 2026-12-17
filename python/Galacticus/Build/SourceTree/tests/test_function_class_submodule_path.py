"""Regression tests for where a functionClass member's submodule is written.

Bug class: each member of a functionClass is emitted as a submodule into
`$BUILDPATH/<path below source/>.p.F90`, the file the Makefile compiles. The
path was taken relative to `$GALACTICUS_EXEC_PATH/source`, but the class files
come from `directiveLocations.xml`, which lists absolute paths in the checkout
`make` runs in. When the variable named a different checkout, the code fell
back to the basename and wrote `$BUILDPATH/<basename>.p.F90`, where nothing
reads it; preprocessing still succeeded, and `make` compiled the stale
`.p.F90` (audit finding F-0197). It must instead be an error.
"""

import os

import pytest

from Galacticus.Build.SourceTree.Process.FunctionClass import _submodule_file_name


def test_member_under_exec_path_mirrors_source_tree(tmp_path, monkeypatch):
    checkout = tmp_path / 'checkout'
    monkeypatch.setenv('GALACTICUS_EXEC_PATH', str(checkout))
    class_file = checkout / 'source' / 'merger_trees' / 'Cole2000' / '_class.F90'
    assert _submodule_file_name(str(class_file), 'work/build') == os.path.join(
        'work/build', 'merger_trees', 'Cole2000', '_class.p.F90')


def test_member_outside_exec_path_is_an_error(tmp_path, monkeypatch):
    # The exec path names another checkout, so the member is not under it.
    monkeypatch.setenv('GALACTICUS_EXEC_PATH', str(tmp_path / 'other'))
    class_file = tmp_path / 'checkout' / 'source' / 'merger_trees' / 'constrained.F90'
    with pytest.raises(RuntimeError, match='is not under'):
        _submodule_file_name(str(class_file), 'work/build')


def test_sibling_directory_with_common_prefix_is_an_error(tmp_path, monkeypatch):
    # `.../checkout/source2/...` shares a string prefix with `.../checkout/source`
    # but is not under it.
    checkout = tmp_path / 'checkout'
    monkeypatch.setenv('GALACTICUS_EXEC_PATH', str(checkout))
    class_file = checkout / 'source2' / 'member.F90'
    with pytest.raises(RuntimeError, match='is not under'):
        _submodule_file_name(str(class_file), 'work/build')


def test_unset_exec_path_is_an_error(monkeypatch):
    monkeypatch.delenv('GALACTICUS_EXEC_PATH', raising=False)
    with pytest.raises(RuntimeError, match='GALACTICUS_EXEC_PATH is not set'):
        _submodule_file_name('/somewhere/source/member.F90', 'work/build')


def test_checkout_reached_through_symlink_matches(tmp_path, monkeypatch):
    # The variable names the real checkout, but the class file path (as written
    # by `pwd` into directiveLocations.xml) goes through a symbolic link.
    checkout = tmp_path / 'checkout'
    (checkout / 'source' / 'cosmology').mkdir(parents=True)
    (checkout / 'source' / 'cosmology' / 'simple.F90').write_text('')
    link = tmp_path / 'link'
    link.symlink_to(checkout)
    monkeypatch.setenv('GALACTICUS_EXEC_PATH', str(checkout))
    class_file = link / 'source' / 'cosmology' / 'simple.F90'
    assert _submodule_file_name(str(class_file), 'work/build') == os.path.join(
        'work/build', 'cosmology', 'simple.p.F90')
