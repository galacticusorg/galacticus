"""Tests for scripts/aux/relevantChanges.py.

The script decides which commits could change the results of a model. The cases below build a small
throwaway repository holding a miniature source tree (one functionClass with three implementations, one
component, and a shared module) and check that

  * an implementation selected in the parameter file, and the class file it belongs to, are "selected";
  * an implementation constructed by name from selected code, and a module it uses, are "reached";
  * an implementation that is neither selected nor constructed is unused;
  * with only a parameter file, a reached class that the file does not set is assumed to take its default;
  * commits are sorted into those levels, and an edit to a default value is flagged while a move is not;
  * a migration registered after the file's lastModified revision is reported only if it matches the file.
"""

import importlib.util
import os
import subprocess

import pytest
from lxml import etree

_SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "relevantChanges.py")


def _load():
    specification = importlib.util.spec_from_file_location("relevantChanges", _SCRIPT)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


FILES = {
    "source/Galacticus.F90": "program Galacticus\n  use :: Shared_Utility\nend program Galacticus\n",
    "source/shared/utility.F90": "module Shared_Utility\nend module Shared_Utility\n",
    "source/shared/unused.F90": "module Unused_Utility\nend module Unused_Utility\n",
    "source/widgets/_class.F90": (
        "module Widgets\n"
        "  !![\n"
        "  <functionClass>\n"
        "   <name>widget</name>\n"
        "   <default>plain</default>\n"
        "  </functionClass>\n"
        "  !!]\n"
        "end module Widgets\n"
    ),
    "source/widgets/plain.F90": (
        "  !![\n"
        "  <widget name=\"widgetPlain\">\n"
        "   <description>A plain widget, unlike :galacticus-class:`widgetFancy`.</description>\n"
        "  </widget>\n"
        "  !!]\n"
        "  ! widgetFancy is mentioned only in comments here.\n"
    ),
    "source/widgets/wrapped.F90": (
        "  use :: Shared_Utility\n"
        "  !![\n"
        "  <widget name=\"widgetWrapped\">\n"
        "   <description>Wraps a fancy widget.</description>\n"
        "  </widget>\n"
        "  !!]\n"
        "  type(widgetFancy) :: inner\n"
    ),
    "source/widgets/fancy.F90": (
        "  !![\n"
        "  <widget name=\"widgetFancy\">\n"
        "  </widget>\n"
        "  !!]\n"
        "  !![\n"
        "  <inputParameter>\n"
        "    <name>sparkle</name>\n"
        "    <defaultValue>1.0d0</defaultValue>\n"
        "  </inputParameter>\n"
        "  !!]\n"
    ),
    "source/widgets/unused.F90": (
        "  !![\n"
        "  <widget name=\"widgetUnused\">\n"
        "  </widget>\n"
        "  !!]\n"
    ),
    "source/gadgets/_class.F90": (
        "module Gadgets\n"
        "  !![\n"
        "  <functionClass>\n"
        "   <name>gadget</name>\n"
        "   <default>basic</default>\n"
        "  </functionClass>\n"
        "  !!]\n"
        "end module Gadgets\n"
    ),
    "source/gadgets/basic.F90": "  !![\n  <gadget name=\"gadgetBasic\">\n  </gadget>\n  !!]\n",
    "source/components/thing/standard/_class.F90": (
        "  !![\n"
        "  <component>\n"
        "   <class>thing</class>\n"
        "   <name>standard</name>\n"
        "   <isDefault>true</isDefault>\n"
        "  </component>\n"
        "  !!]\n"
        "  use :: Gadgets\n"
    ),
    "source/components/thing/standard/helpers.Inc": "! helpers\n",
}

PARAMETERS = (
    "<parameters>\n"
    "  <lastModified revision=\"{revision}\"/>\n"
    "  <widget value=\"wrapped\"/>\n"
    "  <oldName value=\"1\"/>\n"
    "</parameters>\n"
)


def _git(repository, *arguments):
    return subprocess.run(["git", *arguments], cwd=repository, check=True, capture_output=True, text=True).stdout


def _commit(repository, message):
    _git(repository, "add", "-A")
    _git(repository, "-c", "user.name=Test", "-c", "user.email=test@example.com", "commit", "-q", "-m", message)
    return _git(repository, "rev-parse", "HEAD").strip()


def _write(repository, path, text):
    full = os.path.join(repository, path)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "w") as file:
        file.write(text)


@pytest.fixture
def repository(tmp_path):
    root = str(tmp_path)
    _git(root, "init", "-q")
    for path, text in FILES.items():
        _write(root, path, text)
    base = _commit(root, "feat: initial tree")
    return root, base


@pytest.fixture
def module(repository):
    loaded = _load()
    loaded.REPOSITORY = repository[0]
    return loaded


def _parameters(revision):
    return etree.fromstring(PARAMETERS.format(revision=revision).encode())


def test_used_files(repository, module):
    root, base = repository
    index = module.SourceIndex(root)
    selected, reached, notes = module.find_used_files(index, _parameters(base), assume_defaults=True)
    assert "source/widgets/wrapped.F90" in selected
    assert "source/widgets/_class.F90" in selected
    assert "source/components/thing/standard/_class.F90" in selected
    assert "source/components/thing/standard/helpers.Inc" in selected
    assert "source/widgets/fancy.F90" in reached - selected      # constructed by name
    assert "source/shared/utility.F90" in reached - selected     # used module
    assert "source/gadgets/basic.F90" in reached                 # default of a reached class
    assert notes["defaults"] == ["gadgetBasic"]
    assert "source/widgets/plain.F90" not in reached             # named only in documentation and comments
    assert "source/widgets/unused.F90" not in reached
    assert "source/shared/unused.F90" not in reached
    _, reached_exact, _ = module.find_used_files(index, _parameters(base), assume_defaults=False)
    assert "source/gadgets/basic.F90" not in reached_exact


def test_classify_and_flags(repository, module):
    root, base = repository
    _write(root, "source/widgets/wrapped.F90", FILES["source/widgets/wrapped.F90"] + "  ! fix\n")
    _commit(root, "fix(widgetWrapped): a direct fix")
    _write(root, "source/widgets/fancy.F90", FILES["source/widgets/fancy.F90"].replace("1.0d0", "2.0d0"))
    _commit(root, "fix(widgetFancy): change the sparkle default")
    _write(root, "source/widgets/unused.F90", FILES["source/widgets/unused.F90"] + "! fix\n")
    _commit(root, "fix(widgetUnused): an irrelevant fix")
    os.makedirs(os.path.join(root, "source/widgets/sub"))
    os.rename(os.path.join(root, "source/widgets/fancy.F90"), os.path.join(root, "source/widgets/sub/fancy.F90"))
    _commit(root, "refactor(widgetFancy): move the file")

    index = module.SourceIndex(root)
    selected, reached, _ = module.find_used_files(index, _parameters(base), assume_defaults=False)
    commits = {commit["subject"]: commit for commit in module.read_commits(base, "HEAD")}
    assert len(commits) == 4

    def level(subject):
        return min(module.classify_path(path, index, selected, reached) for path in commits[subject]["files"])

    assert level("fix(widgetWrapped): a direct fix") == module.LEVEL_DIRECT
    assert level("fix(widgetFancy): change the sparkle default") == module.LEVEL_SHARED
    assert level("fix(widgetUnused): an irrelevant fix") == module.LEVEL_UNUSED
    changed = commits["fix(widgetFancy): change the sparkle default"]
    moved = commits["refactor(widgetFancy): move the file"]
    assert module.changes_default(changed["sha"], changed["files"])
    assert not module.changes_default(moved["sha"], moved["files"])


def test_migrations(repository, module):
    root, base = repository
    _write(root, "README", "a change\n")
    first = _commit(root, "docs: a change before the migrations")
    _write(root, "README", "another change\n")
    renaming = _commit(root, "refactor!: rename oldName")
    _write(root, "README", "a third change\n")
    other = _commit(root, "refactor!: rename a parameter the file does not use")
    _write(root, "scripts/aux/migrations.xml", (
        "<migrations>\n"
        f"  <migration commit=\"{first}\">\n"
        "    <translation xpath=\"oldName\"><name new=\"tooEarly\"/></translation>\n"
        "  </migration>\n"
        f"  <migration commit=\"{renaming}\">\n"
        "    <translation xpath=\"oldName\"><name new=\"newName\"/></translation>\n"
        "  </migration>\n"
        f"  <migration commit=\"{other}\">\n"
        "    <translation xpath=\"absent\"><remove/></translation>\n"
        "  </migration>\n"
        "</migrations>\n"))
    _commit(root, "chore: register the migrations")
    # The file's lastModified revision is after the first migration, so only the second applies.
    migrations, start = module.find_migrations(_parameters(first), base, "HEAD")
    assert start == first
    assert [migration["commit"] for migration in migrations] == [renaming]
    assert "renamed to newName" in migrations[0]["actions"][0]
    # Without a known lastModified revision, the base revision is used, and both matching migrations apply.
    migrations, start = module.find_migrations(_parameters("0" * 40), base, "HEAD")
    assert start == base
    assert [migration["commit"] for migration in migrations] == [first, renaming]
