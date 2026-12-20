"""Tests for the formatting of changed `use` statements and declarations.

The layout of a block is read from its unchanged statements, so most of these give a block in which one line is marked as changed,
and compare with the whole of the expected text: what must *not* change matters as much as what must."""

import os
import subprocess
import sys

import pytest

from Galacticus.SourceFormat import ChangedLines
from Galacticus.SourceFormat.ChangedLines import changed_lines, format_text

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))


def check(kind, source, expected, changed):
    """Compare the formatted `source` with what is `expected`, and check that formatting it again does nothing."""
    assert format_text(source, changed, kind) == expected
    assert format_text(expected, changed if source.count("\n") == expected.count("\n") else None, kind) == expected


# ------------------------------------------------------------------------------------------------------------ declarations


def test_blank_intent_column_is_kept():
    """Attributes go where the block puts them, leaving the `intent` column blank, rather than in the first free column."""
    check("declaration",
          "    integer                      , intent(  out), optional     :: status\n"
          "    type     (mergerTree        )               , pointer      :: tree\n"
          "    type     (treeNodeList      ), allocatable  , dimension(:) :: nodes\n"
          "    type(treeNode), pointer :: node\n"
          "    integer, intent(in) :: i\n",
          "    integer                      , intent(  out), optional     :: status\n"
          "    type     (mergerTree        )               , pointer      :: tree\n"
          "    type     (treeNodeList      ), allocatable  , dimension(:) :: nodes\n"
          "    type     (treeNode          )               , pointer      :: node\n"
          "    integer                      , intent(in   )               :: i\n", {4, 5})


def test_positional_columns_are_kept():
    """In a block which puts the first attribute in the first column, so does a changed statement."""
    check("declaration",
          "    type   (mergerTree), pointer       :: tree\n"
          "    integer            , intent(in   ) :: i\n"
          "    type(treeNode), pointer :: node\n",
          "    type   (mergerTree), pointer       :: tree\n"
          "    integer            , intent(in   ) :: i\n"
          "    type   (treeNode  ), pointer       :: node\n", {3})


def test_what_fits_moves_nothing_else():
    """Unchanged lines are left exactly as they are, even those which are not aligned."""
    check("declaration",
          "    integer          :: i          , j\n"
          "    logical   :: misaligned,x\n"
          "    double precision :: longVariable, k\n"
          "    double precision :: a, b\n",
          "    integer          :: i          , j\n"
          "    logical   :: misaligned,x\n"
          "    double precision :: longVariable, k\n"
          "    double precision :: a           , b\n", {4})


def test_what_does_not_fit_widens_its_block_only():
    check("declaration",
          "    integer          :: i , j\n"
          "    double precision :: x , y\n"
          "    logical :: isConverged, isDone\n"
          "    call other()\n"
          "    integer          :: k , l\n",
          "    integer          :: i          , j\n"
          "    double precision :: x          , y\n"
          "    logical          :: isConverged, isDone\n"
          "    call other()\n"
          "    integer          :: k , l\n", {3})


def test_runs_with_different_layouts_are_separate():
    """A comment does not end a block, unless what follows it is laid out differently."""
    first = "    integer :: i         , j\n    logical :: longName  , k\n"
    check("declaration",
          first + "    ! A comment.\n    integer :: a, b\n    logical :: x, y\n    real :: z, w\n",
          first + "    ! A comment.\n    integer :: a, b\n    logical :: x, y\n    real    :: z, w\n", {6})
    check("declaration",
          first + "    ! A comment.\n    real :: z, w\n",
          first + "    ! A comment.\n    real    :: z         , w\n", {4})


def test_ampersands_of_a_statement_line_up():
    """They follow the rest of the block only where that does not leave them far from the text."""
    far = "    integer :: i, longText, " + " " * 40 + "&\n         &     k\n"
    check("declaration",
          far + "    integer :: a, b, &\n         & c, longName, &\n         & d\n",
          far + "    integer :: a, b       , &\n         &     c, longName, &\n         &     d\n", {3, 4, 5})


def test_dimension_padding_is_kept():
    check("declaration",
          "    double precision, dimension(:,:,:) :: table\n"
          "    double precision, dimension(:,:  ) :: slice\n"
          "    double precision, dimension(:,:) :: other\n",
          "    double precision, dimension(:,:,:) :: table\n"
          "    double precision, dimension(:,:  ) :: slice\n"
          "    double precision, dimension(:,:)   :: other\n", {2, 3})


def test_new_block_is_made_just_wide_enough():
    check("declaration",
          "  type(treeNode), pointer :: node\n"
          "  integer, parameter :: count=3, total=10\n"
          "  double precision, intent(in) :: x\n",
          "  type            (treeNode), pointer       :: node\n"
          "  integer                   , parameter     :: count=3, total=10\n"
          "  double precision          , intent(in   ) :: x\n", None)


def test_more_than_two_variables_are_split():
    check("declaration",
          "  integer :: i, j, k\n",
          "  integer :: i, j, &\n"
          "       &     k\n", None)


def test_arrow_with_no_space_before_it():
    """Such an arrow in an unchanged statement gives no column to line others up with, but must stay where it is."""
    check("declaration",
          "    type   (list), pointer :: union_=> null()\n"
          "    integer :: i\n",
          "    type   (list), pointer :: union_=> null()\n"
          "    integer                :: i\n", {2})


def test_continuation_lines_move_with_their_statement():
    check("declaration",
          "    integer          :: i, j, &\n"
          "         &              k, l\n"
          "    double precision, intent(in) :: x\n",
          "    integer                         :: i, j, &\n"
          "         &                             k, l\n"
          "    double precision, intent(in   ) :: x\n", {3})
    check("use",
          "    use :: A, only : b, c, &\n"
          "         &           d, e\n"
          "    use :: LongName, only : f\n",
          "    use :: A       , only : b, c, &\n"
          "         &                  d, e\n"
          "    use :: LongName, only : f\n", {3})


def test_finalizer_goes_under_the_targets_of_bound_procedures():
    check("declaration",
          "     final :: thingDestructor\n"
          "     procedure :: operate => thingOperate\n",
          "     final     ::            thingDestructor\n"
          "     procedure :: operate => thingOperate\n", {2})


def test_pointer_assignment_and_openmp():
    """Declarations without an OpenMP sentinel are indented past those which have one."""
    check("declaration",
          "    !$ integer :: threadCount\n"
          "    type(treeNode), pointer :: node => null()\n",
          "    !$ integer                    :: threadCount\n"
          "       type   (treeNode), pointer :: node        => null()\n", None)


@pytest.mark.parametrize("statement", [
    "    integer :: i, j ! A comment, with a comma.\n",
    "    integer :: table(2)=[1, &\n         &   2]\n",
    "    type({Type¦label}), pointer :: x\n",
    "    type, public :: thing\n",
])
def test_statements_which_are_not_rewritten(statement):
    assert format_text(statement, None, "declaration") == statement


def test_line_with_a_comment_is_shifted_with_its_block():
    check("declaration",
          "    integer :: i ! Counter.\n"
          "    double precision :: x\n",
          "    integer          :: i ! Counter.\n"
          "    double precision :: x\n", {2})


def test_long_rows_are_split(monkeypatch):
    monkeypatch.setattr(ChangedLines, "LINE_LENGTH_MAX", 40)
    check("declaration",
          "  integer :: firstLongVariable, secondLongVariable\n",
          "  integer :: firstLongVariable , &\n"
          "       &     secondLongVariable\n", None)


# ---------------------------------------------------------------------------------------------------------- use statements


USES = ("    use :: Error  , only : Error_Report\n"
        "    use :: Display, only : zebra       , aardvark\n")


def test_only_changed_uses_are_sorted():
    check("use", USES + "    use :: Units, only : second, first\n",
          USES + "    use :: Units  , only : first       , second\n", {3})


def test_intrinsic_module_widens_the_block():
    check("use", USES + "    use, intrinsic :: ISO_C_Binding, only : c_size_t\n",
          "    use            :: Error        , only : Error_Report\n"
          "    use            :: Display      , only : zebra       , aardvark\n"
          "    use, intrinsic :: ISO_C_Binding, only : c_size_t\n", {3})


def test_symbols_are_sorted_over_rows():
    check("use",
          "  use :: A, only : e, d, c, b, &\n"
          "       & Assignment\n",
          "  use :: A, only : Assignment, b, c, d, &\n"
          "       &           e\n", None)


def test_operators_and_whole_modules():
    check("use",
          "  use :: ISO_Varying_String, only : varying_string, assignment(=), operator(//)\n"
          "  use :: HDF5\n",
          "  use :: ISO_Varying_String, only : assignment(=), operator(//), varying_string\n"
          "  use :: HDF5\n", None)


# ------------------------------------------------------------------------------------------------------- everything else


def test_embedded_blocks_are_not_touched():
    source = "  !![\n  use :: B, only : d, c\n  integer :: i, j, k\n  !!]\n  ! integer :: i, j, k\n"
    assert format_text(source, None, "use") == source
    assert format_text(source, None, "declaration") == source


def test_a_change_of_content_is_refused(monkeypatch):
    """The comparison of content is the last defense against a fault in the layout, so it must be able to fail."""
    monkeypatch.setattr(ChangedLines, "_render", lambda statement, *_: ["  integer :: j"])
    with pytest.raises(ValueError):
        format_text("  integer :: i\n", None, "declaration")


def git(directory, *arguments):
    subprocess.run(["git", "-C", str(directory), "-c", "user.name=T", "-c", "user.email=t@example.test",
                    "-c", "core.hooksPath=/dev/null", *arguments], check=True, capture_output=True)


@pytest.fixture
def repository(tmp_path):
    """A file with two misaligned blocks, the second of which is changed on a branch."""
    git(tmp_path, "init", "-q", "-b", "master", "--template=")
    path = tmp_path / "a.F90"
    path.write_text("subroutine a()\n  integer :: i\n  double precision :: x\nend subroutine a\n"
                    "subroutine b()\n  integer          :: i\n  double precision :: x\nend subroutine b\n")
    git(tmp_path, "add", ".")
    git(tmp_path, "commit", "-q", "-m", "base")
    git(tmp_path, "checkout", "-q", "-b", "fix")
    path.write_text(path.read_text().replace("  double precision :: x\nend subroutine b",
                                             "  double precision :: x\n  logical :: isDone\nend subroutine b"))
    return path


def test_changed_lines(repository, tmp_path):
    assert changed_lines(str(repository), "master") == {8}
    git(tmp_path, "commit", "-q", "-a", "-m", "change")
    assert changed_lines(str(repository), "master") == {8}
    # Realigned lines do not count, so that a block which was realigned shows its new layout.
    repository.write_text(repository.read_text().replace("integer          :: i", "integer             :: i"))
    assert changed_lines(str(repository), "master") == {8}
    (tmp_path / "new.F90").write_text("x\n")
    assert changed_lines(str(tmp_path / "new.F90"), "master") is None


def test_script(repository):
    script = [sys.executable, os.path.join(ROOT, "scripts", "aux", "formatDeclarations.py"), str(repository), "--base", "master"]
    environment = dict(os.environ, PYTHONPATH=os.path.join(ROOT, "python"))
    before = repository.read_text()
    assert subprocess.run(script + ["--check"], env=environment).returncode == 1
    assert repository.read_text() == before
    assert subprocess.run(script + ["--no-backup"], env=environment).returncode == 0
    # The first block is still misaligned, as it was before the change.
    assert repository.read_text() == before.replace("  logical :: isDone", "  logical          :: isDone")
    assert subprocess.run(script + ["--check"], env=environment).returncode == 0
