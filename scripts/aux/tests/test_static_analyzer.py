"""Tests for checks 5 to 10 of scripts/aux/staticAnalyzer.py.

Check 5 requires that an `Error_Report` call whose message is built from a
string literal appends `{introspection:location}`, so that a fatal error says
where it was raised. The cases below pin the two judgements that make the check
usable on this source tree:

  * a message which is a bare variable is *not* flagged, because the location may
    have been appended where that variable was assigned, and
  * Fortran embedded in the `!![ ... !!]` directive blocks is XML, so its
    continuation lines are escaped as `&amp;`; a call spread over several such
    lines must still be joined before the check is applied, or a call which does
    append the location is reported as though it did not.

Check 6 requires that a `<name>Destructor` is bound with `final ::` and that a
`<name>ConstructorInternal` is named by a `module procedure` line. An unbound
procedure of either kind compiles but is never reached, so the destructor's
objects leak and the constructor's reference counting is skipped. The check is
deliberately file-local: these names are reused across the source tree (there
are nine `summationDestructor`s), so a tree-wide search finds a binding in some
other file and reports nothing.
"""

import os
import subprocess
import sys

_ANALYZER = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), os.pardir, 'staticAnalyzer.py')


def _analyze(tmp_path, source):
    """Run the analyzer over `source`, returning (exitStatus, output)."""
    fileName = tmp_path / 'test.F90'
    fileName.write_text(source)
    result = subprocess.run(
        [sys.executable, _ANALYZER, str(fileName)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        universal_newlines=True,
    )
    return result.returncode, result.stdout


def test_literal_message_without_location_is_reported(tmp_path):
    status, output = _analyze(tmp_path, """
  subroutine test()
    implicit none
    call Error_Report('something went wrong')
    return
  end subroutine test
""")
    assert status == 1
    assert 'introspection:location' in output


def test_literal_message_with_location_is_accepted(tmp_path):
    status, output = _analyze(tmp_path, """
  subroutine test()
    implicit none
    call Error_Report('something went wrong'//{introspection:location})
    return
  end subroutine test
""")
    assert status == 0
    assert output == ''


def test_location_on_a_continuation_line_is_accepted(tmp_path):
    """The marker is frequently on a continuation line, so lines must be joined
    before the check is applied."""
    status, output = _analyze(tmp_path, """
  subroutine test()
    implicit none
    call Error_Report(                         &
         &            'something went wrong'// &
         &            {introspection:location}  &
         &           )
    return
  end subroutine test
""")
    assert status == 0
    assert output == ''


def test_variable_message_is_not_reported(tmp_path):
    """The location may have been appended where the variable was assigned, which
    cannot be determined from the call site."""
    status, output = _analyze(tmp_path, """
  subroutine test()
    implicit none
    call Error_Report(message)
    return
  end subroutine test
""")
    assert status == 0
    assert output == ''


def test_xml_escaped_continuation_is_joined(tmp_path):
    """Fortran inside a directive block is XML, so continuations are `&amp;`."""
    status, output = _analyze(tmp_path, """
  !![
  <method name="test">
   <code>
    if (bad)                                      &amp;
       &amp; call Error_Report(                   &amp;
       &amp;                   'something wrong'//&amp;
       &amp;                   {introspection:location} &amp;
       &amp;                  )
   </code>
  </method>
  !!]
""")
    assert status == 0
    assert output == ''


def test_commented_out_call_is_not_reported(tmp_path):
    status, output = _analyze(tmp_path, """
  subroutine test()
    implicit none
    ! call Error_Report('something went wrong')
    return
  end subroutine test
""")
    assert status == 0
    assert output == ''


def test_apostrophe_in_trailing_comment_does_not_defeat_the_exemption(tmp_path):
    """The literal test must apply to the call's arguments, not to the rest of
    the line: an apostrophe in a trailing comment would otherwise make a message
    which is a bare variable look as though it were built from a literal."""
    status, output = _analyze(tmp_path, """
  subroutine test()
    implicit none
    call Error_Report(message) ! we don't know the location here
    return
  end subroutine test
""")
    assert status == 0
    assert output == ''


def test_parenthesis_inside_a_message_does_not_end_the_arguments(tmp_path):
    """A closing parenthesis inside the message must not be mistaken for the end
    of the argument list, which would hide the location that follows it."""
    status, output = _analyze(tmp_path, """
  subroutine test()
    implicit none
    call Error_Report('bad value (see the manual)'//{introspection:location})
    return
  end subroutine test
""")
    assert status == 0
    assert output == ''


def test_location_only_in_a_trailing_comment_is_still_reported(tmp_path):
    """Mentioning the marker in a comment must not satisfy the check."""
    status, output = _analyze(tmp_path, """
  subroutine test()
    implicit none
    call Error_Report('something went wrong') ! {introspection:location}
    return
  end subroutine test
""")
    assert status == 1
    assert 'introspection:location' in output


# ── Check 6: destructors and internal constructors defined but never bound ────

_DESTRUCTOR = """
  type :: testType
   contains
%s     procedure :: value => testValue
  end type testType

contains

  subroutine testDestructor(self)
    implicit none
    type(testType), intent(inout) :: self

    self%%count=0
    return
  end subroutine testDestructor
"""


def test_unbound_destructor_is_reported(tmp_path):
    status, output = _analyze(tmp_path, _DESTRUCTOR % "")
    assert status == 1
    assert "'testDestructor'" in output
    assert 'final ::' in output


def test_bound_destructor_is_not_reported(tmp_path):
    status, output = _analyze(
        tmp_path, _DESTRUCTOR % "     final     ::          testDestructor\n")
    assert status == 0, output
    assert output == ""


def test_destructor_bound_alongside_others_is_not_reported(tmp_path):
    """`final ::` accepts a comma-separated list of names."""
    status, output = _analyze(
        tmp_path,
        _DESTRUCTOR % "     final     :: otherDestructor, testDestructor\n")
    assert status == 0, output


_CONSTRUCTOR = """
  interface testType
%s  end interface testType

contains

  function testConstructorInternal(mass) result(self)
    implicit none
    type            (testType)                :: self
    double precision          , intent(in   ) :: mass

    self%%mass=mass
    return
  end function testConstructorInternal
"""


def test_unlisted_internal_constructor_is_reported(tmp_path):
    status, output = _analyze(tmp_path, _CONSTRUCTOR % "")
    assert status == 1
    assert "'testConstructorInternal'" in output
    assert 'module procedure' in output


def test_listed_internal_constructor_is_not_reported(tmp_path):
    status, output = _analyze(
        tmp_path,
        _CONSTRUCTOR % "     module procedure testConstructorInternal\n")
    assert status == 0, output


def test_a_procedure_which_is_neither_is_not_reported(tmp_path):
    """Only the two named patterns are checked; ordinary procedures are not."""
    status, output = _analyze(tmp_path, """
  subroutine testSomethingElse(self)
    implicit none
    type(testType), intent(inout) :: self

    self%count=0
    return
  end subroutine testSomethingElse
""")
    assert status == 0, output


def test_prefixed_definitions_are_checked(tmp_path):
    """`elemental`, `impure elemental` and `recursive` precede the keyword."""
    for prefix in ('elemental ', 'impure elemental ', 'pure ', 'recursive '):
        status, output = _analyze(tmp_path, """
  type :: testType
   contains
     procedure :: value => testValue
  end type testType

contains

  %ssubroutine testDestructor(self)
    implicit none
    type(testType), intent(inout) :: self

    self%%count=0
    return
  end subroutine testDestructor
""" % prefix)
        assert status == 1, prefix
        assert "'testDestructor'" in output, prefix

    status, output = _analyze(tmp_path, """
  interface testType
  end interface testType

contains

  recursive function testConstructorInternal(mass) result(self)
    implicit none
    type            (testType)                :: self
    double precision          , intent(in   ) :: mass

    self%mass=mass
    return
  end function testConstructorInternal
""")
    assert status == 1
    assert "'testConstructorInternal'" in output


# Checks 7 to 10 catch traps which otherwise surface only as a failed build, a
# CI-only warning, or a wrong answer at run time (audit finding F-0198).

def _function_class(method):
    """Return a functionClass definition file with the given method directive."""
    return """
module testClassModule
  !![
  <functionClass>
   <name>testClassWithAVeryLongNameIndeed</name>
   <descriptiveName>Test class</descriptiveName>
   <description>A test class.</description>
   <default>simple</default>
%s
  </functionClass>
  !!]
end module testClassModule
""" % method


def test_overlong_generated_method_name_is_reported(tmp_path):
    """The class name (32 characters) plus the method name (30) plus the `__`
    suffix of a method with no `<code>` is 64 characters."""
    status, output = _analyze(tmp_path, _function_class("""
   <method name="abcdefghijklmnopqrstuvwxyzabcd" >
    <description>A method.</description>
    <type>double precision</type>
    <pass>yes</pass>
   </method>
"""))
    assert status == 1
    assert 'testClassWithAVeryLongNameIndeedAbcdefghijklmnopqrstuvwxyzabcd__' in output
    assert '64 characters' in output


def test_generated_method_name_at_the_limit_is_accepted(tmp_path):
    """With `<code>` there is no `__` suffix, so the same method is 62
    characters; a method given an explicit `function` is not generated at all."""
    status, output = _analyze(tmp_path, _function_class("""
   <method name="abcdefghijklmnopqrstuvwxyzabcd" >
    <description>A method.</description>
    <type>double precision</type>
    <pass>yes</pass>
    <code>
      testClassWithAVeryLongNameIndeedAbcdefghijklmnopqrstuvwxyzabcd=0.0d0
    </code>
   </method>
   <method name="abcdefghijklmnopqrstuvwxyzabcdefgh" function="shortName" >
    <description>A method.</description>
    <type>double precision</type>
    <pass>yes</pass>
   </method>
"""))
    assert status == 0, output
    assert output == ''


def test_overlong_declared_procedure_name_is_reported(tmp_path):
    name = 'a' * 64
    status, output = _analyze(tmp_path, """
  double precision function %s(x)
    implicit none
    double precision, intent(in   ) :: x
    %s=x
    return
  end function %s
""" % (name, name, name))
    assert status == 1
    assert "'%s'" % name in output
    status, output = _analyze(tmp_path, """
  subroutine %s()
    implicit none
    return
  end subroutine %s
""" % ('a' * 63, 'a' * 63))
    assert status == 0, output


def test_continued_method_argument_is_reported(tmp_path):
    status, output = _analyze(tmp_path, _function_class("""
   <method name="value" >
    <description>A method.</description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: x, &amp;
      &amp;                                y</argument>
   </method>
"""))
    assert status == 1
    assert 'continued onto a further line' in output


def test_single_line_method_arguments_are_accepted(tmp_path):
    status, output = _analyze(tmp_path, _function_class("""
   <method name="value" >
    <description>A method.</description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: x, y</argument>
    <argument>integer         , intent(in   ) :: i   </argument>
   </method>
"""))
    assert status == 0, output
    assert output == ''


def test_consecutive_public_statements_are_reported(tmp_path):
    """A run of visibility statements is one node in the build, and only the
    names of its last `public ::` statement survive; an intervening `private`
    statement does not break the run."""
    for separator in ('', '  private :: c\n'):
        status, output = _analyze(tmp_path, """
module testModule
  private
  public :: a
%s  public :: b
contains
end module testModule
""" % separator)
        assert status == 1, separator
        assert 'follows the one at line 4' in output, separator


def test_separated_public_statements_are_accepted(tmp_path):
    """Any other line, including a blank line or a comment, starts a new
    visibility node, and a single statement may be continued."""
    for separator in ('\n', '  ! A comment.\n', '  integer :: i\n'):
        status, output = _analyze(tmp_path, """
module testModule
  private
  public :: a
%s  public :: b, &
       &    c
contains
end module testModule
""" % separator)
        assert status == 0, (separator, output)
        assert output == ''


_IMPLEMENTATION = """
  !![
  <testClass name="testClassSimple">
   <description>A test implementation.</description>
  </testClass>
  !!]
  type, extends(testClassClass) :: testClassSimple
     private
     double precision :: value
  end type testClassSimple

%s
contains

  double precision function simpleValue(self)
    implicit none
    class(testClassSimple), intent(inout) :: self

    simpleValue=self%%value
    return
  end function simpleValue
"""


def test_public_module_variable_in_implementation_is_reported(tmp_path):
    status, output = _analyze(tmp_path, _IMPLEMENTATION % """
  double precision, parameter :: valueDefault=1.0d0
  public :: valueDefault
""")
    assert status == 1
    assert "'valueDefault'" in output
    assert 'uninitialized variable' in output


def test_exported_module_variables_in_implementation_are_accepted(tmp_path):
    """A declaration with the `public` attribute, or one listed in a `<scoping>`
    directive, is placed in the class module and exported correctly. Public
    procedures, and any `public ::` statement in a plain module, are fine."""
    status, output = _analyze(tmp_path, _IMPLEMENTATION % """
  !![
  <scoping>
   <module variables="valueScoped"/>
  </scoping>
  !!]
  double precision, parameter, public :: valueDefault=1.0d0
  double precision, parameter         :: valueScoped =2.0d0
  public :: valueScoped, simpleValue
""")
    assert status == 0, output
    assert output == ''
    status, output = _analyze(tmp_path, """
module testModule
  private
  double precision, parameter :: valueDefault=1.0d0
  public :: valueDefault
end module testModule
""")
    assert status == 0, output
