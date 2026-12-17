"""Tests of `constant` directives which take their values from kernel headers.

The value of a `kernelSymbol` constant is found by compiling and running a small C program which prints it. A symbol whose
value is a pointer (e.g. `SIG_IGN`, a signal handler) cannot be printed with an integer format, so needs
`kernelSymbolPointer="true"`, which converts it to an integer first.

Andrew Benson, with assistance from Claude.
"""

import os
import shutil

import pytest

from Galacticus.Build.SourceTree.Process.Constants import _emit_kernel_scalar


@pytest.fixture
def compiler(tmp_path, monkeypatch):
    """Provide the C compiler and a build path, as the build would."""
    compiler_ = os.environ.get('CCOMPILER') or shutil.which('cc') or shutil.which('gcc')
    if compiler_ is None:
        pytest.skip("no C compiler available")
    monkeypatch.setenv('CCOMPILER', compiler_)
    monkeypatch.setenv('BUILDPATH', str(tmp_path))
    monkeypatch.setenv('CFLAGS'   , '')


def _value(code):
    """Return the value from a generated `parameter` line."""
    return int(code.split('=', 1)[1])


def test_kernel_integer(compiler):
    import signal
    directive = {'variable': 'Kernel_SIGTERM', 'kernelSymbol': 'SIGTERM', 'kernelHeader': 'signal'}
    code      = _emit_kernel_scalar(directive, 'integer')
    assert code.startswith("integer, parameter, public :: Kernel_SIGTERM=")
    assert _value(code) == int(signal.SIGTERM)


def test_kernel_pointer(compiler):
    import signal
    directive = {'variable': 'Kernel_SIG_IGN', 'kernelSymbol': 'SIG_IGN', 'kernelHeader': 'signal', 'kernelSymbolPointer': 'true'}
    code      = _emit_kernel_scalar(directive, 'integer')
    assert code.startswith("integer, parameter, public :: Kernel_SIG_IGN=")
    assert _value(code) == int(signal.SIG_IGN)


def test_kernel_pointer_invalid(compiler):
    directive = {'variable': 'Kernel_SIG_IGN', 'kernelSymbol': 'SIG_IGN', 'kernelHeader': 'signal', 'kernelSymbolPointer': 'yes'}
    with pytest.raises(RuntimeError, match='kernelSymbolPointer'):
        _emit_kernel_scalar(directive, 'integer')
