"""Tests that `docBlockAudit.py` checks the keys of every form of the ``:cite:`` role.

Sphinxcontrib-bibtex accepts a bare ``:cite:`` role (an alias of ``:cite:p:``) as well as the forms with a suffix (``:cite:t:``,
``:cite:p:``, ...). The audit once matched only the forms with a suffix, so an unknown key in a bare ``:cite:`` role passed the
check and failed only when the documentation was built.

Andrew Benson, Claude (9-December-2026).
"""

import importlib.util
import os

import pytest

_AUX = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
_SPEC = importlib.util.spec_from_file_location('docBlockAudit', os.path.join(_AUX, 'docBlockAudit.py'))
docBlockAudit = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(docBlockAudit)

_KEYS = {'known_key_2020', 'other_key_2021'}


def _problems(text):
    """Return the problems the audit reports for `text`, given the keys in `_KEYS`."""
    problems = []
    # Text containing only citations never consults the vocabulary, so none is needed.
    docBlockAudit.checkText('test.F90', text, set(), None, _KEYS, problems)
    return [message for path, message in problems]


@pytest.mark.parametrize('role', [':cite:', ':cite:t:', ':cite:p:', ':cite:ts:', ':cite:alp:'])
def test_known_key_accepted(role):
    assert _problems(f'As shown by {role}`known_key_2020`.') == []


@pytest.mark.parametrize('role', [':cite:', ':cite:t:', ':cite:p:', ':cite:ts:', ':cite:alp:'])
def test_unknown_key_reported(role):
    assert _problems(f'As shown by {role}`unknown_key_1999`.') == ['unknown citation key: unknown_key_1999']


def test_bare_role_with_several_keys():
    assert _problems('See :cite:`known_key_2020, unknown_key_1999,other_key_2021`.') \
        == ['unknown citation key: unknown_key_1999']
