"""Tests of `_select_function_globals` in
`Galacticus.Build.SourceTree.Process.FunctionsGlobal`, which restricts an
`establish` directive to the global functions provided by the modules named in
its `modules` attribute.

The providers of each global function are normally found by parsing the file
that contains it; here `_providers` is replaced by a lookup table, so that the
selection logic is tested alone.
"""

import pytest

from Galacticus.Build.SourceTree.Process import FunctionsGlobal


_PROVIDERS = {
    'State_Store':        ['State'],
    'State_Retrieve':     ['State'],
    'Calculations_Reset': ['Calculations_Resets'],
    'nodeOperatorDestruct': ['Nodes_Operators_Utilities', 'Nodes_Operators'],
}

_FUNCTION_GLOBALS = [{'unitName': name} for name in _PROVIDERS]


@pytest.fixture(autouse=True)
def _fake_providers(monkeypatch):
    monkeypatch.setattr(
        FunctionsGlobal, '_providers',
        lambda fg, class_module_map: _PROVIDERS[fg['unitName']])


def _select(modules):
    return [fg['unitName'] for fg in
            FunctionsGlobal._select_function_globals(_FUNCTION_GLOBALS, modules, {})]


def test_selects_functions_of_named_module():
    assert _select('State') == ['State_Store', 'State_Retrieve']


def test_selects_from_several_modules_separated_by_commas_or_spaces():
    expected = ['State_Store', 'State_Retrieve', 'Calculations_Reset']
    assert _select('State, Calculations_Resets') == expected
    assert _select(' State  Calculations_Resets ') == expected


def test_module_names_are_case_insensitive():
    assert _select('state') == ['State_Store', 'State_Retrieve']


def test_any_provider_of_a_function_selects_it():
    assert _select('Nodes_Operators') == ['nodeOperatorDestruct']


def test_module_providing_no_global_functions_is_an_error():
    with pytest.raises(RuntimeError, match='Stat'):
        _select('State, Stat')


def test_empty_module_list_is_an_error():
    with pytest.raises(RuntimeError, match='names no modules'):
        _select(' , ')
