"""Tests for useDependencies.py's handling of `functionsGlobal type="establish"`.

A file establishing global functions needs the modules providing them. With a
`modules` attribute it establishes only those provided by the named modules, so
only those modules may be added to its dependencies - otherwise, since the
providers sit high in the dependency tree, an executable establishing only a
few global functions links in almost all of Galacticus.
"""

import os
import sys

import pytest

sys.path.insert(0, os.path.join(
    os.path.dirname(os.path.abspath(__file__)), os.pardir))
import useDependencies as ud  # noqa: E402

_CONTAINING = {
    '/src/state.F90':   'State',
    '/src/resets.F90':  'Calculations_Resets',
    '/src/forests.F90': 'Tasks_Evolve_Forests_Utilities',
}


@pytest.fixture(autouse=True)
def _containing_modules(monkeypatch):
    monkeypatch.setattr(
        ud, '_find_containing_module_memo',
        lambda file_name, fc_map: _CONTAINING[file_name],
    )


def _modules_used(establish_directives):
    entry = {
        'files':                ['/src/test.F90'],
        'modulesUsed':          [],
        'dependenciesExplicit': [],
        'modulesProvided':      {},
        'submodules':           [],
        'submodulesProvided':   [],
        'libraryDependencies':  {},
    }
    directives = {name: [] for name in ud._DIRECTIVE_NAMES}
    directives['functionsGlobal'] = establish_directives
    locations = {'functionGlobal': {'file': list(_CONTAINING)}}
    ud._apply_directive_requirements(
        entry, {'fileName': 'test.F90', 'subDirectoryName': ''},
        directives, locations, None, './work/build/', 'id', [], {},
        ['/src/test.F90'],
    )
    return entry['modulesUsed']


def test_establish_all():
    assert _modules_used([{'type': 'establish'}]) == [
        './work/build/state.mod',
        './work/build/calculations_resets.mod',
        './work/build/tasks_evolve_forests_utilities.mod',
    ]


def test_establish_selected_modules():
    assert _modules_used(
        [{'type': 'establish', 'modules': 'state, CALCULATIONS_RESETS'}]
    ) == [
        './work/build/state.mod',
        './work/build/calculations_resets.mod',
    ]


def test_establish_selected_modules_across_directives():
    assert _modules_used([
        {'type': 'establish', 'modules': 'State'},
        {'type': 'establish', 'modules': 'Tasks_Evolve_Forests_Utilities'},
    ]) == [
        './work/build/state.mod',
        './work/build/tasks_evolve_forests_utilities.mod',
    ]


def test_establish_unrestricted_directive_wins():
    assert len(_modules_used([
        {'type': 'establish', 'modules': 'State'},
        {'type': 'establish'},
    ])) == 3
