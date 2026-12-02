#!/usr/bin/env python3
"""Check the map of a Galacticus model (see `parametersGraph.py`) against what
a run of that model recorded that it built.

Usage:
    parametersGraphCheck.py <parameterFile> <outputFile> [--changes <file> ...]
                            [--catalog <file>] [--verbose]

A run writes, to the ``Parameters`` group of its output file, every parameter
it read: those set in the parameter file and, marked ``{defaulted}``, those it
took a default for, including each ``functionClass`` object it built from its
class default. This compares the objects recorded there, by their place in the
parameter tree, their element name and their implementation, with the objects
in the map. It checks which objects exist and where, not which object uses
which, since the output file does not record that.

Objects the map shows but the run did not record, and those the run recorded
but the map lacks, are listed, as are objects which are a class default in one
and set in the file in the other.

Andrew Benson (2026).
"""

import argparse
import collections
import json
import os
import re
import sys

import h5py

_REPOSITORY = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir))
sys.path.insert(0, os.path.join(_REPOSITORY, 'python'))

from Galacticus.Parameters import resolve
from Galacticus.Parameters.graph import _scan_components, build_graph

_MARKER = '{defaulted}'
_INDEX = re.compile(r'\[\d+\]$')


def _load_catalog(path):
    if path is not None:
        with open(path) as handle:
            return json.load(handle)
    os.environ['GALACTICUS_EXEC_PATH'] = _REPOSITORY
    from Galacticus.Parameters.catalog import build_catalog
    return build_catalog(os.path.join(_REPOSITORY, 'source'), log=lambda message: None)


def _text(value):
    if isinstance(value, bytes):
        return value.decode()
    if hasattr(value, 'dtype') and value.dtype.kind == 'S' and value.ndim == 0:
        return value.item().decode()
    return None


def recorded_objects(output_file, catalog, components):
    """The objects recorded in the ``Parameters`` group of `output_file`, as
    counters of ``(ancestors, element, implementation)``: all of them, and those
    which were defaulted. `ancestors` is a tuple of element names. `components`
    is as returned by `Galacticus.Parameters.graph._scan_components`. A null
    component, which the map omits, is skipped."""
    function_classes = catalog['functionClasses']
    labels = collections.defaultdict(set)
    for implementation in catalog['implementations'].values():
        for label in (implementation['label'], implementation.get('alias')):
            if label:
                labels[implementation['functionClass']].add(label)
    classes_of = collections.defaultdict(set)
    for name in function_classes:
        classes_of[name].add(name)
    for implementation in catalog['implementations'].values():
        for obj in implementation.get('objects', []):
            classes_of[obj['parameterName']].add(obj['class'])
    for component in components.values():
        for obj in component['objects']:
            classes_of[obj['parameterName']].add(obj['class'])
        # Components are selected by an element named for their class.
        element = 'component' + component['class'][:1].upper() + component['class'][1:]
        labels[element].add(component['name'])
        classes_of[element].add(element)

    found = collections.Counter()
    defaulted = collections.Counter()

    def walk(group, ancestors):
        for name, value in group.attrs.items():
            if name.endswith(_MARKER):
                continue
            label = _text(value)
            if label is None:
                continue
            element = _INDEX.sub('', name)
            is_object = any(label in labels[class_name] for class_name in classes_of.get(element, ()))
            if not is_object or (element.startswith('component') and label == 'null'):
                continue
            key = (ancestors, element, label)
            found[key] += 1
            if group.attrs.get(name + _MARKER) is not None:
                defaulted[key] += 1
        for name, child in group.items():
            if isinstance(child, h5py.Group):
                walk(child, ancestors + (_INDEX.sub('', name),))

    with h5py.File(output_file, 'r') as handle:
        if 'Parameters' not in handle:
            raise RuntimeError(f'{output_file} has no Parameters group')
        walk(handle['Parameters'], ())
    return found, defaulted


def mapped_objects(graph):
    """The objects of the map, keyed as `recorded_objects` keys them: all of
    them, those which are class defaults, and those which the map found no
    user for (and so expects to be absent from the output)."""
    found = collections.Counter()
    defaulted = collections.Counter()
    unused = collections.Counter()
    for node in graph['nodes']:
        if node.get('inline') or node['kind'] == 'module':
            # Built from a parameter set of its own, which no output records,
            # or a module, which is no parameter.
            continue
        element = node.get('element') or node['class']
        if node['path']:
            parts = [part.strip() for part in node['path'].split(' / ')]
            ancestors = tuple(part.split('[', 1)[0] for part in parts[:-1])
            element = parts[-1].split('[', 1)[0]
        else:
            # A class default is added at the root of the parameter tree.
            ancestors = ()
        key = (ancestors, element, node['label'])
        found[key] += 1
        if node['origin'] == 'default':
            defaulted[key] += 1
        if not node['reached']:
            unused[key] += 1
    return found, defaulted, unused


def compare(graph, recorded, recorded_defaulted):
    mapped, mapped_defaulted, unused = mapped_objects(graph)
    # A run records only what it reads, so an object the map found no user for
    # should be absent. One which is recorded none the less has a user the map
    # missed.
    used = mapped - unused
    unused_absent = unused - recorded
    unused_recorded = unused - unused_absent
    missing = used - (recorded - unused_recorded)
    extra = recorded - mapped
    origin = sorted(key for key in mapped.keys() & recorded.keys()
                    if (mapped_defaulted[key] > 0) != (recorded_defaulted[key] > 0))
    return {
        'mapped':   sum(mapped.values()),
        'recorded': sum(recorded.values()),
        'matched':  sum((mapped & recorded).values()),
        'unused':   sorted(unused_absent.elements()),
        'unusedRecorded': sorted(unused_recorded.elements()),
        'missing':  sorted(missing.elements()),
        'extra':    sorted(extra.elements()),
        'origin':   origin,
    }


def _show(key):
    ancestors, element, label = key
    return ' / '.join(ancestors + (f'{element}[{label}]',))


def main(argv):
    parser = argparse.ArgumentParser(
        prog='parametersGraphCheck.py',
        description='Check the map of a Galacticus model against what a run of it recorded.')
    parser.add_argument('parameterFile')
    parser.add_argument('outputFile')
    parser.add_argument('--changes', action='append', default=[], metavar='FILE')
    parser.add_argument('--catalog', metavar='FILE')
    parser.add_argument('--json', metavar='FILE', help='write the comparison as JSON')
    arguments = parser.parse_args(argv[1:])

    tree = resolve.resolve_file(arguments.parameterFile, change_files=arguments.changes)
    catalog = _load_catalog(arguments.catalog)
    source_root = os.path.join(_REPOSITORY, 'source')
    graph = build_graph(tree.getroot(), catalog, source_root=source_root,
                        name=os.path.basename(arguments.parameterFile))
    recorded, recorded_defaulted = recorded_objects(arguments.outputFile, catalog, _scan_components(source_root))
    result = compare(graph, recorded, recorded_defaulted)

    print(f"objects in the map : {result['mapped']} (and {sum(1 for node in graph['nodes'] if node.get('inline'))} "
          'inline defaults, which no output records)')
    print(f"objects recorded   : {result['recorded']}")
    print(f"matched            : {result['matched']}")
    print(f"no user found, and not recorded, as expected ({len(result['unused'])}):")
    for key in result['unused']:
        print(f'    {_show(key)}')
    print(f"no user found, yet recorded: a user the map missed ({len(result['unusedRecorded'])}):")
    for key in result['unusedRecorded']:
        print(f'    {_show(key)}')
    print(f"in the map only ({len(result['missing'])}):")
    for key in result['missing']:
        print(f'    {_show(key)}')
    print(f"recorded only ({len(result['extra'])}):")
    for key in result['extra']:
        print(f'    {_show(key)}')
    print(f"default in one, set in the other ({len(result['origin'])}):")
    for key in result['origin']:
        print(f'    {_show(key)}')
    if arguments.json:
        with open(arguments.json, 'w') as handle:
            json.dump({name: [_show(key) for key in value] if isinstance(value, list) else value
                       for name, value in result.items()}, handle, indent=1)
            handle.write('\n')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
