"""Tests for `Galacticus.Build.Components.Implementations.Output`.

`Implementation_Output_Names` sets the dataset name of each output property.
By default that name is `<class><Property>`; the optional `name` attribute of
the property's `<output>` element replaces that stem, so that a dataset name
can be kept unchanged when a component class or property is renamed (issue
#52).  Labels of rank-1 properties are still appended to the stem.
"""

from Galacticus.Build.Components.Implementations.Output import (
    Implementation_Output_Names,
)
from Galacticus.Build.Components.Utils import output_name_stem


def _content(properties, *, class_name='CGM', impl_name='standard'):
    build  = {}
    member = {'name': impl_name, 'properties': {'property': properties}}
    Implementation_Output_Names(build, {'name': class_name}, member)
    type_name = 'nodeComponent' + class_name[:1].upper() + class_name[1:] \
                + impl_name[:1].upper() + impl_name[1:]
    bound     = build['types'][type_name]['boundFunctions']
    assert len(bound) == 1
    return bound[0]['descriptor']['content']


def _property(property_name, type_, rank, **output):
    output.setdefault('comment', 'A comment.')
    return {
        'name':       property_name,
        'data':       {'type': type_, 'rank': rank},
        'attributes': {},
        'output':     output,
    }


def test_default_name_is_class_and_property():
    content = _content([_property('mass', 'double', 0)])
    assert "%name     ='CGMMass'" in content


def test_explicit_name_replaces_the_default_for_a_scalar():
    content = _content([_property('mass', 'double', 0, name='hotHaloMass')])
    assert "%name     ='hotHaloMass'" in content
    assert 'CGMMass' not in content


def test_labels_are_appended_to_an_explicit_name():
    content = _content([
        _property('abundances', 'double', 1, name='hotHaloAbundances', labels='[Metals,Fe]'),
    ])
    assert "%name     ='hotHaloAbundancesMetals'" in content
    assert "%name     ='hotHaloAbundancesFe'"     in content
    assert 'CGMAbundances' not in content


def test_function_labels_are_appended_to_an_explicit_name():
    content = _content([
        _property('luminosities', 'double', 1, name='hotHaloLuminosities',
                  labels="':'//labelOf({i})", count='countOf()'),
    ])
    assert "%name     ='hotHaloLuminosities'//':'//labelOf(i)" in content


def test_explicit_name_is_passed_to_a_derived_type_output():
    content = _content([_property('chemicals', 'chemicalAbundances', 0, name='hotHaloChemicals')])
    assert "time,'hotHaloChemicals','A comment.'," in content


def test_explicit_name_affects_only_its_own_property():
    content = _content([
        _property('mass',         'double', 0, name='hotHaloMass'),
        _property('outerRadius',  'double', 0),
    ])
    assert "%name     ='hotHaloMass'"    in content
    assert "%name     ='CGMOuterRadius'" in content


def test_output_name_stem_without_an_output_block():
    assert output_name_stem('disk', {'name': 'massStellar'}) == 'diskMassStellar'
