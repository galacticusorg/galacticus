"""Tests for the capability check of `Galacticus.Parameters.validate`: an object
which requires an optional argument that the implementation building it
withholds must be reported, however that object is selected.

Andrew Benson (2026).
"""

import xml.etree.ElementTree as ET

from Galacticus.Parameters.validate import validate_parameters


def _implementation(base, label, objects=(), requires=(), forwards=()):
    return {
        'functionClass': base, 'label': label, 'parent': base + 'Class',
        'parameters': [], 'objects': list(objects), 'directNames': [],
        'requires': [{'method': m, 'argument': a} for m, a in requires],
        'forwards': list(forwards),
    }


def _object(class_, parameter_name, withholds=()):
    return {'class': class_, 'name': parameter_name + '_',
            'parameterName': parameter_name, 'source': 'parameters',
            'sourceElement': None, 'repeatable': False,
            'withholds': [{'method': m, 'argument': a} for m, a in withholds]}


CATALOG = {
    'functionClasses': {
        # The default is the implementation with a requirement, so that a
        # consumer given no mass function at all must also be caught.
        'haloMassFunction': {'default': 'pressSchechter',
                             'implementations': ['multiplier', 'pressSchechter', 'tinker2008']},
        'task':             {'default': 'nodal',
                             'implementations': ['integrator', 'nodal']},
    },
    'implementations': {
        'haloMassFunctionPressSchechter': _implementation(
            'haloMassFunction', 'pressSchechter', requires=[('differential', 'node')]),
        'haloMassFunctionTinker2008': _implementation('haloMassFunction', 'tinker2008'),
        'haloMassFunctionMultiplier': _implementation(
            'haloMassFunction', 'multiplier',
            objects=[_object('haloMassFunction', 'haloMassFunction')],
            forwards=['haloMassFunction_']),
        # Never supplies a node...
        'taskIntegrator': _implementation(
            'task', 'integrator',
            objects=[_object('haloMassFunction', 'haloMassFunction', withholds=[('differential', 'node')])]),
        # ...while this one does.
        'taskNodal': _implementation(
            'task', 'nodal', objects=[_object('haloMassFunction', 'haloMassFunction')]),
    },
    'enumerations': {},
}


def _capability_findings(xml_text):
    findings = validate_parameters(ET.fromstring(xml_text), CATALOG)
    return [f for f in findings if f.kind == 'capability']


def test_compatible_implementation_not_flagged():
    assert _capability_findings("""
        <parameters>
          <task value="integrator"><haloMassFunction value="tinker2008"/></task>
        </parameters>""") == []


def test_explicit_requirement_flagged():
    findings = _capability_findings("""
        <parameters>
          <task value="integrator"><haloMassFunction value="pressSchechter"/></task>
        </parameters>""")
    assert len(findings) == 1
    assert findings[0].level == 'error'
    assert findings[0].path == 'parameters/task/haloMassFunction'
    assert "'node'" in findings[0].message and "'differential'" in findings[0].message


def test_consumer_which_supplies_the_argument_not_flagged():
    assert _capability_findings("""
        <parameters>
          <task value="nodal"><haloMassFunction value="pressSchechter"/></task>
        </parameters>""") == []


def test_requirement_through_a_forwarding_implementation_flagged():
    assert len(_capability_findings("""
        <parameters>
          <task value="integrator">
            <haloMassFunction value="multiplier"><haloMassFunction value="pressSchechter"/></haloMassFunction>
          </task>
        </parameters>""")) == 1
    assert _capability_findings("""
        <parameters>
          <task value="integrator">
            <haloMassFunction value="multiplier"><haloMassFunction value="tinker2008"/></haloMassFunction>
          </task>
        </parameters>""") == []


def test_requirement_of_a_hoisted_object_flagged():
    # The mass function is not inside the task, so objectBuilder finds it in the enclosing element.
    assert len(_capability_findings("""
        <parameters>
          <haloMassFunction value="pressSchechter"/>
          <task value="integrator"/>
        </parameters>""")) == 1


def test_requirement_of_a_default_object_flagged():
    assert len(_capability_findings("""
        <parameters>
          <task value="integrator"/>
        </parameters>""")) == 1


def test_requirement_of_a_default_consumer_checked():
    # The task is itself defaulted at the root (to `nodal`, which supplies a node), and a default
    # multiplier is not selectable here, so nothing is reported - but the walk must not fail.
    assert _capability_findings('<parameters><haloMassFunction value="tinker2008"/></parameters>') == []


def test_requirement_through_an_id_reference_flagged():
    assert len(_capability_findings("""
        <parameters>
          <shared><haloMassFunction id="massFunction" value="pressSchechter"/></shared>
          <task value="integrator"><haloMassFunction idRef="massFunction"/></task>
        </parameters>""")) == 1


def test_self_referencing_forward_terminates():
    # A multiplier with no inner mass function finds itself when objectBuilder walks up - a recursive
    # build which Galacticus rejects at run time. The validator must simply not loop.
    assert _capability_findings("""
        <parameters>
          <task value="integrator"><haloMassFunction value="multiplier"/></task>
        </parameters>""") == []


def _variant(function_classes=None, implementations=None):
    """`CATALOG` with further function classes and implementations."""
    return {
        'functionClasses': dict(CATALOG['functionClasses'], **(function_classes or {})),
        'implementations': dict(CATALOG['implementations'], **(implementations or {})),
        'enumerations':    {},
    }


# A task whose mass function has an inline default of its own, which is built where the task's own
# element holds no mass function: objectBuilder does not look for it in enclosing elements.
_INLINE = _variant(
    function_classes={'task': {'default': 'nodal', 'implementations': ['inline', 'integrator', 'nodal']}},
    implementations={'taskInline': _implementation('task', 'inline', objects=[dict(
        _object('haloMassFunction', 'haloMassFunction', withholds=[('differential', 'node')]),
        default={'haloMassFunction': {'value': 'pressSchechter'}})])})


def _findings(xml_text, catalog):
    findings = validate_parameters(ET.fromstring(xml_text), catalog)
    return [f for f in findings if f.kind == 'capability']


def test_requirement_of_an_inline_default_flagged():
    assert len(_findings('<parameters><task value="inline"/></parameters>', _INLINE)) == 1


def test_object_with_inline_default_not_looked_for_in_enclosing_elements():
    # The mass function at the root is not the task's: the task builds its inline default instead.
    assert len(_findings("""
        <parameters>
          <haloMassFunction value="tinker2008"/>
          <task value="inline"/>
        </parameters>""", _INLINE)) == 1
    assert _findings("""
        <parameters>
          <task value="inline"><haloMassFunction value="tinker2008"/></task>
        </parameters>""", _INLINE) == []


def test_object_not_named_for_its_class_has_no_class_default():
    # Absent, such an object is an error at run time, not a class default, so there is nothing to check.
    catalog = _variant(
        function_classes={'task': {'default': 'nodal', 'implementations': ['integrator', 'named', 'nodal']}},
        implementations={'taskNamed': _implementation('task', 'named', objects=[
            _object('haloMassFunction', 'massFunction', withholds=[('differential', 'node')])])})
    assert _findings('<parameters><task value="named"/></parameters>', catalog) == []
    assert len(_findings("""
        <parameters>
          <task value="named"><massFunction value="pressSchechter"/></task>
        </parameters>""", catalog)) == 1


def test_objects_of_a_default_object_built_by_a_hand_written_call_checked():
    # The task builds an outputter by a hand-written call, declared only in its `<allowedParameters>`.
    # That outputter is a class default, which builds a mass function it never supplies a node.
    declared = {'class': 'outputter', 'parameterName': 'outputter', 'source': 'parameters',
                'sourceElement': None, 'repeatable': False}
    catalog = _variant(
        function_classes={
            'outputter': {'default': 'basic', 'implementations': ['basic']},
            'task':      {'default': 'nodal', 'implementations': ['declaring', 'integrator', 'nodal']}},
        implementations={
            'outputterBasic': _implementation('outputter', 'basic', objects=[
                _object('haloMassFunction', 'haloMassFunction', withholds=[('differential', 'node')])]),
            'taskDeclaring': dict(_implementation('task', 'declaring'), declaredObjects=[declared])})
    assert len(_findings('<parameters><task value="declaring"/></parameters>', catalog)) == 1
    # The default outputter is built from the parameters at the root, so finds a mass function there.
    assert _findings("""
        <parameters>
          <haloMassFunction value="tinker2008"/>
          <task value="declaring"/>
        </parameters>""", catalog) == []
