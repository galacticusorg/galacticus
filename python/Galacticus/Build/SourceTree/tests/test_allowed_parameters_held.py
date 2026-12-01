"""Tests for the objects which an implementation declares in the
``<allowedParameters>`` of its directive (objects held as ``class(*)``
pointers, and so built by global functions rather than ``objectBuilder``).

Each declared object's name is allowed. Where the declaration names a
``variable`` and ``function``, the generated ``allowedParameters`` method
calls that function on the member to add what the held object allows; one
call serves several objects held in the same member. Where it names
neither (the implementation keeps no member holding the object), only the
name is allowed.
"""

from Galacticus.Build.SourceTree import parse_code
from Galacticus.Build.SourceTree.Process.FunctionClass import _build_allowed_parameters_method

_CODE = '''module fooModule
  type, extends(fooClass) :: fooBar
     class(*), pointer :: held_ => null()
  end type fooBar
  interface fooBar
     module procedure barConstructorParameters
  end interface fooBar
contains
  function barConstructorParameters(parameters) result(self)
    type(fooBar) :: self
    type(inputParameters), intent(inout) :: parameters
    return
  end function barConstructorParameters
end module fooModule
'''


def _method(objects):
    tree = parse_code(_CODE)
    classes = [{'name': 'fooBar', 'tree': tree['firstChild'], 'allowedParameters': {'object': objects}}]
    methods = {}
    _build_allowed_parameters_method({'name': 'foo'}, classes, methods)
    return methods['allowedParameters']


def _held(name):
    return {'variable': 'held_', 'name': name, 'source': 'parameters',
            'function': 'heldAllowed_', 'module': 'Functions_Global'}


def test_objects_held_in_one_member_share_one_call():
    method = _method([_held('alpha'), _held('beta')])
    for name in ('alpha', 'beta'):
        assert f"='{name}'" in method['code']
    assert method['code'].count('call heldAllowed_(self%held_,') == 1
    assert 'Functions_Global' in method['modules'].split()


def test_object_declared_without_a_function_only_has_its_name_allowed():
    method = _method([{'name': 'gamma', 'source': 'parameters'}])
    assert "='gamma'" in method['code']
    assert 'call ' not in method['code'].replace('call move_alloc', '')
    assert 'Functions_Global' not in method['modules'].split()
