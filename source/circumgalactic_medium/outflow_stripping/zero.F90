!! Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
!!           2019, 2020, 2021, 2022, 2023, 2024, 2025, 2026
!!    Andrew Benson <abenson@carnegiescience.edu>
!!
!! This file is part of Galacticus.
!!
!!    Galacticus is free software: you can redistribute it and/or modify
!!    it under the terms of the GNU General Public License as published by
!!    the Free Software Foundation, either version 3 of the License, or
!!    (at your option) any later version.
!!
!!    Galacticus is distributed in the hope that it will be useful,
!!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!!    GNU General Public License for more details.
!!
!!    You should have received a copy of the GNU General Public License
!!    along with Galacticus.  If not, see <http://www.gnu.org/licenses/>.

!!{RST
An implementation of the hot halo outflow stripping class which gives zero stripping.
!!}

  !![
  <circumgalacticMediumOutflowStripping name="circumgalacticMediumOutflowStrippingZero" docformat="rst">
   <description>
   An implementation of the hot halo outflow stripping class which gives zero stripping.
   </description>
  </circumgalacticMediumOutflowStripping>
  !!]
  type, extends(circumgalacticMediumOutflowStrippingClass) :: circumgalacticMediumOutflowStrippingZero
     !!{RST
     An implementation of the hot halo outflow stripping class which gives zero stripping.
     !!}
     private
   contains
     procedure :: neverStripped    => zeroNeverStripped
     procedure :: fractionStripped => zeroFractionStripped
  end type circumgalacticMediumOutflowStrippingZero

  interface circumgalacticMediumOutflowStrippingZero
     !!{RST
     Constructors for the :galacticus-class:`circumgalacticMediumOutflowStrippingZero` hot halo outflow stripping class.
     !!}
     module procedure zeroConstructorParameters
  end interface circumgalacticMediumOutflowStrippingZero

contains

  function zeroConstructorParameters(parameters) result(self)
    !!{RST
    Default constructor for the ``zero`` hot halo outflow stripping class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type(circumgalacticMediumOutflowStrippingZero)                :: self
    type(inputParameters                         ), intent(inout) :: parameters

    self=circumgalacticMediumOutflowStrippingZero()
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function zeroConstructorParameters

  logical function zeroNeverStripped(self,node) result(neverStripped)
    !!{RST
    Return true indicating that outflowing mass is never stripped in the hot halo.
    !!}
    implicit none
    class(circumgalacticMediumOutflowStrippingZero), intent(inout) :: self
    type (treeNode                                ), intent(inout) :: node
    !$GLC attributes unused :: self, node

    neverStripped=.true.
    return
  end function zeroNeverStripped

  double precision function zeroFractionStripped(self,node) result(fractionStripped)
    !!{RST
    Return the fraction of outflowing mass stripped in the hot halo.
    !!}
    implicit none
    class(circumgalacticMediumOutflowStrippingZero), intent(inout) :: self
    type (treeNode                                ), intent(inout) :: node
    !$GLC attributes unused :: self, node

    fractionStripped=0.0d0
    return
  end function zeroFractionStripped
