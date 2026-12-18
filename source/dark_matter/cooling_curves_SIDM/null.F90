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

!+    Contributions to this file made by: Andrew Benson, Claude.

  !!{RST
  Implements a null cooling curve for self-interacting dark matter.
  !!}

  !![
  <coolingCurveSIDM name="coolingCurveSIDMNull" docformat="rst">
   <description>
   A null cooling curve for self-interacting dark matter: self-interactions are purely elastic, so :math:`\Lambda(v)=0` and
   gravothermal core collapse is not accelerated by dissipation.
   </description>
  </coolingCurveSIDM>
  !!]
  type, extends(coolingCurveSIDMClass) :: coolingCurveSIDMNull
     !!{RST
     A null cooling curve for self-interacting dark matter.
     !!}
     private
   contains
     procedure :: crossSectionDissipative => nullCrossSectionDissipative
     procedure :: velocityLoss            => nullVelocityLoss
     procedure :: functionShape           => nullFunctionShape
  end type coolingCurveSIDMNull

  interface coolingCurveSIDMNull
     !!{RST
     Constructors for the :galacticus-class:`coolingCurveSIDMNull` cooling curve class.
     !!}
     module procedure nullConstructorParameters
  end interface coolingCurveSIDMNull

contains

  function nullConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`coolingCurveSIDMNull` cooling curve class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type(coolingCurveSIDMNull)                :: self
    type(inputParameters     ), intent(inout) :: parameters

    self=coolingCurveSIDMNull()
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function nullConstructorParameters

  double precision function nullCrossSectionDissipative(self)
    !!{RST
    Return the effective dissipative cross section per unit mass, which is zero for purely elastic self-interactions.
    !!}
    implicit none
    class(coolingCurveSIDMNull), intent(inout) :: self
    !$GLC attributes unused :: self

    nullCrossSectionDissipative=0.0d0
    return
  end function nullCrossSectionDissipative

  double precision function nullVelocityLoss(self)
    !!{RST
    Return the cutoff velocity of the cooling curve. This is irrelevant for purely elastic self-interactions, and zero is returned.
    !!}
    implicit none
    class(coolingCurveSIDMNull), intent(inout) :: self
    !$GLC attributes unused :: self

    nullVelocityLoss=0.0d0
    return
  end function nullVelocityLoss

  double precision function nullFunctionShape(self,x)
    !!{RST
    Return the shape function of the cooling curve, which is zero for purely elastic self-interactions.
    !!}
    implicit none
    class           (coolingCurveSIDMNull), intent(inout) :: self
    double precision                      , intent(in   ) :: x
    !$GLC attributes unused :: self, x

    nullFunctionShape=0.0d0
    return
  end function nullFunctionShape
