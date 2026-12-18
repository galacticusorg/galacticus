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
  Implementation of a simple infall torque calculation in which a fixed fraction of angular momentum is lost during infall.
  !!}

  !![
  <coolingInfallTorque name="coolingInfallTorqueFixed" docformat="rst">
   <description>
   A cooling infall torque class in which a fixed fraction of specific angular momentum is lost from gas as it cools and falls onto the galaxy. The fraction of angular momentum lost during infall is specified by the ``[fractionLossAngularMomentum]`` parameter.
   </description>
  </coolingInfallTorque>
  !!]
  type, extends(coolingInfallTorqueClass) :: coolingInfallTorqueFixed
     !!{RST
     Implementation of a simple infall torque calculation in which a fixed fraction of angular momentum is lost during infall.
     !!}
     private
     double precision :: fractionLossAngularMomentum
   contains
     procedure :: fractionAngularMomentumLoss => fixedFractionAngularMomentumLoss
  end type coolingInfallTorqueFixed

  interface coolingInfallTorqueFixed
     !!{RST
     Constructors for the cooling radius infall radii class.
     !!}
     module procedure fixedConstructorParameters
     module procedure fixedConstructorInternal
  end interface coolingInfallTorqueFixed

contains

  function fixedConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`coolingInfallTorqueFixed` class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type            (coolingInfallTorqueFixed)                :: self
    type            (inputParameters         ), intent(inout) :: parameters
    double precision                                          :: fractionLossAngularMomentum
    
    !![
    <inputParameter docformat="rst">
      <name>fractionLossAngularMomentum</name>
      <defaultValue>0.3d0</defaultValue>
      <description>
      Specifies the fraction of angular momentum that is lost from cooling/infalling gas.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    self=coolingInfallTorqueFixed(fractionLossAngularMomentum)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function fixedConstructorParameters

  function fixedConstructorInternal(fractionLossAngularMomentum) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`coolingInfallTorqueFixed` class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (coolingInfallTorqueFixed)                :: self
    double precision                          , intent(in   ) :: fractionLossAngularMomentum
    !![
    <constructorAssign variables="fractionLossAngularMomentum"/>
    !!]

    ! Validate parameters. A fraction of one or more would give a non-positive angular momentum inflow (and the standard CGM
    ! component divides by one minus this fraction).
    if (fractionLossAngularMomentum < 0.0d0 .or. fractionLossAngularMomentum >= 1.0d0) &
         & call Error_Report('[fractionLossAngularMomentum] must be in the range [0,1)'//{introspection:location})
    return
  end function fixedConstructorInternal

  double precision function fixedFractionAngularMomentumLoss(self,node) result(fractionAngularMomentumLoss)
    !!{RST
    Return the fraction of angular momentum lost during infall.
    !!}
    implicit none
    class(coolingInfallTorqueFixed), intent(inout) :: self
    type (treeNode                ), intent(inout) :: node

    fractionAngularMomentumLoss=self%fractionLossAngularMomentum
    return
  end function fixedFractionAngularMomentumLoss
