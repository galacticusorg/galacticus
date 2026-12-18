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
  Implements a class that switches on a radiation field at a specified time.
  !!}

  use :: Cosmology_Functions, only : cosmologyFunctionsClass

  !![
  <radiationField name="radiationFieldSwitchOn" docformat="rst">
   <description>
   A radiation field class that wraps another radiation field and switches it on at a specified cosmic epoch, returning zero flux before the switch-on redshift. The redshift at which the field activates is controlled by the ``[redshiftSwitchOn]`` parameter.
   </description>
  </radiationField>
  !!]
  type, extends(radiationFieldIntergalacticBackground) :: radiationFieldSwitchOn
     !!{RST
     A radiation field class that switches on another radiation field at a specified time.
     !!}
     private
     class           (cosmologyFunctionsClass), pointer :: cosmologyFunctions_ => null()
     class           (radiationFieldClass    ), pointer :: radiationField_     => null()
     double precision                                   :: redshiftSwitchOn             , timeSwitchOn, &
          &                                                time_
   contains
     final     ::                              switchOnDestructor
     procedure :: flux                      => switchOnFlux
     procedure :: integrateOverCrossSection => switchOnIntegrateOverCrossSection
     procedure :: time                      => switchOnTime
     procedure :: timeSet                   => switchOnTimeSet
     procedure :: timeDependentOnly         => switchOnTimeDependentOnly
  end type radiationFieldSwitchOn

  interface radiationFieldSwitchOn
     !!{RST
     Constructors for the :galacticus-class:`radiationFieldSwitchOn` radiation field class.
     !!}
     module procedure switchOnConstructorParameters
     module procedure switchOnConstructorInternal
  end interface radiationFieldSwitchOn

contains

  function switchOnConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`radiationFieldSwitchOn` radiation field class which takes a parameter list as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type            (radiationFieldSwitchOn )                :: self
    type            (inputParameters        ), intent(inout) :: parameters
    class           (cosmologyFunctionsClass), pointer       :: cosmologyFunctions_
    class           (radiationFieldClass    ), pointer       :: radiationField_
    double precision                                         :: redshiftSwitchOn

    !![
    <inputParameter docformat="rst">
      <name>redshiftSwitchOn</name>
      <description>
      The redshift at which the wrapped radiation field is switched on; at cosmic times corresponding to higher redshifts (earlier times) the field returns zero flux, and at later times it returns the flux of the underlying :galacticus-class:`radiationFieldClass` object.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="cosmologyFunctions" name="cosmologyFunctions_" source="parameters"/>
    <objectBuilder class="radiationField"     name="radiationField_"     source="parameters"/>
    !!]
    self=radiationFieldSwitchOn(cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshiftSwitchOn)),radiationField_,cosmologyFunctions_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"/>
    <objectDestructor name="radiationField_"    />
    !!]
    return
  end function switchOnConstructorParameters

  function switchOnConstructorInternal(timeSwitchOn,radiationField_,cosmologyFunctions_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`radiationFieldSwitchOn` radiation field class.
    !!}
    implicit none
    type            (radiationFieldSwitchOn )                        :: self
    double precision                         , intent(in   )         :: timeSwitchOn
    class           (cosmologyFunctionsClass), intent(in   ), target :: cosmologyFunctions_
    class           (radiationFieldClass    ), intent(in   ), target :: radiationField_
    !![
    <constructorAssign variables="timeSwitchOn, *radiationField_, *cosmologyFunctions_"/>
    !!]

    self%redshiftSwitchOn=self%cosmologyFunctions_%redshiftFromExpansionFactor(self%cosmologyFunctions_%expansionFactor(timeSwitchOn))
    self%time_           =-huge(0.0d0) ! Initialize to a time before any physical time, so that the field is off until its time is set.
    return
  end function switchOnConstructorInternal

  subroutine switchOnDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`radiationFieldSwitchOn` radiation field class.
    !!}
    implicit none
    type(radiationFieldSwitchOn), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyFunctions_"/>
    <objectDestructor name="self%radiationField_"    />
    !!]
    return
  end subroutine switchOnDestructor

  double precision function switchOnFlux(self,wavelength,node)
    !!{RST
    Return the flux in the radiation field.
    !!}
    implicit none
    class           (radiationFieldSwitchOn), intent(inout)  :: self
    double precision                        , intent(in   )  :: wavelength
    type            (treeNode              ), intent(inout)  :: node

    if (self%time_ < self%timeSwitchOn) then
       switchOnFlux=0.0d0
    else
       switchOnFlux=self%radiationField_%flux(wavelength,node)
    end if
    return
  end function switchOnFlux

  double precision function switchOnIntegrateOverCrossSection(self,wavelengthRange,crossSectionFunction,node)
    !!{RST
    Integrate the photon number of the radiation field over a given cross-section function. This is zero before the switch-on
    time, and is delegated to the wrapped radiation field thereafter. Delegating (rather than integrating the flux of this field)
    means that any tabulation of rate coefficients by the wrapped field (for a field which depends only on time) is made over
    its own smooth flux, so the switch-on remains an exact step rather than being smeared by interpolation across it.
    !!}
    implicit none
    class           (radiationFieldSwitchOn      ), intent(inout)               :: self
    double precision                              , intent(in   ), dimension(2) :: wavelengthRange
    procedure       (crossSectionFunctionTemplate), pointer                     :: crossSectionFunction
    type            (treeNode                    ), intent(inout)               :: node

    if (self%time_ < self%timeSwitchOn) then
       switchOnIntegrateOverCrossSection=0.0d0
    else
       switchOnIntegrateOverCrossSection=self%radiationField_%integrateOverCrossSection(wavelengthRange,crossSectionFunction,node)
    end if
    return
  end function switchOnIntegrateOverCrossSection

  double precision function switchOnTime(self)
    !!{RST
    Return the time of the radiation field.
    !!}
    implicit none
    class(radiationFieldSwitchOn), intent(inout) :: self

    switchOnTime=self%time_
    return
  end function switchOnTime

  subroutine switchOnTimeSet(self,time)
    !!{RST
    Set the time of the radiation field.
    !!}
    implicit none
    class           (radiationFieldSwitchOn), intent(inout) :: self
    double precision                        , intent(in   ) :: time

    self%time_=time
    call self%radiationField_%timeSet(time)
    return
  end subroutine switchOnTimeSet

  logical function switchOnTimeDependentOnly(self)
    !!{RST
    Return whether the radiation field in this class depends only on time.
    !!}
    implicit none
    class(radiationFieldSwitchOn), intent(inout) :: self

    switchOnTimeDependentOnly=self%radiationField_%timeDependentOnly()
    return
  end function switchOnTimeDependentOnly
