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
  Implements a class for blackbody radiation fields.
  !!}

  !![
  <radiationField name="radiationFieldBlackBody" docformat="rst">
   <description>
   A radiation field class that models thermal blackbody radiation, computing the specific intensity (energy per unit area, time,
   frequency and solid angle) at a given wavelength using the Planck function. The field is independent of time. The radiation
   field intensity is controlled by the ``[temperature]`` parameter specifying the blackbody temperature in Kelvin.
   </description>
  </radiationField>
  !!]
  type, extends(radiationFieldClass) :: radiationFieldBlackBody
     !!{RST
     A radiation field class for blackbody fields.
     !!}
     private
     double precision :: temperature_
   contains
     !![
     <methods docformat="rst">
       <method description="Return the temperature of the black-body radiation field." method="temperature" />
     </methods>
     !!]
     procedure :: flux              => blackBodyFlux
     procedure :: temperature       => blackBodyTemperature
     procedure :: time              => blackBodyTime
     procedure :: timeSet           => blackBodyTimeSet
     procedure :: timeDependentOnly => blackBodyTimeDependentOnly
  end type radiationFieldBlackBody

  interface radiationFieldBlackBody
     !!{RST
     Constructors for the :galacticus-class:`radiationFieldBlackBody` radiation field class.
     !!}
     module procedure blackBodyConstructorParameters
     module procedure blackBodyConstructorInternal
  end interface radiationFieldBlackBody

contains

  function blackBodyConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`radiationFieldBlackBody` radiation field class which takes a parameter list as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (radiationFieldBlackBody)                :: self
    type            (inputParameters        ), intent(inout) :: parameters
    double precision                                         :: temperature_

    !![
    <inputParameter docformat="rst">
      <name>temperature</name>
      <variable>temperature_</variable>
      <description>
      The temperature (in Kelvin) of the blackbody radiation field, which sets the peak wavelength and total emitted flux via the Planck function.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    self=radiationFieldBlackBody(temperature_)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function blackBodyConstructorParameters

  function blackBodyConstructorInternal(temperature_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`radiationFieldBlackBody` radiation field class.
    !!}
    implicit none
    type            (radiationFieldBlackBody)                :: self
    double precision                         , intent(in   ) :: temperature_
    !![
    <constructorAssign variables="temperature_"/>
    !!]

    return
  end function blackBodyConstructorInternal

  double precision function blackBodyFlux(self,wavelength,node)
    !!{RST
    Return the flux of a blackBody radiation field.
    !!}
    use :: Numerical_Constants_Prefixes, only : centi
    use :: Numerical_Constants_Units   , only : ergs
    use :: Thermodynamics_Radiation    , only : Blackbody_Emission, radianceTypeFrequency
    implicit none
    class           (radiationFieldBlackBody), intent(inout) :: self
    double precision                         , intent(in   ) :: wavelength
    type            (treeNode               ), intent(inout) :: node
    !$GLC attributes unused :: node

    blackBodyFlux=+centi**2                                                               &
         &        /ergs                                                                   &
         &        *Blackbody_Emission(wavelength,self%temperature_,radianceTypeFrequency)
    return
  end function blackBodyFlux

  double precision function blackBodyTemperature(self)
    !!{RST
    Return the temperature of a black body radiation field.
    !!}
    implicit none
    class(radiationFieldBlackBody), intent(inout) :: self

    blackBodyTemperature=self%temperature_
    return
  end function blackBodyTemperature

  double precision function blackBodyTime(self)
    !!{RST
    Return the time for which this radiation field is set.
    !!}
    use Error, only : Error_Report
    implicit none
    class(radiationFieldBlackBody), intent(inout) :: self
    !$GLC attributes unused :: self

    blackBodyTime=0.0d0
    call Error_Report('time is not applicable to this radiation field'//{introspection:location})
    return
  end function blackBodyTime

  subroutine blackBodyTimeSet(self,time)
    !!{RST
    Set the time of the radiation field. Time is not applicable to a black body radiation field, so an error is reported.
    !!}
    use Error, only : Error_Report
    implicit none
    class           (radiationFieldBlackBody), intent(inout) :: self
    double precision                         , intent(in   ) :: time
    !$GLC attributes unused :: self, time

    call Error_Report('time is not applicable to this radiation field'//{introspection:location})
    return
  end subroutine blackBodyTimeSet

  logical function blackBodyTimeDependentOnly(self)
    !!{RST
    Return false as this radiation field depends on non-time variables.
    !!}
    implicit none
    class(radiationFieldBlackBody), intent(inout) :: self
    !$GLC attributes unused :: self

    blackBodyTimeDependentOnly=.false.
    return
  end function blackBodyTimeDependentOnly
