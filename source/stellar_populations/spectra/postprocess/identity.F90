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
  An implementation of a spectrum postprocessor that does nothing.
  !!}

  !![
  <stellarPopulationSpectraPostprocessor name="stellarPopulationSpectraPostprocessorIdentity" docformat="rst">
   <description>
   A stellar population postprocessing class which leaves the spectrum unchanged.
   </description>
  </stellarPopulationSpectraPostprocessor>
  !!]
  type, extends(stellarPopulationSpectraPostprocessorClass) :: stellarPopulationSpectraPostprocessorIdentity
     !!{RST
     An identity spectrum postprocessor.
     !!}
     private
   contains
     procedure :: multiplier          => identityMultiplier
     procedure :: isRedshiftDependent => identityIsRedshiftDependent
     procedure :: isAgeDependent      => identityIsAgeDependent
  end type stellarPopulationSpectraPostprocessorIdentity

  interface stellarPopulationSpectraPostprocessorIdentity
     !!{RST
     Constructors for the :galacticus-class:`stellarPopulationSpectraPostprocessorIdentity` stellar population spectra postprocessor class.
     !!}
     module procedure identityConstructorParameters
  end interface stellarPopulationSpectraPostprocessorIdentity

contains

  function identityConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`stellarPopulationSpectraPostprocessorIdentity` stellar population spectra postprocessor class which takes a parameter list as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type(stellarPopulationSpectraPostprocessorIdentity)                :: self
    type(inputParameters                              ), intent(inout) :: parameters

    self=stellarPopulationSpectraPostprocessorIdentity()
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function identityConstructorParameters

  double precision function identityMultiplier(self,wavelength,age,metallicity,redshift,alphaToIron)
    !!{RST
    Perform an identity postprocessing on a spectrum.
    !!}
    implicit none
    class           (stellarPopulationSpectraPostprocessorIdentity), intent(inout)           :: self
    double precision                                               , intent(in   )           :: age        , metallicity, &
         &                                                                                      redshift   , wavelength
    double precision                                               , intent(in   ), optional :: alphaToIron
    !$GLC attributes unused :: self, age, redshift, wavelength, metallicity, alphaToIron

    identityMultiplier=1.0d0
    return
  end function identityMultiplier

  logical function identityIsRedshiftDependent(self) result(isRedshiftDependent)
    !!{RST
    Return false indicating that the postprocessor is redshift independent.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorIdentity), intent(inout) :: self
    !$GLC attributes unused :: self

    isRedshiftDependent=.false.
    return
  end function identityIsRedshiftDependent

  logical function identityIsAgeDependent(self) result(isAgeDependent)
    !!{RST
    Return false indicating that the postprocessor is independent of the age of the stellar population.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorIdentity), intent(inout) :: self
    !$GLC attributes unused :: self

    isAgeDependent=.false.
    return
  end function identityIsAgeDependent
