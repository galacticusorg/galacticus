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
  An implementation of a spectrum postprocessor that suppresses the Lyman continuum.
  !!}

  !![
  <stellarPopulationSpectraPostprocessor name="stellarPopulationSpectraPostprocessorLycSuppress" docformat="rst">
   <description>
   A stellar population spectrum postprocessor class that suppresses all emission in the Lyman continuum.
   </description>
  </stellarPopulationSpectraPostprocessor>
  !!]
  type, extends(stellarPopulationSpectraPostprocessorClass) :: stellarPopulationSpectraPostprocessorLycSuppress
     !!{RST
     A stellar population spectrum postprocessor which completely suppresses the Lyman continuum.
     !!}
     private
   contains
     procedure :: multiplier          => lycSuppressMultiplier
     procedure :: isRedshiftDependent => lycSuppressIsRedshiftDependent
     procedure :: isAgeDependent      => lycSuppressIsAgeDependent
  end type stellarPopulationSpectraPostprocessorLycSuppress

  interface stellarPopulationSpectraPostprocessorLycSuppress
     !!{RST
     Constructors for the :galacticus-class:`stellarPopulationSpectraPostprocessorLycSuppress` stellar population spectra postprocessor class.
     !!}
     module procedure lycSuppressConstructorParameters
  end interface stellarPopulationSpectraPostprocessorLycSuppress

contains

  function lycSuppressConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`stellarPopulationSpectraPostprocessorLycSuppress` stellar population spectra postprocessor class which takes a parameter list as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type(stellarPopulationSpectraPostprocessorLycSuppress)                :: self
    type(inputParameters                                 ), intent(inout) :: parameters

    self=stellarPopulationSpectraPostprocessorLycSuppress()
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function lycSuppressConstructorParameters

  double precision function lycSuppressMultiplier(self,wavelength,age,metallicity,redshift,alphaToIron)
    !!{RST
    Suppress the Lyman continuum in a spectrum.
    !!}
    use :: Numerical_Constants_Atomic, only : lymanSeriesLimitWavelengthHydrogen_atomic
    implicit none
    class           (stellarPopulationSpectraPostprocessorLycSuppress), intent(inout)           :: self
    double precision                                                  , intent(in   )           :: age        , metallicity, &
         &                                                                                         redshift   , wavelength
    double precision                                                  , intent(in   ), optional :: alphaToIron
    !$GLC attributes unused :: self, age, redshift, metallicity, alphaToIron

    if (wavelength < lymanSeriesLimitWavelengthHydrogen_atomic) then
       lycSuppressMultiplier=0.0d0
    else
       lycSuppressMultiplier=1.0d0
    end if
    return
  end function lycSuppressMultiplier

  logical function lycSuppressIsRedshiftDependent(self) result(isRedshiftDependent)
    !!{RST
    Return false indicating that the postprocessor is redshift independent.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorLycSuppress), intent(inout) :: self
    !$GLC attributes unused :: self

    isRedshiftDependent=.false.
    return
  end function lycSuppressIsRedshiftDependent

  logical function lycSuppressIsAgeDependent(self) result(isAgeDependent)
    !!{RST
    Return false indicating that the postprocessor is independent of the age of the stellar population.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorLycSuppress), intent(inout) :: self
    !$GLC attributes unused :: self

    isAgeDependent=.false.
    return
  end function lycSuppressIsAgeDependent
