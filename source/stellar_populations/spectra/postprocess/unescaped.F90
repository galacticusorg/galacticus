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
  An implementation of a spectrum postprocessor that keeps only unescaped populations.
  !!}

  !![
  <stellarPopulationSpectraPostprocessor name="stellarPopulationSpectraPostprocessorUnescaped" docformat="rst">
   <description>
   A stellar population spectra postprocessor that retains only the emission from stellar populations that have not yet escaped their birth environment (i.e., those younger than a specified timescale), suppressing the contribution of stars older than the escape timescale.
   </description>
  </stellarPopulationSpectraPostprocessor>
  !!]
  type, extends(stellarPopulationSpectraPostprocessorClass) :: stellarPopulationSpectraPostprocessorUnescaped
     !!{RST
     An unescaped spectrum postprocessor.
     !!}
     private
     double precision :: timescale
   contains
     procedure :: multiplier          => unescapedMultiplier
     procedure :: ageWindowIsSharp    => unescapedAgeWindowIsSharp
     procedure :: isRedshiftDependent => unescapedIsRedshiftDependent
  end type stellarPopulationSpectraPostprocessorUnescaped

  interface stellarPopulationSpectraPostprocessorUnescaped
     !!{RST
     Constructors for the unescaped spectrum postprocessor class.
     !!}
     module procedure unescapedConstructorParameters
     module procedure unescapedConstructorInternal
  end interface stellarPopulationSpectraPostprocessorUnescaped

contains

  function unescapedConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the unescaped spectrum postprocessor class which accepts a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (stellarPopulationSpectraPostprocessorUnescaped)                :: self
    type            (inputParameters                               ), intent(inout) :: parameters
    double precision                                                                :: timescale

    !![
    <inputParameter docformat="rst">
      <name>timescale</name>
      <defaultValue>1.0d-2</defaultValue>
      <description>
      The timescale for "escape" of stellar populations in the "unescaped" spectra postprocessing method.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    self=stellarPopulationSpectraPostprocessorUnescaped(timescale)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function unescapedConstructorParameters

  function unescapedConstructorInternal(timescale) result(self)
    !!{RST
    Internal constructor for the unescaped spectrum postprocessor class.
    !!}
    implicit none
    type            (stellarPopulationSpectraPostprocessorUnescaped)                :: self
    double precision                                                , intent(in   ) :: timescale
    !![
    <constructorAssign variables="timescale"/>
    !!]

    return
  end function unescapedConstructorInternal

  double precision function unescapedMultiplier(self,wavelength,age,metallicity,redshift,alphaToIron)
    !!{RST
    Perform an unescaped postprocessing on a spectrum.
    !!}
    implicit none
    class           (stellarPopulationSpectraPostprocessorUnescaped), intent(inout)           :: self
    double precision                                                , intent(in   )           :: age        , metallicity, redshift, &
         &                                                                                       wavelength
    double precision                                                , intent(in   ), optional :: alphaToIron
    !$GLC attributes unused :: redshift, wavelength, metallicity, alphaToIron

    unescapedMultiplier=exp(-age/self%timescale)
    return
  end function unescapedMultiplier

  logical function unescapedIsRedshiftDependent(self) result(isRedshiftDependent)
    !!{RST
    Return false indicating that the postprocessor is redshift independent.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorUnescaped), intent(inout) :: self
    !$GLC attributes unused :: self

    isRedshiftDependent=.false.
    return
  end function unescapedIsRedshiftDependent

  logical function unescapedAgeWindowIsSharp(self) result(ageWindowIsSharp)
    !!{RST
    Return false: the multiplier decays exponentially with age and is never exactly zero, so this chain can not be
    used to define an age bin for decomposition.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorUnescaped), intent(inout) :: self
    !$GLC attributes unused :: self

    ageWindowIsSharp=.false.
    return
  end function unescapedAgeWindowIsSharp
