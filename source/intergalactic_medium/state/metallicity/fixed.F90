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

!+    Contributions to this file made by: Niusha Ahvazi, Claude.
  
  !!{RST
  An intergalactic medium state decorator class which provides a fixed metallicity for the :term:`IGM`.
  !!}

  !![
  <intergalacticMediumState name="intergalacticMediumStateMetallicityFixed" docformat="rst">
   <description>
   An intergalactic medium state decorator class that overrides the metallicity of an underlying :term:`IGM` state object with a single constant value given by ``[metallicity]``, while passing all other state properties through unchanged. This enables simple models where the :term:`IGM` metallicity is assumed to be uniform and time-independent.
   </description>
  </intergalacticMediumState>
  !!]
  type, extends(intergalacticMediumStateClass) :: intergalacticMediumStateMetallicityFixed
     !!{RST
     An :term:`IGM` state class which provides a fixed metallicity for the :term:`IGM`, given by ``[metallicity]``.
     !!}
     private
     class           (intergalacticMediumStateClass), pointer :: intergalacticMediumState_ => null()
     double precision                                         :: metallicity_
   contains
     final     ::                                   metallicityFixedDestructor
     procedure :: electronFraction               => metallicityFixedElectronFraction
     procedure :: temperature                    => metallicityFixedTemperature
     procedure :: neutralHydrogenFraction        => metallicityFixedNeutralHydrogenFraction
     procedure :: neutralHeliumFraction          => metallicityFixedNeutralHeliumFraction
     procedure :: singlyIonizedHeliumFraction    => metallicityFixedSinglyIonizedHeliumFraction
     procedure :: metallicity                    => metallicityFixedMetallicity
     procedure :: massJeans                      => metallicityFixedMassJeans
     procedure :: electronScatteringOpticalDepth => metallicityFixedElectronScatteringOpticalDepth
     procedure :: electronScatteringTime         => metallicityFixedElectronScatteringTime
  end type intergalacticMediumStateMetallicityFixed

  interface intergalacticMediumStateMetallicityFixed
     !!{RST
     Constructors for the :galacticus-class:`intergalacticMediumStateMetallicityFixed` :term:`IGM` state class.
     !!}
     module procedure metallicityFixedIGMConstructorParameters
     module procedure metallicityFixedIGMConstructorInternal
  end interface intergalacticMediumStateMetallicityFixed

contains

  function metallicityFixedIGMConstructorParameters(parameters) result (self)
    !!{RST
    Constructor for the :galacticus-class:`intergalacticMediumStateMetallicityFixed` :term:`IGM` state class which takes a parameter set as input.
    !!}
    use :: Input_Parameters                , only : inputParameter  , inputParameters
    use :: Numerical_Constants_Astronomical, only : metallicitySolar
    implicit none
    type            (intergalacticMediumStateMetallicityFixed)                :: self
    type            (inputParameters                         ), intent(inout) :: parameters
    class           (intergalacticMediumStateClass           ), pointer       :: intergalacticMediumState_
    double precision                                                          :: metallicity

    ! Check and read parameters.
    !![
    <inputParameter docformat="rst">
      <name>metallicity</name>
      <source>parameters</source>
      <description>
      The metallicity (relative to Solar) of the :term:`IGM`.
      </description>
    </inputParameter>
    <objectBuilder class="intergalacticMediumState" name="intergalacticMediumState_" source="parameters"/>
    !!]
    ! Convert metallicity to a mass fraction.
    metallicity=+metallicity      &
         &      *metallicitySolar
    ! Construct the object.
    self=intergalacticMediumStateMetallicityFixed(metallicity,intergalacticMediumState_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="intergalacticMediumState_"/>
    !!]
    return
  end function metallicityFixedIGMConstructorParameters

  function metallicityFixedIGMConstructorInternal(metallicity,intergalacticMediumState_) result(self)
    !!{RST
    Constructor for the :galacticus-class:`intergalacticMediumStateMetallicityFixed` :term:`IGM` state class.
    !!}
    implicit none
    type            (intergalacticMediumStateMetallicityFixed)                        :: self
    double precision                                          , intent(in   )         :: metallicity
    class           (intergalacticMediumStateClass           ), intent(inout), target :: intergalacticMediumState_
    !![
    <constructorAssign variables="*intergalacticMediumState_"/>
    !!]

    self%metallicity_=metallicity
    return
  end function metallicityFixedIGMConstructorInternal

  subroutine metallicityFixedDestructor(self)
    !!{RST
    Destructor for the metallicityFixed :term:`IGM` state class.
    !!}
    implicit none
    type(intergalacticMediumStateMetallicityFixed), intent(inout) :: self

    !![
    <objectDestructor name="self%intergalacticMediumState_"/>
    !!]
    return
  end subroutine metallicityFixedDestructor

  double precision function metallicityFixedElectronFraction(self,time)
    !!{RST
    Return the electron fraction of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityFixed), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityFixedElectronFraction=self%intergalacticMediumState_%electronFraction(time)
    return
  end function metallicityFixedElectronFraction

  double precision function metallicityFixedNeutralHydrogenFraction(self,time)
    !!{RST
    Return the neutral hydrogen fraction of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityFixed), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityFixedNeutralHydrogenFraction=self%intergalacticMediumState_%neutralHydrogenFraction(time)  
    return
  end function metallicityFixedNeutralHydrogenFraction

  double precision function metallicityFixedNeutralHeliumFraction(self,time)
    !!{RST
    Return the neutral helium fraction of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityFixed), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityFixedNeutralHeliumFraction=self%intergalacticMediumState_%neutralHeliumFraction(time)  
    return
  end function metallicityFixedNeutralHeliumFraction

  double precision function metallicityFixedSinglyIonizedHeliumFraction(self,time)
    !!{RST
    Return the singly-ionized helium fraction of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityFixed), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityFixedSinglyIonizedHeliumFraction=self%intergalacticMediumState_%singlyIonizedHeliumFraction(time)  
    return
  end function metallicityFixedSinglyIonizedHeliumFraction

  double precision function metallicityFixedTemperature(self,time)
    !!{RST
    Return the temperature of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityFixed), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityFixedTemperature=self%intergalacticMediumState_%temperature(time)  
    return
  end function metallicityFixedTemperature

  double precision function metallicityFixedMetallicity(self,time)
    !!{RST
    Return the metallicity of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityFixed), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityFixedMetallicity=self%metallicity_
    return
  end function metallicityFixedMetallicity

  double precision function metallicityFixedMassJeans(self,time)
    !!{RST
    Return the Jeans mass of the :term:`IGM`, which is unaffected by the metallicity, so is taken from the decorated state.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityFixed), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityFixedMassJeans=self%intergalacticMediumState_%massJeans(time)
    return
  end function metallicityFixedMassJeans

  double precision function metallicityFixedElectronScatteringOpticalDepth(self,time,assumeFullyIonized)
    !!{RST
    Return the electron scattering optical depth from the present day back to the given ``time`` in the :term:`IGM`. This is
    unaffected by the metallicity, so is taken from the decorated state.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityFixed), intent(inout)           :: self
    double precision                                          , intent(in   )           :: time
    logical                                                   , intent(in   ), optional :: assumeFullyIonized

    metallicityFixedElectronScatteringOpticalDepth=self%intergalacticMediumState_%electronScatteringOpticalDepth(time,assumeFullyIonized)
    return
  end function metallicityFixedElectronScatteringOpticalDepth

  double precision function metallicityFixedElectronScatteringTime(self,opticalDepth,assumeFullyIonized)
    !!{RST
    Return the cosmological time at which the given electron scattering ``opticalDepth`` is reached (integrating from the present
    day) in the :term:`IGM`. This is unaffected by the metallicity, so is taken from the decorated state.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityFixed), intent(inout)           :: self
    double precision                                          , intent(in   )           :: opticalDepth
    logical                                                   , intent(in   ), optional :: assumeFullyIonized

    metallicityFixedElectronScatteringTime=self%intergalacticMediumState_%electronScatteringTime(opticalDepth,assumeFullyIonized)
    return
  end function metallicityFixedElectronScatteringTime
