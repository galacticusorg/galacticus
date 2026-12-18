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
  An intergalactic medium state decorator class which provides a redshift-dependent metallicity, specified by a polynomial, for the :term:`IGM`.
  !!}

  !![
  <intergalacticMediumState name="intergalacticMediumStateMetallicityPolynomial" docformat="rst">
   <description>
   An intergalactic medium state decorator class that overrides the metallicity of an underlying :term:`IGM` state with a redshift-dependent polynomial, :math:`Z(z)/Z_\odot = 10^{\sum_i c_i [\log_{10}(1+z)]^i}`, where the polynomial coefficients :math:`c_i` are provided via ``[coefficients]``. All other state properties are passed through unchanged.
   </description>
  </intergalacticMediumState>
  !!]
  type, extends(intergalacticMediumStateClass) :: intergalacticMediumStateMetallicityPolynomial
     !!{RST
     An :term:`IGM` state class which provides a redshift-dependent metallicity for the :term:`IGM`, specified by a polynomial with
     coefficients ``[coefficients]``.
     !!}
     private
     class           (intergalacticMediumStateClass), pointer                   :: intergalacticMediumState_ => null()
     double precision                               , allocatable, dimension(:) :: coefficients
   contains
     final     ::                                  metallicityPolynomialDestructor
     procedure :: electronFraction               => metallicityPolynomialElectronFraction
     procedure :: temperature                    => metallicityPolynomialTemperature
     procedure :: neutralHydrogenFraction        => metallicityPolynomialNeutralHydrogenFraction
     procedure :: neutralHeliumFraction          => metallicityPolynomialNeutralHeliumFraction
     procedure :: singlyIonizedHeliumFraction    => metallicityPolynomialSinglyIonizedHeliumFraction
     procedure :: metallicity                    => metallicityPolynomialMetallicity
     procedure :: massJeans                      => metallicityPolynomialMassJeans
     procedure :: electronScatteringOpticalDepth => metallicityPolynomialElectronScatteringOpticalDepth
     procedure :: electronScatteringTime         => metallicityPolynomialElectronScatteringTime
  end type intergalacticMediumStateMetallicityPolynomial

  interface intergalacticMediumStateMetallicityPolynomial
     !!{RST
     Constructors for the :galacticus-class:`intergalacticMediumStateMetallicityPolynomial` :term:`IGM` state class.
     !!}
     module procedure metallicityPolynomialIGMConstructorParameters
     module procedure metallicityPolynomialIGMConstructorInternal
  end interface intergalacticMediumStateMetallicityPolynomial

contains

  function metallicityPolynomialIGMConstructorParameters(parameters) result (self)
    !!{RST
    Constructor for the :galacticus-class:`intergalacticMediumStateMetallicityPolynomial` :term:`IGM` state class which takes a parameter set as input.
    !!}
    use :: Input_Parameters                , only : inputParameter  , inputParameters
    implicit none
    type            (intergalacticMediumStateMetallicityPolynomial)                :: self
    type            (inputParameters                              ), intent(inout) :: parameters
    class           (cosmologyFunctionsClass                      ), pointer       :: cosmologyFunctions_
    class           (intergalacticMediumStateClass                ), pointer       :: intergalacticMediumState_
    double precision, allocatable, dimension(:)                                    :: coefficients

    ! Check and read parameters.
    allocate(coefficients(parameters%count('coefficients')))
    !![
    <inputParameter docformat="rst">
      <name>coefficients</name>
      <source>parameters</source>
      <description>
      The polynomial coefficients, :math:`c_i`, in the function :math:`Z(z)/Z_\odot = 10^{\sum_{i=0}^N c_i [\log_{10}(1+z)]^i}`.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyFunctions"       name="cosmologyFunctions_"       source="parameters"/>
    <objectBuilder class="intergalacticMediumState" name="intergalacticMediumState_" source="parameters"/>
    !!]
    ! Construct the object.
    self=intergalacticMediumStateMetallicityPolynomial(coefficients,cosmologyFunctions_,intergalacticMediumState_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"      />
    <objectDestructor name="intergalacticMediumState_"/>
    !!]
    return
  end function metallicityPolynomialIGMConstructorParameters

  function metallicityPolynomialIGMConstructorInternal(coefficients,cosmologyFunctions_,intergalacticMediumState_) result(self)
    !!{RST
    Constructor for the :galacticus-class:`intergalacticMediumStateMetallicityPolynomial` :term:`IGM` state class.
    !!}
    implicit none
    type            (intergalacticMediumStateMetallicityPolynomial)                              :: self
    double precision                                               , intent(in   ), dimension(:) :: coefficients
    class           (cosmologyFunctionsClass                      ), intent(inout), target       :: cosmologyFunctions_
    class           (intergalacticMediumStateClass                ), intent(inout), target       :: intergalacticMediumState_
    !![
    <constructorAssign variables="coefficients,*cosmologyFunctions_,*intergalacticMediumState_"/>
    !!]

    return
  end function metallicityPolynomialIGMConstructorInternal

  subroutine metallicityPolynomialDestructor(self)
    !!{RST
    Destructor for the metallicityPolynomial :term:`IGM` state class.
    !!}
    implicit none
    type(intergalacticMediumStateMetallicityPolynomial), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyFunctions_"      />
    <objectDestructor name="self%intergalacticMediumState_"/>
    !!]
    return
  end subroutine metallicityPolynomialDestructor

  double precision function metallicityPolynomialElectronFraction(self,time)
    !!{RST
    Return the electron fraction of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityPolynomial), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityPolynomialElectronFraction=self%intergalacticMediumState_%electronFraction(time)
    return
  end function metallicityPolynomialElectronFraction

  double precision function metallicityPolynomialNeutralHydrogenFraction(self,time)
    !!{RST
    Return the neutral hydrogen fraction of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityPolynomial), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityPolynomialNeutralHydrogenFraction=self%intergalacticMediumState_%neutralHydrogenFraction(time)  
    return
  end function metallicityPolynomialNeutralHydrogenFraction

  double precision function metallicityPolynomialNeutralHeliumFraction(self,time)
    !!{RST
    Return the neutral helium fraction of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityPolynomial), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityPolynomialNeutralHeliumFraction=self%intergalacticMediumState_%neutralHeliumFraction(time)  
    return
  end function metallicityPolynomialNeutralHeliumFraction

  double precision function metallicityPolynomialSinglyIonizedHeliumFraction(self,time)
    !!{RST
    Return the singly-ionized helium fraction of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityPolynomial), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityPolynomialSinglyIonizedHeliumFraction=self%intergalacticMediumState_%singlyIonizedHeliumFraction(time)  
    return
  end function metallicityPolynomialSinglyIonizedHeliumFraction

  double precision function metallicityPolynomialTemperature(self,time)
    !!{RST
    Return the temperature of the :term:`IGM`.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityPolynomial), intent(inout) :: self
    double precision                                          , intent(in   ) :: time

    metallicityPolynomialTemperature=self%intergalacticMediumState_%temperature(time)  
    return
  end function metallicityPolynomialTemperature

  double precision function metallicityPolynomialMetallicity(self,time)
    !!{RST
    Return the metallicity of the :term:`IGM`.
    !!}
    use :: Numerical_Constants_Astronomical, only : metallicitySolar
    implicit none
    class           (intergalacticMediumStateMetallicityPolynomial), intent(inout) :: self
    double precision                                          , intent(in   ) :: time
    integer :: i
    double precision :: redshift

    redshift =self%cosmologyFunctions_%redshiftFromExpansionFactor(self%cosmologyFunctions_%expansionFactor(time))


    metallicityPolynomialMetallicity=0.0d0
    do i=1,size(self%coefficients)

    metallicityPolynomialMetallicity=+metallicityPolynomialMetallicity &
  &+self%coefficients(i)*log10(1.0d0+redshift)**(i-1)
    end do
    metallicityPolynomialMetallicity=metallicitySolar*10.0d0**metallicityPolynomialMetallicity

    return
  end function metallicityPolynomialMetallicity

  double precision function metallicityPolynomialMassJeans(self,time)
    !!{RST
    Return the Jeans mass of the :term:`IGM`, which is unaffected by the metallicity, so is taken from the decorated state.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityPolynomial), intent(inout) :: self
    double precision                                               , intent(in   ) :: time

    metallicityPolynomialMassJeans=self%intergalacticMediumState_%massJeans(time)
    return
  end function metallicityPolynomialMassJeans

  double precision function metallicityPolynomialElectronScatteringOpticalDepth(self,time,assumeFullyIonized)
    !!{RST
    Return the electron scattering optical depth from the present day back to the given ``time`` in the :term:`IGM`. This is
    unaffected by the metallicity, so is taken from the decorated state.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityPolynomial), intent(inout)           :: self
    double precision                                               , intent(in   )           :: time
    logical                                                        , intent(in   ), optional :: assumeFullyIonized

    metallicityPolynomialElectronScatteringOpticalDepth=self%intergalacticMediumState_%electronScatteringOpticalDepth(time,assumeFullyIonized)
    return
  end function metallicityPolynomialElectronScatteringOpticalDepth

  double precision function metallicityPolynomialElectronScatteringTime(self,opticalDepth,assumeFullyIonized)
    !!{RST
    Return the cosmological time at which the given electron scattering ``opticalDepth`` is reached (integrating from the present
    day) in the :term:`IGM`. This is unaffected by the metallicity, so is taken from the decorated state.
    !!}
    implicit none
    class           (intergalacticMediumStateMetallicityPolynomial), intent(inout)           :: self
    double precision                                               , intent(in   )           :: opticalDepth
    logical                                                        , intent(in   ), optional :: assumeFullyIonized

    metallicityPolynomialElectronScatteringTime=self%intergalacticMediumState_%electronScatteringTime(opticalDepth,assumeFullyIonized)
    return
  end function metallicityPolynomialElectronScatteringTime
