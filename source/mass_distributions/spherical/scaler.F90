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
  Implementation of a scaling spherical mass distribution class.
  !!}

  !![
  <massDistribution name="massDistributionSphericalScaler" docformat="rst">
    <description>
    A mass distribution class for scaling spherical mass distributions. Specifically, the density at position :math:`\mathbf{x}` is given by

    .. math::

       \rho(\mathbf{x}) = \frac{f_\mathrm{M}}{f_\mathrm{r}^3} \rho^\prime(\mathbf{x}/f_\mathrm{r}),

    where :math:`\rho^\prime(\mathbf{x})` is the original mass distribution, and :math:`f_\mathrm{r}=`\ ``[factorScalingLength]``, and :math:`f_\mathrm{M}=`\ ``[factorScalingMass]``.

    If the original mass distribution is dimensionless, all of its gravitational quantities (potential, rotation curve,
    acceleration, tidal tensor, potential and kinetic energies, freefall radii, and specific angular momenta) are in units with
    :math:`\mathrm{G}=1`. The scaled mass distribution is dimensionful, so it applies the appropriate factors of
    :math:`\mathrm{G}` (and converts times to Gyr) when wrapping a dimensionless mass distribution.
    </description>
   <stateStorable>
    <!-- Not stored: tidalTensorPrevious - the memoized tidal tensor is not state-storable. -->
    <!-- Reset on restore: positionTidalTensorPrevious - the key for that memoized tensor, reset so that it is recomputed after a
         restore rather than taken from the unrestored memo. -->
    <restoreTo variables="positionTidalTensorPrevious" state="-huge(0.0d0)"/>
    <exclude variables="tidalTensorPrevious"/>
   </stateStorable>
  </massDistribution>
  !!]
  type, public, extends(massDistributionSpherical) :: massDistributionSphericalScaler
     !!{RST
     A mass distribution class for scaling spherical mass distributions.
     !!}
     class           (massDistributionSpherical     ), pointer      :: massDistribution_           => null()
     double precision                                               :: factorScalingLength                  , factorScalingMass
     ! Memoized results.
     double precision                                , dimension(3) :: positionTidalTensorPrevious
     type            (tensorRank2Dimension3Symmetric)               :: tidalTensorPrevious
   contains
     !![
     <methods docformat="rst">
       <method method="initialize"   description="(Re)initialize the scaling factors of the scaled mass distribution."                                             />
       <method method="reinitialize" description="Re-point the scaled mass distribution (e.g. when re-used from a pool) and clear stale memoized state."           />
       <method method="timeScaling"  description="Return the factor by which times in the scaled mass distribution exceed those in the unscaled mass distribution."/>
     </methods>
     !!]
     final     ::                                      sphericalScalerDestructor
     procedure :: initialize                        => sphericalScalerInitialize
     procedure :: reinitialize                      => sphericalScalerReinitialize
     procedure :: massTotal                         => sphericalScalerMassTotal
     procedure :: density                           => sphericalScalerDensity
     procedure :: densityGradientRadial             => sphericalScalerDensityGradientRadial
     procedure :: densitySlopeLogarithmicCentral    => sphericalScalerDensitySlopeLogarithmicCentral
     procedure :: densityRadialMoment               => sphericalScalerDensityRadialMoment
     procedure :: massEnclosedBySphere              => sphericalScalerMassEnclosedBySphere
     procedure :: massEnclosedByCylinder            => sphericalScalerMassEnclosedByCylinder
     procedure :: velocityRotationCurveMaximum      => sphericalScalerVelocityRotationCurveMaximum
     procedure :: radiusRotationCurveMaximum        => sphericalScalerRadiusRotationCurveMaximum
     procedure :: radiusEnclosingMass               => sphericalScalerRadiusEnclosingMass
     procedure :: radiusCylindricalEnclosingMass    => sphericalScalerRadiusCylindricalEnclosingMass
     procedure :: radiusEnclosingDensity            => sphericalScalerRadiusEnclosingDensity
     procedure :: radiusFromSpecificAngularMomentum => sphericalScalerRadiusFromSpecificAngularMomentum
     procedure :: fourierTransform                  => sphericalScalerFourierTransform
     procedure :: radiusFreefall                    => sphericalScalerRadiusFreefall
     procedure :: radiusFreefallIncreaseRate        => sphericalScalerRadiusFreefallIncreaseRate
     procedure :: timeScaling                       => sphericalScalerTimeScaling
     procedure :: energyPotential                   => sphericalScalerEnergyPotential
     procedure :: densitySphericalAverage           => sphericalScalerDensitySphericalAverage
     procedure :: rotationCurve                     => sphericalScalerRotationCurve
     procedure :: rotationCurveGradient             => sphericalScalerRotationCurveGradient
     procedure :: potentialIsAnalytic               => sphericalScalerPotentialIsAnalytic
     procedure :: potential                         => sphericalScalerPotential
     procedure :: radiusHalfMass                    => sphericalScalerRadiusHalfMass
     procedure :: tidalTensor                       => sphericalScalerTidalTensor
     procedure :: acceleration                      => sphericalScalerAcceleration
     procedure :: positionSample                    => sphericalScalerPositionSample
  end type massDistributionSphericalScaler

  interface massDistributionSphericalScaler
     !!{RST
     Constructors for the :galacticus-class:`massDistributionSphericalScaler` mass distribution class.
     !!}
     module procedure sphericalScalerConstructorParameters
     module procedure sphericalScalerConstructorInternal
  end interface massDistributionSphericalScaler

contains

  function sphericalScalerConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`massDistributionSphericalScaler` mass distribution class which builds the object from a parameter set.
    !!}
    use :: Error           , only : Error_Report
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (massDistributionSphericalScaler)                :: self
    type            (inputParameters                ), intent(inout) :: parameters
    class           (massDistributionClass          ), pointer       :: massDistribution_
    double precision                                                 :: factorScalingLength                     , factorScalingMass
    logical                                                          :: chandrasekharIntegralSuppressExtendedMass

    !![
    <inputParameter docformat="rst">
      <name>factorScalingLength</name>
      <description>
      The factor by which to scale lengths.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>factorScalingMass</name>
      <description>
      The factor by which to scale the mass.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>chandrasekharIntegralSuppressExtendedMass</name>
      <defaultValue>.true.</defaultValue>
      <source>parameters</source>
      <description>
      If true, the Chandrasekhar integral (used to compute dynamical friction) is suppressed by a factor
      :math:`\min(1,M_\mathrm{sat}(&lt;r)/M_\mathrm{sat})`, where :math:`M_\mathrm{sat}(&lt;r)` is the mass of the perturbing
      subhalo within a distance :math:`r` (its distance from the center of the host) of its own center, to account for the finite
      extent of the subhalo. If false, no such suppression is applied.
      </description>
    </inputParameter>
    <objectBuilder class="massDistribution" name="massDistribution_" source="parameters"/>
    !!]
    select type (massDistribution_)
    class is (massDistributionSpherical)
       self=massDistributionSphericalScaler(factorScalingLength,factorScalingMass,massDistribution_,chandrasekharIntegralSuppressExtendedMass)
    class default
       call Error_Report('a spherically-symmetric mass distribution is required'//{introspection:location})
    end select
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="massDistribution_"/>
    !!]
    return
  end function sphericalScalerConstructorParameters
  
  function sphericalScalerConstructorInternal(factorScalingLength,factorScalingMass,massDistribution_,chandrasekharIntegralSuppressExtendedMass) result(self)
    !!{RST
    Constructor for the :galacticus-class:`massDistributionSphericalScaler` mass distribution class.
    !!}
    implicit none
    type            (massDistributionSphericalScaler)                          :: self
    class           (massDistributionSpherical      ), intent(in   ), target   :: massDistribution_
    double precision                                 , intent(in   )           :: factorScalingLength                      , factorScalingMass
    logical                                          , intent(in   ), optional :: chandrasekharIntegralSuppressExtendedMass
    !![
    <constructorAssign variables="factorScalingLength, factorScalingMass, chandrasekharIntegralSuppressExtendedMass, *massDistribution_"/>
    !!]
 
    self%componentType              =self%massDistribution_%componentType
    self%     massType              =self%massDistribution_%     massType
    self%dimensionless              =.false.
    self%positionTidalTensorPrevious=-huge(0.0d0)
    return
  end function sphericalScalerConstructorInternal

  subroutine sphericalScalerInitialize(self,factorScalingLength,factorScalingMass)
    !!{RST
    (Re)initialize the scaling factors of a :galacticus-class:`massDistributionSphericalScaler` mass distribution. Used to re-use a pooled scaler for a new system without reallocating it (the wrapped, dimensionless mass distribution is unchanged). In addition to the two scaling factors, the memoized tidal tensor (which is scale-dependent) is cleared, along with any tabulations cached in the spherical base class.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout) :: self
    double precision                                 , intent(in   ) :: factorScalingLength, factorScalingMass

    self%factorScalingLength        =factorScalingLength
    self%factorScalingMass          =factorScalingMass
    self%positionTidalTensorPrevious=-huge(0.0d0)
    call self%tabulationReset()
    return
  end subroutine sphericalScalerInitialize

  subroutine sphericalScalerReinitialize(self,massDistribution_)
    !!{RST
    Re-point the scaled mass distribution of a :galacticus-class:`massDistributionSphericalScaler` to that for a new system, and clear all stale memoized state. This is used when the object is re-used from a pool: it releases the currently-held scaled distribution (returning, e.g., a pooled distribution to its own pool), takes a counted reference to the new one, and resets the memoized tidal tensor and the tabulations cached in the spherical base class, so that the re-used object never serves results computed for the previous system. The scaling factors are unchanged. Any attached kinematics distribution is not modified, and must be re-pointed separately by the caller.
    !!}
    implicit none
    class(massDistributionSphericalScaler), intent(inout)         :: self
    class(massDistributionSpherical      ), intent(in   ), target :: massDistribution_

    !![
    <objectDestructor name="self%massDistribution_"/>
    !!]
    self%massDistribution_ => massDistribution_
    !![
    <referenceCountIncrement object="self%massDistribution_"/>
    !!]
    self%componentType              =self%massDistribution_%componentType
    self%     massType              =self%massDistribution_%     massType
    self%positionTidalTensorPrevious=-huge(0.0d0)
    call self%tabulationReset()
    return
  end subroutine sphericalScalerReinitialize

  subroutine sphericalScalerDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`massDistributionSphericalScaler` mass distribution class.
    !!}
    implicit none
    type(massDistributionSphericalScaler), intent(inout) :: self

    !![
    <objectDestructor name="self%massDistribution_"/>
    !!]
    return
  end subroutine sphericalScalerDestructor

  double precision function sphericalScalerMassTotal(self)
    !!{RST
    Return the total mass in a scaled spherical distribution.
    !!}
    implicit none
    class(massDistributionSphericalScaler), intent(inout) :: self

    sphericalScalerMassTotal=+self%massDistribution_%massTotal        () &
         &                   *self                  %factorScalingMass
    return
  end function sphericalScalerMassTotal

  double precision function sphericalScalerDensity(self,coordinates)
    !!{RST
    Return the density at the specified ``coordinates`` in a scaled spherical mass distribution.
    !!}
    implicit none
    class(massDistributionSphericalScaler), intent(inout) :: self
    class(coordinate                     ), intent(in   ) :: coordinates
    class(coordinate                     ), allocatable  :: coordinatesScaled

    if (self%factorScalingMass > 0.0d0) then
       call coordinates%scale(1.0d0/self%factorScalingLength,coordinatesScaled)
       sphericalScalerDensity=+self%massDistribution_%density            (coordinatesScaled) &
            &                 *self                  %factorScalingMass                      &
            &                 /self                  %factorScalingLength**3
    else
       sphericalScalerDensity=+0.0d0
    end if
    return
  end function sphericalScalerDensity

  double precision function sphericalScalerDensityGradientRadial(self,coordinates,logarithmic)
    !!{RST
    Return the density gradient in the radial direction in a scaled spherical mass distribution.
    !!}
    implicit none
    class  (massDistributionSphericalScaler), intent(inout), target      :: self
    class  (coordinate                     ), intent(in   )              :: coordinates
    logical                                 , intent(in   ), optional    :: logarithmic
    class  (coordinate                     )               , allocatable :: coordinatesScaled
    !![
    <optionalArgument name="logarithmic" defaultsTo=".false."/>
    !!]
    
    call coordinates%scale(1.0d0/self%factorScalingLength,coordinatesScaled)
    sphericalScalerDensityGradientRadial=+self%massDistribution_%densityGradientRadial(                   &
         &                                                                             coordinatesScaled, &
         &                                                                             logarithmic        &
         &                                                                            )
    if (.not.logarithmic_)                                                            &
         & sphericalScalerDensityGradientRadial=+sphericalScalerDensityGradientRadial &
         &                                      *self%factorScalingMass               &
         &                                      /self%factorScalingLength**4
    return
  end function sphericalScalerDensityGradientRadial

  double precision function sphericalScalerDensitySlopeLogarithmicCentral(self) result(slope)
    !!{RST
    Return the central logarithmic slope of the density profile in a scaled spherical mass distribution. Scaling the length
    and mass of a distribution leaves its logarithmic slope unchanged.
    !!}
    implicit none
    class(massDistributionSphericalScaler), intent(inout) :: self

    if (self%factorScalingMass > 0.0d0) then
       slope=self%massDistribution_%densitySlopeLogarithmicCentral()
    else
       ! The distribution has zero mass, and so zero density everywhere.
       slope=0.0d0
    end if
    return
  end function sphericalScalerDensitySlopeLogarithmicCentral

  double precision function sphericalScalerMassEnclosedBySphere(self,radius)
    !!{RST
    Computes the mass enclosed within a sphere of given ``radius`` for a scaled spherical mass distribution.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout), target :: self
    double precision                                 , intent(in   )         :: radius

    sphericalScalerMassEnclosedBySphere=+self%massDistribution_%massEnclosedBySphere(                          &
         &                                                                                 radius              &
         &                                                                           /self%factorScalingLength &
         &                                                                          )                          &
         &                              *self                  %factorScalingMass
    return
  end function sphericalScalerMassEnclosedBySphere

  double precision function sphericalScalerMassEnclosedByCylinder(self,radius) result(mass)
    !!{RST
    Computes the mass enclosed within a sphere of given ``radius`` for a scaled spherical mass distribution.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout), target :: self
    double precision                                 , intent(in   )         :: radius

    mass   =+self%massDistribution_%massEnclosedByCylinder(                          &
         &                                                 +     radius              &
         &                                                 /self%factorScalingLength &
         &                                                )                          &
         &  *self                  %factorScalingMass
    return
  end function sphericalScalerMassEnclosedByCylinder

  logical function sphericalScalerPotentialIsAnalytic(self) result(isAnalytic)
    !!{RST
    Return that the potential has an analytic form.
    !!}
    implicit none
    class(massDistributionSphericalScaler), intent(inout) :: self

    isAnalytic=self%massDistribution_%potentialIsAnalytic()
    return
  end function sphericalScalerPotentialIsAnalytic

  double precision function sphericalScalerPotential(self,coordinates,status)
    !!{RST
    Return the potential at the specified ``coordinates`` in a scaled spherical mass distribution.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class(massDistributionSphericalScaler  ), intent(inout), target      :: self
    class(coordinate                       ), intent(in   )              :: coordinates
    type (enumerationStructureErrorCodeType), intent(  out), optional    :: status
    class(coordinate                       )               , allocatable :: coordinatesScaled

    call coordinates%scale(1.0d0/self%factorScalingLength,coordinatesScaled)
    sphericalScalerPotential=+self%massDistribution_%potential                     (                   &
         &                                                                          coordinatesScaled, &
         &                                                                          status             &
         &                                                                         )                   &
         &                  *self                  %factorScalingMass                                  &
         &                  /self                  %factorScalingLength
    if (self%massDistribution_%isDimensionless())                   &
         & sphericalScalerPotential=+sphericalScalerPotential       &
         &                          *gravitationalConstant_internal
    return
  end function sphericalScalerPotential

  double precision function sphericalScalerDensityRadialMoment(self,moment,radiusMinimum,radiusMaximum,isInfinite)
    !!{RST
    Computes radial moments of the density in a scaled spherical mass distribution.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout)           :: self
    double precision                                 , intent(in   )           :: moment
    double precision                                 , intent(in   ), optional :: radiusMinimum, radiusMaximum
    logical                                          , intent(  out), optional :: isInfinite

    sphericalScalerDensityRadialMoment=0.0d0
    !![
    <conditionalCall>
      <call>sphericalScalerDensityRadialMoment=self%massDistribution_%densityRadialMoment(moment=moment,isInfinite=isInfinite{conditions})</call>
      <argument name="radiusMinimum" value="radiusMinimum/self%factorScalingLength" condition="present(radiusMinimum)"/>
      <argument name="radiusMaximum" value="radiusMaximum/self%factorScalingLength" condition="present(radiusMaximum)"/>
    </conditionalCall>
    !!]
    sphericalScalerDensityRadialMoment=+     sphericalScalerDensityRadialMoment  &
         &                             *self%factorScalingMass                   &
         &                             /self%factorScalingLength**(2.0d0-moment)
    return    
  end function sphericalScalerDensityRadialMoment

  double precision function sphericalScalerRadiusHalfMass(self)
    !!{RST
    Computes the half-mass radius in a scaled spherical mass distribution.
    !!}
    implicit none
    class(massDistributionSphericalScaler), intent(inout) :: self

    sphericalScalerRadiusHalfMass=+self%massDistribution_%radiusHalfMass     () &
         &                        *self                  %factorScalingLength
    return
  end function sphericalScalerRadiusHalfMass

  function sphericalScalerAcceleration(self,coordinates)
    !!{RST
    Computes the gravitational acceleration at ``coordinates`` for spherically-symmetric mass distributions.
    !!}
    use :: Coordinates                     , only : assignment(=), coordinateCartesian
    use :: Numerical_Constants_Astronomical, only : gigaYear     , gravitationalConstant_internal, megaParsec
    use :: Numerical_Constants_Prefixes    , only : kilo
    implicit none
    type            (coordinateCartesian            )                :: sphericalScalerAcceleration
    class           (massDistributionSphericalScaler), intent(inout) :: self
    class           (coordinate                     ), intent(in   ) :: coordinates
    class           (coordinate                     ), allocatable   :: coordinatesScaled
    double precision                                 , dimension(3)  :: accelerationVector

    call coordinates%scale(1.0d0/self%factorScalingLength,coordinatesScaled)
    accelerationVector=self%massDistribution_%acceleration(coordinatesScaled)
    accelerationVector=+accelerationVector                    &
         &             *self%factorScalingMass                &
         &             /self%factorScalingLength**2
    if (self%massDistribution_%isDimensionless())             &
         & accelerationVector=+accelerationVector             &
         &                    *kilo                           &
         &                    *gigaYear                       &
         &                    /megaParsec                     &
         &                    *gravitationalConstant_internal
    sphericalScalerAcceleration=accelerationVector
    return
  end function sphericalScalerAcceleration

  double precision function sphericalScalerDensitySphericalAverage(self,radius)
    !!{RST
    Return the spherically-averaged density at the specified ``coordinates`` in a scaled spherical mass distribution.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout) :: self
    double precision                                 , intent(in   ) :: radius

    sphericalScalerDensitySphericalAverage=+self%massDistribution_%densitySphericalAverage(                          &
         &                                                                                 +     radius              &
         &                                                                                 /self%factorScalingLength &
         &                                                                                )                          &
         &                                 *self                  %factorScalingMass                                 &
         &                                 /self                  %factorScalingLength**3
    return
  end function sphericalScalerDensitySphericalAverage

  double precision function sphericalScalerRotationCurve(self,radius)
    !!{RST
    Return the mid-plane rotation curve for a scaled spherical distribution.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class           (massDistributionSphericalScaler), intent(inout) :: self
    double precision                                 , intent(in   ) :: radius

    sphericalScalerRotationCurve=+      self%massDistribution_%rotationCurve      (                          &
         &                                                                         +     radius              &
         &                                                                         /self%factorScalingLength &
         &                                                                        )                          &
         &                       *sqrt(                                                                      &
         &                             +self                  %factorScalingMass                             &
         &                             /self                  %factorScalingLength                           &
         &                            )
    if (self%massDistribution_%isDimensionless())                             &
         & sphericalScalerRotationCurve=+sphericalScalerRotationCurve         &
         &                              *sqrt(gravitationalConstant_internal)
    return
  end function sphericalScalerRotationCurve

  double precision function sphericalScalerRotationCurveGradient(self,radius)
    !!{RST
    Return the mid-plane rotation curve gradient (specifically, :math:`\mathrm{d}V^2_\mathrm{c}/\mathrm{d}r`) for a scaled spherical distribution.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class           (massDistributionSphericalScaler), intent(inout)  :: self
    double precision                                 , intent(in   )  :: radius

    sphericalScalerRotationCurveGradient=+self%massDistribution_%rotationCurveGradient(                          &
         &                                                                             +     radius              &
         &                                                                             /self%factorScalingLength &
         &                                                                            )                          &
         &                               *self%factorScalingMass                                                 &
         &                               /self%factorScalingLength**2
    if (self%massDistribution_%isDimensionless())                                     &
         & sphericalScalerRotationCurveGradient=+sphericalScalerRotationCurveGradient &
         &                                      *gravitationalConstant_internal
    return
  end function sphericalScalerRotationCurveGradient

  function sphericalScalerTidalTensor(self,coordinates) result(tidalTensor)
    !!{RST
    Computes the gravitational tidal tensor at ``coordinates`` in a scaled spherical mass distribution.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    type            (tensorRank2Dimension3Symmetric )                :: tidalTensor
    class           (massDistributionSphericalScaler), intent(inout) :: self
    class           (coordinate                     ), intent(in   ) :: coordinates
    class           (coordinate                     ), allocatable   :: coordinatesScaled
    ! The memoized tidal tensor is keyed on the Cartesian components of the coordinates, so that the cache
    ! behaves correctly irrespective of the coordinate system in which `coordinates` is expressed.
    double precision                                 , dimension(3)  :: position

    position=coordinates%toCartesian()
    if (any(position /= self%positionTidalTensorPrevious)) then
       call coordinates%scale(1.0d0/self%factorScalingLength,coordinatesScaled)
       self%tidalTensorPrevious=+self%massDistribution_%tidalTensor           (                  &
            &                                                                  coordinatesScaled &
            &                                                                 )                  &
            &                   *self                  %factorScalingMass                        &
            &                   /self                  %factorScalingLength**3
       if (self%massDistribution_%isDimensionless())                   &
            & self%tidalTensorPrevious=+self%tidalTensorPrevious       &
            &                          *gravitationalConstant_internal
       self%positionTidalTensorPrevious=position
    end if
    tidalTensor=self%tidalTensorPrevious
    return
  end function sphericalScalerTidalTensor
  
  function sphericalScalerPositionSample(self,randomNumberGenerator_)
    !!{RST
    Sample a position from a scaled spherical mass distribution.
    !!}
    use :: Coordinates, only : coordinateCartesian, assignment(=)
    implicit none
    type            (coordinateCartesian            )                :: sphericalScalerPositionSample
    class           (massDistributionSphericalScaler), intent(inout) :: self
    class           (randomNumberGeneratorClass     ), intent(inout) :: randomNumberGenerator_
    double precision                                 , dimension(3)  :: positionArray

    positionArray                =self%massDistribution_%positionSample(randomNumberGenerator_)
    positionArray                =+positionArray*self%factorScalingLength
    sphericalScalerPositionSample=positionArray
    return
  end function sphericalScalerPositionSample

  double precision function sphericalScalerFourierTransform(self,radiusOuter,wavenumber) result(fourierTransform)
    !!{RST
    Compute the Fourier transform of the density profile at the given ``wavenumber`` in a spherical, scaled mass distribution.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout) :: self
    double precision                                 , intent(in   ) :: radiusOuter  , wavenumber

    fourierTransform=self%massDistribution_%fourierTransform(radiusOuter/self%factorScalingLength,wavenumber*self%factorScalingLength)
    return
  end function sphericalScalerFourierTransform

  double precision function sphericalScalerRadiusFreefall(self,time) result(radius)
    !!{RST
    Compute the freefall radius at the given ``time`` in a scaled spherical mass distribution.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout) :: self
    double precision                                 , intent(in   ) :: time

    radius=+self%massDistribution_%radiusFreefall(                            &
         &                                        +     time                  &
         &                                        /self%timeScaling        () &
         &                                       )                            &
         & *                                       self%factorScalingLength
    return
  end function sphericalScalerRadiusFreefall
  
  double precision function sphericalScalerRadiusFreefallIncreaseRate(self,time) result(radiusIncreaseRate)
    !!{RST
    Compute the rate of increase of the freefall radius at the given ``time`` in a scaled spherical mass distribution.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout) :: self
    double precision                                 , intent(in   ) :: time
    double precision                                                 :: timeScaling

    timeScaling       =+self%timeScaling()
    radiusIncreaseRate=+self%massDistribution_%radiusFreefallIncreaseRate(                          &
         &                                                                +time                     &
         &                                                                /timeScaling              &
         &                                                               )                          &
         &             *                                                   self%factorScalingLength &
         &             /                                                   timeScaling
    return
  end function sphericalScalerRadiusFreefallIncreaseRate

  double precision function sphericalScalerTimeScaling(self) result(timeScaling)
    !!{RST
    Return the factor by which times in the scaled mass distribution exceed the corresponding times in the unscaled mass
    distribution. Dynamical times scale as :math:`\sqrt{f_\mathrm{r}^3/f_\mathrm{M}}`. If the unscaled mass distribution is
    dimensionless its times are in units with :math:`\mathrm{G}=1`, so are additionally converted to Gyr.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal, MpcPerKmPerSToGyr
    implicit none
    class(massDistributionSphericalScaler), intent(inout) :: self

    timeScaling=+sqrt(                             &
         &            +self%factorScalingLength**3 &
         &            /self%factorScalingMass      &
         &           )
    if (self%massDistribution_%isDimensionless())            &
         & timeScaling=+timeScaling                          &
         &             /sqrt(gravitationalConstant_internal) &
         &             *MpcPerKmPerSToGyr
    return
  end function sphericalScalerTimeScaling

  double precision function sphericalScalerEnergyPotential(self,radiusOuter) result(energy)
    !!{RST
    Compute the potential energy within a given ``radius`` in a scaled spherical mass distribution.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class           (massDistributionSphericalScaler), intent(inout) :: self
    double precision                                 , intent(in   ) :: radiusOuter

    energy =+self%massDistribution_%energyPotential(radiusOuter/self%factorScalingLength   ) &
         &  *                                                   self%factorScalingMass  **2  &
         &  /                                                   self%factorScalingLength
    if (self%massDistribution_%isDimensionless()) &
         & energy=+energy                         &
         &        *gravitationalConstant_internal
    return
  end function sphericalScalerEnergyPotential

  double precision function sphericalScalerVelocityRotationCurveMaximum(self) result(velocity)
    !!{RST
    Return the peak velocity in the rotation curve for an spherical scaled mass distribution.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class(massDistributionSphericalScaler), intent(inout) :: self

    velocity=+self%massDistribution_%velocityRotationCurveMaximum() &
         &   *sqrt(                                                 &
         &         +self%factorScalingMass                          &
         &         /self%factorScalingLength                        &
         &        )
    if (self%massDistribution_%isDimensionless())                   &
         & velocity=+velocity                                       &
         &          *sqrt(gravitationalConstant_internal)
    return
  end function sphericalScalerVelocityRotationCurveMaximum

  double precision function sphericalScalerRadiusRotationCurveMaximum(self) result(radius)
    !!{RST
    Return the peak velocity in the rotation curve for an spherical scaled mass distribution.
    !!}
    implicit none
    class(massDistributionSphericalScaler), intent(inout), target :: self

    radius=+self%massDistribution_%radiusRotationCurveMaximum() &
         & *self%factorScalingLength
    return
  end function sphericalScalerRadiusRotationCurveMaximum

  double precision function sphericalScalerRadiusEnclosingMass(self,mass,massFractional) result(radius)
    !!{RST
    Computes the radius enclosing a given mass or mass fraction for spherical scaled mass distributions.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout), target   :: self
    double precision                                 , intent(in   ), optional :: mass, massFractional

    if (present(massFractional)) then
       if (massFractional <= 0.0d0) then
          radius=+0.0d0
       else
          radius=+self%massDistribution_%radiusEnclosingMass(massFractional=massFractional                       )
       end if
    else if (present(mass)) then
       if (mass <= 0.0d0) then
          radius=+0.0d0
       else
          radius=+self%massDistribution_%radiusEnclosingMass(mass          =mass          /self%factorScalingMass)
       end if
    else
       radius=+0.0d0
       call Error_Report('either "mass" or "massFractional" must be provided'//{introspection:location})
    end if
    radius=+radius                   &
         & *self%factorScalingLength
    return
  end function sphericalScalerRadiusEnclosingMass
  
  double precision function sphericalScalerRadiusCylindricalEnclosingMass(self,mass,massFractional) result(radius)
    !!{RST
    Computes the radius enclosing a given mass or mass fraction for spherical scaled mass distributions.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout), target   :: self
    double precision                                 , intent(in   ), optional :: mass, massFractional

    if (present(massFractional)) then
       if (massFractional <= 0.0d0) then
          radius=+0.0d0
       else
          radius=+self%massDistribution_%radiusCylindricalEnclosingMass(massFractional=massFractional                       )
       end if
    else if (present(mass)) then
       if (mass <= 0.0d0) then
          radius=+0.0d0
       else
          radius=+self%massDistribution_%radiusCylindricalEnclosingMass(mass          =mass          /self%factorScalingMass)
       end if
    else
       radius=+0.0d0
       call Error_Report('either "mass" or "massFractional" must be provided'//{introspection:location})
    end if
    radius=+radius                   &
         & *self%factorScalingLength
    return
  end function sphericalScalerRadiusCylindricalEnclosingMass
  
  double precision function sphericalScalerRadiusEnclosingDensity(self,density,radiusGuess) result(radius)
    !!{RST
    Computes the radius enclosing a given mean density for spherical scaled mass distributions.
    !!}
    implicit none
    class           (massDistributionSphericalScaler), intent(inout), target   :: self
    double precision                                 , intent(in   )           :: density
    double precision                                 , intent(in   ), optional :: radiusGuess

    if (present(radiusGuess)) then
       radius=+self%massDistribution_%radiusEnclosingDensity(                              &
            &                                                +density                      &
            &                                                *self%factorScalingLength**3  &
            &                                                /self%factorScalingMass     , &
            &                                                +radiusGuess                  &
            &                                                /self%factorScalingLength     &
            &                                               )                              &
            & *                                               self%factorScalingLength
    else
       radius=+self%massDistribution_%radiusEnclosingDensity(                              &
            &                                                +density                      &
            &                                                *self%factorScalingLength**3  &
            &                                                /self%factorScalingMass       &
            &                                               )                              &
            & *                                               self%factorScalingLength
    end if
    return
  end function sphericalScalerRadiusEnclosingDensity

  double precision function sphericalScalerRadiusFromSpecificAngularMomentum(self,angularMomentumSpecific) result(radius)
    !!{RST
    Computes the radius corresponding to a given specific angular momentum for sphericalScaler mass distributions.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class           (massDistributionSphericalScaler), intent(inout), target :: self
    double precision                                 , intent(in   )         :: angularMomentumSpecific
    double precision                                                         :: angularMomentumSpecificScaled

    angularMomentumSpecificScaled=+angularMomentumSpecific        &
         &                        /sqrt(                          &
         &                              +self%factorScalingMass   &
         &                              *self%factorScalingLength &
         &                             )
    if (self%massDistribution_%isDimensionless())                              &
         & angularMomentumSpecificScaled=+angularMomentumSpecificScaled        &
         &                               /sqrt(gravitationalConstant_internal)
    radius=+self%massDistribution_%radiusFromSpecificAngularMomentum(angularMomentumSpecificScaled) &
         & *                                                         self%factorScalingLength
    return
  end function sphericalScalerRadiusFromSpecificAngularMomentum
