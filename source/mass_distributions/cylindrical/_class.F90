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
  Implementation of an abstract mass distribution class for cylindrically symmetric distributions.
  !!}

  !![
  <massDistribution name="massDistributionCylindrical" abstract="yes" docformat="rst">
   <description>
   An abstract mass distribution class for cylindrically symmetric distributions.
   </description>
  </massDistribution>
  !!]
  type, extends(massDistributionClass), abstract :: massDistributionCylindrical
     !!{RST
     Implementation of an abstract mass distribution class for cylindrically symmetric distributions.
     !!}
     private
   contains
     !![
     <methods docformat="rst">
       <method description="Returns the cylindrical radius enclosing half of the mass of the mass distribution." method="radiusHalfMass"/>
     </methods>
     !!]
     procedure                                      :: symmetry              => cylindricalSymmetry
     procedure                                      :: chandrasekharIntegral => cylindricalChandrasekharIntegral
     procedure                                      :: densityRadialMoment   => cylindricalDensityRadialMoment
     procedure(cylindricalRadiusHalfMass), deferred :: radiusHalfMass
  end type massDistributionCylindrical

  abstract interface

     double precision function cylindricalRadiusHalfMass(self)
       !!{RST
       Interface for cylindrically symmetric mass distribution half mass radii functions.
       !!}
       import massDistributionCylindrical
       class(massDistributionCylindrical), intent(inout) :: self
     end function cylindricalRadiusHalfMass

  end interface

contains

  function cylindricalSymmetry(self)
    !!{RST
    Returns symmetry label for mass distributions with cylindrical symmetry.
    !!}
    implicit none
    type (enumerationMassDistributionSymmetryType)                :: cylindricalSymmetry
    class(massDistributionCylindrical            ), intent(inout) :: self
    !$GLC attributes unused :: self

    cylindricalSymmetry=massDistributionSymmetryCylindrical
    return
  end function cylindricalSymmetry

  function cylindricalChandrasekharIntegral(self,massDistributionEmbedding,massDistributionPerturber,massPerturber,coordinates,velocity,logarithmCoulomb,dynamicalFrictionGaseous_,componentsEmbedded)
    !!{RST
    Compute the Chandrasekhar integral at the specified ``coordinates`` in a cylindrical mass distribution. For collisional
    (gaseous) distributions the drag is computed from the Mach number of the perturber relative to the rotating gas using
    ``dynamicalFrictionGaseous_``. Otherwise, the collisionless :cite:t:`chandrasekhar_dynamical_1943` formula is applied using
    an anisotropic Gaussian velocity distribution for the disk.
    !!}
    use :: Coordinates                     , only : coordinateCartesian           , coordinateSpherical, coordinateCylindrical       , assignment(=)
    use :: Galactic_Structure_Options      , only : componentTypeAll              , massTypeAll        , enumerationComponentTypeType, enumerationMassTypeType
    use :: Numerical_Constants_Math        , only : Pi
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    type            (coordinateCartesian              )                          :: cylindricalChandrasekharIntegral
    class           (massDistributionCylindrical      ), intent(inout)           :: self
    class           (massDistributionClass            ), intent(inout)           :: massDistributionEmbedding                           , massDistributionPerturber
    double precision                                   , intent(in   )           :: massPerturber                                       , logarithmCoulomb
    class           (coordinate                       ), intent(in   )           :: coordinates
    type            (coordinateCartesian              ), intent(in   )           :: velocity
    class           (dynamicalFrictionGaseousClass    ), intent(inout)           :: dynamicalFrictionGaseous_
    logical                                            , intent(in   ), optional :: componentsEmbedded
    double precision                                   , dimension(3  )          :: velocityCartesian_                                  , integralVector                  , &
         &                                                                          accelerationArray
    double precision                                   , parameter               :: toomreQRadiusHalfMass                        =1.50d0  ! The Toomre Q-parameter at the disk half-mass radius (Benson et al.,
    ! 2004 , https://ui.adsabs.harvard.edu/abs/2004MNRAS.351.1215B, Appendix A).
    double precision                                   , parameter               :: toomreQFactor                                =3.36d0  ! The factor appearing in the definition of the Toomre Q-parameter for
    ! a stellar disk (Binney & Tremaine, eqn. 6.71).
    double precision                                   , dimension(3  )          :: velocityDisk                                         , velocityRelative                , &
         &                                                                           positionCartesianMidplane                                 , &
         &                                                                           positionCylindricalHalfMass                          , positionCartesian
    type            (massDistributionGaussianEllipsoid), save                    :: velocityDistribution
    logical                                            , save                    :: velocityDistributionInitialized              =.false.
    !$omp threadprivate(velocityDistribution,velocityDistributionInitialized)
    type            (coordinateCartesian              )                          :: coordinates_                                         , coordinatesMidplane             , &
         &                                                                          coordinatesMidplaneHalfMass                          , velocityCartesian
    double precision                                                             :: velocityDispersionRadial                             , velocityDispersionAzimuthal     , &
         &                                                                          velocityDispersionVertical                           , velocityCircular                , &
         &                                                                          velocityCircularHalfMassRadius                       , velocityCircularSquaredGradient , &
         &                                                                          velocityCircularSquaredGradientHalfMassRadius        , density                         , &
         &                                                                          densityMidPlane                                      , densitySurface                  , &
         &                                                                          heightScale                                          , radiusMidplane                  , &
         &                                                                          frequencyCircular                                    , frequencyEpicyclic              , &
         &                                                                          frequencyCircularHalfMassRadius                      , frequencyEpicyclicHalfMassRadius, &
         &                                                                          densitySurfaceRadiusHalfMass                         , velocityDispersionRadialHalfMass, &
         &                                                                          velocityDispersionMaximum                            , velocityRelativeMagnitude       , &
         &                                                                          factorSuppressionExtendedMass                        , soundSpeed                      , &
         &                                                                          machNumber
    double precision                                   , dimension(3,3)          :: rotation
    !$GLC attributes unused :: componentsEmbedded

    ! Initialize the result to zero so that early returns below yield a well-defined (zero) integral.
    cylindricalChandrasekharIntegral              =  [0.0d0,0.0d0,0.0d0]
    ! A perturber of zero mass experiences no drag (and the extended-mass suppression factor below is then undefined).
    if (massPerturber <= 0.0d0) return
    coordinates_                                  =   coordinates
    positionCartesian                             =   coordinates_
    positionCartesianMidplane                     =  [     positionCartesian(1),positionCartesian(2),0.0d0]
    positionCylindricalHalfMass                   =  [self%radiusHalfMass   ( ),0.0d0               ,0.0d0]
    coordinatesMidplane                           =   positionCartesianMidplane
    coordinatesMidplaneHalfMass                   =   positionCylindricalHalfMass
    radiusMidplane                                =   coordinatesMidplane%rSpherical()
    velocityCircular                              =   massDistributionEmbedding%rotationCurve        (     radiusMidplane  )
    velocityCircularSquaredGradient               =   massDistributionEmbedding%rotationCurveGradient(     radiusMidplane  )
    velocityCircularHalfMassRadius                =   massDistributionEmbedding%rotationCurve        (self%radiusHalfMass())
    velocityCircularSquaredGradientHalfMassRadius =   massDistributionEmbedding%rotationCurveGradient(self%radiusHalfMass())
    velocityDisk                                  = +[positionCartesianMidplane(2),-positionCartesianMidplane(1),0.0d0] &
         &                                          /radiusMidplane                                                     &
         &                                          *velocityCircular
    ! Compute epicyclic frequency.
    frequencyCircular               =velocityCircular              /     radiusMidplane
    frequencyCircularHalfMassRadius =velocityCircularHalfMassRadius/self%radiusHalfMass()
    frequencyEpicyclic              =sqrt(velocityCircularSquaredGradient              /     radiusMidplane  +2.0d0*frequencyCircular              **2)
    frequencyEpicyclicHalfMassRadius=sqrt(velocityCircularSquaredGradientHalfMassRadius/self%radiusHalfMass()+2.0d0*frequencyCircularHalfMassRadius**2)
    ! Get disk structural properties.
    density                     =+self%density       (coordinates                )
    densityMidPlane             =+self%density       (coordinatesMidplane        )
    densitySurface              =+self%surfaceDensity(coordinatesMidplane        )
    densitySurfaceRadiusHalfMass=+self%surfaceDensity(coordinatesMidplaneHalfMass)
    if (density <= 0.0d0) return
    heightScale                 =+0.5d0           &
         &                       *densitySurface  &
         &                       /densityMidPlane
    ! Compute suppression factor due to satellite being an extended mass distribution. This is largely untested - it is meant to
    ! simply avoid extremely large accelerations for subhalo close to the disk plane when that subhalo is much more extended than
    ! the disk.
    factorSuppressionExtendedMass=min(1.0d0,massDistributionPerturber%massEnclosedBySphere(heightScale)/massPerturber)
    ! Find the velocity of the perturber.
    velocityCartesian           = velocity
    velocityCartesian_          = velocityCartesian
    ! Handle collisional (gaseous) distributions.
    if (associated(self%kinematicsDistribution_)) then
       if (self%kinematicsDistribution_%isCollisional()) then
          ! The drag depends on the Mach number of the perturber relative to the rotating gas.
          velocityRelative         =+velocityCartesian_-velocityDisk
          velocityRelativeMagnitude=+sqrt(sum(velocityRelative**2))
          if (velocityRelativeMagnitude <= 0.0d0) return
          soundSpeed               =+self%kinematicsDistribution_%soundSpeed(coordinates)
          if (soundSpeed > 0.0d0) then
             machNumber            =+velocityRelativeMagnitude &
                  &                 /soundSpeed
          else
             machNumber            =+huge(0.0d0)
          end if
          integralVector                  =-density                                                              &
               &                           *velocityRelative                                                     &
               &                           /velocityRelativeMagnitude                                        **3 &
               &                           *dynamicalFrictionGaseous_%forceFactor(machNumber,logarithmCoulomb)   &
               &                           *factorSuppressionExtendedMass
          cylindricalChandrasekharIntegral=integralVector
          return
       end if
    end if
    ! Compute normalization of the radial velocity dispersion.
    velocityDispersionRadialHalfMass=+toomreQFactor                    &
         &                           *gravitationalConstant_internal   &
         &                           *densitySurfaceRadiusHalfMass     &
         &                           *toomreQRadiusHalfMass            &
         &                           /frequencyEpicyclicHalfMassRadius
    ! Find the velocity dispersion components of the disk.
    velocityDispersionRadial   =+velocityDispersionRadialHalfMass      &
         &                      *sqrt(                                 &
         &                            +densitySurface                  &
         &                            /densitySurfaceRadiusHalfMass    &
         &                           )
    velocityDispersionAzimuthal=+velocityDispersionRadial*frequencyEpicyclic/2.0d0/frequencyCircular
    velocityDispersionVertical =+sqrt(Pi*gravitationalConstant_internal*densitySurface*heightScale)
    velocityDispersionMaximum  =+maxval([velocityDispersionRadial,velocityDispersionAzimuthal,velocityDispersionVertical])
    if (velocityDispersionMaximum <= 0.0d0) return
    velocityDispersionRadial   =+velocityDispersionRadial   /velocityDispersionMaximum
    velocityDispersionAzimuthal=+velocityDispersionAzimuthal/velocityDispersionMaximum
    velocityDispersionVertical =+velocityDispersionVertical /velocityDispersionMaximum
    if (any([velocityDispersionRadial,velocityDispersionAzimuthal,velocityDispersionVertical] <= 0.0d0)) return
    ! Find the relative velocity of the perturber and the disk.
    velocityRelative           =(velocityCartesian_-velocityDisk)/velocityDispersionMaximum
    ! Handle limiting case of large relative velocity.
    velocityRelativeMagnitude  =sqrt(sum(velocityRelative**2))
    ! Initialize the velocity distribution.
    rotation=reshape(                                                                               &
         &            [                                                                             &
         &             +positionCartesianMidplane(1),-positionCartesianMidplane(2),+0.0d0         , &
         &             +positionCartesianMidplane(2),+positionCartesianMidplane(1),+0.0d0         , &
         &             +0.0d0                       ,+0.0d0                       ,+radiusMidplane  &
         &            ]                                                                             &
         &           /radiusMidplane                                                              , &
         &           [3,3]                                                                          &
         &          )
    coordinates_=velocityRelative
    if (.not.velocityDistributionInitialized) then
       velocityDistribution           =massDistributionGaussianEllipsoid(scaleLength=[1.0d0,1.0d0,1.0d0],rotation=rotation,mass=1.0d0,dimensionless=.true.)
       velocityDistributionInitialized=.true.
    end if
    call velocityDistribution%initialize(scaleLength=[velocityDispersionRadial,velocityDispersionAzimuthal,velocityDispersionVertical],rotation=rotation)
    ! Evaluate the integral.
    accelerationArray               =velocityDistribution%acceleration(coordinates_)
    integralVector                  =+density                          &
         &                           *accelerationArray                &
         &                           /velocityDispersionMaximum    **2 &
         &                           *factorSuppressionExtendedMass    &
         &                           *logarithmCoulomb
    cylindricalChandrasekharIntegral=integralVector
    return
  end function cylindricalChandrasekharIntegral

  double precision function cylindricalDensityRadialMoment(self,moment,radiusMinimum,radiusMaximum,isInfinite)
    !!{RST
    Computes radial moments of the density in cylindrical mass distributions.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (massDistributionCylindrical), intent(inout)           :: self
    double precision                             , intent(in   )           :: moment
    double precision                             , intent(in   ), optional :: radiusMinimum, radiusMaximum
    logical                                      , intent(  out), optional :: isInfinite

    cylindricalDensityRadialMoment=0.0d0
    call Error_Report('radial density moments are not defined in cylindrical mass distributions'//{introspection:location})
    return
  end function cylindricalDensityRadialMoment
