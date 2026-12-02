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
Contains a program which tests that a scaled mass distribution matches the equivalent dimensionful mass distribution.
!!}

program Test_Mass_Distributions_Scaler_Dimensionless
  !!{RST
  Tests that a :galacticus-class:`massDistributionSphericalScaler` (with an attached
  :galacticus-class:`kinematicsDistributionSphericalScaler`) gives the same gravitational quantities as the equivalent
  dimensionful mass distribution, constructed directly. A dimensionless mass distribution computes all of its gravitational
  quantities in units with :math:`\mathrm{G}=1`, and the scaler must apply the appropriate factors of :math:`\mathrm{G}` when
  wrapping one. Cases covered are:

  * a dimensionless NFW profile (for which freefall radii, energies, specific angular momenta, and velocity dispersions are
    computed analytically or from scale-free tabulations);
  * a dimensionless Hernquist profile (for which these are computed numerically, including the numerical solution of the Jeans
    equation);
  * a dimensionful NFW profile, scaled with :math:`f_\mathrm{M} \ne f_\mathrm{r}^3`, so that dynamical times differ between the
    scaled and unscaled profiles (as a control on the scalings themselves).

  In each case the rotation curve and potential (which the scaler already handled correctly) are included as controls.

  It also tests directly that dimensionless NFW, Hernquist, Burkert, Einasto, Zhao (1996), and isothermal mass distributions
  compute their freefall radii (and rates of increase), potential energies, and the radii corresponding to given specific
  angular momenta (and, where an analytic kinematics distribution is available, their velocity dispersions and kinetic energies)
  in units with :math:`\mathrm{G}=1`, by comparison with dimensionful distributions with the same parameters. With
  :math:`\tau=t_\mathrm{u}/\sqrt{\mathrm{G}}` the dimensionful time corresponding to unit dimensionless time (where
  :math:`t_\mathrm{u}` converts Mpc/(km/s) to Gyr), the dimensionless results should be :math:`r_\mathrm{ff}(t\tau)`,
  :math:`\tau\dot{r}_\mathrm{ff}(t\tau)`, :math:`W/\mathrm{G}`, :math:`r(j\sqrt{\mathrm{G}})`, :math:`\sigma/\sqrt{\mathrm{G}}`, and
  :math:`K/\mathrm{G}` in terms of the dimensionful results.
  !!}
  use :: Coordinates                     , only : coordinateSpherical           , assignment(=)
  use :: Display                         , only : displayVerbositySet           , verbosityLevelStandard
  use :: Error                           , only : Error_Handler_Register
  use :: Events_Hooks                    , only : eventsHooksInitialize
  use :: IO_HDF5                         , only : ioHDF5AccessInitialize
  use :: Mass_Distributions              , only : massDistributionSpherical     , massDistributionNFW           , massDistributionHernquist          , massDistributionSphericalScaler      , &
       &                                          massDistributionBurkert       , massDistributionEinasto       , massDistributionZhao1996           , massDistributionIsothermal           , &
       &                                          kinematicsDistributionClass   , kinematicsDistributionNFW     , kinematicsDistributionCollisionless, kinematicsDistributionSphericalScaler, &
       &                                          kinematicsDistributionBurkert , kinematicsDistributionZhao1996
  use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal, MpcPerKmPerSToGyr
  use :: Unit_Tests                      , only : Assert                        , Unit_Tests_Begin_Group        , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  ! Tolerances. Analytic and tabulated quantities of the scaled and reference profiles are evaluated at the same scale-free
  ! points, so agree closely. Numerical quantities are computed to relative tolerances of 10⁻³. Errors in the factor of G are
  ! at least of order 10⁴.
  double precision, parameter :: toleranceAnalytic=1.0d-6, toleranceNumerical=1.0d-2

  call displayVerbositySet   (verbosityLevelStandard)
  call Error_Handler_Register(                      )
  call eventsHooksInitialize (                      )
  call ioHDF5AccessInitialize(                      )
  call Unit_Tests_Begin_Group("Spherical scaler matches the equivalent dimensionful distribution")
  call caseNFW               (                                     )
  call caseHernquist         (                                     )
  call caseNFWDimensionful   (                                     )
  call Unit_Tests_End_Group  (                                     )
  call Unit_Tests_Begin_Group("Dimensionless distributions use G=1")
  call conventionAll         (                                     )
  call Unit_Tests_End_Group  (                                     )
  call Unit_Tests_Finish     (                                     )

contains

  subroutine caseNFW()
    !!{RST
    A dimensionless NFW profile, scaled to a dimensionful one.
    !!}
    implicit none
    double precision                             , parameter :: factorScalingLength            =2.0d-2, factorScalingMass               =1.0d10
    class           (massDistributionSpherical  ), pointer   :: massDistributionUnscaled_             , massDistributionReference_
    class           (kinematicsDistributionClass), pointer   :: kinematicsDistributionUnscaled_       , kinematicsDistributionReference_

    allocate(massDistributionNFW       :: massDistributionUnscaled_       )
    allocate(massDistributionNFW       :: massDistributionReference_      )
    allocate(kinematicsDistributionNFW :: kinematicsDistributionUnscaled_ )
    allocate(kinematicsDistributionNFW :: kinematicsDistributionReference_)
    select type (massDistributionUnscaled_)
    type is (massDistributionNFW)
       !![
       <referenceConstruct object="massDistributionUnscaled_"  constructor="massDistributionNFW(scaleLength=1.0d0,densityNormalization=1.0d0,dimensionless=.true.)"/>
       !!]
    end select
    select type (massDistributionReference_)
    type is (massDistributionNFW)
       !![
       <referenceConstruct object="massDistributionReference_" constructor="massDistributionNFW(scaleLength=factorScalingLength,densityNormalization=factorScalingMass/factorScalingLength**3,dimensionless=.false.)"/>
       !!]
    end select
    select type (kinematicsDistributionUnscaled_)
    type is (kinematicsDistributionNFW)
       !![
       <referenceConstruct object="kinematicsDistributionUnscaled_"  constructor="kinematicsDistributionNFW(useSeriesApproximation=.false.)"/>
       !!]
    end select
    select type (kinematicsDistributionReference_)
    type is (kinematicsDistributionNFW)
       !![
       <referenceConstruct object="kinematicsDistributionReference_" constructor="kinematicsDistributionNFW(useSeriesApproximation=.false.)"/>
       !!]
    end select
    call compare("dimensionless NFW",factorScalingLength,factorScalingMass,massDistributionUnscaled_,kinematicsDistributionUnscaled_,massDistributionReference_,kinematicsDistributionReference_,radius=3.0d-2,time=1.0d0,tolerance=toleranceAnalytic)
    !![
    <objectDestructor name="massDistributionUnscaled_"       />
    <objectDestructor name="massDistributionReference_"      />
    <objectDestructor name="kinematicsDistributionUnscaled_" />
    <objectDestructor name="kinematicsDistributionReference_"/>
    !!]
    return
  end subroutine caseNFW

  subroutine caseHernquist()
    !!{RST
    A dimensionless Hernquist profile, scaled to a dimensionful one.
    !!}
    implicit none
    double precision                             , parameter :: factorScalingLength            =5.0d-3, factorScalingMass               =1.0d10
    class           (massDistributionSpherical  ), pointer   :: massDistributionUnscaled_             , massDistributionReference_
    class           (kinematicsDistributionClass), pointer   :: kinematicsDistributionUnscaled_       , kinematicsDistributionReference_

    allocate(massDistributionHernquist           :: massDistributionUnscaled_       )
    allocate(massDistributionHernquist           :: massDistributionReference_      )
    allocate(kinematicsDistributionCollisionless :: kinematicsDistributionUnscaled_ )
    allocate(kinematicsDistributionCollisionless :: kinematicsDistributionReference_)
    select type (massDistributionUnscaled_)
    type is (massDistributionHernquist)
       !![
       <referenceConstruct object="massDistributionUnscaled_"  constructor="massDistributionHernquist(dimensionless=.true.)"/>
       !!]
    end select
    select type (massDistributionReference_)
    type is (massDistributionHernquist)
       !![
       <referenceConstruct object="massDistributionReference_" constructor="massDistributionHernquist(mass=factorScalingMass,scaleLength=factorScalingLength,dimensionless=.false.)"/>
       !!]
    end select
    select type (kinematicsDistributionUnscaled_)
    type is (kinematicsDistributionCollisionless)
       !![
       <referenceConstruct object="kinematicsDistributionUnscaled_"  constructor="kinematicsDistributionCollisionless()"/>
       !!]
    end select
    select type (kinematicsDistributionReference_)
    type is (kinematicsDistributionCollisionless)
       !![
       <referenceConstruct object="kinematicsDistributionReference_" constructor="kinematicsDistributionCollisionless()"/>
       !!]
    end select
    call compare("dimensionless Hernquist",factorScalingLength,factorScalingMass,massDistributionUnscaled_,kinematicsDistributionUnscaled_,massDistributionReference_,kinematicsDistributionReference_,radius=1.0d-2,time=0.5d0,tolerance=toleranceNumerical)
    !![
    <objectDestructor name="massDistributionUnscaled_"       />
    <objectDestructor name="massDistributionReference_"      />
    <objectDestructor name="kinematicsDistributionUnscaled_" />
    <objectDestructor name="kinematicsDistributionReference_"/>
    !!]
    return
  end subroutine caseHernquist

  subroutine caseNFWDimensionful()
    !!{RST
    A dimensionful NFW profile, scaled with :math:`f_\mathrm{M} \ne f_\mathrm{r}^3`.
    !!}
    implicit none
    double precision                             , parameter :: factorScalingLength            =2.0d+0, factorScalingMass              =3.0d00, &
         &                                                      scaleLength                    =1.0d-2, densityNormalization           =1.0d15
    class           (massDistributionSpherical  ), pointer   :: massDistributionUnscaled_             , massDistributionReference_
    class           (kinematicsDistributionClass), pointer   :: kinematicsDistributionUnscaled_       , kinematicsDistributionReference_

    allocate(massDistributionNFW       :: massDistributionUnscaled_       )
    allocate(massDistributionNFW       :: massDistributionReference_      )
    allocate(kinematicsDistributionNFW :: kinematicsDistributionUnscaled_ )
    allocate(kinematicsDistributionNFW :: kinematicsDistributionReference_)
    select type (massDistributionUnscaled_)
    type is (massDistributionNFW)
       !![
       <referenceConstruct object="massDistributionUnscaled_"  constructor="massDistributionNFW(scaleLength=scaleLength,densityNormalization=densityNormalization,dimensionless=.false.)"/>
       !!]
    end select
    select type (massDistributionReference_)
    type is (massDistributionNFW)
       !![
       <referenceConstruct object="massDistributionReference_" constructor="massDistributionNFW(scaleLength=scaleLength*factorScalingLength,densityNormalization=densityNormalization*factorScalingMass/factorScalingLength**3,dimensionless=.false.)"/>
       !!]
    end select
    select type (kinematicsDistributionUnscaled_)
    type is (kinematicsDistributionNFW)
       !![
       <referenceConstruct object="kinematicsDistributionUnscaled_"  constructor="kinematicsDistributionNFW(useSeriesApproximation=.false.)"/>
       !!]
    end select
    select type (kinematicsDistributionReference_)
    type is (kinematicsDistributionNFW)
       !![
       <referenceConstruct object="kinematicsDistributionReference_" constructor="kinematicsDistributionNFW(useSeriesApproximation=.false.)"/>
       !!]
    end select
    call compare("dimensionful NFW",factorScalingLength,factorScalingMass,massDistributionUnscaled_,kinematicsDistributionUnscaled_,massDistributionReference_,kinematicsDistributionReference_,radius=3.0d-2,time=1.0d0,tolerance=toleranceAnalytic)
    !![
    <objectDestructor name="massDistributionUnscaled_"       />
    <objectDestructor name="massDistributionReference_"      />
    <objectDestructor name="kinematicsDistributionUnscaled_" />
    <objectDestructor name="kinematicsDistributionReference_"/>
    !!]
    return
  end subroutine caseNFWDimensionful

  subroutine compare(label,factorScalingLength,factorScalingMass,massDistributionUnscaled_,kinematicsDistributionUnscaled_,massDistributionReference_,kinematicsDistributionReference_,radius,time,tolerance)
    !!{RST
    Scale ``massDistributionUnscaled_`` (with its kinematics distribution ``kinematicsDistributionUnscaled_``) by the given
    factors, and compare the result with ``massDistributionReference_`` (with its kinematics distribution
    ``kinematicsDistributionReference_``) at the given ``radius`` and ``time``.
    !!}
    implicit none
    character       (len=*                      ), intent(in   )          :: label
    double precision                             , intent(in   )          :: factorScalingLength            , factorScalingMass               , &
         &                                                                   radius                         , time                            , &
         &                                                                   tolerance
    class           (massDistributionSpherical  ), intent(inout), pointer :: massDistributionUnscaled_      , massDistributionReference_
    class           (kinematicsDistributionClass), intent(inout), pointer :: kinematicsDistributionUnscaled_, kinematicsDistributionReference_
    class           (massDistributionSpherical  )               , pointer :: massDistributionScaled_
    class           (kinematicsDistributionClass)               , pointer :: kinematicsDistributionScaled_
    type            (coordinateSpherical        )                         :: position                       , positionOuter
    double precision                                                      :: angularMomentumSpecific

    call massDistributionUnscaled_ %setKinematicsDistribution(kinematicsDistributionUnscaled_ )
    call massDistributionReference_%setKinematicsDistribution(kinematicsDistributionReference_)
    allocate(massDistributionSphericalScaler       :: massDistributionScaled_      )
    allocate(kinematicsDistributionSphericalScaler :: kinematicsDistributionScaled_)
    select type (massDistributionScaled_)
    type is (massDistributionSphericalScaler)
       !![
       <referenceConstruct object="massDistributionScaled_"       constructor="massDistributionSphericalScaler      (factorScalingLength=factorScalingLength,factorScalingMass=factorScalingMass,massDistribution_      =massDistributionUnscaled_      )"/>
       !!]
    end select
    select type (kinematicsDistributionScaled_)
    type is (kinematicsDistributionSphericalScaler)
       !![
       <referenceConstruct object="kinematicsDistributionScaled_" constructor="kinematicsDistributionSphericalScaler(factorScalingLength=factorScalingLength,factorScalingMass=factorScalingMass,kinematicsDistribution_=kinematicsDistributionUnscaled_)"/>
       !!]
    end select
    call massDistributionScaled_%setKinematicsDistribution(kinematicsDistributionScaled_)
    position     =[      radius,0.0d0,0.0d0]
    positionOuter=[2.0d0*radius,0.0d0,0.0d0]
    angularMomentumSpecific=+radius*massDistributionReference_%rotationCurve(radius)
    call Unit_Tests_Begin_Group(label)
    call Assert('rotation curve (control)'               ,massDistributionScaled_%rotationCurve                    (radius                                                  ),massDistributionReference_%rotationCurve                (radius                           ),relTol=tolerance)
    call Assert('potential difference (control)'         ,massDistributionScaled_%potential(position)-massDistributionScaled_%potential(positionOuter),massDistributionReference_%potential(position)-massDistributionReference_%potential(positionOuter),relTol=tolerance)
    call Assert('maximum rotation curve velocity'        ,massDistributionScaled_%velocityRotationCurveMaximum     (                                                        ),massDistributionReference_%velocityRotationCurveMaximum (                                 ),relTol=tolerance)
    call Assert('radius from specific angular momentum'  ,massDistributionScaled_%radiusFromSpecificAngularMomentum(angularMomentumSpecific),massDistributionReference_%radiusFromSpecificAngularMomentum(angularMomentumSpecific   ),relTol=tolerance)
    call Assert('freefall radius'                        ,massDistributionScaled_%radiusFreefall                   (time                                                    ),massDistributionReference_%radiusFreefall               (time                             ),relTol=tolerance)
    call Assert('freefall radius increase rate'          ,massDistributionScaled_%radiusFreefallIncreaseRate       (time                                                    ),massDistributionReference_%radiusFreefallIncreaseRate   (time                             ),relTol=tolerance)
    call Assert('potential energy'                       ,massDistributionScaled_%energyPotential                  (radius                                                  ),massDistributionReference_%energyPotential              (radius                           ),relTol=tolerance)
    call Assert('kinetic energy'                         ,massDistributionScaled_%energyKinetic                    (radius  ,massDistributionScaled_                        ),massDistributionReference_%energyKinetic                (radius,massDistributionReference_),relTol=tolerance)
    call Assert('velocity dispersion'                    ,kinematicsDistributionScaled_%velocityDispersion1D       (position,massDistributionScaled_,massDistributionScaled_),kinematicsDistributionReference_%velocityDispersion1D(position,massDistributionReference_,massDistributionReference_),relTol=tolerance)
    call Unit_Tests_End_Group()
    !![
    <objectDestructor name="massDistributionScaled_"      />
    <objectDestructor name="kinematicsDistributionScaled_"/>
    !!]
    return
  end subroutine compare

  subroutine conventionAll()
    !!{RST
    Test that each dimensionless mass distribution uses G=1.
    !!}
    implicit none
    class(massDistributionSpherical  ), pointer :: massDistributionDimensionless_      , massDistributionDimensionful_
    class(kinematicsDistributionClass), pointer :: kinematicsDistributionDimensionless_, kinematicsDistributionDimensionful_

    nullify(kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    ! NFW.
    allocate(massDistributionNFW :: massDistributionDimensionless_)
    allocate(massDistributionNFW :: massDistributionDimensionful_ )
    select type (massDistributionDimensionless_)
    type is (massDistributionNFW)
       !![
       <referenceConstruct object="massDistributionDimensionless_" constructor="massDistributionNFW(scaleLength=1.0d0,densityNormalization=1.0d0,dimensionless=.true. )"/>
       !!]
    end select
    select type (massDistributionDimensionful_)
    type is (massDistributionNFW)
       !![
       <referenceConstruct object="massDistributionDimensionful_"  constructor="massDistributionNFW(scaleLength=1.0d0,densityNormalization=1.0d0,dimensionless=.false.)"/>
       !!]
    end select
    allocate(kinematicsDistributionNFW :: kinematicsDistributionDimensionless_)
    allocate(kinematicsDistributionNFW :: kinematicsDistributionDimensionful_ )
    select type (kinematicsDistributionDimensionless_)
    type is (kinematicsDistributionNFW)
       !![
       <referenceConstruct object="kinematicsDistributionDimensionless_" constructor="kinematicsDistributionNFW(useSeriesApproximation=.false.)"/>
       !!]
    end select
    select type (kinematicsDistributionDimensionful_)
    type is (kinematicsDistributionNFW)
       !![
       <referenceConstruct object="kinematicsDistributionDimensionful_"  constructor="kinematicsDistributionNFW(useSeriesApproximation=.false.)"/>
       !!]
    end select
    call convention("NFW",massDistributionDimensionless_,massDistributionDimensionful_,toleranceAnalytic,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    call conventionDestroy(massDistributionDimensionless_,massDistributionDimensionful_,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    ! Hernquist (numerical freefall radii, energies, and solution of the Jeans equation).
    allocate(massDistributionHernquist :: massDistributionDimensionless_)
    allocate(massDistributionHernquist :: massDistributionDimensionful_ )
    select type (massDistributionDimensionless_)
    type is (massDistributionHernquist)
       !![
       <referenceConstruct object="massDistributionDimensionless_" constructor="massDistributionHernquist(dimensionless=.true.)"/>
       !!]
    end select
    select type (massDistributionDimensionful_)
    type is (massDistributionHernquist)
       !![
       <referenceConstruct object="massDistributionDimensionful_"  constructor="massDistributionHernquist(mass=1.0d0,scaleLength=1.0d0,dimensionless=.false.)"/>
       !!]
    end select
    allocate(kinematicsDistributionCollisionless :: kinematicsDistributionDimensionless_)
    allocate(kinematicsDistributionCollisionless :: kinematicsDistributionDimensionful_ )
    select type (kinematicsDistributionDimensionless_)
    type is (kinematicsDistributionCollisionless)
       !![
       <referenceConstruct object="kinematicsDistributionDimensionless_" constructor="kinematicsDistributionCollisionless()"/>
       !!]
    end select
    select type (kinematicsDistributionDimensionful_)
    type is (kinematicsDistributionCollisionless)
       !![
       <referenceConstruct object="kinematicsDistributionDimensionful_"  constructor="kinematicsDistributionCollisionless()"/>
       !!]
    end select
    call convention("Hernquist",massDistributionDimensionless_,massDistributionDimensionful_,toleranceNumerical,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    call conventionDestroy(massDistributionDimensionless_,massDistributionDimensionful_,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    ! Burkert.
    allocate(massDistributionBurkert :: massDistributionDimensionless_)
    allocate(massDistributionBurkert :: massDistributionDimensionful_ )
    select type (massDistributionDimensionless_)
    type is (massDistributionBurkert)
       !![
       <referenceConstruct object="massDistributionDimensionless_" constructor="massDistributionBurkert(scaleLength=1.0d0,densityNormalization=1.0d0,dimensionless=.true. )"/>
       !!]
    end select
    select type (massDistributionDimensionful_)
    type is (massDistributionBurkert)
       !![
       <referenceConstruct object="massDistributionDimensionful_"  constructor="massDistributionBurkert(scaleLength=1.0d0,densityNormalization=1.0d0,dimensionless=.false.)"/>
       !!]
    end select
    allocate(kinematicsDistributionBurkert :: kinematicsDistributionDimensionless_)
    allocate(kinematicsDistributionBurkert :: kinematicsDistributionDimensionful_ )
    select type (kinematicsDistributionDimensionless_)
    type is (kinematicsDistributionBurkert)
       !![
       <referenceConstruct object="kinematicsDistributionDimensionless_" constructor="kinematicsDistributionBurkert()"/>
       !!]
    end select
    select type (kinematicsDistributionDimensionful_)
    type is (kinematicsDistributionBurkert)
       !![
       <referenceConstruct object="kinematicsDistributionDimensionful_"  constructor="kinematicsDistributionBurkert()"/>
       !!]
    end select
    call convention("Burkert",massDistributionDimensionless_,massDistributionDimensionful_,toleranceAnalytic,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    call conventionDestroy(massDistributionDimensionless_,massDistributionDimensionful_,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    ! Zhao (1996), with (α,β,γ)=(1,3,1) for which energies are analytic.
    allocate(massDistributionZhao1996 :: massDistributionDimensionless_)
    allocate(massDistributionZhao1996 :: massDistributionDimensionful_ )
    select type (massDistributionDimensionless_)
    type is (massDistributionZhao1996)
       !![
       <referenceConstruct object="massDistributionDimensionless_" constructor="massDistributionZhao1996(alpha=1.0d0,beta=3.0d0,gamma=1.0d0,scaleLength=1.0d0,densityNormalization=1.0d0,dimensionless=.true. )"/>
       !!]
    end select
    select type (massDistributionDimensionful_)
    type is (massDistributionZhao1996)
       !![
       <referenceConstruct object="massDistributionDimensionful_"  constructor="massDistributionZhao1996(alpha=1.0d0,beta=3.0d0,gamma=1.0d0,scaleLength=1.0d0,densityNormalization=1.0d0,dimensionless=.false.)"/>
       !!]
    end select
    allocate(kinematicsDistributionZhao1996 :: kinematicsDistributionDimensionless_)
    allocate(kinematicsDistributionZhao1996 :: kinematicsDistributionDimensionful_ )
    select type (kinematicsDistributionDimensionless_)
    type is (kinematicsDistributionZhao1996)
       !![
       <referenceConstruct object="kinematicsDistributionDimensionless_" constructor="kinematicsDistributionZhao1996()"/>
       !!]
    end select
    select type (kinematicsDistributionDimensionful_)
    type is (kinematicsDistributionZhao1996)
       !![
       <referenceConstruct object="kinematicsDistributionDimensionful_"  constructor="kinematicsDistributionZhao1996()"/>
       !!]
    end select
    call convention("Zhao1996",massDistributionDimensionless_,massDistributionDimensionful_,toleranceAnalytic,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    call conventionDestroy(massDistributionDimensionless_,massDistributionDimensionful_,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    ! Einasto (no analytic kinematics distribution).
    allocate(massDistributionEinasto :: massDistributionDimensionless_)
    allocate(massDistributionEinasto :: massDistributionDimensionful_ )
    select type (massDistributionDimensionless_)
    type is (massDistributionEinasto)
       !![
       <referenceConstruct object="massDistributionDimensionless_" constructor="massDistributionEinasto(shapeParameter=0.18d0,scaleLength=1.0d0,densityNormalization=1.0d0,dimensionless=.true. )"/>
       !!]
    end select
    select type (massDistributionDimensionful_)
    type is (massDistributionEinasto)
       !![
       <referenceConstruct object="massDistributionDimensionful_"  constructor="massDistributionEinasto(shapeParameter=0.18d0,scaleLength=1.0d0,densityNormalization=1.0d0,dimensionless=.false.)"/>
       !!]
    end select
    call convention("Einasto",massDistributionDimensionless_,massDistributionDimensionful_,toleranceAnalytic)
    call conventionDestroy(massDistributionDimensionless_,massDistributionDimensionful_,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    ! Isothermal (no analytic kinematics distribution).
    allocate(massDistributionIsothermal :: massDistributionDimensionless_)
    allocate(massDistributionIsothermal :: massDistributionDimensionful_ )
    select type (massDistributionDimensionless_)
    type is (massDistributionIsothermal)
       !![
       <referenceConstruct object="massDistributionDimensionless_" constructor="massDistributionIsothermal(dimensionless=.true.)"/>
       !!]
    end select
    select type (massDistributionDimensionful_)
    type is (massDistributionIsothermal)
       !![
       <referenceConstruct object="massDistributionDimensionful_"  constructor="massDistributionIsothermal(mass=1.0d0,lengthReference=1.0d0,dimensionless=.false.)"/>
       !!]
    end select
    call convention("isothermal",massDistributionDimensionless_,massDistributionDimensionful_,toleranceAnalytic)
    call conventionDestroy(massDistributionDimensionless_,massDistributionDimensionful_,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    return
  end subroutine conventionAll

  subroutine conventionDestroy(massDistributionDimensionless_,massDistributionDimensionful_,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    !!{RST
    Destroy the distributions used in a convention test.
    !!}
    implicit none
    class(massDistributionSpherical  ), intent(inout), pointer :: massDistributionDimensionless_      , massDistributionDimensionful_
    class(kinematicsDistributionClass), intent(inout), pointer :: kinematicsDistributionDimensionless_, kinematicsDistributionDimensionful_

    !![
    <objectDestructor name="massDistributionDimensionless_"/>
    <objectDestructor name="massDistributionDimensionful_" />
    !!]
    if (associated(kinematicsDistributionDimensionless_)) then
       !![
       <objectDestructor name="kinematicsDistributionDimensionless_"/>
       <objectDestructor name="kinematicsDistributionDimensionful_" />
       !!]
    end if
    nullify(kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    return
  end subroutine conventionDestroy

  subroutine convention(label,massDistributionDimensionless_,massDistributionDimensionful_,tolerance,kinematicsDistributionDimensionless_,kinematicsDistributionDimensionful_)
    !!{RST
    Test that ``massDistributionDimensionless_`` gives the results of ``massDistributionDimensionful_`` (constructed with the same
    parameters) converted to units with G=1.
    !!}
    implicit none
    character       (len=*                      ), intent(in   )                    :: label
    class           (massDistributionSpherical  ), intent(inout), pointer           :: massDistributionDimensionless_            , massDistributionDimensionful_
    double precision                             , intent(in   )                    :: tolerance
    class           (kinematicsDistributionClass), intent(inout), pointer, optional :: kinematicsDistributionDimensionless_      , kinematicsDistributionDimensionful_
    double precision                             , parameter                        :: radius                              =1.5d0, time                               =1.0d0, &
         &                                                                             angularMomentumSpecific             =0.7d0
    type            (coordinateSpherical        )                                   :: position
    double precision                                                                :: timeUnit

    timeUnit=MpcPerKmPerSToGyr/sqrt(gravitationalConstant_internal)
    position=[radius,0.0d0,0.0d0]
    call Unit_Tests_Begin_Group(label)
    call Assert('rotation curve (control)'             ,massDistributionDimensionless_%rotationCurve                    (radius                 ),massDistributionDimensionful_%rotationCurve                    (radius                                             )/sqrt(gravitationalConstant_internal),relTol=tolerance)
    call Assert('freefall radius'                      ,massDistributionDimensionless_%radiusFreefall                   (time                   ),massDistributionDimensionful_%radiusFreefall                   (time*timeUnit                                      )                                     ,relTol=tolerance)
    call Assert('freefall radius increase rate'        ,massDistributionDimensionless_%radiusFreefallIncreaseRate       (time                   ),massDistributionDimensionful_%radiusFreefallIncreaseRate       (time*timeUnit                                      )*timeUnit                            ,relTol=tolerance)
    call Assert('potential energy'                     ,massDistributionDimensionless_%energyPotential                  (radius                 ),massDistributionDimensionful_%energyPotential                  (radius                                             )/     gravitationalConstant_internal ,relTol=tolerance)
    call Assert('radius from specific angular momentum',massDistributionDimensionless_%radiusFromSpecificAngularMomentum(angularMomentumSpecific),massDistributionDimensionful_%radiusFromSpecificAngularMomentum(angularMomentumSpecific*sqrt(gravitationalConstant_internal))                                     ,relTol=tolerance)
    if (present(kinematicsDistributionDimensionless_)) then
       call massDistributionDimensionless_%setKinematicsDistribution(kinematicsDistributionDimensionless_)
       call massDistributionDimensionful_ %setKinematicsDistribution(kinematicsDistributionDimensionful_ )
       call Assert('velocity dispersion'               ,kinematicsDistributionDimensionless_%velocityDispersion1D(position,massDistributionDimensionless_,massDistributionDimensionless_),kinematicsDistributionDimensionful_%velocityDispersion1D(position,massDistributionDimensionful_,massDistributionDimensionful_)/sqrt(gravitationalConstant_internal),relTol=tolerance)
       call Assert('kinetic energy'                    ,massDistributionDimensionless_%energyKinetic(radius,massDistributionDimensionless_),massDistributionDimensionful_%energyKinetic(radius,massDistributionDimensionful_)/gravitationalConstant_internal,relTol=tolerance)
    end if
    call Unit_Tests_End_Group()
    return
  end subroutine convention

end program Test_Mass_Distributions_Scaler_Dimensionless
