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
Tests of the isothermal self-interacting dark matter mass distribution including a non-spherical (disk) baryonic component. Inside
the interaction radius the dark matter density is :math:`\rho(r)=\rho_0\exp[-\phi(r)/\sigma_0^2]`, where :math:`\phi` is the
total potential. The structure of the dark matter is spherical, so only the monopole of the baryonic potential can enter, and
therefore

.. math::

   \sigma_0^2 \ln\left[\frac{\rho(0)}{\rho(r)}\right] = \Phi_\mathrm{DM}(r)-\Phi_\mathrm{DM}(0) + \int_0^r \frac{\mathrm{G}
   M_\mathrm{b}(&lt;r^\prime)}{r^{\prime 2}} \mathrm{d}r^\prime,

where :math:`\Phi_\mathrm{DM}` is the potential of the dark matter alone, and :math:`M_\mathrm{b}(&lt;r)` is the baryonic mass
within a sphere of radius :math:`r`. This holds only if the baryonic density used in solving for the dark matter profile is the
spherically-averaged density of the disk. (Using instead the density at a single point at each radius, such as on the polar axis,
would, for a disk, include only the small part of its mass close to that axis.)
!!}

program Tests_Mass_Distributions_SIDM_Isothermal_Baryons
  use :: Coordinates                     , only : assignment(=)                                      , &
  &                                               coordinateSpherical
  use :: Dark_Matter_Particles           , only : darkMatterParticleCDM                              , &
  &                                               darkMatterParticleSelfInteractingDarkMatterConstant
  use :: Display                         , only : displayVerbositySet                                , &
  &                                               verbosityLevelStandard
  use :: Events_Hooks                    , only : eventsHooksInitialize
  use :: Galactic_Structure_Options      , only : componentTypeDarkHalo                              , &
  &                                               massTypeDark
  use :: IO_HDF5                         , only : ioHDF5AccessInitialize
  use :: Mass_Distributions              , only : kinematicsDistributionNFW                          , &
  &                                               kinematicsDistributionSIDMIsothermal               , &
  &                                               massDistributionExponentialDisk                    , &
  &                                               massDistributionNFW                                , &
  &                                               massDistributionSphericalSIDMIsothermalBaryons     , &
  &                                               nonAnalyticSolversNumerical                        , &
  &                                               sphericalSIDMIsothermalBaryonsInitializor
  use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
  use :: Numerical_Integration           , only : integrator
  use :: Unit_Tests                      , only : Assert                                             , &
  &                                               Unit_Tests_Begin_Group                             , &
  &                                               Unit_Tests_End_Group                               , &
  &                                               Unit_Tests_Finish
  implicit none
  type            (darkMatterParticleCDM                              ), pointer                 :: darkMatterParticleCDM_
  type            (darkMatterParticleSelfInteractingDarkMatterConstant), pointer                 :: darkMatterParticleSIDM_
  type            (massDistributionNFW                                ), pointer                 :: massDistributionNFW_
  type            (kinematicsDistributionNFW                          ), pointer                 :: kinematicsDistributionNFW_
  type            (massDistributionExponentialDisk                    ), pointer                 :: massDistributionDisk_
  type            (massDistributionSphericalSIDMIsothermalBaryons     ), pointer                 :: massDistributionSIDM_
  type            (kinematicsDistributionSIDMIsothermal               ), pointer                 :: kinematicsDistributionSIDM_
  procedure       (sphericalSIDMIsothermalBaryonsInitializor          ), pointer                 :: initializationFunction      => null()
  class           (*                                                  ), pointer                 :: initializationSelf          => null()                , &
       &                                                                                            initializationArgument      => null()
  type            (coordinateSpherical                                )                          :: coordinatesCenter                                    , &
       &                                                                                            coordinates
  type            (integrator                                         )                          :: integrator_
  ! Fractions of the interaction radius at which the relation is tested.
  double precision                                                     , dimension(3), parameter :: fractionRadiusInteraction  =   [0.25d0,0.50d0,0.75d0]
  double precision                                                     , dimension(3)            :: logDensityRatio                                      , &
       &                                                                                            potentialDifference
  ! A Milky Way-like halo (in M☉ and Mpc), with a massive exponential disk.
  double precision                                                     , parameter               :: massHalo                   =   1.0d12                , &
       &                                                                                            radiusVirial               =   0.26d0                , &
       &                                                                                            radiusScale                =   2.6d-2                , &
       &                                                                                            massDisk                   =   5.0d10                , &
       &                                                                                            radiusScaleDisk            =   3.0d-3                , &
       &                                                                                            heightScaleDisk            =   3.0d-4                , &
       &                                                                                            timeAge                    =   13.8d0                , &
       &                                                                                            velocityRelativeMean       =   1.3d2
  double precision                                                                               :: radiusInteraction                                    , &
       &                                                                                            velocityDispersionCentral
  integer                                                                                        :: i

  call displayVerbositySet   (verbosityLevelStandard)
  call eventsHooksInitialize (                      )
  call ioHDF5AccessInitialize(                      )
  ! Construct the dark matter particle, the dark matter halo (prior to thermalization), and the disk.
  allocate(darkMatterParticleCDM_     )
  allocate(darkMatterParticleSIDM_    )
  allocate(massDistributionNFW_       )
  allocate(kinematicsDistributionNFW_ )
  allocate(massDistributionDisk_      )
  allocate(massDistributionSIDM_      )
  allocate(kinematicsDistributionSIDM_)
  !![
  <referenceConstruct object="darkMatterParticleCDM_"     >
   <constructor>
    darkMatterParticleCDM                              (                                                               &amp;
     &amp;                                             )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkMatterParticleSIDM_"    >
   <constructor>
    darkMatterParticleSelfInteractingDarkMatterConstant(                                                               &amp;
     &amp;                                              crossSectionSelfInteraction=1.0d0                          , &amp;
     &amp;                                              darkMatterParticle_        =darkMatterParticleCDM_           &amp;
     &amp;                                             )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="massDistributionNFW_"       >
   <constructor>
    massDistributionNFW                                (                                                               &amp;
     &amp;                                              mass                       =massHalo                       , &amp;
     &amp;                                              radiusVirial               =radiusVirial                   , &amp;
     &amp;                                              scaleLength                =radiusScale                      &amp;
     &amp;                                             )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="kinematicsDistributionNFW_" >
   <constructor>
    kinematicsDistributionNFW                          (                                                               &amp;
     &amp;                                              useSeriesApproximation     =.false.                          &amp;
     &amp;                                             )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="massDistributionDisk_"      >
   <constructor>
    massDistributionExponentialDisk                    (                                                               &amp;
     &amp;                                              mass                       =massDisk                       , &amp;
     &amp;                                              radiusScale                =radiusScaleDisk                , &amp;
     &amp;                                              scaleHeight                =heightScaleDisk                , &amp;
     &amp;                                              dimensionless              =.false.                          &amp;
     &amp;                                             )
   </constructor>
  </referenceConstruct>
  !!]
  call massDistributionNFW_%setKinematicsDistribution(kinematicsDistributionNFW_)
  ! Construct the isothermal SIDM distribution with the disk as its baryonic component. With no initialization function, the
  ! solution is computed immediately.
  !![
  <referenceConstruct object="massDistributionSIDM_"      >
   <constructor>
    massDistributionSphericalSIDMIsothermalBaryons     (                                                               &amp;
     &amp;                                              timeAge                    =timeAge                        , &amp;
     &amp;                                              velocityRelativeMean       =velocityRelativeMean           , &amp;
     &amp;                                              nonAnalyticSolver          =nonAnalyticSolversNumerical    , &amp;
     &amp;                                              massDistribution_          =massDistributionNFW_           , &amp;
     &amp;                                              massDistributionBaryonic   =massDistributionDisk_          , &amp;
     &amp;                                              darkMatterParticle_        =darkMatterParticleSIDM_        , &amp;
     &amp;                                              initializationFunction     =initializationFunction         , &amp;
     &amp;                                              initializationSelf         =initializationSelf             , &amp;
     &amp;                                              initializationArgument     =initializationArgument         , &amp;
     &amp;                                              componentType              =componentTypeDarkHalo          , &amp;
     &amp;                                              massType                   =massTypeDark                     &amp;
     &amp;                                             )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="kinematicsDistributionSIDM_">
   <constructor>
    kinematicsDistributionSIDMIsothermal               (                                                               &amp;
     &amp;                                             )
   </constructor>
  </referenceConstruct>
  !!]
  call massDistributionSIDM_%setKinematicsDistribution(kinematicsDistributionSIDM_)
  ! Evaluate both sides of the relation at radii inside the interaction radius.
  call Unit_Tests_Begin_Group('Isothermal SIDM core with an exponential disk')
  coordinatesCenter        =[0.0d0,0.0d0,0.0d0]
  radiusInteraction        =massDistributionSIDM_      %radiusInteraction   (                                                               )
  velocityDispersionCentral=kinematicsDistributionSIDM_%velocityDispersion1D(coordinatesCenter,massDistributionSIDM_,massDistributionSIDM_)
  integrator_              =integrator(integrandPotentialBaryonic,toleranceRelative=1.0d-6)
  do i=1,size(fractionRadiusInteraction)
     coordinates           =[fractionRadiusInteraction(i)*radiusInteraction,0.0d0,0.0d0]
     logDensityRatio    (i)=+velocityDispersionCentral**2                                                                  &
          &                 *log(                                                                                          &
          &                      +massDistributionSIDM_%density  (coordinatesCenter)                                       &
          &                      /massDistributionSIDM_%density  (coordinates      )                                       &
          &                     )
     potentialDifference(i)=+massDistributionSIDM_%potential(coordinates      )                                            &
          &                 -massDistributionSIDM_%potential(coordinatesCenter)                                            &
          &                 +integrator_          %integrate(0.0d0,fractionRadiusInteraction(i)*radiusInteraction)
  end do
  call Assert(                                                                        &
       &      'dark matter density follows the total (monopole) potential'          , &
       &      logDensityRatio                                                       , &
       &      potentialDifference                                                   , &
       &      relTol=1.0d-2                                                           &
       &     )
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  !![
  <objectDestructor name="kinematicsDistributionSIDM_"/>
  <objectDestructor name="massDistributionSIDM_"      />
  <objectDestructor name="massDistributionDisk_"      />
  <objectDestructor name="kinematicsDistributionNFW_" />
  <objectDestructor name="massDistributionNFW_"       />
  <objectDestructor name="darkMatterParticleSIDM_"    />
  <objectDestructor name="darkMatterParticleCDM_"     />
  !!]

contains

  double precision function integrandPotentialBaryonic(radius)
    !!{RST
    Integrand, :math:`\mathrm{G} M_\mathrm{b}(&lt;r)/r^2`, for the monopole potential of the disk.
    !!}
    implicit none
    double precision, intent(in   ) :: radius

    if (radius <= 0.0d0) then
       integrandPotentialBaryonic=0.0d0
    else
       integrandPotentialBaryonic=+gravitationalConstant_internal                     &
            &                     *massDistributionDisk_%massEnclosedBySphere(radius) &
            &                     /radius**2
    end if
    return
  end function integrandPotentialBaryonic

end program Tests_Mass_Distributions_SIDM_Isothermal_Baryons
