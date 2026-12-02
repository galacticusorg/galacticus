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
Tests of the Chandrasekhar integral in a composite host. The host is an NFW halo split into two components, each an NFW
distribution of half the mass with the same scale length. In the potential of the whole host, each component has the
velocity dispersion of the full NFW halo (the Jeans equation is linear in the density of the tracer), so the Chandrasekhar
integral computed with ``componentsEmbedded`` true must match that of a single NFW halo, for which the velocity dispersion is
known analytically. When each component is treated as self-gravitating (the default) its velocity dispersion squared is half
that of the full halo, and the integral must equal twice that of one component in isolation.
!!}

program Tests_Dynamical_Friction_Host_Potential
  use :: Coordinates                         , only : assignment(=)                            , coordinateCartesian
  use :: Display                             , only : displayVerbositySet                      , verbosityLevelStandard
  use :: Events_Hooks                        , only : eventsHooksInitialize
  use :: IO_HDF5                             , only : ioHDF5AccessInitialize
  use :: Mass_Distributions                  , only : kinematicsDistributionNFW                , massDistributionComposite, massDistributionList, massDistributionNFW, &
       &                                              massDistributionClass
  use :: Satellite_Dynamical_Friction_Gaseous, only : dynamicalFrictionGaseousChandrasekhar1943
  use :: Unit_Tests                          , only : Assert                                   , Unit_Tests_Begin_Group   , Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  type            (dynamicalFrictionGaseousChandrasekhar1943)               :: dynamicalFrictionGaseous_
  type            (massDistributionNFW                      )               :: massDistributionFull             , massDistributionPerturber       , &
       &                                                                       massDistributionHalf
  type            (kinematicsDistributionNFW                )               :: kinematicsDistributionFull       , kinematicsDistributionHalf
  type            (massDistributionList                     ), pointer      :: massDistributions
  class           (massDistributionClass                    ), pointer      :: massDistributionHost
  type            (coordinateCartesian                      )               :: position                         , velocity                        , &
       &                                                                       integral
  double precision                                           , dimension(3) :: integralFull                     , integralHalf                    , &
       &                                                                       integralHostEmbedded             , integralHostDefault
  double precision                                           , parameter    :: massHalo                  =1.0d12, radiusVirial             =0.30d0, &
       &                                                                       radiusScale               =3.0d-2, massPerturber            =1.0d09, &
       &                                                                       logarithmCoulomb          =2.0d00

  call displayVerbositySet   (verbosityLevelStandard)
  call eventsHooksInitialize (                      )
  call ioHDF5AccessInitialize(                      )
  ! Build the full halo, and the perturber.
  massDistributionFull      =massDistributionNFW      (mass                  =      massHalo     ,radiusVirial=radiusVirial,scaleLength=radiusScale)
  massDistributionPerturber =massDistributionNFW      (mass                  =      massPerturber,radiusVirial=3.0d-2      ,scaleLength=3.0d-3     )
  kinematicsDistributionFull=kinematicsDistributionNFW(useSeriesApproximation=.false.                                                              )
  call massDistributionFull%setKinematicsDistribution(kinematicsDistributionFull)
  ! Build an isolated half-mass halo.
  massDistributionHalf      =massDistributionNFW      (mass                  =0.5d0*massHalo     ,radiusVirial=radiusVirial,scaleLength=radiusScale)
  kinematicsDistributionHalf=kinematicsDistributionNFW(useSeriesApproximation=.false.                                                              )
  call massDistributionHalf%setKinematicsDistribution(kinematicsDistributionHalf)
  ! Build the composite host from two half-mass halos.
  allocate(massDistributions     )
  allocate(massDistributions%next)
  call halfHaloBuild(massDistributions     )
  call halfHaloBuild(massDistributions%next)
  allocate(massDistributionComposite :: massDistributionHost)
  select type (massDistributionHost)
  type is (massDistributionComposite)
     massDistributionHost=massDistributionComposite(massDistributions)
  end select
  dynamicalFrictionGaseous_=dynamicalFrictionGaseousChandrasekhar1943()
  ! A perturber at about 22 kpc moving at 150 km/s, comparable to the velocity dispersion of the halo there, so that the
  ! integral is sensitive to the velocity dispersion. The radius, 2^(-11/2) Mpc, is a node of the lattice on which the Jeans
  ! equation solution is tabulated (two points per octave), so that the numerical solution is compared without the error of
  ! interpolating between nodes (about 0.3% in the integral between nodes).
  position=[2.0d0**(-5.5d0),0.0d0,0.0d0]
  velocity=[0.0d0,1.5d2,0.0d0]
  integral            =massDistributionFull%chandrasekharIntegral(massDistributionFull,massDistributionPerturber,massPerturber,position,velocity,logarithmCoulomb,dynamicalFrictionGaseous_                          )
  integralFull        =integral
  integral            =massDistributionHalf%chandrasekharIntegral(massDistributionHalf,massDistributionPerturber,massPerturber,position,velocity,logarithmCoulomb,dynamicalFrictionGaseous_                          )
  integralHalf        =integral
  integral            =massDistributionHost%chandrasekharIntegral(massDistributionHost,massDistributionPerturber,massPerturber,position,velocity,logarithmCoulomb,dynamicalFrictionGaseous_                          )
  integralHostDefault =integral
  integral            =massDistributionHost%chandrasekharIntegral(massDistributionHost,massDistributionPerturber,massPerturber,position,velocity,logarithmCoulomb,dynamicalFrictionGaseous_,componentsEmbedded=.true.)
  integralHostEmbedded=integral
  call Unit_Tests_Begin_Group("Chandrasekhar integral in a composite host")
  call Assert('integral is non-zero'                                    ,abs(integralFull(2)) > 0.0d0                                            ,.true.                           )
  call Assert('components in the host potential match the single halo'  ,integralHostEmbedded                                                    ,integralFull      ,relTol=1.0d-06)
  call Assert('self-gravitating components sum to twice one component'  ,integralHostDefault                                                     ,2.0d0*integralHalf,relTol=1.0d-12)
  call Assert('self-gravitating components differ from the single halo' ,abs(integralHostDefault(2)-integralFull(2)) > 0.1d0*abs(integralFull(2)),.true.                           )
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()

contains

  subroutine halfHaloBuild(massDistributionItem)
    !!{RST
    Build one half-mass component of the composite host.
    !!}
    implicit none
    type(massDistributionList     ), intent(inout) :: massDistributionItem
    type(kinematicsDistributionNFW), pointer       :: kinematicsDistribution_

    ! The kinematics distribution is allocated, as the mass distribution keeps a reference to it.
    allocate(kinematicsDistribution_)
    allocate(massDistributionNFW :: massDistributionItem%massDistribution_)
    select type (massDistribution_ => massDistributionItem%massDistribution_)
    type is (massDistributionNFW)
       massDistribution_      =massDistributionNFW      (mass                  =0.5d0*massHalo,radiusVirial=radiusVirial,scaleLength=radiusScale)
       kinematicsDistribution_=kinematicsDistributionNFW(useSeriesApproximation=.false.                                                         )
       call massDistribution_%setKinematicsDistribution(kinematicsDistribution_)
    end select
    return
  end subroutine halfHaloBuild

end program Tests_Dynamical_Friction_Host_Potential
