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
Contains a program which tests that the tabulated numerical solution of the Jeans equation is not reused for a different
embedding mass distribution.
!!}

program Test_Kinematic_Distributions_Jeans_Cache
  !!{RST
  Tests that the tabulated numerical solution of the Jeans equation held by a kinematics distribution is not reused when the
  velocity dispersion is next requested for a different embedding mass distribution. The embedding mass distributions are NFW
  profiles with the same scale and virial radii as the tracer, but with masses larger by factors of 10 and 100. As the Jeans
  equation integrand is :math:`\rho(r) \mathrm{G} M_\mathrm{embedding}(r)/r^2`, the velocity dispersion of the tracer in an
  embedding of :math:`f` times its mass is exactly :math:`\sqrt{f}` times that of the self-gravitating tracer. Cases covered are:

  * a collisionless kinematics distribution (which always solves the Jeans equation numerically), with the velocity dispersion
    requested first for the self-gravitating tracer, then for the tracer embedded in the more massive profile, and then for the
    self-gravitating tracer again;
  * an NFW kinematics distribution (which solves the Jeans equation numerically only when embedded), with the velocity
    dispersion requested for two different embeddings in turn.
  !!}
  use :: Coordinates                     , only : coordinateSpherical                , assignment(=)
  use :: Display                         , only : displayVerbositySet                , verbosityLevelStandard
  use :: Error                           , only : Error_Handler_Register
  use :: Events_Hooks                    , only : eventsHooksInitialize
  use :: IO_HDF5                         , only : ioHDF5AccessInitialize
  use :: Mass_Distributions              , only : massDistributionClass              , massDistributionNFW      , kinematicsDistributionClass, kinematicsDistributionNFW, &
       &                                          kinematicsDistributionCollisionless
  use :: Unit_Tests                      , only : Assert                             , Unit_Tests_Begin_Group   , Unit_Tests_End_Group       , Unit_Tests_Finish
  implicit none
  ! An NFW halo holding the dark matter fraction of a 10¹⁰ M☉ halo, as in tests.kinematic_distributions.velocity_dispersion_gradient.exe.
  double precision                             , parameter :: massProfile =8.436409768474469d+09, radiusVirial=6.699153395662194d-02, &
       &                                                      radiusScale =4.466102263774796d-03
  ! Tolerance on ratios of velocity dispersions. Each is tabulated with a relative tolerance of 10⁻⁶ (with a maximum of 10⁻³), and
  ! interpolated on the same grid. Reusing the table for the wrong embedding gives ratios in error by factors of √10.
  double precision                             , parameter :: toleranceRatio                      =1.0d-3
  class           (massDistributionClass      ), pointer   :: massDistributionTracer_                    , massDistributionEmbedding10_, &
       &                                                      massDistributionEmbedding100_
  class           (kinematicsDistributionClass), pointer   :: kinematicsDistributionCollisionless_       , kinematicsDistributionNFW_
  type            (coordinateSpherical        )            :: coordinates
  double precision                                         :: velocityDispersionSelf                     , velocityDispersionEmbedded10, &
       &                                                      velocityDispersionEmbedded100              , velocityDispersionSelfAgain

  call displayVerbositySet   (verbosityLevelStandard)
  call Error_Handler_Register(                      )
  call eventsHooksInitialize (                      )
  call ioHDF5AccessInitialize(                      )
  call Unit_Tests_Begin_Group("Jeans equation solution cache")
  ! Construct the tracer and embedding mass distributions.
  massDistributionTracer_       => nfwConstruct(       massProfile)
  massDistributionEmbedding10_  => nfwConstruct(10.0d0*massProfile)
  massDistributionEmbedding100_ => nfwConstruct( 1.0d2*massProfile)
  coordinates=[radiusScale,0.0d0,0.0d0]
  ! Collisionless kinematics: self-gravitating, then embedded, then self-gravitating again.
  allocate(kinematicsDistributionCollisionless :: kinematicsDistributionCollisionless_)
  select type (kinematicsDistributionCollisionless_)
  type is (kinematicsDistributionCollisionless)
     !![
     <referenceConstruct object="kinematicsDistributionCollisionless_" constructor="kinematicsDistributionCollisionless()"/>
     !!]
  end select
  velocityDispersionSelf      =kinematicsDistributionCollisionless_%velocityDispersion1D(coordinates,massDistributionTracer_,massDistributionTracer_     )
  velocityDispersionEmbedded10=kinematicsDistributionCollisionless_%velocityDispersion1D(coordinates,massDistributionTracer_,massDistributionEmbedding10_)
  velocityDispersionSelfAgain =kinematicsDistributionCollisionless_%velocityDispersion1D(coordinates,massDistributionTracer_,massDistributionTracer_     )
  call Assert("collisionless: embedded (×10) / self-gravitating",velocityDispersionEmbedded10/velocityDispersionSelf,sqrt(10.0d0),relTol=toleranceRatio)
  call Assert("collisionless: self-gravitating again / first"   ,velocityDispersionSelfAgain /velocityDispersionSelf,      1.0d0 ,relTol=toleranceRatio)
  ! NFW kinematics: embedded in each of two different embeddings in turn.
  allocate(kinematicsDistributionNFW :: kinematicsDistributionNFW_)
  select type (kinematicsDistributionNFW_)
  type is (kinematicsDistributionNFW)
     !![
     <referenceConstruct object="kinematicsDistributionNFW_" constructor="kinematicsDistributionNFW(useSeriesApproximation=.false.)"/>
     !!]
  end select
  velocityDispersionEmbedded10 =kinematicsDistributionNFW_%velocityDispersion1D(coordinates,massDistributionTracer_,massDistributionEmbedding10_ )
  velocityDispersionEmbedded100=kinematicsDistributionNFW_%velocityDispersion1D(coordinates,massDistributionTracer_,massDistributionEmbedding100_)
  call Assert("NFW: embedded (×100) / embedded (×10)",velocityDispersionEmbedded100/velocityDispersionEmbedded10,sqrt(10.0d0),relTol=toleranceRatio)
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  !![
  <objectDestructor name="kinematicsDistributionCollisionless_"/>
  <objectDestructor name="kinematicsDistributionNFW_"          />
  <objectDestructor name="massDistributionTracer_"             />
  <objectDestructor name="massDistributionEmbedding10_"        />
  <objectDestructor name="massDistributionEmbedding100_"       />
  !!]

contains

  function nfwConstruct(mass) result(massDistribution_)
    !!{RST
    Construct an NFW mass distribution of the given ``mass`` (within the virial radius), with the scale and virial radii of the
    tracer.
    !!}
    implicit none
    class           (massDistributionClass), pointer       :: massDistribution_
    double precision                       , intent(in   ) :: mass

    allocate(massDistributionNFW :: massDistribution_)
    select type (massDistribution_)
    type is (massDistributionNFW)
       !![
       <referenceConstruct object="massDistribution_" constructor="massDistributionNFW(scaleLength=radiusScale,mass=mass,radiusVirial=radiusVirial)"/>
       !!]
    end select
    return
  end function nfwConstruct

end program Test_Kinematic_Distributions_Jeans_Cache
