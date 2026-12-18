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
Contains a program which tests the normalization and truncation of the "hydrostatic" CGM mass distribution of the Enzo code.
!!}

program Test_Mass_Distributions_Enzo_Hydrostatic
  !!{RST
  Tests the :galacticus-class:`massDistributionEnzoHydrostatic` mass distribution, with temperatures given by
  :galacticus-class:`kinematicsDistributionEnzoHydrostatic` for an NFW halo, with and without truncation at its outer radius.

  The profile is normalized to enclose the given mass within its outer radius, and the density and enclosed mass must be
  consistent with this whichever of them is evaluated first. A truncated profile must match the untruncated one within the outer
  radius, and have no mass beyond it. The outer radius is chosen to lie about midway (logarithmically) between two of the
  radii at which the enclosed mass is tabulated, where any error in interpolating across the truncation is largest.

  Reference values were found by integrating the density profile directly, using ``scipy.integrate.quad``. The temperature is
  above the floor of 100 K at all radii considered, so these depend only on the shape of the NFW mass profile.
  !!}
  use :: Coordinates       , only : coordinateSpherical            , assignment(=)
  use :: Display           , only : displayVerbositySet            , verbosityLevelStandard
  use :: Error             , only : Error_Handler_Register
  use :: Events_Hooks      , only : eventsHooksInitialize
  use :: Mass_Distributions, only : massDistributionEnzoHydrostatic, massDistributionNFW   , kinematicsDistributionEnzoHydrostatic
  use :: Unit_Tests        , only : Assert                         , Unit_Tests_Begin_Group, Unit_Tests_End_Group                 , Unit_Tests_Finish
  implicit none
  type            (massDistributionNFW                  ), pointer                  :: massDistributionNFW_
  type            (massDistributionEnzoHydrostatic      ), pointer                  :: massDistributionUntruncated           , massDistributionTruncated        , &
       &                                                                               massDistributionDensityFirst          , massDistributionEmpty
  type            (kinematicsDistributionEnzoHydrostatic), pointer                  :: kinematicsDistribution_
  type            (coordinateSpherical                  )                           :: coordinates                           , coordinatesOuter
  double precision                                       , parameter                :: mass                        =1.00d11  , radiusOuter              =0.160d0, &
       &                                                                               radiusCore                  =1.60d-2
  ! Radii, in units of the outer radius, and reference enclosed masses (in units of the mass within the outer radius) and
  ! densities (in M☉/Mpc³) for the untruncated profile. The first of these lies within the core.
  integer                                                , parameter                :: countRadii                  =7        , countInside              =5
  double precision                                       , dimension(countRadii )   :: radiusScaleFree=[0.05d0,0.25d0,0.50d0,0.90d0,1.00d0,2.00d0,4.00d0]
  double precision                                       , dimension(countRadii )   :: massReference  =[1.99539516d-02,5.24539170d-01,7.56277081d-01,9.60568714d-01,1.00000000d+00,1.29841767d+00,1.70827091d+00]
  double precision                                       , dimension(countRadii )   :: densityReference=[9.30401374d+14,4.29633206d+13,5.18009099d+12,9.83074385d+11,7.38019808d+11,1.20063254d+11,2.15253293d+10]
  double precision                                       , dimension(countRadii )   :: massUntruncated                       , massTruncated                   , &
       &                                                                               densityUntruncated                    , densityTruncated                , &
       &                                                                               gradientUntruncated                   , gradientTruncated               , &
       &                                                                               massDensityFirst
  ! The enclosed mass is interpolated (linearly in the logarithms) between tabulated radii.
  double precision                                       , parameter                :: toleranceInterpolation      =1.0d-2
  integer                                                                           :: i
  double precision                                                                  :: densityDensityFirst

  call displayVerbositySet   (verbosityLevelStandard)
  call Error_Handler_Register(                      )
  call eventsHooksInitialize (                      )
  call Unit_Tests_Begin_Group("Enzo hydrostatic mass distribution")
  allocate(massDistributionNFW_   )
  allocate(kinematicsDistribution_)
  !![
  <referenceConstruct object="massDistributionNFW_"    constructor="massDistributionNFW(mass=1.0d12,radiusVirial=0.3d0,scaleLength=3.0d-2)"/>
  <referenceConstruct object="kinematicsDistribution_" constructor="kinematicsDistributionEnzoHydrostatic(massDistributionNFW_)"           />
  !!]
  massDistributionUntruncated  => profileBuild(mass ,truncate=.false.)
  massDistributionTruncated    => profileBuild(mass ,truncate=.true. )
  massDistributionDensityFirst => profileBuild(mass ,truncate=.false.)
  massDistributionEmpty        => profileBuild(0.0d0,truncate=.false.)
  ! Evaluate the enclosed mass first in the truncated and untruncated profiles, and the density first in the other.
  coordinatesOuter   =[radiusOuter,0.0d0,0.0d0]
  densityDensityFirst=massDistributionDensityFirst%density(coordinatesOuter)
  do i=1,countRadii
     massUntruncated (i)=massDistributionUntruncated %massEnclosedBySphere(radiusScaleFree(i)*radiusOuter)
     massTruncated   (i)=massDistributionTruncated   %massEnclosedBySphere(radiusScaleFree(i)*radiusOuter)
     massDensityFirst(i)=massDistributionDensityFirst%massEnclosedBySphere(radiusScaleFree(i)*radiusOuter)
  end do
  do i=1,countRadii
     coordinates           =[radiusScaleFree(i)*radiusOuter,0.0d0,0.0d0]
     densityUntruncated (i)=massDistributionUntruncated%density              (coordinates                    )
     densityTruncated   (i)=massDistributionTruncated  %density              (coordinates                    )
     gradientUntruncated(i)=massDistributionUntruncated%densityGradientRadial(coordinates,logarithmic=.false.)
     gradientTruncated  (i)=massDistributionTruncated  %densityGradientRadial(coordinates,logarithmic=.false.)
  end do
  ! Untruncated profile.
  call Unit_Tests_Begin_Group("Untruncated")
  call Assert("enclosed mass"                                  ,massUntruncated    /mass,massReference         ,relTol=toleranceInterpolation)
  call Assert("density"                                        ,densityUntruncated      ,densityReference      ,relTol=1.0d-3                )
  call Assert("enclosed mass, if density is evaluated first"   ,massDensityFirst   /mass,massReference         ,relTol=toleranceInterpolation)
  call Assert("density at outer radius, if evaluated first"    ,densityDensityFirst     ,densityReference   (5),relTol=1.0d-3                )
  coordinates=[0.0d0,0.0d0,0.0d0]
  call Assert("density at zero radius equals that of the core" ,massDistributionUntruncated%density(coordinates),densityUntruncated(1),relTol=1.0d-10)
  coordinates=[radiusOuter,0.0d0,0.0d0]
  call Assert("density is zero if the mass is zero"            ,massDistributionEmpty      %density(coordinates),0.0d0                               )
  call Unit_Tests_End_Group()
  ! Truncated profile.
  call Unit_Tests_Begin_Group("Truncated")
  call Assert("enclosed mass is unchanged within outer radius"   ,massTruncated    (            1:countInside)/mass,massUntruncated    (1:countInside)/mass       ,relTol=1.0d-3)
  call Assert("enclosed mass is constant beyond outer radius"    ,massTruncated    (countInside+1:countRadii )/mass,spread(1.0d0,1,countRadii-countInside)        ,relTol=1.0d-3)
  call Assert("density is unchanged within outer radius"         ,densityTruncated (            1:countInside)     ,densityUntruncated (1:countInside)            ,relTol=1.0d-6)
  call Assert("density is zero beyond outer radius"              ,densityTruncated (countInside+1:countRadii )     ,spread(0.0d0,1,countRadii-countInside)                      )
  call Assert("density gradient is unchanged within outer radius",gradientTruncated(            1:countInside)     ,gradientUntruncated(1:countInside)            ,relTol=1.0d-6)
  call Assert("density gradient is zero beyond outer radius"     ,gradientTruncated(countInside+1:countRadii )     ,spread(0.0d0,1,countRadii-countInside)                      )
  call Unit_Tests_End_Group()
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  !![
  <objectDestructor name="massDistributionUntruncated" />
  <objectDestructor name="massDistributionTruncated"   />
  <objectDestructor name="massDistributionDensityFirst"/>
  <objectDestructor name="massDistributionEmpty"       />
  <objectDestructor name="kinematicsDistribution_"     />
  <objectDestructor name="massDistributionNFW_"        />
  !!]

contains

  function profileBuild(mass,truncate) result(massDistribution_)
    !!{RST
    Build an Enzo hydrostatic mass distribution of the given ``mass``, truncated at its outer radius if ``truncate`` is true.
    !!}
    implicit none
    type            (massDistributionEnzoHydrostatic), pointer       :: massDistribution_
    double precision                                 , intent(in   ) :: mass
    logical                                          , intent(in   ) :: truncate

    allocate(massDistribution_)
    !![
    <referenceConstruct object="massDistribution_" constructor="massDistributionEnzoHydrostatic(mass=mass,radiusOuter=radiusOuter,radiusScale=radiusCore,truncateAtOuterRadius=truncate)"/>
    !!]
    call massDistribution_%setKinematicsDistribution(kinematicsDistribution_)
    return
  end function profileBuild

end program Test_Mass_Distributions_Enzo_Hydrostatic
