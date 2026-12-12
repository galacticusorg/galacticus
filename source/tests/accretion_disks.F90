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

!!{RST
Contains a program to test accretion disk functions.
!!}

!+ Contributions to this file made by: Andrew Benson, Claude.

program Test_Accretion_Disks
  !!{RST
  Tests of accretion disk functions. The expected :term:`ADAF` jet power efficiencies were computed using an independent
  implementation of the :cite:t:`benson_maximum_2009` model (``bensonBabul2009_galacticusAlpha.py`` in the `galacticusDevTools
  <https://github.com/galacticusorg/galacticusDevTools>`_ repository) with the :math:`\alpha(j)` fitting functions used by
  Galacticus and the Kerr metric factor :math:`\mathcal{A}=1+j^2/r^2+2j^2/r^3`. The expected spin-up rates, :math:`\mathrm{d}j/\mathrm{d}\ln
  M`, are from the same implementation, with the angular momentum of the accreted material evaluated at the :term:`ISCO`, and
  with the rotational energy extracted from the black hole reduced by the factor that limits the jet efficiency to
  ``[efficiencyJetMaximum]`` (which applies for :math:`j \gtrsim 0.969`). The expected efficiencies for a fixed viscosity
  parameter, :math:`\alpha=0.1`, were computed using the same independent implementation (``bensonBabul2009.py``, with
  ``alpha=0.1``). The radiative efficiency of the Eddington-limited disk is checked for each type of disk component requested.
  !!}
  use :: Accretion_Disks             , only : accretionDisksADAF            , adafEnergyPureADAF    , adafFieldEnhancementExponential, adafRadiativeEfficiencyTypeFixed, &
          &                                   adafViscosityFit              , adafViscosityFixed    , accretionDisksEddingtonLimited , accretionDiskTypeAny            , &
          &                                   accretionDiskTypeThin         , accretionDiskTypeADAF
  use :: Display                     , only : displayVerbositySet           , verbosityLevelStandard
  use :: Galacticus_Nodes            , only : nodeComponentBlackHoleStandard
  use :: Numerical_Constants_Physical, only : speedLight
  use :: Numerical_Constants_Prefixes, only : kilo
  use :: Unit_Tests                  , only : Assert                        , Unit_Tests_Begin_Group, Unit_Tests_End_Group           , Unit_Tests_Finish               , &
          &                                   compareEquals
  implicit none
  double precision                                , dimension(6) :: spin                 =[0.0000d+0,0.2000d+0,0.4000d+0,0.6000d+0,0.8000d+0,0.9500d+0]
  double precision                                , dimension(6) :: jetPowerExpected     =[2.9928d-3,4.0715d-3,7.5336d-3,1.9602d-2,5.6359d-2,4.2037d-1]
  double precision                                , dimension(6) :: jetPowerFixedExpected=[6.8812d-4,1.2853d-3,3.1617d-3,8.1174d-3,2.4564d-2,2.0189d-1]
  double precision                                , dimension(6) :: jetPower                                                                           , viscosityParameter
  double precision                                , dimension(5) :: spinRate             =[0.6000d+0,0.9500d+0,0.9700d+0,0.9900d+0,0.9980d+0]
  double precision                                , dimension(5) :: spinUpExpected       =[1.35974d+0,-0.43903d+0,-1.50785d+0,-1.16135d+0,-0.880847d+0]
  double precision                                , dimension(5) :: spinUp
  double precision                                , dimension(3) :: jetPowerCapped
  type            (accretionDisksADAF            )               :: accretionDisk                                                                      , accretionDiskFixed
  type            (accretionDisksEddingtonLimited)               :: accretionDiskEddingtonLimited
  type            (nodeComponentBlackHoleStandard)               :: blackHole
  integer                                                        :: i

  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)

  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Accretion disks")
  ! Build an accretion disk.
  accretionDisk=accretionDisksADAF(                                                       &
       &                                                adafEnergyPureADAF              , &
       &                                                adafFieldEnhancementExponential , &
       &                                                adafRadiativeEfficiencyTypeFixed, &
       &                                                adafViscosityFit                , &
       &                           efficiencyJetMaximum=2.000d0                         , &
       &                           efficiencyRadiation =0.010d0                         , &
       &                           adiabaticIndex      =1.444d0                           &
       &                          )
  ! Compute jet power efficiency.
  do i=1,size(spin)
     call blackHole%massSet(  1.0d0)
     call blackHole%spinSet(spin(i))
     jetPower(i)=accretionDisk%powerJet(blackHole,accretionRateMass=1.0d0)/(speedLight/kilo)**2
  end do
  ! Test jet power efficiency.
  call Assert("Jet power efficiency vs. spin [ADAF]" ,jetPower,jetPowerExpected,compareEquals,relTol=1.0d-3)
  ! Compute spin-up rates (dj/dln M, since the black hole mass and accretion rate are both unity).
  do i=1,size(spinRate)
     call blackHole%massSet(      1.0d0)
     call blackHole%spinSet(spinRate(i))
     spinUp(i)=accretionDisk%rateSpinUp(blackHole,accretionRateMass=1.0d0)
     if (i > 2) jetPowerCapped(i-2)=accretionDisk%powerJet(blackHole,accretionRateMass=1.0d0)/(speedLight/kilo)**2
  end do
  ! Test spin-up rates, including those where the jet efficiency (and so the spin-down due to rotational energy extraction) is
  ! limited.
  call Assert("Spin-up rate vs. spin [ADAF]"                   ,spinUp        ,spinUpExpected     ,compareEquals,relTol=1.0d-3)
  call Assert("Jet power efficiency limited to maximum [ADAF]" ,jetPowerCapped,[2.0d0,2.0d0,2.0d0],compareEquals,relTol=1.0d-6)
  ! Build an accretion disk with a fixed viscosity parameter.
  accretionDiskFixed=accretionDisksADAF(                                                       &
       &                                                     adafEnergyPureADAF              , &
       &                                                     adafFieldEnhancementExponential , &
       &                                                     adafRadiativeEfficiencyTypeFixed, &
       &                                                     adafViscosityFixed              , &
       &                                efficiencyJetMaximum=2.000d0                         , &
       &                                efficiencyRadiation =0.010d0                         , &
       &                                adiabaticIndex      =1.444d0                         , &
       &                                viscosityAlpha      =0.100d0                           &
       &                               )
  ! Compute the viscosity parameter and jet power efficiency.
  do i=1,size(spin)
     call blackHole%massSet(  1.0d0)
     call blackHole%spinSet(spin(i))
     viscosityParameter(i)=accretionDiskFixed%viscosityParameter(spin(i))
     jetPower          (i)=accretionDiskFixed%powerJet          (blackHole,accretionRateMass=1.0d0)/(speedLight/kilo)**2
  end do
  ! Test viscosity parameter and jet power efficiency.
  call Assert("Viscosity parameter vs. spin [ADAF, fixed α]" ,viscosityParameter,spread(0.1d0,1,size(spin)),compareEquals,relTol=1.0d-6)
  call Assert("Jet power efficiency vs. spin [ADAF, fixed α]",jetPower          ,jetPowerFixedExpected     ,compareEquals,relTol=1.0d-3)
  ! Build an Eddington-limited accretion disk, and test its radiative efficiency for each type of disk component requested. This
  ! disk is radiatively efficient (i.e. thin), so it has no ADAF component.
  accretionDiskEddingtonLimited=accretionDisksEddingtonLimited(efficiencyRadiation=0.1d0,efficiencyJet=2.0d0)
  call blackHole%massSet(1.0d0)
  call blackHole%spinSet(0.0d0)
  call Assert("Radiative efficiency [Eddington-limited, default]",accretionDiskEddingtonLimited%efficiencyRadiative(blackHole,1.0d0                      ),0.1d0,compareEquals,relTol=1.0d-12)
  call Assert("Radiative efficiency [Eddington-limited, any]"    ,accretionDiskEddingtonLimited%efficiencyRadiative(blackHole,1.0d0,accretionDiskTypeAny ),0.1d0,compareEquals,relTol=1.0d-12)
  call Assert("Radiative efficiency [Eddington-limited, thin]"   ,accretionDiskEddingtonLimited%efficiencyRadiative(blackHole,1.0d0,accretionDiskTypeThin),0.1d0,compareEquals,relTol=1.0d-12)
  call Assert("Radiative efficiency [Eddington-limited, ADAF]"   ,accretionDiskEddingtonLimited%efficiencyRadiative(blackHole,1.0d0,accretionDiskTypeADAF),0.0d0,compareEquals,absTol=1.0d-12)
  ! End the unit testing.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish()
end program Test_Accretion_Disks
