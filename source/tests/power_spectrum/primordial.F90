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
Contains a program that tests primordial power spectrum calculations.
!!}

program Tests_Power_Spectrum_Primordial
  !!{RST
  Tests primordial power spectrum calculations.
  !!}
  use :: Display                 , only : displayVerbositySet                     , verbosityLevelStandard
  use :: Numerical_Constants_Math, only : Pi
  use :: Power_Spectra_Primordial, only : powerSpectrumPrimordialCosmologicalCube , powerSpectrumPrimordialPiecewisePowerLaw, powerSpectrumPrimordialPowerLaw
  use :: Unit_Tests              , only : Assert                                  , Unit_Tests_Begin_Group, Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  type            (powerSpectrumPrimordialPiecewisePowerLaw), pointer                 :: powerSpectrumPrimordial_
  type            (powerSpectrumPrimordialPowerLaw         ), pointer                 :: powerSpectrumPrimordialPowerLaw_
  type            (powerSpectrumPrimordialCosmologicalCube ), pointer                 :: powerSpectrumPrimordialCosmologicalCube_
  double precision                                          , parameter, dimension(4) :: wavenumbersCube                         =[1.2d0,1.5d0,1.6d0,1.7d0]
  double precision                                          , parameter               :: tolerance                               =1.0d-6                    , stepLogarithmic                =1.0d-4
  double precision                                          , parameter, dimension(4) :: wavenumbers                             =[0.1d0,3.0d0,5.0d0,20.0d0]
  double precision                                                     , dimension(4) :: logarithmicDerivative                                              , logarithmicDerivativeNumerical
  integer                                                                             :: i

  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Primordial power spectra")
  ! Test that index is correct.
  allocate(powerSpectrumPrimordial_)
  !![
  <referenceConstruct object="powerSpectrumPrimordial_">
   <constructor>
     powerSpectrumPrimordialPiecewisePowerLaw(                                                &amp;
      &amp;                                   index_             =[0.900d0,0.950d0, 1.000d0], &amp;
      &amp;                                   running            =[0.000d0,0.000d0, 0.000d0], &amp;
      &amp;                                   runningRunning     =[0.000d0,0.000d0, 0.000d0], &amp;
      &amp;                                   wavenumberReference=[        1.000d0,10.000d0]  &amp;
      &amp;                                  )
   </constructor>
  </referenceConstruct>
  !!]
  call Assert(                                                                                                                                                                         &
       &      'dlnPₚ/dlnk(k) = nₛ(k)'                                                                                                                                                , &
       &      [powerSpectrumPrimordial_%logarithmicDerivative(0.50d0),powerSpectrumPrimordial_%logarithmicDerivative(3.00d0),powerSpectrumPrimordial_%logarithmicDerivative(20.00d0)], &
       &      [                                               0.90d0 ,                                               0.95d0 ,                                                1.00d0 ], &
       &      relTol=1.0d-6                                                                                                                                                            &
       &     )
  !![
  <objectDestructor name="powerSpectrumPrimordial_"/>
  !!]
  ! Test that power spectrum is continuous.
  allocate(powerSpectrumPrimordial_)
  !![
  <referenceConstruct object="powerSpectrumPrimordial_">
   <constructor>
     powerSpectrumPrimordialPiecewisePowerLaw(                                                &amp;
      &amp;                                   index_             =[0.900d0,0.950d0, 1.000d0], &amp;
      &amp;                                   running            =[0.020d0,0.010d0, 0.000d0], &amp;
      &amp;                                   runningRunning     =[0.005d0,0.003d0, 0.000d0], &amp;
      &amp;                                   wavenumberReference=[        1.000d0,10.000d0]  &amp;
      &amp;                                  )
   </constructor>
  </referenceConstruct>
  !!]
  call Assert(                                                                                                                    &
       &      'Pₚ(k) continuous'                                                                                                , &
       &      [powerSpectrumPrimordial_%power(1.0d0*(1.0d0-tolerance)),powerSpectrumPrimordial_%power(10.0d0*(1.0d0-tolerance))], &
       &      [powerSpectrumPrimordial_%power(1.0d0*(1.0d0+tolerance)),powerSpectrumPrimordial_%power(10.0d0*(1.0d0+tolerance))], &
       &      relTol=2.0d0*tolerance                                                                                              &
       &     )
  ! Test that the logarithmic derivative matches a numerical derivative of the power spectrum when the index runs.
  do i=1,size(wavenumbers)
     logarithmicDerivativeNumerical(i)=+(                                                                           &
          &                              +log(powerSpectrumPrimordial_%power(wavenumbers(i)*exp(+stepLogarithmic))) &
          &                              -log(powerSpectrumPrimordial_%power(wavenumbers(i)*exp(-stepLogarithmic))) &
          &                             )                                                                           &
          &                            /2.0d0                                                                       &
          &                            /stepLogarithmic
     logarithmicDerivative         (i)=+powerSpectrumPrimordial_%logarithmicDerivative(wavenumbers(i))
  end do
  call Assert(                                &
       &      'dlnPₚ/dlnk(k) with running'  , &
       &      logarithmicDerivative         , &
       &      logarithmicDerivativeNumerical, &
       &      relTol=1.0d-6                   &
       &     )
  !![
  <objectDestructor name="powerSpectrumPrimordial_"/>
  !!]
  ! Test that the logarithmic derivative of the cosmological cube power spectrum matches a numerical derivative of the power
  ! spectrum. The cube length is chosen such that the minimum wavenumber is 1, so the test wavenumbers span both the
  ! 1 < k/k_min < √2 and √2 < k/k_min < √3 regimes.
  allocate(powerSpectrumPrimordialPowerLaw_        )
  allocate(powerSpectrumPrimordialCosmologicalCube_)
  !![
  <referenceConstruct object="powerSpectrumPrimordialPowerLaw_">
   <constructor>
     powerSpectrumPrimordialPowerLaw        (                                                           &amp;
      &amp;                                  index_                  =1.0d0                           , &amp;
      &amp;                                  running                 =0.0d0                           , &amp;
      &amp;                                  runningRunning          =0.0d0                           , &amp;
      &amp;                                  wavenumberReference     =1.0d0                           , &amp;
      &amp;                                  runningSmallScalesOnly  =.false.                           &amp;
      &amp;                                 )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumPrimordialCosmologicalCube_">
   <constructor>
     powerSpectrumPrimordialCosmologicalCube(                                                           &amp;
      &amp;                                  lengthCube              =2.0d0*Pi                        , &amp;
      &amp;                                  wavenumberMinimumFactor =1.0d0                           , &amp;
      &amp;                                  powerSpectrumPrimordial_=powerSpectrumPrimordialPowerLaw_  &amp;
      &amp;                                 )
   </constructor>
  </referenceConstruct>
  !!]
  do i=1,size(wavenumbersCube)
     logarithmicDerivativeNumerical(i)=+(                                                                                               &
          &                              +log(powerSpectrumPrimordialCosmologicalCube_%power(wavenumbersCube(i)*exp(+stepLogarithmic))) &
          &                              -log(powerSpectrumPrimordialCosmologicalCube_%power(wavenumbersCube(i)*exp(-stepLogarithmic))) &
          &                             )                                                                                               &
          &                            /2.0d0                                                                                           &
          &                            /stepLogarithmic
     logarithmicDerivative         (i)=+powerSpectrumPrimordialCosmologicalCube_%logarithmicDerivative(wavenumbersCube(i))
  end do
  call Assert(                                         &
       &      'dlnPₚ/dlnk(k) for a cosmological cube', &
       &      logarithmicDerivative                  , &
       &      logarithmicDerivativeNumerical         , &
       &      relTol=1.0d-6                            &
       &     )
  !![
  <objectDestructor name="powerSpectrumPrimordialCosmologicalCube_"/>
  <objectDestructor name="powerSpectrumPrimordialPowerLaw_"        />
  !!]
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Tests_Power_Spectrum_Primordial
