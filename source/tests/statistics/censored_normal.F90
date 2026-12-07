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
Contains a program that tests estimation of the mean of a normally-distributed sample which includes upper and lower limits.
!!}

program Tests_Statistics_Censored_Normal
  !!{RST
  Tests estimation of the mean of a normally-distributed sample which includes upper and lower limits.
  !!}
  use :: Display                   , only : displayVerbositySet , verbosityLevelStandard
  use :: Statistics_Censored_Normal, only : Censored_Normal_Mean
  use :: Unit_Tests                , only : Assert              , Unit_Tests_Begin_Group, Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  double precision, dimension(0) :: none
  double precision               :: mean, varianceMean

  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Censored normal mean")
  ! With no limits, the mean and its variance are the sample mean and the sample variance (with N-1) divided by N.
  call Censored_Normal_Mean([1.0d0,1.5d0,0.7d0,1.2d0,0.9d0],none,none,mean,varianceMean)
  call Assert('no limits: mean'           ,[mean,varianceMean],[1.06d0,0.0186d0],relTol=1.0d-12)
  ! With a single value, and no limits, the variance of the mean is undefined, and is returned as zero.
  call Censored_Normal_Mean([0.3d0],none,none,mean,varianceMean)
  call Assert('single value: mean'        ,[mean,varianceMean],[0.3d0,0.0d0]    ,absTol=1.0d-15)
  ! With limits, compare to an independent calculation, which maximized the likelihood in the parameters (μ, log s) using
  ! scipy.optimize.minimize (Nelder-Mead followed by BFGS), and found the variance of μ from a finite-difference Hessian of the
  ! negative log-likelihood in (μ, s) (steps of 10⁻⁴ s), multiplied by N/(N-1). That calculation is converged to about 10⁻⁸ in μ and
  ! 10⁻⁶ in its variance, so the tolerances here are set accordingly. The first sample is log₁₀ of the measured velocity dispersions (in
  ! km/s), and of the largest upper limits, of the galaxies in the lowest stellar mass bin (10^2.5-10^3.5 M☉) of the
  ! localGroupMassVelocityDispersionRelation analysis.
  call Censored_Normal_Mean(                                                                                                                   &
       &                    [0.322219294734d0,0.079181246048d0,0.633468455580d0,0.690196080029d0,0.732393759823d0,0.934498451244d0, &
       &                     0.556302500767d0,1.021189299070d0,0.672097857936d0                                                     ], &
       &                    [0.892094602690d0,0.301029995664d0,0.531478917042d0,0.342422680822d0,0.544068044350d0                   ], &
       &                    none                                                                                                     , &
       &                    mean                                                                                                     , &
       &                    varianceMean                                                                                               &
       &                   )
  call Assert('upper limits: mean'        ,mean        ,0.4881358670d0  ,relTol=1.0d-6)
  call Assert('upper limits: variance'    ,varianceMean,9.7568977d-03   ,relTol=1.0d-5)
  call Censored_Normal_Mean([0.2d0,-0.3d0,0.5d0,0.1d0,-0.1d0,0.4d0],[-0.5d0,0.0d0],[0.6d0],mean,varianceMean)
  call Assert('upper and lower limits: mean'    ,mean        ,0.0602761417d0  ,relTol=1.0d-6)
  call Assert('upper and lower limits: variance',varianceMean,3.1366293d-02   ,relTol=1.0d-5)
  ! End unit tests.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Tests_Statistics_Censored_Normal
