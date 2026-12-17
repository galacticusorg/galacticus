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
Contains a program which tests the likelihood of subhalo counts computed by ``Subhalo_Counts_Log_Likelihood``.
!!}

program Test_Output_Analyses_Subhalo_Count_Likelihood
  !!{RST
  Tests ``Subhalo_Counts_Log_Likelihood``, the likelihood used by the subhalo mass function and radial distribution output
  analyses. The target is a mean count per host over :math:`n` hosts, and the likelihood is that of the total count over those
  hosts, which follows a negative binomial distribution with :math:`r=n/s^2` and :math:`p=1/(1+s^2\mu)`. Reference values were
  computed independently using ``scipy.stats.nbinom.logpmf(N,n/s**2,1/(1+s**2*mu))+0.5*log(2*pi*var)`` summed over bins, with
  :math:`\mathrm{var}=N_\mathrm{eff}(1+s^2N_\mathrm{eff}/n)` and :math:`N_\mathrm{eff}=\mathrm{max}(1,N)`, for :math:`s=0.18`.
  (That the sum of :math:`n` single-host counts follows this distribution was also checked by direct convolution.) Cases are:

  * a target averaged over 47 hosts, including bins with mean counts well below one per host (which the previous, single-host
    likelihood rounded to the nearest integer);
  * a target from a single host;
  * an empty model bin with a non-zero target (which uses a model mean of :math:`1/(2m)`, unless empty model bins are ignored),
    and with a zero target (which contributes nothing).

  Except where stated, the number of model hosts, :math:`m`, is made so large that the model's own sampling variance (included
  through a factor :math:`1+n/m` in the variance) is negligible. The effect of a finite :math:`m` is tested in
  ``tests.subhalo_counts_likelihood``.
  !!}
  use :: Display                       , only : displayVerbositySet          , verbosityLevelStandard
  use :: Error                         , only : Error_Handler_Register
  use :: Output_Analyses_Subhalo_Counts, only : Subhalo_Counts_Log_Likelihood
  use :: Unit_Tests                    , only : Assert                       , Unit_Tests_Begin_Group, Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  double precision, parameter :: scatterFractional=0.18d00, toleranceRelative =1.0d-9, &
       &                         countHostsModel  =1.00d12, countHostsModelFew=1.0d+2

  call displayVerbositySet   (verbosityLevelStandard)
  call Error_Handler_Register(                      )
  call Unit_Tests_Begin_Group("Subhalo count likelihood")
  call Assert(                                                                                                                                                                                     &
       &      'mean over 47 hosts'                                                                                                                                                               , &
       &      Subhalo_Counts_Log_Likelihood([31.0d0,0.5d0,2.0d0,0.02d0],[1466.0d0/47.0d0,20.0d0/47.0d0,94.0d0/47.0d0,0.0d0],47,countHostsModel,scatterFractional   ,ignoreEmptyModelBins=.false.), &
       &      -3.098592433536261d-01                                                                                                                                                             , &
       &      relTol=toleranceRelative                                                                                                                                                             &
       &     )
  call Assert(                                                                                                                                                                                     &
       &      'single host'                                                                                                                                                                      , &
       &      Subhalo_Counts_Log_Likelihood([2.5d0,0.1d0],[3.0d0,0.0d0]                                                    , 1,countHostsModel,scatterFractional   ,ignoreEmptyModelBins=.false.), &
       &      +7.638894694204973d-01                                                                                                                                                             , &
       &      relTol=toleranceRelative                                                                                                                                                             &
       &     )
  call Assert(                                                                                                                                                                                     &
       &      'empty model bin, non-zero target'                                                                                                                                                 , &
       &      Subhalo_Counts_Log_Likelihood([0.0d0                   ,1.0d0],[1.0d0/34.0d0,5.0d0/34.0d0]                   ,34,countHostsModelFew,scatterFractional,ignoreEmptyModelBins=.false.), &
       &      Subhalo_Counts_Log_Likelihood([0.5d0/countHostsModelFew,1.0d0],[1.0d0/34.0d0,5.0d0/34.0d0]                   ,34,countHostsModelFew,scatterFractional,ignoreEmptyModelBins=.false.), &
       &      relTol=1.0d-12                                                                                                                                                                       &
       &     )
  call Assert(                                                                                                                                                                                     &
       &      'empty model bin, non-zero target, ignored'                                                                                                                                        , &
       &      Subhalo_Counts_Log_Likelihood([0.0d0,1.0d0],[1.0d0/34.0d0,5.0d0/34.0d0]                                      ,34,countHostsModel,scatterFractional   ,ignoreEmptyModelBins=.true. ), &
       &      -1.904038553301292d+01                                                                                                                                                             , &
       &      relTol=toleranceRelative                                                                                                                                                             &
       &     )
  call Assert(                                                                                                                                                                                     &
       &      'empty model bin, zero target'                                                                                                                                                     , &
       &      Subhalo_Counts_Log_Likelihood([0.0d0,1.0d0],[0.0d0,5.0d0/34.0d0]                                             ,34,countHostsModel,scatterFractional   ,ignoreEmptyModelBins=.false.), &
       &      -1.904038553301292d+01                                                                                                                                                             , &
       &      relTol=toleranceRelative                                                                                                                                                             &
       &     )
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Test_Output_Analyses_Subhalo_Count_Likelihood
