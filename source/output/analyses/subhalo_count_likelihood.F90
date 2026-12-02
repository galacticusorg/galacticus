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
Contains a module which implements the likelihood of subhalo counts used by output analyses of subhalo distributions.
!!}

module Output_Analyses_Subhalo_Counts
  !!{RST
  Implements the likelihood of subhalo counts used by output analyses of subhalo distributions.
  !!}
  private
  public :: Subhalo_Counts_Log_Likelihood

contains

  double precision function Subhalo_Counts_Log_Likelihood(countMean,countMeanTarget,countHostsTarget,negativeBinomialScatterFractional,ignoreEmptyModelBins) result(logLikelihood)
    !!{RST
    Return the log-likelihood of target subhalo counts in a set of bins, given the model mean counts per host, ``countMean``. The
    target, ``countMeanTarget``, is the mean count per host over :math:`n=`\ ``countHostsTarget`` hosts, so that :math:`N=n
    \bar{N}_\mathrm{target}` in each bin is the integer total count over those hosts.

    The number of subhalos in a bin in a single host is assumed to follow a negative binomial distribution
    :cite:p:`boylan-kolchin_theres_2010`, with mean :math:`\mu` (the model mean count per host) and variance :math:`\mu (1 + s^2
    \mu)`, where :math:`s=`\ ``negativeBinomialScatterFractional`` is the fractional scatter relative to Poisson. That is, the
    number of successes before :math:`r=1/s^2` failures, with success probability :math:`p=1/(1+s^2\mu)`. The sum of :math:`n`
    independent such counts follows a negative binomial distribution with the same :math:`p` and :math:`r=n/s^2`, so the
    likelihood of the total count, :math:`N`, is evaluated exactly from that distribution.

    Each bin's log-likelihood is "de-normalized" by adding :math:`\frac{1}{2}\log(2\pi\sigma^2)` (the normalization term of the
    corresponding normal distribution), where :math:`\sigma^2 = N_\mathrm{eff} (1 + s^2 N_\mathrm{eff}/n)` is the variance of
    the total count with mean :math:`N_\mathrm{eff}=\mathrm{max}(1,N)`. This allows :math:`-\log\mathcal{L}` to be used as a
    metric for significant shifts in model results, without changing the relative likelihood of models (as it is independent of
    the model).

    Bins in which the model count is zero are ignored if ``ignoreEmptyModelBins`` is true. Otherwise, if the target count in
    such a bin is non-zero, the likelihood is impossible.
    !!}
    use :: Error                            , only : Error_Report
    use :: ISO_Varying_String               , only : var_str                                       , varying_string, operator(//)
    use :: Models_Likelihoods_Constants     , only : logImpossible
    use :: Numerical_Constants_Math         , only : Pi
    use :: Statistics_Distributions_Discrete, only : distributionFunctionDiscrete1DNegativeBinomial
    use :: String_Handling                  , only : operator(//)
    implicit none
    double precision                                                , intent(in   ), dimension(:) :: countMean                        , countMeanTarget
    integer                                                         , intent(in   )               :: countHostsTarget
    double precision                                                , intent(in   )               :: negativeBinomialScatterFractional
    logical                                                         , intent(in   )               :: ignoreEmptyModelBins
    ! Tolerance used in checking that the target total count in each bin is an integer.
    double precision                                                , parameter                   :: toleranceInteger                 =1.0d-6
    type            (distributionFunctionDiscrete1DNegativeBinomial)                              :: distribution
    integer                                                                                       :: i                                , countTotalTarget
    double precision                                                                              :: countTotalTargetReal             , countEffective    , &
         &                                                                                           variance                         , probabilitySuccess, &
         &                                                                                           countFailures
    character       (len=32                                        )                              :: label
    type            (varying_string                                )                              :: message

    if (size(countMeanTarget) /= size(countMean)) call Error_Report('model and target counts must have the same number of bins'//{introspection:location})
    if (countHostsTarget      <  1              ) call Error_Report('number of target hosts must be positive'                  //{introspection:location})
    countFailures=+dble(countHostsTarget                 ) &
         &        /     negativeBinomialScatterFractional**2
    logLikelihood=+0.0d0
    do i=1,size(countMean)
       ! Find the total count in the target over all hosts.
       countTotalTargetReal=+dble(countHostsTarget   ) &
            &               *     countMeanTarget (i)
       countTotalTarget    =nint(countTotalTargetReal)
       if (abs(countTotalTargetReal-dble(countTotalTarget)) > toleranceInteger*max(1.0d0,countTotalTargetReal)) then
          write (label,'(e16.10)') countMeanTarget(i)
          message=var_str('target mean count per host (')//trim(adjustl(label))//') in bin '//i//' is not a multiple of 1/'//countHostsTarget//' - it should be the mean over the number of hosts given in the target'
          call Error_Report(message//{introspection:location})
       end if
       if (countMean(i) <= 0.0d0) then
          if (ignoreEmptyModelBins) cycle
          if (countTotalTarget > 0) then
             logLikelihood=logImpossible
             return
          end if
       else
          countEffective    =+dble(max(1,countTotalTarget))
          variance          =+      countEffective                         &
               &             *(                                            &
               &               +1.0d0                                      &
               &               +negativeBinomialScatterFractional**2       &
               &               *countEffective                             &
               &               /dble(countHostsTarget)                     &
               &              )
          probabilitySuccess=+1.0d0                                        &
               &             /(                                            &
               &               +1.0d0                                      &
               &               +negativeBinomialScatterFractional**2       &
               &               *countMean(i)                               &
               &              )
          distribution      = distributionFunctionDiscrete1DNegativeBinomial(probabilitySuccess,countFailures)
          logLikelihood     =+logLikelihood                                         &
               &             +distribution%massLogarithmic(countTotalTarget)        &
               &             +0.5d0                                                 &
               &             *log(                                                  &
               &                  +2.0d0                                            &
               &                  *Pi                                               &
               &                  *variance                                         &
               &                 )
       end if
    end do
    return
  end function Subhalo_Counts_Log_Likelihood

end module Output_Analyses_Subhalo_Counts
