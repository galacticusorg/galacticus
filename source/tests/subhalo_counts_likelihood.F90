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
Contains a program to test the likelihood of subhalo counts.
!!}

program Test_Subhalo_Counts_Likelihood
  !!{RST
  Tests the likelihood of subhalo counts, ``Subhalo_Counts_Log_Likelihood()``. Three properties are tested:

  * as the number of model hosts becomes large, the likelihood must be that of the sum of :math:`n` independent negative binomial
    counts, computed here directly from the probability mass function;
  * for a finite number of model hosts, :math:`m`, the distribution implied by the likelihood (after removing its
    de-normalization term) must be normalized, with mean :math:`n\mu` and variance :math:`n\mu(1+s^2\mu)(1+n/m)`, found here by
    summing over all target counts;
  * a bin in which the model count is zero must give the likelihood for a model mean of :math:`1/(2m)` when the target count is
    non-zero, and must contribute nothing when the target count is zero or empty model bins are ignored.
  !!}
  use :: Display                       , only : displayVerbositySet          , verbosityLevelStandard
  use :: Numerical_Constants_Math      , only : Pi
  use :: Output_Analyses_Subhalo_Counts, only : Subhalo_Counts_Log_Likelihood
  use :: Unit_Tests                    , only : Assert                       , Unit_Tests_Begin_Group, Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  ! Fractional scatter, number of target hosts, model mean count per host, and number of model hosts.
  double precision, parameter :: scatterFractional=0.18d0, countMean            =2.3d00, &
       &                         countHostsModel  =8.0d0 , countHostsLarge      =1.0d12
  integer         , parameter :: countHostsTarget =5     , countTotalMaximum    =400
  double precision            :: logLikelihood           , logLikelihoodExpected       , &
       &                         probability             , probabilityTotal            , &
       &                         countTotalMean          , countTotalMeanSquared       , &
       &                         varianceExpected        , countMeanFloor
  integer                     :: countTotal

  call displayVerbositySet   (verbosityLevelStandard                   )
  call Unit_Tests_Begin_Group("Subhalo counts likelihood"              )
  ! Large number of model hosts: compare with the sum of independent negative binomial counts.
  countTotal           =7
  logLikelihood        =Subhalo_Counts_Log_Likelihood([countMean],[dble(countTotal)/dble(countHostsTarget)],countHostsTarget,countHostsLarge,scatterFractional,.false.)
  logLikelihoodExpected=+logProbabilityNegativeBinomial(countTotal,1.0d0/(1.0d0+scatterFractional**2*countMean),dble(countHostsTarget)/scatterFractional**2) &
       &                +logDenormalization            (countTotal,countHostsLarge                                                                         )
  call Assert('large number of model hosts gives the sum of negative binomial counts',logLikelihood,logLikelihoodExpected,relTol=1.0d-9)
  ! Finite number of model hosts: find the moments of the implied distribution.
  probabilityTotal     =0.0d0
  countTotalMean       =0.0d0
  countTotalMeanSquared=0.0d0
  do countTotal=0,countTotalMaximum
     probability          =exp(                                                                                                                                                 &
          &                    +Subhalo_Counts_Log_Likelihood([countMean],[dble(countTotal)/dble(countHostsTarget)],countHostsTarget,countHostsModel,scatterFractional,.false.) &
          &                    -logDenormalization           (countTotal,countHostsModel)                                                                                       &
          &                   )
     probabilityTotal     =probabilityTotal     +probability
     countTotalMean       =countTotalMean       +probability*dble(countTotal)
     countTotalMeanSquared=countTotalMeanSquared+probability*dble(countTotal)**2
  end do
  varianceExpected=+dble(countHostsTarget)*countMean           &
       &           *(1.0d0+scatterFractional**2*countMean)     &
       &           *(1.0d0+dble(countHostsTarget)/countHostsModel)
  call Assert('implied distribution is normalized'                ,probabilityTotal                           ,1.0d0                           ,relTol=1.0d-9)
  call Assert('implied distribution has the model mean'           ,countTotalMean                             ,dble(countHostsTarget)*countMean,relTol=1.0d-9)
  call Assert('implied distribution includes the model variance'  ,countTotalMeanSquared-countTotalMean**2    ,varianceExpected                ,relTol=1.0d-9)
  ! Empty model bins.
  countTotal    =3
  countMeanFloor=0.5d0/countHostsModel
  logLikelihood        =Subhalo_Counts_Log_Likelihood([0.0d0         ],[dble(countTotal)/dble(countHostsTarget)],countHostsTarget,countHostsModel,scatterFractional,.false.)
  logLikelihoodExpected=Subhalo_Counts_Log_Likelihood([countMeanFloor],[dble(countTotal)/dble(countHostsTarget)],countHostsTarget,countHostsModel,scatterFractional,.false.)
  call Assert('empty model bin uses a mean of 1/(2m)'                         ,logLikelihood,logLikelihoodExpected,relTol=1.0d-12)
  logLikelihood        =Subhalo_Counts_Log_Likelihood([0.0d0         ],[dble(countTotal)/dble(countHostsTarget)],countHostsTarget,countHostsModel,scatterFractional,.true. )
  call Assert('empty model bin is ignored when requested'                     ,logLikelihood,0.0d0                ,absTol=0.0d0  )
  logLikelihood        =Subhalo_Counts_Log_Likelihood([0.0d0         ],[0.0d0                                  ],countHostsTarget,countHostsModel,scatterFractional,.false.)
  call Assert('empty model bin with an empty target bin contributes nothing'  ,logLikelihood,0.0d0                ,absTol=0.0d0  )
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()

contains

  double precision function logProbabilityNegativeBinomial(count,probabilitySuccess,countFailures)
    !!{RST
    Return the logarithm of the probability of ``count`` successes before ``countFailures`` failures with success probability
    ``probabilitySuccess``, computed directly from the probability mass function.
    !!}
    implicit none
    integer         , intent(in   ) :: count
    double precision, intent(in   ) :: probabilitySuccess, countFailures

    logProbabilityNegativeBinomial=+log_gamma(dble(count)+countFailures)        &
         &                         -log_gamma(            countFailures)        &
         &                         -log_gamma(dble(count)+1.0d0        )        &
         &                         +countFailures*log(      probabilitySuccess) &
         &                         +dble(count)  *log(1.0d0-probabilitySuccess)
    return
  end function logProbabilityNegativeBinomial

  double precision function logDenormalization(countTotal,countHostsModel)
    !!{RST
    Return the de-normalization term added to the log-likelihood of each bin.
    !!}
    implicit none
    integer         , intent(in   ) :: countTotal
    double precision, intent(in   ) :: countHostsModel
    double precision                :: countEffective

    countEffective    =dble(max(1,countTotal))
    logDenormalization=+0.5d0                                                                   &
         &             *log(                                                                    &
         &                  +2.0d0                                                              &
         &                  *Pi                                                                 &
         &                  *countEffective                                                     &
         &                  *(1.0d0+scatterFractional**2*countEffective/dble(countHostsTarget)) &
         &                  *(1.0d0+dble(countHostsTarget)/countHostsModel)                     &
         &                 )
    return
  end function logDenormalization

end program Test_Subhalo_Counts_Likelihood
