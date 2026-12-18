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

program Tests_Merger_Tree_Branching_Constraint_Conditioned
  !!{RST
  Tests of the merger tree branching probability class which conditions a branch on reaching a specified progenitor. These use a
  critical density universe and an :math:`n=-1` power spectrum filtered with a sharp :math:`k`-space window function, for which
  :math:`S(M) \propto M^{-2/3}`, together with the analytic first crossing rate for a constant barrier. The reference rates are
  computed here directly from those analytic forms, per unit critical overdensity scaled to the present day, and so do not rely on
  the conversions made within the class being tested.
  !!}
  use, intrinsic :: ISO_C_Binding                       , only : c_long
  use            :: Cosmological_Density_Field          , only : cosmologicalMassVarianceFilteredPower                       , &
  &                                                              criticalOverdensitySphericalCollapseClsnlssMttrCsmlgclCnstnt
  use            :: Cosmology_Functions                 , only : cosmologyFunctionsMatterLambda
  use            :: Cosmology_Parameters                , only : cosmologyParametersSimple
  use            :: Dark_Matter_Particles               , only : darkMatterParticleCDM
  use            :: Display                             , only : displayVerbositySet                                         , &
  &                                                              verbosityLevelWorking
  use            :: Error                               , only : Error_Handler_Register
  use            :: Events_Hooks                        , only : eventsHooksInitialize
  use            :: Excursion_Sets_Barriers             , only : excursionSetBarrierCriticalOverdensity
  use            :: Excursion_Sets_First_Crossings      , only : excursionSetFirstCrossingLinearBarrier
  use            :: Galacticus_Nodes                    , only : mergerTree                                                  , &
  &                                                              treeNode
  use            :: Linear_Growth                       , only : linearGrowthCollisionlessMatter
  use            :: Merger_Tree_Branching               , only : mergerTreeBranchingProbabilityClass                         , &
  &                                                              mergerTreeBranchingProbabilityConstraintConditioned         , &
  &                                                              mergerTreeBranchingProbabilityGeneralizedPressSchechter     , &
  &                                                              mergerTreeBranchingProbabilityParkinsonColeHelly
  use            :: Merger_Tree_Branching_Modifiers     , only : mergerTreeBranchingProbabilityModifierIdentity
  use            :: Merger_Trees_Build_Mass_Resolution  , only : mergerTreeMassResolutionFixed
  use            :: Numerical_Constants_Math            , only : Pi
  use            :: Numerical_Random_Numbers            , only : randomNumberGeneratorGSL
  use            :: Power_Spectra_Primordial            , only : powerSpectrumPrimordialPowerLaw
  use            :: Power_Spectra_Primordial_Transferred, only : powerSpectrumPrimordialTransferredSimple
  use            :: Power_Spectrum_Normalizers          , only : powerSpectrumNormalizerSigma8
  use            :: Power_Spectrum_Window_Functions     , only : powerSpectrumWindowFunctionSharpKSpace
  use            :: Transfer_Functions                  , only : transferFunctionIdentity
  use            :: Unit_Tests                          , only : Assert                                                      , &
  &                                                              Unit_Tests_Begin_Group                                      , &
  &                                                              Unit_Tests_End_Group                                        , &
  &                                                              Unit_Tests_Finish
  implicit none
  type            (cosmologyParametersSimple                                   )                                                             :: cosmologyParameters_
  type            (cosmologyFunctionsMatterLambda                              )                                                             :: cosmologyFunctions_
  type            (linearGrowthCollisionlessMatter                             )                                                             :: linearGrowth_
  type            (powerSpectrumPrimordialPowerLaw                             )                                                             :: powerSpectrumPrimordial_
  type            (transferFunctionIdentity                                    )                                                             :: transferFunction_
  type            (powerSpectrumNormalizerSigma8                               )                                                             :: powerSpectrumNormalizer_
  type            (powerSpectrumPrimordialTransferredSimple                    )                                                             :: powerSpectrumPrimordialTransferred_
  type            (powerSpectrumWindowFunctionSharpKSpace                      )                                                             :: powerSpectrumWindowFunction_
  type            (cosmologicalMassVarianceFilteredPower                       ), target                                                     :: cosmologicalMassVariance_
  type            (darkMatterParticleCDM                                       )                                                             :: darkMatterParticle_
  type            (criticalOverdensitySphericalCollapseClsnlssMttrCsmlgclCnstnt)                                                             :: criticalOverdensity_
  type            (excursionSetBarrierCriticalOverdensity                      )                                                             :: excursionSetBarrier_
  type            (excursionSetFirstCrossingLinearBarrier                      )                                                             :: excursionSetFirstCrossing_
  type            (mergerTreeBranchingProbabilityModifierIdentity              )                                                             :: modifier_
  type            (mergerTreeBranchingProbabilityGeneralizedPressSchechter     ), target                                                     :: wrapped                                                                 , &
       &                                                                                                                                        wrappedLowerHalf
  type            (mergerTreeBranchingProbabilityParkinsonColeHelly            ), target                                                     :: wrappedParkinsonColeHelly
  class           (mergerTreeBranchingProbabilityClass                         ), pointer                                                    :: wrapped_
  type            (mergerTreeMassResolutionFixed                               )                                                             :: massResolution_
  type            (randomNumberGeneratorGSL                                    )                                                             :: randomNumberGenerator_
  type            (mergerTree                                                  ), target                                                     :: tree
  type            (treeNode                                                    ), target                                                     :: node
  ! Cases use a wide window at two redshifts, and the default window, which needs a finer tabulation, all with a wrapped object
  ! which uses the full range of its distribution function. Two further cases repeat the first, and two more the default window,
  ! with wrapped objects which draw only the smaller member of each split: generalized Press-Schechter, and Parkinson-Cole-Helly
  ! with G=1 (for which the rates are the same).
  integer                                                                       , parameter                                                  :: countCase                          =7                                   , &
       &                                                                                                                                        countCaseFullRange                 =3                                   , &
       &                                                                                                                                        countFine                          =20000                               , &
       &                                                                                                                                        countParent                        =3                                   , &
       &                                                                                                                                        countFraction                      =5                                   , &
       &                                                                                                                                        countOffset                        =2                                   , &
       &                                                                                                                                        countNearTop                       =2
  double precision                                                              , parameter                                                  :: massConstraint                     =1.0d12                              , &
       &                                                                                                                                        massResolutionFixed                =1.0d10                              , &
       &                                                                                                                                        stepDelta                          =0.01d0                              , &
       &                                                                                                                                        massMinimum                        =1.0d6
  double precision                                                              , dimension(              countCase             ), parameter :: redshiftConstraint                 =[1.00d0,3.00d0,1.000d0,1.00d0,1.00d0,1.000d0,1.000d0], &
       &                                                                                                                                        windowsLogMass                     =[0.30d0,0.30d0,0.050d0,0.30d0,0.30d0,0.050d0,0.050d0], &
       &                                                                                                                                        stepsLogMass                       =[0.02d0,0.02d0,0.005d0,0.02d0,0.02d0,0.005d0,0.005d0]
  ! Offsets of the critical overdensity from the constraint at which the tabulation is checked. The largest comes first, so that
  ! the table is built only once.
  double precision                                                              , dimension(countOffset                         ), parameter :: deltaOffsets                       =[1.00d0,0.30d0]
  ! For the default window the parents include masses just above the window, where the expectation is hardest to converge, and
  ! twice the mass of the constraint, where both members of an equal split lie in the window. If only the smaller member of a
  ! split is drawn, the upper edge of the window is carried to larger masses by the sub-resolution mass loss alone, and so stays
  ! sharp, as there are no small jumps to smooth it, and the backward equation can not be checked by finite differences near it.
  ! The parent just above the window is then a little further from it.
  double precision                                                              , dimension(countParent  ,countCase             ), parameter :: massesParent                       =reshape([3.0d12,1.0d13,3.0d13,3.0d12,1.0d13,3.0d13,1.1d12,2.0d12,1.0d13,3.0d12,1.0d13,3.0d13,3.0d12,1.0d13,3.0d13,1.2d12,2.0d12,1.0d13,1.2d12,2.0d12,1.0d13],[countParent,countCase])
  ! Each redshift has its own objects, rather than assigning a constructor result onto an object already in use.
  !![
  <workaround type="gfortran" PR="110626" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=110626" docformat="rst">
  <description>
  Assigning a new value to an object of this type that is already in use finalizes the old value of its resource-manager
  component twice. The fix for PR 110626 in gfortran 16.2 covers only types with no pointer or allocatable components, and
  the PR was reopened for the remaining case.
  </description>
  </workaround>
  !!]
  type            (mergerTreeBranchingProbabilityConstraintConditioned         ), dimension(              countCase             )            :: conditioned                                                             , &
       &                                                                                                                                        conditionedFine
  type            (mergerTreeBranchingProbabilityConstraintConditioned         )                                                             :: conditionedExtended
  ! A mass and critical overdensity offset beyond the range of the initial table, used to force it to be extended.
  double precision                                                              , parameter                                                  :: massExtended                       =1.0d15                              , &
       &                                                                                                                                        deltaOffsetExtended                =2.00d0
  ! Masses just below the top of the initial table, which extends to a little above four times the largest parent mass. A
  ! dependence of the solution on the extent of the table enters at its top, and moves down by one mass step per step in critical
  ! overdensity, so these masses are within its reach at both offsets.
  double precision                                                              , dimension(            countNearTop            ), parameter :: massesNearTop                   =[1.1d14,1.2d14]
  double precision                                                              , dimension(countParent+countNearTop            )            :: massesInitial
  double precision                                                              , dimension(countParent+countNearTop,countOffset)            :: expectationsInitial
  double precision                                                              , dimension(countFraction                       ), parameter :: fractionsSought                    =[1.0d-3,1.0d-2,0.25d0,0.50d0,0.75d0]
  ! Tolerances. The largest deviations attained are 0.28% (first step), 0.57% (backward equation), 0.47% (grid convergence), and
  ! 0.010% (inversion of the cumulative rate). A quadrature that does not resolve the default window fails the grid convergence
  ! assertions by up to 7%. Omitting the draws of exactly half of the parent mass, for objects which draw only the smaller member
  ! of a split, fails 8 of these assertions, by up to 4%. Omitting the growth factor from the tabulated rates fails 36 of these
  ! assertions, and omitting it from only the sub-resolution mass loss fails 5 of them.
  double precision                                                              , parameter                                                  :: toleranceFirstStep                 =1.0d-2                              , &
       &                                                                                                                                        toleranceResidual                  =2.0d-2                              , &
       &                                                                                                                                        toleranceConvergence               =1.0d-2                              , &
       &                                                                                                                                        toleranceInverse                   =2.0d-2                              , &
       &                                                                                                                                        toleranceExact                     =1.0d-12
  double precision                                                                                                                           :: timePresent                                                             , &
       &                                                                                                                                        timeConstraint                                                          , &
       &                                                                                                                                        deltaConstraint                                                         , &
       &                                                                                                                                        varianceConstraint                                                      , &
       &                                                                                                                                        growthFactor                                                            , &
       &                                                                                                                                        delta                                                                   , &
       &                                                                                                                                        time                                                                    , &
       &                                                                                                                                        massParent                                                              , &
       &                                                                                                                                        expected                                                                , &
       &                                                                                                                                        actual                                                                  , &
       &                                                                                                                                        H                                                                       , &
       &                                                                                                                                        HFine                                                                   , &
       &                                                                                                                                        probability                                                             , &
       &                                                                                                                                        massBranch                                                              , &
       &                                                                                                                                        rateExpected                                                            , &
       &                                                                                                                                        massDrawn                                                               , &
       &                                                                                                                                        drift                                                                   , &
       &                                                                                                                                        gradient                                                                , &
       &                                                                                                                                        derivative                                                              , &
       &                                                                                                                                        windowLogMass                                                           , &
       &                                                                                                                                        stepLogMass
  double precision                                                              , dimension(countParent                         )            :: massParents
  logical                                                                                                                                    :: lowerHalfOnly
  integer                                                                                                                                    :: i                                                                       , &
       &                                                                                                                                        j                                                                       , &
       &                                                                                                                                        k
  character       (len=16                                                      )                                                             :: label

  call displayVerbositySet     (verbosityLevelWorking)
  call Error_Handler_Register  (                     )
  call eventsHooksInitialize   (                     )
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="Power_Spectrum_Normalizer_Utilities"/>
  !!]
  darkMatterParticle_                =darkMatterParticleCDM                         ()
  cosmologyParameters_               =cosmologyParametersSimple                     (OmegaMatter=1.0d0,OmegaBaryon=0.0d0,OmegaDarkEnergy=0.0d0,temperatureCMB=2.78d0,HubbleConstant=70.0d0)
  cosmologyFunctions_                =cosmologyFunctionsMatterLambda                (cosmologyParameters_=cosmologyParameters_)
  linearGrowth_                      =linearGrowthCollisionlessMatter               (cosmologyParameters_=cosmologyParameters_,cosmologyFunctions_=cosmologyFunctions_)
  powerSpectrumPrimordial_           =powerSpectrumPrimordialPowerLaw               (index_=-1.0d0,running=0.0d0,runningRunning=0.0d0,wavenumberReference=1.0d0,runningSmallScalesOnly=.false.)
  transferFunction_                  =transferFunctionIdentity                      (cosmologyParameters_=cosmologyParameters_,time=13.8d0)
  powerSpectrumNormalizer_           =powerSpectrumNormalizerSigma8                 (sigma8=1.0d0,tolerance=1.0d-4,integrationFailureIsFatal=.true.,cosmologyParameters_=cosmologyParameters_,cosmologyFunctions_=cosmologyFunctions_,transferFunction_=transferFunction_)
  powerSpectrumPrimordialTransferred_=powerSpectrumPrimordialTransferredSimple      (powerSpectrumPrimordial_=powerSpectrumPrimordial_,transferFunction_=transferFunction_,linearGrowth_=linearGrowth_,powerSpectrumNormalizer_=powerSpectrumNormalizer_)
  powerSpectrumWindowFunction_       =powerSpectrumWindowFunctionSharpKSpace        (cosmologyParameters_=cosmologyParameters_,normalization=0.0d0)
  cosmologicalMassVariance_          =cosmologicalMassVarianceFilteredPower         (tolerance=1.0d-4,toleranceTopHat=1.0d-4,rootVarianceLogarithmicGradientTolerance=1.0d-9,integrationFailureIsFatal=.true.,storeTabulations=.true.,nonMonotonicIsFatal=.true.,monotonicInterpolation=.false.,truncateAtParticleHorizon=.false.,cosmologyParameters_=cosmologyParameters_,cosmologyFunctions_=cosmologyFunctions_,linearGrowth_=linearGrowth_,powerSpectrumPrimordialTransferred_=powerSpectrumPrimordialTransferred_,powerSpectrumWindowFunction_=powerSpectrumWindowFunction_)
  criticalOverdensity_               =criticalOverdensitySphericalCollapseClsnlssMttrCsmlgclCnstnt(linearGrowth_=linearGrowth_,cosmologyFunctions_=cosmologyFunctions_,cosmologicalMassVariance_=cosmologicalMassVariance_,darkMatterParticle_=darkMatterParticle_,tableStore=.true.)
  excursionSetBarrier_               =excursionSetBarrierCriticalOverdensity        (criticalOverdensity_=criticalOverdensity_,cosmologicalMassVariance_=cosmologicalMassVariance_)
  excursionSetFirstCrossing_         =excursionSetFirstCrossingLinearBarrier        (fractionalTimeStep=1.0d-3,excursionSetBarrier_=excursionSetBarrier_,cosmologicalMassVariance_=cosmologicalMassVariance_)
  modifier_                          =mergerTreeBranchingProbabilityModifierIdentity()
  wrapped                            =mergerTreeBranchingProbabilityGeneralizedPressSchechter(deltaStepMaximum=1.0d-1,massMinimum=massMinimum,smoothAccretion=.true.,distributionFunctionLowerHalfOnly=.false.,distributionFunctionNormalize=.true.,cosmologyFunctions_=cosmologyFunctions_,criticalOverdensity_=criticalOverdensity_,cosmologicalMassVariance_=cosmologicalMassVariance_,excursionSetFirstCrossing_=excursionSetFirstCrossing_,mergerTreeBranchingProbabilityModifier_=modifier_)
  wrappedLowerHalf                   =mergerTreeBranchingProbabilityGeneralizedPressSchechter(deltaStepMaximum=1.0d-1,massMinimum=massMinimum,smoothAccretion=.true.,distributionFunctionLowerHalfOnly=.true. ,distributionFunctionNormalize=.true.,cosmologyFunctions_=cosmologyFunctions_,criticalOverdensity_=criticalOverdensity_,cosmologicalMassVariance_=cosmologicalMassVariance_,excursionSetFirstCrossing_=excursionSetFirstCrossing_,mergerTreeBranchingProbabilityModifier_=modifier_)
  wrappedParkinsonColeHelly          =mergerTreeBranchingProbabilityParkinsonColeHelly       (G0=1.0d0,gamma1=0.0d0,gamma2=0.0d0,accuracyFirstOrder=0.1d0,precisionHypergeometric=1.0d-6,hypergeometricTabulate=.false.,cdmAssumptions=.false.,tolerateRoundOffErrors=.false.,cosmologicalMassVariance_=cosmologicalMassVariance_,criticalOverdensity_=criticalOverdensity_)
  massResolution_                    =mergerTreeMassResolutionFixed                 (massResolution=massResolutionFixed)
  randomNumberGenerator_             =randomNumberGeneratorGSL                      (8213_c_long)
  node%hostTree => tree
  timePresent=cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0)
  call Unit_Tests_Begin_Group("Constraint-conditioned merger tree branching")
  do i=1,countCase
     windowLogMass=windowsLogMass(  i)
     stepLogMass  =stepsLogMass  (  i)
     massParents  =massesParent  (:,i)
     lowerHalfOnly=i > countCaseFullRange
     select case (i-countCaseFullRange)
     case (1,3)
        wrapped_ => wrappedLowerHalf
        call Unit_Tests_Begin_Group("generalized Press-Schechter, lower half only")
     case (2,4)
        wrapped_ => wrappedParkinsonColeHelly
        call Unit_Tests_Begin_Group("Parkinson-Cole-Helly, G = 1")
     case default
        wrapped_ => wrapped
        call Unit_Tests_Begin_Group("generalized Press-Schechter, full range")
     end select
     write (label,'(f4.1)') redshiftConstraint(i)
     call Unit_Tests_Begin_Group("z₁ = "//trim(adjustl(label)))
     write (label,'(f5.3)') windowLogMass
     call Unit_Tests_Begin_Group("window = ± "//trim(adjustl(label)))
     timeConstraint    =+cosmologyFunctions_      %cosmicTime(expansionFactor=1.0d0/(1.0d0+redshiftConstraint(i)))
     deltaConstraint   =+criticalOverdensity_     %value     (time=timeConstraint,mass=massConstraint)    &
          &             /linearGrowth_            %value     (time=timeConstraint                    )
     varianceConstraint=+cosmologicalMassVariance_%rootVariance(time=timePresent ,mass=massConstraint)**2
     conditioned    (i)=mergerTreeBranchingProbabilityConstraintConditioned(deltaConstraint,varianceConstraint,windowLogMass,      stepLogMass,      stepDelta,0.1d0,wrapped_,massResolution_,cosmologyFunctions_,criticalOverdensity_,cosmologicalMassVariance_,linearGrowth_)
     conditionedFine(i)=mergerTreeBranchingProbabilityConstraintConditioned(deltaConstraint,varianceConstraint,windowLogMass,0.5d0*stepLogMass,0.5d0*stepDelta,0.1d0,wrapped_,massResolution_,cosmologyFunctions_,criticalOverdensity_,cosmologicalMassVariance_,linearGrowth_)
     ! One step away from the constraint the expectation is the step multiplied by the rate of producing a progenitor in the
     ! window, as nothing else has yet contributed. This fixes the normalization of the rates used in the tabulation, including
     ! the conversion to the present-day-scaled critical overdensity. Limited by the quadrature across the edges of the window.
     delta=deltaConstraint-stepDelta
     do j=1,countParent
        if (massParents(j) < 2.0d0*massConstraint*exp(windowLogMass)) cycle
        expected=stepDelta*gainWindow(massParents(j))
        actual  =conditioned(i)%progenitorExpectation(massParents(j),delta,massResolutionFixed,node)
        write (label,'(e8.1)') massParents(j)
        call Assert('first step from the constraint, M = '//trim(adjustl(label)),actual,expected,relTol=toleranceFirstStep)
     end do
     ! Away from the constraint, the tabulated solution must satisfy the backward equation, and be converged.
     do k=1,countOffset
        delta=deltaConstraint-deltaOffsets(k)
        time =criticalOverdensity_%timeOfCollapse(criticalOverdensity=delta,mass=massConstraint,node=node)
        write (label,'(f4.2)') deltaOffsets(k)
        call Unit_Tests_Begin_Group("δ₁ - δ = "//trim(adjustl(label)))
        do j=1,countParent
           massParent  =massParents(j)
           H           =conditioned(i)%progenitorExpectation(massParent,delta,massResolutionFixed,node)
           derivative  =-(                                                                                                   &
                &         +conditioned(i)%progenitorExpectation(massParent,delta+stepDelta,massResolutionFixed,node)         &
                &         -conditioned(i)%progenitorExpectation(massParent,delta-stepDelta,massResolutionFixed,node)         &
                &        )                                                                                                   &
                &       /2.0d0                                                                                               &
                &       /stepDelta
           gradient    =+(                                                                                                   &
                &         +conditioned(i)%progenitorExpectation(massParent*exp(+stepLogMass),delta,massResolutionFixed,node) &
                &         -conditioned(i)%progenitorExpectation(massParent*exp(-stepLogMass),delta,massResolutionFixed,node) &
                &        )                                                                                                   &
                &       /2.0d0                                                                                               &
                &       /stepLogMass
           growthFactor=+cosmologicalMassVariance_%rootVariance(time=time       ,mass=massParent) &
                &       /cosmologicalMassVariance_%rootVariance(time=timePresent,mass=massParent)
           drift       =+wrapped_%fractionSubresolution(massParent,delta,time,massResolutionFixed,node) &
                &       *growthFactor
           expected    =-drift*gradient+integralBackward(massParent,delta)
           write (label,'(e8.1)') massParent
           call Assert('backward equation, M = '//trim(adjustl(label)),derivative,expected,relTol=toleranceResidual)
           HFine=conditionedFine(i)%progenitorExpectation(massParent,delta,massResolutionFixed,node)
           call Assert('grid convergence, M = '//trim(adjustl(label)),H,HFine,relTol=toleranceConvergence)
        end do
        call Unit_Tests_End_Group()
     end do
     ! The remaining checks are made well away from the constraint.
     delta=deltaConstraint-deltaOffsets(1)
     time =criticalOverdensity_%timeOfCollapse(criticalOverdensity=delta,mass=massConstraint,node=node)
     ! Halos can not gain mass going back in time, so masses below the window can never contribute.
     massParent=massConstraint*exp(-windowLogMass-3.0d0*stepLogMass)
     call Assert('expectation vanishes below the window',conditioned(i)%progenitorExpectation(massParent,deltaConstraint-deltaOffsets(1),massResolutionFixed,node),0.0d0)
     ! The conditioned rate must be the rate at which the pair is drawn multiplied by the ratio of expectations.
     massParent=1.0d13
     do j=1,3
        select case (j)
        case (1)
           massDrawn=2.0d11                               ! In the lower half.
        case (2)
           massDrawn=7.0d12                               ! In the upper half.
        case (3)
           massDrawn=massParent-0.5d0*massResolutionFixed ! Unresolved complement.
        end select
        rateExpected=+rateWrapped(massParent,delta,time,massDrawn)
        if (massParent-massDrawn >= massResolutionFixed) rateExpected=rateExpected+rateWrapped(massParent,delta,time,massParent-massDrawn)
        rateExpected=+rateExpected                                                                    &
             &       *conditioned(i)%progenitorExpectation(massDrawn ,delta,massResolutionFixed,node) &
             &       /conditioned(i)%progenitorExpectation(massParent,delta,massResolutionFixed,node)
        call Assert('conditioned rate',conditioned(i)%rate(massParent,delta,time,massDrawn,node),rateExpected,relTol=toleranceExact)
     end do
     ! Quantities unaffected by the conditioning are forwarded unchanged.
     call Assert('sub-resolution fraction forwarded',conditioned(i)%fractionSubresolution(massParent,delta,time,massResolutionFixed,node),wrapped_%fractionSubresolution(massParent,delta,time,massResolutionFixed,node),relTol=toleranceExact)
     ! The maximum step is that of the wrapped object, limited to a fraction (here 0.1) of the distance remaining to the
     ! constraint. Steps are in the critical overdensity at the current time, so that distance, which is scaled to the present
     ! day, is converted using the growth factor of the root variance. In this Einstein-de Sitter cosmology that factor is the
     ! linear growth factor, D(t)=(t/t₀)^⅔, independent of mass. Here the limit applies, so the step is reduced. Within a
     ! negligible distance of the constraint the limit is lifted, so that the constraint can be reached.
     call Assert('maximum step limited near constraint',conditioned(i)%stepMaximum(massParent,delta,time,massResolutionFixed) < wrapped_%stepMaximum(massParent,delta,time,massResolutionFixed),.true.)
     call Assert(                                                                       &
          &      'maximum step is a fraction of remaining distance'                   , &
          &      conditioned(i)%stepMaximum(massParent,delta,time,massResolutionFixed), &
          &      min(                                                                   &
          &          wrapped_%stepMaximum(massParent,delta,time,massResolutionFixed)  , &
          &          +0.1d0                                                             &
          &          *(deltaConstraint-delta)                                           &
          &          *(time/timePresent)**(2.0d0/3.0d0)                                 &
          &         )                                                                 , &
          &      relTol=1.0d-6                                                          &
          &     )
     call Assert(                                                                                                                                                                                                                 &
          &      'maximum step forwarded at constraint'                                                                                                                                                                         , &
          &      conditioned(i)%stepMaximum(massParent,deltaConstraint*(1.0d0-1.0d-7),criticalOverdensity_%timeOfCollapse(criticalOverdensity=deltaConstraint*(1.0d0-1.0d-7),mass=massConstraint,node=node),massResolutionFixed), &
          &      wrapped_      %stepMaximum(massParent,deltaConstraint*(1.0d0-1.0d-7),criticalOverdensity_%timeOfCollapse(criticalOverdensity=deltaConstraint*(1.0d0-1.0d-7),mass=massConstraint,node=node),massResolutionFixed), &
          &      relTol=toleranceExact                                                                                                                                                                                            &
          &     )
     ! The branch mass returned must invert the cumulative rate. The accuracy is limited by that of the integrals in the class.
     probability=conditioned(i)%probability(massParent,delta,time,massResolutionFixed,node)
     do j=1,countFraction
        massBranch=conditioned(i)%massBranch(massParent,delta,time,massResolutionFixed,fractionsSought(j)*probability,randomNumberGenerator_,node)
        call Assert('branch mass inverts the cumulative rate',integralRate(massParent,delta,time,massBranch),fractionsSought(j)*probability,relTol=toleranceInverse)
     end do
     call Unit_Tests_End_Group()
     call Unit_Tests_End_Group()
     call Unit_Tests_End_Group()
  end do
  ! Extending the table, to larger masses and to lower critical overdensities, must leave the expectation exactly unchanged where
  ! it was previously tabulated, so that trees do not depend on the order in which they are built. A step in critical overdensity
  ! differing from those above gives this object a table of its own.
  call Unit_Tests_Begin_Group("table extension")
  i                 =1
  lowerHalfOnly     =.false.
  windowLogMass     =windowsLogMass(i)
  timeConstraint    =+cosmologyFunctions_      %cosmicTime(expansionFactor=1.0d0/(1.0d0+redshiftConstraint(i)))
  deltaConstraint   =+criticalOverdensity_     %value     (time=timeConstraint,mass=massConstraint)             &
       &             /linearGrowth_            %value     (time=timeConstraint                    )
  varianceConstraint=+cosmologicalMassVariance_%rootVariance(time=timePresent ,mass=massConstraint)**2
  conditionedExtended=mergerTreeBranchingProbabilityConstraintConditioned(deltaConstraint,varianceConstraint,windowLogMass,stepsLogMass(i),2.0d0*stepDelta,0.1d0,wrapped,massResolution_,cosmologyFunctions_,criticalOverdensity_,cosmologicalMassVariance_,linearGrowth_)
  ! The initial table is built for the largest parent mass and offset, so that all of the values recorded come from that table.
  massesInitial(1:countParent   )=massesParent (:,i)
  massesInitial(countParent+1:  )=massesNearTop
  H=conditionedExtended%progenitorExpectation(massesParent(countParent,i),deltaConstraint-deltaOffsets(1),massResolutionFixed,node)
  do k=1,countOffset
     do j=1,countParent+countNearTop
        expectationsInitial(j,k)=conditionedExtended%progenitorExpectation(massesInitial(j),deltaConstraint-deltaOffsets(k),massResolutionFixed,node)
     end do
  end do
  H=conditionedExtended%progenitorExpectation(massExtended,deltaConstraint-deltaOffsetExtended,massResolutionFixed,node)
  do k=1,countOffset
     write (label,'(f4.2)') deltaOffsets(k)
     call Unit_Tests_Begin_Group("δ₁ - δ = "//trim(adjustl(label)))
     do j=1,countParent+countNearTop
        write (label,'(es8.1)') massesInitial(j)
        call Assert('unchanged by extension, M = '//trim(adjustl(label)),conditionedExtended%progenitorExpectation(massesInitial(j),deltaConstraint-deltaOffsets(k),massResolutionFixed,node),expectationsInitial(j,k))
     end do
     call Unit_Tests_End_Group()
  end do
  call Unit_Tests_End_Group()
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()

contains

  double precision function variance(mass)
    !!{RST
    The variance at the present day.
    !!}
    implicit none
    double precision, intent(in   ) :: mass

    variance=cosmologicalMassVariance_%rootVariance(time=timePresent,mass=mass)**2
    return
  end function variance

  double precision function rateDraw(massHalo,massDrawn)
    !!{RST
    The analytic rate per unit drawn mass and per unit present-day-scaled critical overdensity for a halo to draw the given mass.
    !!}
    implicit none
    double precision, intent(in   ) :: massHalo, massDrawn

    rateDraw=+(massHalo/massDrawn)                                       &
         &   *(2.0d0/3.0d0)*variance(massDrawn)/massDrawn                &
         &   /sqrt(2.0d0*Pi*(variance(massDrawn)-variance(massHalo))**3)
    return
  end function rateDraw

  double precision function rateDrawPair(massHalo,massDrawn)
    !!{RST
    The analytic rate per unit drawn mass and per unit present-day-scaled critical overdensity at which a split producing the given
    mass and its complement is drawn through the given mass: half of the first crossing rate if either member of the pair may be
    drawn, and all of it, for the smaller member only, otherwise.
    !!}
    implicit none
    double precision, intent(in   ) :: massHalo, massDrawn

    if (lowerHalfOnly) then
       if (massDrawn > 0.5d0*massHalo) then
          rateDrawPair=+0.0d0
       else
          rateDrawPair=+      rateDraw(massHalo,massDrawn)
       end if
    else
       rateDrawPair   =+0.5d0*rateDraw(massHalo,massDrawn)
    end if
    return
  end function rateDrawPair

  double precision function rateWrapped(massHalo,delta,time,massDrawn)
    !!{RST
    The rate at which the wrapped object draws a split through the given mass, as in ``rateDrawPair``, but using the rate given by
    the wrapped object.
    !!}
    implicit none
    double precision, intent(in   ) :: massHalo, delta    , &
         &                             time    , massDrawn

    if (lowerHalfOnly) then
       if (massDrawn > 0.5d0*massHalo) then
          rateWrapped=+0.0d0
       else
          rateWrapped=+      wrapped_%rate(massHalo,delta,time,massDrawn,node)
       end if
    else
       rateWrapped   =+0.5d0*wrapped_%rate(massHalo,delta,time,massDrawn,node)
    end if
    return
  end function rateWrapped

  double precision function gainWindow(massHalo)
    !!{RST
    The rate of producing a progenitor in the window, by drawing it directly or as the complement of the drawn mass.
    !!}
    implicit none
    double precision, intent(in   ) :: massHalo
    double precision                :: x
    integer                         :: k

    gainWindow=0.0d0
    do k=1,countFine
       x         =massConstraint*exp(windowLogMass*(2.0d0*(dble(k)-0.5d0)/dble(countFine)-1.0d0))
       gainWindow=+gainWindow                                                                     &
            &     +(rateDrawPair(massHalo,x)+rateDrawPair(massHalo,massHalo-x))                   &
            &     *x                                                                              &
            &     *2.0d0*windowLogMass/dble(countFine)
    end do
    return
  end function gainWindow

  double precision function expectation(mass,delta)
    !!{RST
    The tabulated expectation, or zero below the mass resolution.
    !!}
    implicit none
    double precision, intent(in   ) :: mass, delta

    expectation=0.0d0
    if (mass >= massResolutionFixed) expectation=conditioned(i)%progenitorExpectation(mass,delta,massResolutionFixed,node)
    return
  end function expectation

  double precision function integralBackward(massHalo,delta)
    !!{RST
    The jump term of the backward equation: draws of mass in the lower half, integrated over the logarithm of the drawn mass, and
    in the upper half, integrated over the logarithm of the complement.
    !!}
    implicit none
    double precision, intent(in   ) :: massHalo, delta
    double precision                :: logLower, logUpper, &
         &                             x       , H_
    integer                         :: k

    integralBackward=0.0d0
    H_              =expectation(massHalo,delta)
    if (massHalo > 2.0d0*massResolutionFixed) then
       logLower=log(      massResolutionFixed)
       logUpper=log(0.5d0*massHalo           )
       do k=1,countFine
          x               =exp(logLower+(logUpper-logLower)*(dble(k)-0.5d0)/dble(countFine))
          integralBackward=+integralBackward                                                 &
               &           +rateDrawPair(massHalo,x)                                         &
               &           *(expectation(x,delta)+expectation(massHalo-x,delta)-H_)          &
               &           *x                                                                &
               &           *(logUpper-logLower)/dble(countFine)
       end do
    end if
    logLower=log(1.0d-10*massHalo)
    logUpper=log(0.5d0  *massHalo)
    do k=1,countFine
       x               =exp(logLower+(logUpper-logLower)*(dble(k)-0.5d0)/dble(countFine))
       integralBackward=+integralBackward                                                 &
            &           +rateDrawPair(massHalo,massHalo-x)                                &
            &           *(expectation(massHalo-x,delta)+expectation(x,delta)-H_)          &
            &           *x                                                                &
            &           *(logUpper-logLower)/dble(countFine)
    end do
    return
  end function integralBackward

  double precision function integralRate(massHalo,delta,time,massBranch)
    !!{RST
    The integral of the conditioned rate from the mass resolution to the given branch mass, over the logarithm of the complement.
    !!}
    implicit none
    double precision, intent(in   ) :: massHalo, delta     , &
         &                             time    , massBranch
    double precision                :: logLower, logUpper  , &
         &                             x
    integer                         :: k

    integralRate=0.0d0
    logLower    =log(massHalo-massBranch         )
    logUpper    =log(massHalo-massResolutionFixed)
    do k=1,countFine
       x           =exp(logLower+(logUpper-logLower)*(dble(k)-0.5d0)/dble(countFine))
       integralRate=+integralRate                                             &
            &       +conditioned(i)%rate(massHalo,delta,time,massHalo-x,node) &
            &       *x                                                        &
            &       *(logUpper-logLower)/dble(countFine)
    end do
    return
  end function integralRate

end program Tests_Merger_Tree_Branching_Constraint_Conditioned
