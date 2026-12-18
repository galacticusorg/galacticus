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

program Tests_Sigma
  !!{RST
  Tests calculations of the mass variance, :math:`\sigma(M)`.
  !!}
  use :: Cosmological_Density_Field          , only : cosmologicalMassVarianceFilteredPower   , cosmologicalMassVarianceArtificialHalos, cosmologicalMassVariancePeakBackgroundSplit, haloEnvironmentFixed
  use :: Cosmology_Functions                 , only : cosmologyFunctionsMatterLambda
  use :: Cosmology_Parameters                , only : cosmologyParametersSimple               , hubbleUnitsLittleH
  use :: Dark_Matter_Particles               , only : darkMatterParticleCDM
  use :: Display                             , only : displayVerbositySet                     , verbosityLevelStandard
  use :: Error                               , only : Error_Handler_Register
  use :: Linear_Growth                       , only : linearGrowthCollisionlessMatter
  use :: Numerical_Constants_Math            , only : Pi
  use :: Numerical_Ranges                    , only : Make_Range                              , rangeTypeLogarithmic
  use :: Power_Spectra_Primordial            , only : powerSpectrumPrimordialPowerLaw
  use :: Power_Spectra_Primordial_Transferred, only : powerSpectrumPrimordialTransferredSimple, powerSpectrumPrimordialTransferredFile
  use :: IO_HDF5                             , only : hdf5File                                , hdf5Group
  use :: ISO_Varying_String                  , only : var_str
  use :: Power_Spectrum_Normalizers          , only : powerSpectrumNormalizerSigma8           , powerSpectrumNormalizerIdentity
  use :: Power_Spectrum_Window_Functions     , only : powerSpectrumWindowFunctionSharpKSpace  , powerSpectrumWindowFunctionTopHat
  use :: Transfer_Functions                  , only : transferFunctionIdentity                , transferFunctionEisensteinHu1999
  use :: Unit_Tests                          , only : Assert                                  , Unit_Tests_Begin_Group                 , Unit_Tests_End_Group                       , Unit_Tests_Finish
  implicit none
  integer                                                                                                     , parameter :: massCount                              =10
  double precision                                                                                            , parameter :: massMaximum                            =1.0d15                , massMinimum                              =1.0d6
  double precision                                          , dimension(massCount                            )            :: mass                                                          , massFromSigma                                  , &
       &                                                                                                                     sigma
  ! Masses at which σ(M) is tested for invariance under extension of the tabulation. Each is a whole decade, and so is a point
  ! of the absolute lattice to which the tabulation is pinned - the tabulated values are what extension preserves exactly, so it
  ! is at the tabulated points that invariance is asserted. (Between them the cubic spline interpolant is not preserved: every
  ! one of its coefficients depends on every tabulated value, so adding points at either end changes it - noticeably only near
  ! the former ends, which a further test below examines.)
  integer                                                                                                     , parameter :: massCountExtension                     =3
  double precision                                          , dimension(massCountExtension                   ), parameter :: massExtension(massCountExtension)      =[1.0d11,1.0d12,1.0d13]
  double precision                                          , dimension(massCountExtension                   )            :: sigmaNarrow                                                   , sigmaExtended
  ! Masses at which σ(M) is tested for invariance under extension of the tabulation with the (local) monotonic interpolator. The
  ! seed tabulation (10⁶-10¹⁸ M☉, at 10 points per decade) has usable range x₄=10⁶·³ M☉ to x₋₄=10¹⁷·⁷ M☉. The first four masses
  ! lie in its fourth and fourth-from-last intervals, the closest to its ends which are used without extension. The fifth lies in
  ! its third-from-last interval, which is excluded, so requesting it must extend the tabulation upward. The sixth lies below the
  ! usable range, and extends the tabulation down to the lattice point 10⁵ M☉ just below half of it - the narrowest extension the
  ! safety margin allows - leaving it in the fourth interval of the extended tabulation. None is on the lattice.
  integer                                                                                                     , parameter :: massCountEdge                               =6
  double precision                                          , dimension(massCountEdge                        ), parameter :: massEdge(massCountEdge)                     =[2.0d6,2.3d6,4.0d17,5.0d17,5.5d17,2.02d5]
  double precision                                          , dimension(massCountEdge                        )            :: sigmaEdgeNarrow                                                    , sigmaEdgeExtended                        , &
       &                                                                                                                     alphaEdgeNarrow                                                    , alphaEdgeExtended
  type            (darkMatterParticleCDM                   )                                                              :: darkMatterParticleCDM_
  type            (cosmologyParametersSimple               )                                                              :: cosmologyParameters_
  type            (cosmologyFunctionsMatterLambda          )                                                              :: cosmologyFunctions_
  type            (linearGrowthCollisionlessMatter         )                                                              :: linearGrowth_
  type            (cosmologicalMassVarianceFilteredPower   )                                                              :: cosmologicalMassVarianceLCDM_                                      , cosmologicalMassVarianceFilteredPower_   , &
       &                                                                                                                     cosmologicalMassVarianceExtension_                                 , cosmologicalMassVarianceEdge_
  type            (powerSpectrumWindowFunctionSharpKSpace  )                                                              :: powerSpectrumWindowFunctionSharpKSpace_
  type            (powerSpectrumWindowFunctionTopHat       )                                                              :: powerSpectrumWindowFunctionLCDM_
  type            (powerSpectrumPrimordialPowerLaw         )                                                              :: powerSpectrumPrimordialLCDM_                                       , powerSpectrumPrimordialPowerLaw_
  type            (transferFunctionIdentity                )                                                              :: transferFunctionIdentity_
  type            (transferFunctionEisensteinHu1999        )                                                              :: transferFunctionLCDM_
  type            (powerSpectrumPrimordialTransferredSimple)                                                              :: powerSpectrumPrimordialTransferredLCDM_                            , powerSpectrumPrimordialTransferredSimple_, &
       &                                                                                                                     powerSpectrumPrimordialTransferredExtension_                       , powerSpectrumPrimordialTransferredEdge_
  type            (powerSpectrumNormalizerSigma8           )                                                              :: powerSpectrumNormalizerLCDM_                                       , powerSpectrumNormalizerSimple_           , &
       &                                                                                                                     powerSpectrumNormalizerExtension_                                  , powerSpectrumNormalizerEdge_
  ! Masses at which the time gradient of the root-variance of the peak-background split class is tested against a finite
  ! difference. All are below the environment mass, so that the conditional variance is non-zero.
  integer                                                                                                     , parameter :: massCountTime                               =3
  double precision                                          , dimension(massCountTime                        ), parameter :: massTime(massCountTime)                     =[1.0d10,1.0d12,1.0d13]
  double precision                                                                                            , parameter :: stepLogarithmicTime                         =1.0d-2
  double precision                                          , dimension(massCountTime                        )            :: gradientTimeAnalytic                                               , gradientTimeNumerical                    , &
       &                                                                                                                     growthArtificialHalos                                              , growthArtificialHalosUnity
  type            (cosmologicalMassVarianceArtificialHalos )                                                              :: cosmologicalMassVarianceArtificialHalos_                           , cosmologicalMassVarianceArtificialHalosUnity_
  type            (cosmologicalMassVariancePeakBackgroundSplit)                                                           :: cosmologicalMassVariancePeakBackgroundSplit_
  type            (haloEnvironmentFixed                    )                                                              :: haloEnvironmentFixed_
  double precision                                                                                                        :: timeGradient
  ! Masses at which the inversion of σ(M) for the artificial halos class is tested. They span the regimes in which the
  ! artificial term dominates (low masses) and in which the LCDM variance dominates (high masses).
  integer                                                                                                     , parameter :: massCountInverse                            =4
  double precision                                          , dimension(massCountInverse                     ), parameter :: massInverse(massCountInverse)               =[1.0d06,1.0d10,1.0d13,1.0d15]
  double precision                                          , dimension(massCountInverse                     )            :: massInvertedPresent                                                , massInvertedPast
  integer                                                                                                                 :: iMass
  double precision                                                                                                        :: mass8                                                              , radius8                                  , &
       &                                                                                                                     sigma8                                                             , sigmaForce
  ! A power spectrum tabulated in a file as a function of wavenumber and redshift. For such a power spectrum the growth of σ(M)
  ! is treated as mass-dependent, so σ(M) is tabulated at a set of times.
  integer                                                                                                     , parameter :: countWavenumberFile                         =141                   , countRedshiftFile                        =6
  double precision                                          , dimension(                    countRedshiftFile), parameter :: redshiftFile(countRedshiftFile)             =[0.0d0,1.0d0,3.0d0,1.0d1,3.0d1,1.0d2]
  double precision                                          , dimension(countWavenumberFile                   )           :: wavenumberFile
  double precision                                          , dimension(countWavenumberFile,countRedshiftFile)            :: powerFile
  type            (powerSpectrumNormalizerIdentity         )                                                              :: powerSpectrumNormalizerIdentity_
  type            (powerSpectrumPrimordialTransferredFile  )                                                              :: powerSpectrumPrimordialTransferredFile_
  type            (cosmologicalMassVarianceFilteredPower   )                                                              :: cosmologicalMassVarianceFileReference_                             , cosmologicalMassVarianceFileEarly_
  double precision                                                                                                        :: timePresent                                                        , timeEarly                                , &
       &                                                                                                                     rootVarianceTarget                                                 , rootVarianceEarly                        , &
       &                                                                                                                     massFromRootVarianceFile
  integer                                                                                                                 :: iRedshift

  ! Initialize error handling.
  call Error_Handler_Register()
  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="Power_Spectrum_Normalizer_Utilities"/>
  !!]
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Power spectrum: σ(M)")
  ! Create an array of masses.
  mass=Make_Range(massMinimum,massMaximum,massCount,rangeType=rangeTypeLogarithmic)
  ! Construct required objects.
  !![
  <referenceConstruct object="darkMatterParticleCDM_"                 >
   <constructor>
    darkMatterParticleCDM                    (                                                                                 &amp;
     &amp;                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyParameters_"                   >
   <constructor>
    cosmologyParametersSimple                (                                                                                 &amp;
     &amp;                                    OmegaMatter                             = 0.31530d0                            , &amp;
     &amp;                                    OmegaBaryon                             = 0.04930d0                            , &amp;
     &amp;                                    OmegaDarkEnergy                         = 0.68470d0                            , &amp;
     &amp;                                    temperatureCMB                          = 2.72548d0                            , &amp;
     &amp;                                    HubbleConstant                          =67.36000d0                              &amp;
     &amp;                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctions_"                    >
   <constructor>
    cosmologyFunctionsMatterLambda           (                                                                                 &amp;
     &amp;                                    cosmologyParameters_                    =cosmologyParameters_                    &amp;
     &amp;                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="linearGrowth_"                          >
   <constructor>
    linearGrowthCollisionlessMatter          (                                                                                 &amp;
     &amp;                                    cosmologyParameters_                    =cosmologyParameters_                  , &amp;
     &amp;                                    cosmologyFunctions_                     =cosmologyFunctions_                     &amp;
     &amp;                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumPrimordialLCDM_"           >
   <constructor>
    powerSpectrumPrimordialPowerLaw          (                                                                                 &amp;
     &amp;                                    index_                                  =+0.9649d0                             , &amp;
     &amp;                                    running                                 =+0.0000d0                             , &amp;
     &amp;                                    runningRunning                          =+0.0000d0                             , &amp;
     &amp;                                    wavenumberReference                     =+1.0000d0                             , &amp;
     &amp;                                    runningSmallScalesOnly                  =.false.                                 &amp;
     &amp;                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="transferFunctionLCDM_"                  >
   <constructor>
    transferFunctionEisensteinHu1999         (                                                                                 &amp;
     &amp;                                    neutrinoNumberEffective                 =3.046d0                               , &amp;
     &amp;                                    neutrinoMassSummed                      =0.000d0                               , &amp;
     &amp;                                    darkMatterParticle_                     =darkMatterParticleCDM_                , &amp;
     &amp;                                    cosmologyParameters_                    =cosmologyParameters_                  , &amp;
     &amp;                                    cosmologyFunctions_                     =cosmologyFunctions_                     &amp;
     &amp;                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumNormalizerLCDM_"           >
   <constructor>
    powerSpectrumNormalizerSigma8            (                                                                                 &amp;
     &amp;                                    sigma8                                  =0.8111d+0                             , &amp;
     &amp;                                    tolerance                               =1.0000d-4                             , &amp;
     &amp;                                    integrationFailureIsFatal               =.true.                                , &amp;
     &amp;                                    cosmologyParameters_                    =cosmologyParameters_                  , &amp;
     &amp;                                    cosmologyFunctions_                     =cosmologyFunctions_                   , &amp;
     &amp;                                    transferFunction_                       =transferFunctionLCDM_                   &amp;
     &amp;                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumPrimordialTransferredLCDM_">
   <constructor>
    powerSpectrumPrimordialTransferredSimple(                                                                                  &amp;
     &amp;                                   powerSpectrumPrimordial_                =powerSpectrumPrimordialLCDM_           , &amp;
     &amp;                                   transferFunction_                       =transferFunctionLCDM_                  , &amp;
     &amp;                                   linearGrowth_                           =linearGrowth_                          , &amp;
     &amp;                                   powerSpectrumNormalizer_                =powerSpectrumNormalizerLCDM_             &amp;
     &amp;                                  )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumWindowFunctionLCDM_"       >
   <constructor>
    powerSpectrumWindowFunctionTopHat       (                                                                                  &amp;
     &amp;                                   cosmologyParameters_                    =cosmologyParameters_                     &amp;
     &amp;                                  )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologicalMassVarianceLCDM_"          >
   <constructor>
    cosmologicalMassVarianceFilteredPower   (                                                                                  &amp;
     &amp;                                   tolerance                               =1.0000d-4                              , &amp;
     &amp;                                   toleranceTopHat                         =1.0000d-4                              , &amp;
     &amp;                                   rootVarianceLogarithmicGradientTolerance=1.0d-9                                 , &amp;
     &amp;                                   integrationFailureIsFatal               =.true.                                 , &amp;
     &amp;                                   storeTabulations                        =.true.                                 , &amp;
     &amp;                                   nonMonotonicIsFatal                     =.true.                                 , &amp;
     &amp;                                   monotonicInterpolation                  =.false.                                , &amp;
     &amp;                                   truncateAtParticleHorizon               =.false.                                , &amp;
     &amp;                                   cosmologyParameters_                    =cosmologyParameters_                   , &amp;
     &amp;                                   cosmologyFunctions_                     =cosmologyFunctions_                    , &amp;
     &amp;                                   linearGrowth_                           =linearGrowth_                          , &amp;
     &amp;                                   powerSpectrumPrimordialTransferred_     =powerSpectrumPrimordialTransferredLCDM_, &amp;
     &amp;                                   powerSpectrumWindowFunction_            =powerSpectrumWindowFunctionLCDM_         &amp;
     &amp;                                  )
   </constructor>
  </referenceConstruct>
  !!]
  ! Check that converting from mass to σ(M) and back to mass gives consistent answers at z=0.
  do iMass=1,massCount
     sigma        (iMass)=cosmologicalMassVarianceLCDM_%rootVariance(mass (iMass),cosmologyFunctions_%cosmicTime(1.0d0               ))
     massFromSigma(iMass)=cosmologicalMassVarianceLCDM_%mass        (sigma(iMass),cosmologyFunctions_%cosmicTime(1.0d0               ))
  end do
  call Assert('M -> σ(M) -> M conversion loop at z=0 ',mass,massFromSigma,relTol=1.0d-2)
  ! Check that converting from mass to σ(M) and back to mass gives consistent answers at z=10.
  do iMass=1,massCount
     sigma        (iMass)=cosmologicalMassVarianceLCDM_%rootVariance(mass (iMass),cosmologyFunctions_%cosmicTime(1.0d0/(1.0d0+10.0d0)))
     massFromSigma(iMass)=cosmologicalMassVarianceLCDM_%mass        (sigma(iMass),cosmologyFunctions_%cosmicTime(1.0d0/(1.0d0+10.0d0)))
  end do
  call Assert('M -> σ(M) -> M conversion loop at z=10',mass,massFromSigma,relTol=1.0d-2)
  ! Compute the mass corresponding to 8Mpc/h.
  radius8=8.0d0   /cosmologyParameters_%HubbleConstant(hubbleUnitsLittleH)
  mass8  =4.0d0*Pi*cosmologyParameters_%densityCritical()*cosmologyParameters_%OmegaMatter()*radius8**3/3.0d0
  sigma8=cosmologicalMassVarianceLCDM_%rootVariance(mass8,cosmologyFunctions_%cosmicTime(1.0d0))
  call Assert('σ₈ equals specified value',sigma8,0.8111d0                              ,relTol=1.0d-3)
  call Assert('σ₈ equals value reported' ,sigma8,cosmologicalMassVarianceLCDM_%sigma8(),relTol=1.0d-3)
  ! Check normalization of σ(M) when using a non-top-hat filter. Here, we use a simple power-law power spectrum with index
  ! n=-1, and a sharp k-space filter, and normalize to σ₈=1. For these, the normalization of σ(M₈) can be computed analytically to
  ! be (π√2/3)^{1/3}.
  powerSpectrumPrimordialPowerLaw_         =powerSpectrumPrimordialPowerLaw         (                                                                                    &
       &                                                                             index_                                  =-1.0d0                                   , &
       &                                                                             running                                 =+0.0d0                                   , &
       &                                                                             runningRunning                          =+0.0d0                                   , &
       &                                                                             wavenumberReference                     =+1.0d0                                   , &
       &                                                                             runningSmallScalesOnly                  =.false.                                    &
       &                                                                            )
  transferFunctionIdentity_                =transferFunctionIdentity                (                                                                                    &
       &                                                                             cosmologyParameters_                    =cosmologyParameters_                     , &
       &                                                                             time                                    =13.8d0                                     &
       &                                                                            )
  powerSpectrumNormalizerSimple_           =powerSpectrumNormalizerSigma8           (                                                                                    &
       &                                                                             sigma8                                  =1.0d+0                                   , &
       &                                                                             tolerance                               =1.0d-4                                   , &
       &                                                                             integrationFailureIsFatal               =.true.                                   , &
       &                                                                             cosmologyParameters_                    =cosmologyParameters_                     , &
       &                                                                             cosmologyFunctions_                     =cosmologyFunctions_                      , &
       &                                                                             transferFunction_                       =transferFunctionIdentity_                  &
       &                                                                            )
  powerSpectrumPrimordialTransferredSimple_=powerSpectrumPrimordialTransferredSimple(                                                                                    &
       &                                                                             powerSpectrumPrimordial_                =powerSpectrumPrimordialPowerLaw_         , &
       &                                                                             transferFunction_                       =transferFunctionIdentity_                , &
       &                                                                             linearGrowth_                           =linearGrowth_                            , &
       &                                                                             powerSpectrumNormalizer_                =powerSpectrumNormalizerSimple_             &
       &                                                                            )
  powerSpectrumWindowFunctionSharpKSpace_  =powerSpectrumWindowFunctionSharpKSpace  (                                                                                    &
       &                                                                             cosmologyParameters_                    =cosmologyParameters_                     , &
       &                                                                             normalization                           =0.0d0                                      &
       &                                                                            )
  cosmologicalMassVarianceFilteredPower_   =cosmologicalMassVarianceFilteredPower   (                                                                                    &
       &                                                                             tolerance                               =1.0d-4                                   , &
       &                                                                             toleranceTopHat                         =1.0d-4                                   , &
       &                                                                             rootVarianceLogarithmicGradientTolerance=1.0d-9                                   , &
       &                                                                             integrationFailureIsFatal               =.true.                                   , &
       &                                                                             storeTabulations                        =.true.                                   , &
       &                                                                             nonMonotonicIsFatal                     =.true.                                   , &
       &                                                                             monotonicInterpolation                  =.false.                                  , &
       &                                                                             truncateAtParticleHorizon               =.false.                                  , &
       &                                                                             cosmologyParameters_                    =cosmologyParameters_                     , &
       &                                                                             cosmologyFunctions_                     =cosmologyFunctions_                      , &
       &                                                                             linearGrowth_                           =linearGrowth_                            , &
       &                                                                             powerSpectrumPrimordialTransferred_     =powerSpectrumPrimordialTransferredSimple_, &
       &                                                                             powerSpectrumWindowFunction_            =powerSpectrumWindowFunctionSharpKSpace_    &
       &                                                                            )
  sigma8=cosmologicalMassVarianceFilteredPower_%rootVariance(mass8,cosmologyFunctions_%cosmicTime(1.0d0))
  call Assert('σ(M₈) amplitude with sharp k-space window function',sigma8,(sqrt(2.0d0)*Pi/3.0d0)**(1.0d0/3.0d0),relTol=1.0d-4)
  ! Check that σ(M) at a tabulated mass is unchanged when the tabulation is subsequently extended in either direction. The
  ! tabulation is pinned to an absolute lattice, so extending it moves no abscissa which it already contains and recomputes no
  ! value tabulated at one - which is what makes σ(M), and everything derived from it, independent of the order and extent of
  ! the requests which happen to have driven the tabulation. Before the tabulation was pinned the grid was laid out afresh
  ! across whatever range was then required, and these values moved by of order a part in a thousand.
  !
  ! This object exists solely for this test, and differs from that above only in σ₈ (set through the normalizer of its power
  ! spectrum): the tabulations are cached in memory under a name derived from the parameters of the object, so an object identical
  ! to one already used would simply adopt the tabulation built for it - already spanning the full range - and never extend
  ! anything. Storage to file is disabled for the same reason.
  powerSpectrumNormalizerExtension_          =powerSpectrumNormalizerSigma8            (                                                                                       &
       &                                                                                sigma8                                  =0.9000d+0                                   , &
       &                                                                                tolerance                               =1.0000d-4                                   , &
       &                                                                                integrationFailureIsFatal               =.true.                                      , &
       &                                                                                cosmologyParameters_                    =cosmologyParameters_                        , &
       &                                                                                cosmologyFunctions_                     =cosmologyFunctions_                         , &
       &                                                                                transferFunction_                       =transferFunctionLCDM_                         &
       &                                                                               )
  powerSpectrumPrimordialTransferredExtension_=powerSpectrumPrimordialTransferredSimple(                                                                                       &
       &                                                                                powerSpectrumPrimordial_                =powerSpectrumPrimordialLCDM_                , &
       &                                                                                transferFunction_                       =transferFunctionLCDM_                       , &
       &                                                                                linearGrowth_                           =linearGrowth_                               , &
       &                                                                                powerSpectrumNormalizer_                =powerSpectrumNormalizerExtension_             &
       &                                                                               )
  cosmologicalMassVarianceExtension_       =cosmologicalMassVarianceFilteredPower      (                                                                                       &
       &                                                                                tolerance                               =1.0000d-4                                   , &
       &                                                                                toleranceTopHat                         =1.0000d-4                                   , &
       &                                                                                rootVarianceLogarithmicGradientTolerance=1.0000d-9                                   , &
       &                                                                                integrationFailureIsFatal               =.true.                                      , &
       &                                                                                storeTabulations                        =.false.                                     , &
       &                                                                                nonMonotonicIsFatal                     =.true.                                      , &
       &                                                                                monotonicInterpolation                  =.false.                                     , &
       &                                                                                truncateAtParticleHorizon               =.false.                                     , &
       &                                                                                cosmologyParameters_                    =cosmologyParameters_                        , &
       &                                                                                cosmologyFunctions_                     =cosmologyFunctions_                         , &
       &                                                                                linearGrowth_                           =linearGrowth_                               , &
       &                                                                                powerSpectrumPrimordialTransferred_     =powerSpectrumPrimordialTransferredExtension_, &
       &                                                                                powerSpectrumWindowFunction_            =powerSpectrumWindowFunctionLCDM_              &
       &                                                                               )
  ! Tabulate over a narrow range of mass, and record σ(M) across it.
  do iMass=1,massCountExtension
     sigmaNarrow  (iMass)=cosmologicalMassVarianceExtension_%rootVariance(massExtension(iMass),cosmologyFunctions_%cosmicTime(1.0d0))
  end do
  ! Force the tabulation to be extended, upward in mass and then downward. Every tabulation spans at least the seed range of
  ! 10⁶-10¹⁸ M☉, so the masses requested must lie beyond it to extend anything.
  sigmaForce=cosmologicalMassVarianceExtension_%rootVariance(1.0d20,cosmologyFunctions_%cosmicTime(1.0d0))
  sigmaForce=cosmologicalMassVarianceExtension_%rootVariance(1.0d03,cosmologyFunctions_%cosmicTime(1.0d0))
  do iMass=1,massCountExtension
     sigmaExtended(iMass)=cosmologicalMassVarianceExtension_%rootVariance(massExtension(iMass),cosmologyFunctions_%cosmicTime(1.0d0))
  end do
  call Assert('σ(M) at tabulated masses is unchanged by extension of the tabulation',sigmaNarrow,sigmaExtended,relTol=1.0d-6)
  ! Check that σ(M) at untabulated masses near the ends of the usable range of the tabulation is unchanged when the tabulation is
  ! extended beyond them, with the (default) monotonic interpolator. That interpolator is local, so σ(M) in an interval depends
  ! only on nearby tabulated values - except in the three end intervals, in which the derivatives at the tabulated points can not
  ! be estimated from the full stencil. Those intervals are never used: a mass falling in one extends the tabulation. The test
  ! would therefore fail if the usable range included an end interval, or if the safety margin of an extension left the requested
  ! mass in one. As for the test above, this object differs from the others in σ₈ so that it builds its own tabulation.
  powerSpectrumNormalizerEdge_          =powerSpectrumNormalizerSigma8            (                                                                                  &
       &                                                                           sigma8                                  =0.8500d+0                              , &
       &                                                                           tolerance                               =1.0000d-4                              , &
       &                                                                           integrationFailureIsFatal               =.true.                                 , &
       &                                                                           cosmologyParameters_                    =cosmologyParameters_                   , &
       &                                                                           cosmologyFunctions_                     =cosmologyFunctions_                    , &
       &                                                                           transferFunction_                       =transferFunctionLCDM_                    &
       &                                                                          )
  powerSpectrumPrimordialTransferredEdge_=powerSpectrumPrimordialTransferredSimple(                                                                                  &
       &                                                                           powerSpectrumPrimordial_                =powerSpectrumPrimordialLCDM_           , &
       &                                                                           transferFunction_                       =transferFunctionLCDM_                  , &
       &                                                                           linearGrowth_                           =linearGrowth_                          , &
       &                                                                           powerSpectrumNormalizer_                =powerSpectrumNormalizerEdge_             &
       &                                                                          )
  cosmologicalMassVarianceEdge_          =cosmologicalMassVarianceFilteredPower   (                                                                                  &
       &                                                                           tolerance                               =1.0000d-4                              , &
       &                                                                           toleranceTopHat                         =1.0000d-4                              , &
       &                                                                           rootVarianceLogarithmicGradientTolerance=1.0000d-9                              , &
       &                                                                           integrationFailureIsFatal               =.true.                                 , &
       &                                                                           storeTabulations                        =.false.                                , &
       &                                                                           nonMonotonicIsFatal                     =.true.                                 , &
       &                                                                           monotonicInterpolation                  =.true.                                 , &
       &                                                                           truncateAtParticleHorizon               =.false.                                , &
       &                                                                           cosmologyParameters_                    =cosmologyParameters_                   , &
       &                                                                           cosmologyFunctions_                     =cosmologyFunctions_                    , &
       &                                                                           linearGrowth_                           =linearGrowth_                          , &
       &                                                                           powerSpectrumPrimordialTransferred_     =powerSpectrumPrimordialTransferredEdge_, &
       &                                                                           powerSpectrumWindowFunction_            =powerSpectrumWindowFunctionLCDM_         &
       &                                                                          )
  ! Tabulate over the seed range, and record σ(M), and its logarithmic gradient, near the ends of its usable range. (Requesting
  ! the last two of these masses extends the tabulation, as described above.)
  sigmaForce=cosmologicalMassVarianceEdge_%rootVariance(1.0d11,cosmologyFunctions_%cosmicTime(1.0d0))
  do iMass=1,massCountEdge
     sigmaEdgeNarrow  (iMass)=cosmologicalMassVarianceEdge_%rootVariance                   (massEdge(iMass),cosmologyFunctions_%cosmicTime(1.0d0))
     alphaEdgeNarrow  (iMass)=cosmologicalMassVarianceEdge_%rootVarianceLogarithmicGradient(massEdge(iMass),cosmologyFunctions_%cosmicTime(1.0d0))
  end do
  ! Force the tabulation to be extended, upward in mass and then downward, beyond the seed range.
  sigmaForce=cosmologicalMassVarianceEdge_%rootVariance(1.0d20,cosmologyFunctions_%cosmicTime(1.0d0))
  sigmaForce=cosmologicalMassVarianceEdge_%rootVariance(1.0d03,cosmologyFunctions_%cosmicTime(1.0d0))
  do iMass=1,massCountEdge
     sigmaEdgeExtended(iMass)=cosmologicalMassVarianceEdge_%rootVariance                   (massEdge(iMass),cosmologyFunctions_%cosmicTime(1.0d0))
     alphaEdgeExtended(iMass)=cosmologicalMassVarianceEdge_%rootVarianceLogarithmicGradient(massEdge(iMass),cosmologyFunctions_%cosmicTime(1.0d0))
  end do
  call Assert('σ(M) near the ends of the usable range is unchanged by extension of the tabulation'       ,all(sigmaEdgeNarrow == sigmaEdgeExtended),.true.)
  call Assert('dlogσ/dlogM near the ends of the usable range is unchanged by extension of the tabulation',all(alphaEdgeNarrow == alphaEdgeExtended),.true.)
  ! Check the logarithmic gradient with respect to time of the conditional root-variance of the peak-background split class,
  ! against a centered finite difference of the root-variance itself. The class decorated is an artificial halos variance with a
  ! growth exponent β≠1, so that the growth of the variance is mass-dependent and the gradients of the total and background
  ! variances differ; the zero-point mass is chosen so that the artificial term is comparable to the LCDM variance at the masses
  ! tested.
  cosmologicalMassVarianceArtificialHalos_    =cosmologicalMassVarianceArtificialHalos    (                                                                    &
       &                                                                                   massZeroPoint            =1.0d13                                  , &
       &                                                                                   exponentMass             =-0.8d0                                  , &
       &                                                                                   exponentGrowthFactor     =+2.0d0                                  , &
       &                                                                                   cosmologicalMassVariance_=cosmologicalMassVarianceLCDM_           , &
       &                                                                                   cosmologyFunctions_      =cosmologyFunctions_                     , &
       &                                                                                   linearGrowth_            =linearGrowth_                             &
       &                                                                                  )
  haloEnvironmentFixed_                       =haloEnvironmentFixed                       (                                                                    &
       &                                                                                   cosmologyFunctions_      =cosmologyFunctions_                     , &
       &                                                                                   linearGrowth_            =linearGrowth_                           , &
       &                                                                                   overdensity              =0.0d0                                   , &
       &                                                                                   massEnvironment          =1.0d14                                    &
       &                                                                                  )
  cosmologicalMassVariancePeakBackgroundSplit_=cosmologicalMassVariancePeakBackgroundSplit(                                                                    &
       &                                                                                   factorMassEnvironment    =1.0d0                                   , &
       &                                                                                   haloEnvironment_         =haloEnvironmentFixed_                   , &
       &                                                                                   cosmologicalMassVariance_=cosmologicalMassVarianceArtificialHalos_  &
       &                                                                                  )
  timeGradient=cosmologyFunctions_%cosmicTime(1.0d0/(1.0d0+0.5d0))
  do iMass=1,massCountTime
     gradientTimeAnalytic (iMass)=+cosmologicalMassVariancePeakBackgroundSplit_%rootVarianceLogarithmicGradientTime(massTime(iMass),timeGradient                           )
     gradientTimeNumerical(iMass)=+(                                                                                                                                         &
          &                         +log(cosmologicalMassVariancePeakBackgroundSplit_%rootVariance                 (massTime(iMass),timeGradient*exp(+stepLogarithmicTime))) &
          &                         -log(cosmologicalMassVariancePeakBackgroundSplit_%rootVariance                 (massTime(iMass),timeGradient*exp(-stepLogarithmicTime))) &
          &                        )                                                                                                                                         &
          &                       /2.0d0                                                                                                                                     &
          &                       /stepLogarithmicTime
  end do
  call Assert('dlogσ/dlogt of the peak-background split conditional variance matches a finite difference',gradientTimeAnalytic,gradientTimeNumerical,relTol=1.0d-3)
  ! Check that the peak-background split leaves σ₈ - which is the cosmological value - unchanged. The environment mass is less than
  ! that corresponding to 8h⁻¹Mpc, such that the conditional variance on that scale is zero.
  call Assert('σ₈ is unchanged by the peak-background split',cosmologicalMassVariancePeakBackgroundSplit_%sigma8(),cosmologicalMassVarianceLCDM_%sigma8(),relTol=1.0d-6)
  ! Check that the artificial halos class reports mass-dependent growth of the variance exactly when the growth it computes is
  ! mass-dependent. The decorated LCDM variance grows as D(t), independent of mass. The artificial term grows as D^β(t), so the
  ! growth of the total variance, σ(M,t)/σ(M,t₀), depends on mass for β=2, but not for β=1.
  cosmologicalMassVarianceArtificialHalosUnity_=cosmologicalMassVarianceArtificialHalos   (                                                         &
       &                                                                                   massZeroPoint            =1.0d13                       , &
       &                                                                                   exponentMass             =-0.8d0                       , &
       &                                                                                   exponentGrowthFactor     =+1.0d0                       , &
       &                                                                                   cosmologicalMassVariance_=cosmologicalMassVarianceLCDM_, &
       &                                                                                   cosmologyFunctions_      =cosmologyFunctions_          , &
       &                                                                                   linearGrowth_            =linearGrowth_                  &
       &                                                                                  )
  do iMass=1,massCountTime
     growthArtificialHalos     (iMass)=+cosmologicalMassVarianceArtificialHalos_     %rootVariance(massTime(iMass),timeGradient                         ) &
          &                            /cosmologicalMassVarianceArtificialHalos_     %rootVariance(massTime(iMass),cosmologyFunctions_%cosmicTime(1.0d0))
     growthArtificialHalosUnity(iMass)=+cosmologicalMassVarianceArtificialHalosUnity_%rootVariance(massTime(iMass),timeGradient                         ) &
          &                            /cosmologicalMassVarianceArtificialHalosUnity_%rootVariance(massTime(iMass),cosmologyFunctions_%cosmicTime(1.0d0))
  end do
  call Assert('artificial halos, β=1: growth of σ(M) is mass-independent'          ,growthArtificialHalosUnity                                                       ,spread(growthArtificialHalosUnity(1),1,massCountTime),relTol=1.0d-6)
  call Assert('artificial halos, β=1: growth of σ(M) is reported mass-independent' ,cosmologicalMassVarianceArtificialHalosUnity_%growthIsMassDependent()                                                                  ,.false.      )
  call Assert('artificial halos, β=2: growth of σ(M) is mass-dependent'            ,abs(growthArtificialHalos(massCountTime)/growthArtificialHalos(1)-1.0d0) > 1.0d-2                                                      ,.true.       )
  call Assert('artificial halos, β=2: growth of σ(M) is reported mass-dependent'   ,cosmologicalMassVarianceArtificialHalos_     %growthIsMassDependent()                                                                  ,.true.       )
  ! Check that the mass corresponding to a given root-variance in the artificial halos class inverts the root-variance, at the
  ! present day and at an earlier time (at which the artificial term, which scales as D^{2β} with β=2, has a different
  ! normalization relative to the LCDM variance).
  do iMass=1,massCountInverse
     massInvertedPresent(iMass)=cosmologicalMassVarianceArtificialHalos_%mass(                                                                                                                 &
          &                                                                   cosmologicalMassVarianceArtificialHalos_%rootVariance(massInverse(iMass),cosmologyFunctions_%cosmicTime(1.0d0)), &
          &                                                                                                                                            cosmologyFunctions_%cosmicTime(1.0d0)   &
          &                                                                  )
     massInvertedPast   (iMass)=cosmologicalMassVarianceArtificialHalos_%mass(                                                                                                                 &
          &                                                                   cosmologicalMassVarianceArtificialHalos_%rootVariance(massInverse(iMass),timeGradient                         ), &
          &                                                                                                                                            timeGradient                            &
          &                                                                  )
  end do
  call Assert('M(σ) inverts σ(M) for the artificial halos variance at z=0'  ,massInvertedPresent,massInverse,relTol=1.0d-5)
  call Assert('M(σ) inverts σ(M) for the artificial halos variance at z=0.5',massInvertedPast   ,massInverse,relTol=1.0d-5)
  ! Check M(σ) for a mass-dependent growth of σ(M), where σ(M) is tabulated at a set of times, for a σ which lies beyond the
  ! tabulated range of masses at the requested time, but not at the earliest tabulated time. Since σ(M) grows with time, the
  ! earliest table has the smallest σ at the maximum tabulated mass, so this requires that the tabulation be extended to higher
  ! mass based on the tables at the requested time, not on the earliest table.
  !
  ! Write the LCDM power spectrum to a file at a set of redshifts. A power spectrum read from a file is treated as having
  ! mass-dependent growth.
  wavenumberFile=Make_Range(1.0d-6,1.0d4,countWavenumberFile,rangeTypeLogarithmic)
  do iRedshift=1,countRedshiftFile
     do iMass=1,countWavenumberFile
        powerFile(iMass,iRedshift)=powerSpectrumPrimordialTransferredLCDM_%power(                                                                                                          &
             &                                                                   wavenumberFile(iMass)                                                                                   , &
             &                                                                   cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshiftFile(iRedshift)))  &
             &                                                                  )
     end do
  end do
  ! The file and group are closed when they are finalized at the end of this block.
  block
    type(hdf5File ) :: fileObject
    type(hdf5Group) :: groupParameters
    fileObject     =hdf5File('testSuite/outputs/sigmaPowerSpectrumFile.hdf5',overWrite=.true.,readOnly=.false.)
    call fileObject     %writeAttribute(1                                     ,'fileFormat'             )
    call fileObject     %writeAttribute('extrapolate'                         ,'extrapolationWavenumber')
    call fileObject     %writeAttribute('extrapolate'                         ,'extrapolationRedshift'  )
    call fileObject     %writeDataset  (wavenumberFile                        ,'wavenumber'             )
    call fileObject     %writeDataset  (redshiftFile                          ,'redshift'               )
    call fileObject     %writeDataset  (powerFile                             ,'power'                  )
    groupParameters=fileObject%openGroup('parameters')
    call groupParameters%writeAttribute(cosmologyParameters_%OmegaMatter    (),'OmegaMatter'            )
    call groupParameters%writeAttribute(cosmologyParameters_%OmegaDarkEnergy(),'OmegaDarkEnergy'        )
    call groupParameters%writeAttribute(cosmologyParameters_%OmegaBaryon    (),'OmegaBaryon'            )
    call groupParameters%writeAttribute(cosmologyParameters_%HubbleConstant (),'HubbleConstant'         )
    call groupParameters%writeAttribute(cosmologyParameters_%temperatureCMB (),'temperatureCMB'         )
  end block
  ! Build two mass variance objects using this power spectrum. Tabulations are not stored to file, and the two objects use
  ! different tolerances, so that they do not share a tabulation through the in-memory cache (which is keyed by a descriptor of
  ! the object): neither can then see a tabulation extended by the other.
  powerSpectrumNormalizerIdentity_       =powerSpectrumNormalizerIdentity      (                                                                                                 )
  powerSpectrumPrimordialTransferredFile_=powerSpectrumPrimordialTransferredFile(                                                                                                  &
       &                                                                        fileName                                =var_str('testSuite/outputs/sigmaPowerSpectrumFile.hdf5'), &
       &                                                                        cosmologyParameters_                    =cosmologyParameters_                                    , &
       &                                                                        cosmologyFunctions_                     =cosmologyFunctions_                                     , &
       &                                                                        powerSpectrumNormalizer_                =powerSpectrumNormalizerIdentity_                          &
       &                                                                       )
  cosmologicalMassVarianceFileReference_ =cosmologicalMassVarianceFilteredPower (                                                                                                  &
       &                                                                        tolerance                               =2.0000d-4                                               , &
       &                                                                        toleranceTopHat                         =1.0000d-4                                               , &
       &                                                                        rootVarianceLogarithmicGradientTolerance=1.0d-9                                                  , &
       &                                                                        integrationFailureIsFatal               =.true.                                                  , &
       &                                                                        storeTabulations                        =.false.                                                 , &
       &                                                                        nonMonotonicIsFatal                     =.true.                                                  , &
       &                                                                        monotonicInterpolation                  =.false.                                                 , &
       &                                                                        truncateAtParticleHorizon               =.false.                                                 , &
       &                                                                        cosmologyParameters_                    =cosmologyParameters_                                    , &
       &                                                                        cosmologyFunctions_                     =cosmologyFunctions_                                     , &
       &                                                                        linearGrowth_                           =linearGrowth_                                           , &
       &                                                                        powerSpectrumPrimordialTransferred_     =powerSpectrumPrimordialTransferredFile_                 , &
       &                                                                        powerSpectrumWindowFunction_            =powerSpectrumWindowFunctionLCDM_                          &
       &                                                                       )
  cosmologicalMassVarianceFileEarly_     =cosmologicalMassVarianceFilteredPower (                                                                                                  &
       &                                                                        tolerance                               =1.0000d-4                                               , &
       &                                                                        toleranceTopHat                         =1.0000d-4                                               , &
       &                                                                        rootVarianceLogarithmicGradientTolerance=1.0d-9                                                  , &
       &                                                                        integrationFailureIsFatal               =.true.                                                  , &
       &                                                                        storeTabulations                        =.false.                                                 , &
       &                                                                        nonMonotonicIsFatal                     =.true.                                                  , &
       &                                                                        monotonicInterpolation                  =.false.                                                 , &
       &                                                                        truncateAtParticleHorizon               =.false.                                                 , &
       &                                                                        cosmologyParameters_                    =cosmologyParameters_                                    , &
       &                                                                        cosmologyFunctions_                     =cosmologyFunctions_                                     , &
       &                                                                        linearGrowth_                           =linearGrowth_                                           , &
       &                                                                        powerSpectrumPrimordialTransferred_     =powerSpectrumPrimordialTransferredFile_                 , &
       &                                                                        powerSpectrumWindowFunction_            =powerSpectrumWindowFunctionLCDM_                          &
       &                                                                       )
  ! The reference object gives σ at z=0 for a mass of 10²¹M☉. This is above the maximum mass of the initial tabulation, which
  ! (with its safety margin) extends to 10²⁰M☉.
  timePresent       =cosmologyFunctions_%cosmicTime(1.0d0)
  timeEarly         =cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(5.0d1))
  rootVarianceTarget=cosmologicalMassVarianceFileReference_%rootVariance(1.0d21,timePresent)
  ! First evaluate the second object at z=50, so that its tabulation extends to early times (its earliest tabulated time is
  ! t≈0.02 Gyr). At the maximum tabulated mass, 10²⁰M☉, σ is then 6×10⁻⁵ in the earliest table and 4×10⁻³ at z=0. Since σ ∝
  ! M^{-2/3} at these masses, σ(10²¹M☉,z=0)≈9×10⁻⁴ lies between the two: it is beyond the tabulated range at z=0, but not in
  ! the earliest table.
  rootVarianceEarly =cosmologicalMassVarianceFileEarly_    %rootVariance(1.0d12,timeEarly  )
  ! Now find the mass corresponding to the target σ at z=0. This must be the mass from which the target was computed.
  massFromRootVarianceFile=cosmologicalMassVarianceFileEarly_%mass(rootVarianceTarget,timePresent)
  call Assert('M(σ) with mass-dependent growth, beyond the tabulated range at the requested time only',massFromRootVarianceFile,1.0d21,relTol=1.0d-2)
  ! End unit tests.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Tests_Sigma
