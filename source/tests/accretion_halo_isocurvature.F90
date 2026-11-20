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
Contains a program which tests the correction to halo accretion due to isocurvature perturbations from :cite:t:`jessop_ripples_2026`.
!!}

program Tests_Accretion_Halo_Isocurvature
  !!{RST
  Tests the correction to halo accretion due to isocurvature perturbations from :cite:t:`jessop_ripples_2026`. Compares results for halos of mass :math:`10^{11}\mathrm{M}_\odot` to their stated result :cite:p:`jessop_ripples_2026`.
  !!}
  use :: Accretion_Halos                     , only : accretionHaloIsocurvature
  use :: Cosmology_Parameters                , only : cosmologyParametersSimple
  use :: Cosmology_Functions                 , only : cosmologyFunctionsMatterLambda                              , cosmologyFunctionsMatterDarkEnergy
  use :: Cosmological_Density_Field          , only : criticalOverdensitySphericalCollapseClsnlssMttrCsmlgclCnstnt, cosmologicalMassVarianceFilteredPower
  use :: Dark_Matter_Particles               , only : darkMatterParticleCDM
  use :: Display                             , only : displayVerbositySet                                         , verbosityLevelStandard
  use :: Events_Hooks                        , only : eventsHooksInitialize
  use :: Functions_Global_Utilities          , only : Functions_Global_Set
  use :: Galacticus_Nodes                    , only : nodeClassHierarchyInitialize                                , nodeComponentBasic                   , treeNode                               , nodeClassHierarchyFinalize  , &
       &                                              nodeComponentDarkMatterProfile
  use :: Node_Components                     , only : Node_Components_Initialize                                  , Node_Components_Thread_Initialize    , Node_Components_Thread_Uninitialize    , Node_Components_Uninitialize
  use :: Input_Paths                         , only : inputPath                                                   , pathTypeExec
  use :: Input_Parameters                    , only : inputParameters
  use :: Linear_Growth                       , only : linearGrowthCollisionlessMatter
  use :: Power_Spectra_Primordial            , only : powerSpectrumPrimordialPowerLaw
  use :: Power_Spectra_Primordial_Transferred, only : powerSpectrumPrimordialTransferredSimple
  use :: Power_Spectrum_Normalizers          , only : powerSpectrumNormalizerSigma8
  use :: Power_Spectrum_Window_Functions     , only : powerSpectrumWindowFunctionTopHat
  use :: Transfer_Functions                  , only : transferFunctionEisensteinHu1999
  use :: Unit_Tests                          , only : Assert                                                      , Unit_Tests_Begin_Group               , Unit_Tests_End_Group, Unit_Tests_Finish
  use :: ISO_Varying_String                  , only : assignment(=)                                               , operator(//)                         , varying_string
  implicit none
  type            (treeNode                                                    ), pointer                 :: node
  class           (nodeComponentBasic                                          ), pointer                 :: basic
  type            (accretionHaloIsocurvature                                   ), pointer                 :: accretionHalo_                    , accretionHaloNull      => null()
  ! Objects and workspace used to check that the tabulation of correlations does not depend on the order in which halo masses
  ! are requested of it. These masses all lie above that used for the test against the published result, so that none of them
  ! requires the perturbations to be computed to a larger wavenumber than has already been reached.
  double precision                                                              , dimension(3), parameter :: massOrder=[1.0d11,2.0d11,5.0d11]
  type            (accretionHaloIsocurvature                                   )                          :: accretionHaloAscending            , accretionHaloDescending, &
       &                                                                                                     accretionHaloDarkEnergy
  type            (cosmologyFunctionsMatterDarkEnergy                          ), pointer                 :: cosmologyFunctionsDarkEnergy_
  double precision                                                              , dimension(3)            :: fractionAscending                 , fractionDescending
  integer                                                                                                 :: i
  type            (cosmologyParametersSimple                                   ), pointer                 :: cosmologyParameters_
  type            (cosmologyFunctionsMatterLambda                              ), pointer                 :: cosmologyFunctions_
  type            (linearGrowthCollisionlessMatter                             ), pointer                 :: linearGrowth_
  type            (cosmologicalMassVarianceFilteredPower                       ), pointer                 :: cosmologicalMassVariance_
  type            (powerSpectrumWindowFunctionTopHat                           ), pointer                 :: powerSpectrumWindowFunction_
  type            (powerSpectrumPrimordialPowerLaw                             ), pointer                 :: powerSpectrumPrimordial_
  type            (transferFunctionEisensteinHu1999                            ), pointer                 :: transferFunction_
  type            (powerSpectrumPrimordialTransferredSimple                    ), pointer                 :: powerSpectrumPrimordialTransferred_
  type            (powerSpectrumNormalizerSigma8                               ), pointer                 :: powerSpectrumNormalizer_
  type            (darkMatterParticleCDM                                       ), pointer                 :: darkMatterParticle_
  type            (criticalOverdensitySphericalCollapseClsnlssMttrCsmlgclCnstnt), pointer                 :: criticalOverdensity_
  double precision                                                                                        :: fractionRelative                  , fractionRelativeDarkEnergy
  type            (inputParameters                                             )                          :: parameters
  type            (varying_string                                              )                          :: parameterFile

  ! Initialize.
  parameterFile=inputPath(pathTypeExec)//'testSuite/parameters/accretionHaloIsocurvature.xml'
  parameters   =inputParameters(parameterFile)
  call displayVerbositySet              (verbosityLevelStandard)
  call eventsHooksInitialize            (                      )
  call Functions_Global_Set             (                      )
  call nodeClassHierarchyInitialize     (parameters            )
  call Node_Components_Initialize       (parameters            )
  call Node_Components_Thread_Initialize(parameters            )
  ! Construct all required objects.
  allocate(accretionHalo_                     )
  allocate(cosmologyParameters_               )
  allocate(cosmologyFunctions_                )
  allocate(linearGrowth_                      )
  allocate(cosmologicalMassVariance_          )
  allocate(powerSpectrumWindowFunction_       )
  allocate(powerSpectrumPrimordial_           )
  allocate(transferFunction_                  )
  allocate(powerSpectrumNormalizer_           )
  allocate(powerSpectrumPrimordialTransferred_)
  allocate(darkMatterParticle_                )
  allocate(criticalOverdensity_               )
  !![
  <referenceConstruct object="darkMatterParticle_"                >
   <constructor>
    darkMatterParticleCDM                                       (                                                                                  &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyParameters_"               >
   <constructor>
    cosmologyParametersSimple                                   (                                                                                  &amp;
     &amp;                                                       OmegaMatter                             = 0.3060d0                              , &amp;
     &amp;                                                       OmegaBaryon                             = 0.0486d0                              , &amp;
     &amp;                                                       OmegaDarkEnergy                         = 0.6940d0                              , &amp;
     &amp;                                                       temperatureCMB                          = 2.7255d0                              , &amp;
     &amp;                                                       HubbleConstant                          =68.1000d0                                &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctions_"                >
   <constructor>
    cosmologyFunctionsMatterLambda                              (                                                                                  &amp;
     &amp;                                                       cosmologyParameters_                    =cosmologyParameters_                     &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="linearGrowth_"                      >
   <constructor>
    linearGrowthCollisionlessMatter                             (                                                                                  &amp;
     &amp;                                                       cosmologyParameters_                    =cosmologyParameters_                   , &amp;
     &amp;                                                       cosmologyFunctions_                     =cosmologyFunctions_                      &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumPrimordial_"           >
   <constructor>
    powerSpectrumPrimordialPowerLaw                             (                                                                                  &amp;
     &amp;                                                       index_                                  =+0.967d0                               , &amp;
     &amp;                                                       running                                 =+0.000d0                               , &amp;
     &amp;                                                       runningRunning                          =+0.000d0                               , &amp;
     &amp;                                                       wavenumberReference                     =+1.000d0                               , &amp;
     &amp;                                                       runningSmallScalesOnly                  =.false.                                  &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="transferFunction_"                  >
   <constructor>
    transferFunctionEisensteinHu1999                            (                                                                                  &amp;
     &amp;                                                       neutrinoNumberEffective                 =3.046d0                                , &amp;
     &amp;                                                       neutrinoMassSummed                      =0.0d0                                  , &amp;
     &amp;                                                       darkMatterParticle_                     =darkMatterParticle_                    , &amp;
     &amp;                                                       cosmologyParameters_                    =cosmologyParameters_                   , &amp;
     &amp;                                                       cosmologyFunctions_                     =cosmologyFunctions_                      &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumNormalizer_">
   <constructor>
    powerSpectrumNormalizerSigma8                               (                                                                                  &amp;
     &amp;                                                       sigma8                                  =0.807d+0                               , &amp;
     &amp;                                                       tolerance                               =1.000d-4                               , &amp;
     &amp;                                                       integrationFailureIsFatal               =.true.                                 , &amp;
     &amp;                                                       cosmologyParameters_                    =cosmologyParameters_                   , &amp;
     &amp;                                                       cosmologyFunctions_                     =cosmologyFunctions_                    , &amp;
     &amp;                                                       transferFunction_                       =transferFunction_                        &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumPrimordialTransferred_">
   <constructor>
    powerSpectrumPrimordialTransferredSimple                    (                                                                                  &amp;
     &amp;                                                       powerSpectrumPrimordial_                =powerSpectrumPrimordial_               , &amp;
     &amp;                                                       transferFunction_                       =transferFunction_                      , &amp;
     &amp;                                                       linearGrowth_                           =linearGrowth_                          , &amp;
     &amp;                                                       powerSpectrumNormalizer_                =powerSpectrumNormalizer_                 &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumWindowFunction_"       >
   <constructor>
    powerSpectrumWindowFunctionTopHat                           (                                                                                  &amp;
     &amp;                                                       cosmologyParameters_                    =cosmologyParameters_                     &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologicalMassVariance_"          >
   <constructor>
    cosmologicalMassVarianceFilteredPower                       (                                                                                  &amp;
     &amp;                                                       tolerance                               =1.000d-4                               , &amp;
     &amp;                                                       toleranceTopHat                         =1.000d-4                               , &amp;
     &amp;                                                       rootVarianceLogarithmicGradientTolerance=1.000d-9                               , &amp;
     &amp;                                                       integrationFailureIsFatal               =.true.                                 , &amp;
     &amp;                                                       storeTabulations                        =.true.                                 , &amp;
     &amp;                                                       nonMonotonicIsFatal                     =.true.                                 , &amp;
     &amp;                                                       monotonicInterpolation                  =.false.                                , &amp;
     &amp;                                                       truncateAtParticleHorizon               =.false.                                , &amp;
     &amp;                                                       cosmologyParameters_                    =cosmologyParameters_                   , &amp;
     &amp;                                                       cosmologyFunctions_                     =cosmologyFunctions_                    , &amp;
     &amp;                                                       linearGrowth_                           =linearGrowth_                          , &amp;
     &amp;                                                       powerSpectrumPrimordialTransferred_     =powerSpectrumPrimordialTransferred_    , &amp;
     &amp;                                                       powerSpectrumWindowFunction_            =powerSpectrumWindowFunction_             &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="criticalOverdensity_"               >
   <constructor>
    criticalOverdensitySphericalCollapseClsnlssMttrCsmlgclCnstnt(                                                                                  &amp;
     &amp;                                                       cosmologyFunctions_                     =cosmologyFunctions_                    , &amp;
     &amp;                                                       linearGrowth_                           =linearGrowth_                          , &amp;
     &amp;                                                       cosmologicalMassVariance_               =cosmologicalMassVariance_              , &amp;
     &amp;                                                       darkMatterParticle_                     =darkMatterParticle_                    , &amp;
     &amp;                                                       normalization                           =1.0d0,                                   &amp;
     &amp;                                                       tableStore                              =.true.                                   &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="accretionHalo_"                     >
   <constructor>
    accretionHaloIsocurvature                                   (                                                                                  &amp;
     &amp;                                                       countPerDecade                          =0                                      , &amp;
     &amp;                                                       accretionHalo_                          =accretionHaloNull                      , &amp;
     &amp;                                                       cosmologyParameters_                    =cosmologyParameters_                   , &amp;
     &amp;                                                       cosmologyFunctions_                     =cosmologyFunctions_                    , &amp;
     &amp;                                                       criticalOverdensity_                    =criticalOverdensity_                   , &amp;
     &amp;                                                       linearGrowth_                           =linearGrowth_                            &amp;
     &amp;                                                      )
   </constructor>
  </referenceConstruct>
  !!]
  ! Build a node at the present day with a mass of 10¹¹M☉.
  node  => treeNode      (                 )
  basic => node    %basic(autoCreate=.true.)
  call basic%timeSet            (cosmologyFunctions_%cosmicTime(1.0d00))
  call basic%timeLastIsolatedSet(cosmologyFunctions_%cosmicTime(1.0d00))
  call basic%massSet            (                               1.0d11 )
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Accretion onto halos: isocurvature perturbation correction")
  ! Get the accreted fraction (relative to the universal baryon fraction).
  fractionRelative=accretionHalo_%fraction(node)
  call Assert('Relative baryon fraction for 10¹¹M☉ halo at z=0',fractionRelative,1.0d0-0.0069d0,relTol=1.0d-4)
  ! Check that the tabulation of correlations does not depend on the order in which halo masses are requested of it. The masses
  ! tabulated are points of an absolute lattice, so two objects asked for the same halo masses must agree exactly, whichever
  ! order they were asked in and however far each extended its tabulation before answering. Without pinning the tabulation is
  ! laid out afresh across whatever range has accumulated, and the two disagree at the level of the interpolation error.
  accretionHaloAscending =accretionHaloIsocurvature(                                            &
       &                                            countPerDecade      =0                    , &
       &                                            accretionHalo_      =accretionHaloNull    , &
       &                                            cosmologyParameters_=cosmologyParameters_ , &
       &                                            cosmologyFunctions_ =cosmologyFunctions_  , &
       &                                            criticalOverdensity_=criticalOverdensity_ , &
       &                                            linearGrowth_       =linearGrowth_          &
       &                                           )
  accretionHaloDescending=accretionHaloIsocurvature(                                            &
       &                                            countPerDecade      =0                    , &
       &                                            accretionHalo_      =accretionHaloNull    , &
       &                                            cosmologyParameters_=cosmologyParameters_ , &
       &                                            cosmologyFunctions_ =cosmologyFunctions_  , &
       &                                            criticalOverdensity_=criticalOverdensity_ , &
       &                                            linearGrowth_       =linearGrowth_          &
       &                                           )
  do i=1,size(massOrder)
     call basic%massSet(massOrder(i))
     fractionAscending (i)=accretionHaloAscending %fraction(node)
  end do
  do i=size(massOrder),1,-1
     call basic%massSet(massOrder(i))
     fractionDescending(i)=accretionHaloDescending%fraction(node)
  end do
  call Assert('Relative baryon fraction is independent of the order in which halo masses are requested',fractionAscending,fractionDescending,absTol=0.0d0)
  ! Check that the dark energy equation of state is passed to CLASS when computing perturbations. With w=-0.8 (rather than a
  ! cosmological constant) the perturbations, and so the relative baryon fraction, must differ. Only the CLASS calculation is
  ! given the w=-0.8 cosmology - the critical overdensity and linear growth objects are deliberately left as for a cosmological
  ! constant, so that only the CLASS perturbations differ. The linear growth to the present is then smaller (D₀=0.734 rather
  ! than 0.783 for Ω_M=0.306), so the suppression, 1-f, of the baryon fraction is larger, by a factor of about 1.07.
  allocate(cosmologyFunctionsDarkEnergy_)
  !![
  <referenceConstruct object="cosmologyFunctionsDarkEnergy_">
   <constructor>
    cosmologyFunctionsMatterDarkEnergy(                                                    &amp;
     &amp;                             cosmologyParameters_       =cosmologyParameters_  , &amp;
     &amp;                             darkEnergyEquationOfStateW0=-0.8d0                , &amp;
     &amp;                             darkEnergyEquationOfStateW1=+0.0d0                  &amp;
     &amp;                            )
   </constructor>
  </referenceConstruct>
  !!]
  accretionHaloDarkEnergy=accretionHaloIsocurvature(                                                    &
       &                                            countPerDecade      =0                            , &
       &                                            accretionHalo_      =accretionHaloNull            , &
       &                                            cosmologyParameters_=cosmologyParameters_         , &
       &                                            cosmologyFunctions_ =cosmologyFunctionsDarkEnergy_, &
       &                                            criticalOverdensity_=criticalOverdensity_         , &
       &                                            linearGrowth_       =linearGrowth_                  &
       &                                           )
  call basic%massSet(1.0d11)
  fractionRelativeDarkEnergy=accretionHaloDarkEnergy%fraction(node)
  call Assert(                                                                                                  &
       &      'Relative baryon fraction depends on the dark energy equation of state'                              , &
       &      (1.0d0-fractionRelativeDarkEnergy)/(1.0d0-fractionRelative) > 1.02d0                                 &
       &      .and.                                                                                                &
       &      (1.0d0-fractionRelativeDarkEnergy)/(1.0d0-fractionRelative) < 1.12d0                               , &
       &      .true.                                                                                               &
       &     )
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  ! Clean up.
  call parameters%reset  ()
  call parameters%destroy()
  !![
  <objectDestructor name="accretionHalo_"                     />
  <objectDestructor name="cosmologyParameters_"               />
  <objectDestructor name="cosmologyFunctions_"                />
  <objectDestructor name="cosmologyFunctionsDarkEnergy_"      />
  <objectDestructor name="linearGrowth_"                      />
  <objectDestructor name="cosmologicalMassVariance_"          />
  <objectDestructor name="powerSpectrumWindowFunction_"       />
  <objectDestructor name="powerSpectrumPrimordial_"           />
  <objectDestructor name="transferFunction_"                  />
  <objectDestructor name="powerSpectrumPrimordialTransferred_"/>
  <objectDestructor name="powerSpectrumNormalizer_"           />
  <objectDestructor name="darkMatterParticle_"                />
  <objectDestructor name="criticalOverdensity_"               />
  !!]
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()
end program Tests_Accretion_Halo_Isocurvature
