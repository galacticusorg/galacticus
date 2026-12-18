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
Contains a program which tests spherical collapse calculations for a dark energy Universe, specifically using an open cosmology.
!!}

program Tests_Spherical_Collapse_Dark_Energy_Open
  !!{RST
  Tests spherical collapse calculations for a dark energy Universe, specifically using an open cosmology. Compares results to the analytic solution (e.g. :cite:author:`kitayama_semianalytic_1996` :cite:year:`kitayama_semianalytic_1996`; eqn. A4).
  !!}
  use :: Cosmology_Functions                 , only : cosmologyFunctionsMatterDarkEnergy
  use :: Cosmology_Parameters                , only : cosmologyParametersSimple
  use :: Cosmological_Density_Field          , only : criticalOverdensitySphericalCollapseClsnlssMttrDrkEnrgy  , cosmologicalMassVarianceFilteredPower
  use :: Dark_Matter_Particles               , only : darkMatterParticleCDM
  use :: Display                             , only : displayVerbositySet                                      , verbosityLevelStandard
  use :: Events_Hooks                        , only : eventsHooksInitialize
  use :: Linear_Growth                       , only : linearGrowthCollisionlessMatter
  use :: Numerical_Constants_Math            , only : Pi
  use :: Power_Spectra_Primordial            , only : powerSpectrumPrimordialPowerLaw
  use :: Power_Spectra_Primordial_Transferred, only : powerSpectrumPrimordialTransferredSimple
  use :: Power_Spectrum_Normalizers          , only : powerSpectrumNormalizerSigma8
  use :: Power_Spectrum_Window_Functions     , only : powerSpectrumWindowFunctionTopHat
  use :: Transfer_Functions                  , only : transferFunctionEisensteinHu1999
  use :: Unit_Tests                          , only : Assert                                                   , Unit_Tests_Begin_Group               , Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  double precision                                                           , dimension(7) :: redshift                           =[0.0d0,1.0d0,3.0d0,7.0d0,15.0d0,31.0d0,63.0d0]
  type            (cosmologyParametersSimple                                )               :: cosmologyParameters_
  type            (cosmologyFunctionsMatterDarkEnergy                       )               :: cosmologyFunctions_
  type            (linearGrowthCollisionlessMatter                          )               :: linearGrowth_
  type            (cosmologicalMassVarianceFilteredPower                    )               :: cosmologicalMassVariance_
  type            (powerSpectrumWindowFunctionTopHat                        )               :: powerSpectrumWindowFunction_
  type            (powerSpectrumPrimordialPowerLaw                          )               :: powerSpectrumPrimordial_
  type            (transferFunctionEisensteinHu1999                         )               :: transferFunction_
  type            (powerSpectrumPrimordialTransferredSimple                 )               :: powerSpectrumPrimordialTransferred_
  type            (powerSpectrumNormalizerSigma8                            )               :: powerSpectrumNormalizer_
  type            (darkMatterParticleCDM                                    )               :: darkMatterParticle_
  type            (criticalOverdensitySphericalCollapseClsnlssMttrDrkEnrgy  )               :: criticalOverdensity_
  character       (len=1024                                                 )               :: message
  integer                                                                                   :: iExpansion
  double precision                                                                          :: age                                                                               , criticalOverdensityValue, &
       &                                                                                       criticalOverdensityExpected                                                       , etaf                    , &
       &                                                                                       expansionFactor

  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Initialize event hooks.
  call eventsHooksInitialize()
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="Power_Spectrum_Normalizer_Utilities"/>
  !!]
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Spherical collapse: dark energy solver (open cosmology)")
  ! Test spherical collapse in a flat universe.
  !![
  <referenceConstruct object="darkMatterParticle_"                >
   <constructor>
    darkMatterParticleCDM                                    (                                                                                  &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyParameters_"               >
   <constructor>
    cosmologyParametersSimple                                (                                                                                  &amp;
     &amp;                                                    OmegaMatter                             = 0.3d0                                 , &amp;
     &amp;                                                    OmegaBaryon                             = 0.0d0                                 , &amp;
     &amp;                                                    OmegaDarkEnergy                         = 0.0d0                                 , &amp;
     &amp;                                                    temperatureCMB                          = 2.7d0                                 , &amp;
     &amp;                                                    HubbleConstant                          =70.0d0                                   &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctions_"                >
   <constructor>
    cosmologyFunctionsMatterDarkEnergy                       (                                                                                  &amp;
     &amp;                                                    cosmologyParameters_                    =cosmologyParameters_                  ,  &amp;
     &amp;                                                    darkEnergyEquationOfStateW0             =-1.0d0                                ,  &amp;
     &amp;                                                    darkEnergyEquationOfStateW1             =+0.0d0                                   &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="linearGrowth_"                      >
   <constructor>
    linearGrowthCollisionlessMatter                          (                                                                                  &amp;
     &amp;                                                    cosmologyParameters_                    =cosmologyParameters_                   , &amp;
     &amp;                                                    cosmologyFunctions_                     =cosmologyFunctions_                      &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumPrimordial_"           >
   <constructor>
    powerSpectrumPrimordialPowerLaw                          (                                                                                  &amp;
     &amp;                                                    index_                                  =+1.0d0                                 , &amp;
     &amp;                                                    running                                 =+0.0d0                                 , &amp;
     &amp;                                                    runningRunning                          =+0.0d0                                 , &amp;
     &amp;                                                    wavenumberReference                     =+1.0d0                                 , &amp;
     &amp;                                                    runningSmallScalesOnly                  =.false.                                  &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="transferFunction_"                  >
   <constructor>
    transferFunctionEisensteinHu1999                         (                                                                                  &amp;
     &amp;                                                    neutrinoNumberEffective                 =3.046d0                                , &amp;
     &amp;                                                    neutrinoMassSummed                      =0.0d0                                  , &amp;
     &amp;                                                    darkMatterParticle_                     =darkMatterParticle_                    , &amp;
     &amp;                                                    cosmologyParameters_                    =cosmologyParameters_                   , &amp;
     &amp;                                                    cosmologyFunctions_                     =cosmologyFunctions_                      &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumNormalizer_">
   <constructor>
    powerSpectrumNormalizerSigma8                            (                                                                                  &amp;
     &amp;                                                    sigma8                                  =0.8d0                                  , &amp;
     &amp;                                                    tolerance                               =1.0d-4                                 , &amp;
     &amp;                                                    integrationFailureIsFatal               =.true.                                 , &amp;
     &amp;                                                    cosmologyParameters_                    =cosmologyParameters_                   , &amp;
     &amp;                                                    cosmologyFunctions_                     =cosmologyFunctions_                    , &amp;
     &amp;                                                    transferFunction_                       =transferFunction_                        &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumPrimordialTransferred_">
   <constructor>
    powerSpectrumPrimordialTransferredSimple                 (                                                                                  &amp;
     &amp;                                                    powerSpectrumPrimordial_                =powerSpectrumPrimordial_               , &amp;
     &amp;                                                    transferFunction_                       =transferFunction_                      , &amp;
     &amp;                                                    linearGrowth_                           =linearGrowth_                          , &amp;
     &amp;                                                    powerSpectrumNormalizer_                =powerSpectrumNormalizer_                 &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumWindowFunction_"       >
   <constructor>
    powerSpectrumWindowFunctionTopHat                        (                                                                                  &amp;
     &amp;                                                    cosmologyParameters_                    =cosmologyParameters_                     &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologicalMassVariance_"          >
   <constructor>
    cosmologicalMassVarianceFilteredPower                    (                                                                                  &amp;
     &amp;                                                    tolerance                               =1.0d-4                                 , &amp;
     &amp;                                                    toleranceTopHat                         =1.0d-4                                 , &amp;
     &amp;                                                    rootVarianceLogarithmicGradientTolerance=1.0d-9                                 , &amp;
     &amp;                                                    integrationFailureIsFatal               =.true.                                 , &amp;
     &amp;                                                    storeTabulations                        =.true.                                 , &amp;
     &amp;                                                    nonMonotonicIsFatal                     =.true.                                 , &amp;
     &amp;                                                    monotonicInterpolation                  =.false.                                , &amp;
     &amp;                                                    truncateAtParticleHorizon               =.false.                                , &amp;
     &amp;                                                    cosmologyParameters_                    =cosmologyParameters_                   , &amp;
     &amp;                                                    cosmologyFunctions_                     =cosmologyFunctions_                    , &amp;
     &amp;                                                    linearGrowth_                           =linearGrowth_                          , &amp;
     &amp;                                                    powerSpectrumPrimordialTransferred_     =powerSpectrumPrimordialTransferred_    , &amp;
     &amp;                                                    powerSpectrumWindowFunction_            =powerSpectrumWindowFunction_             &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="criticalOverdensity_"               >
   <constructor>
    criticalOverdensitySphericalCollapseClsnlssMttrDrkEnrgy  (                                                                                  &amp;
     &amp;                                                    cosmologyFunctions_                     =cosmologyFunctions_                    , &amp;
     &amp;                                                    linearGrowth_                           =linearGrowth_                          , &amp;
     &amp;                                                    cosmologicalMassVariance_               =cosmologicalMassVariance_              , &amp;
     &amp;                                                    darkMatterParticle_                     =darkMatterParticle_                    , &amp;
     &amp;                                                    normalization                           =1.0d0                                  , &amp;
     &amp;                                                    tableStore                              =.true.                                   &amp;
     &amp;                                                   )
   </constructor>
  </referenceConstruct>
  !!]
  ! Get the default cosmology functions object.
  do iExpansion=1,size(redshift)
     expansionFactor            =cosmologyFunctions_ %expansionFactorFromRedshift(redshift       (iExpansion))
     age                        =cosmologyFunctions_ %cosmicTime                 (expansionFactor            )
     criticalOverdensityValue   =criticalOverdensity_%value                      (age                        )
     etaf                       =acosh(2.0d0/cosmologyFunctions_%omegaMatterEpochal(age)-1.0d0)
     criticalOverdensityExpected=1.5d0*(3.0d0*sinh(etaf)*(sinh(etaf)-etaf)/(cosh(etaf)-1.0d0)**2-2.0d0)*(1.0d0+(2.0d0*Pi/(sinh(etaf)-etaf))**(2.0d0/3.0d0))
     write (message,'(a,f6.1,a,f6.4,a)') "critical density for collapse [z=",redshift(iExpansion),";Ωₘ=",cosmologyFunctions_%omegaMatterEpochal(age),"]"
     call Assert(trim(message),criticalOverdensityValue,criticalOverdensityExpected,relTol=2.1d-4)
  end do
  ! End unit tests.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Tests_Spherical_Collapse_Dark_Energy_Open
