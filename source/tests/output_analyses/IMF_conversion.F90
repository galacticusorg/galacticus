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
Contains a program which tests the conversion of stellar masses and star formation rates between initial mass functions in output
analyses.
!!}

program Test_Output_Analyses_IMF_Conversion
  !!{RST
  Tests the conversion of stellar masses and star formation rates between initial mass functions in output analyses, by the
  :galacticus-class:`outputAnalysisPropertyOperatorIMFConversion` property operator, and the scatter added by the
  :galacticus-class:`outputAnalysisDistributionOperatorRandomErrorIMF` distribution operator.
  !!}
  use, intrinsic :: ISO_C_Binding                             , only : c_size_t
  use            :: Display                                   , only : displayVerbositySet                         , verbosityLevelStandard
  use            :: Events_Hooks                              , only : eventsHooksInitialize
  use            :: Functions_Global_Utilities                , only : Functions_Global_Set
  use            :: Input_Parameters                          , only : inputParameters
  use            :: ISO_Varying_String                        , only : var_str
  use            :: Output_Analyses_Options                   , only : enumerationOutputAnalysisPropertyTypeType   , outputAnalysisPropertyTypeLinear         , outputAnalysisPropertyTypeLog10
  use            :: Output_Analysis_Property_Operators        , only : outputAnalysisPropertyOperatorIMFConversion , imfConversionQuantityMass                , imfConversionQuantityStarFormationRate, imfConversionQuantitySpecificStarFormationRate
  use            :: Output_Times                              , only : outputTimes                                 , outputTimesClass
  use            :: Stellar_Astrophysics                      , only : stellarAstrophysics                         , stellarAstrophysicsClass
  use            :: Stellar_Feedback                          , only : stellarFeedback                             , stellarFeedbackClass
  use            :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunction                         , initialMassFunctionClass                 , initialMassFunctionSalpeter1955       , &
       &                                                                initialMassFunctionChabrier2001
  use            :: Supernovae_Type_Ia                        , only : supernovaeTypeIa                            , supernovaeTypeIaClass
  use            :: Unit_Tests                                , only : Assert                                      , Unit_Tests_Begin_Group                   , Unit_Tests_End_Group                  , Unit_Tests_Finish
  implicit none
  type            (inputParameters                            )               :: parameters
  class           (outputTimesClass                           ), pointer      :: outputTimes_
  class           (initialMassFunctionClass                   ), pointer      :: initialMassFunctionModel
  type            (initialMassFunctionSalpeter1955            ), pointer      :: initialMassFunctionData
  type            (initialMassFunctionChabrier2001            ), pointer      :: initialMassFunctionChabrier
  class           (stellarAstrophysicsClass                   ), pointer      :: stellarAstrophysics_
  class           (stellarFeedbackClass                       ), pointer      :: stellarFeedback_
  class           (supernovaeTypeIaClass                      ), pointer      :: supernovaeTypeIa_
  type            (outputAnalysisPropertyOperatorIMFConversion)               :: conversionMass          , conversionStarFormationRate, &
       &                                                                         conversionSpecific      , conversionIdentity         , &
       &                                                                         conversionChabrier
  type            (enumerationOutputAnalysisPropertyTypeType  )               :: propertyType
  double precision                                             , dimension(2) :: logRatioMass            , logRatioStarFormationRate  , &
       &                                                                         logRatioSpecific        , logRatioIdentity           , &
       &                                                                         spreadMass              , spreadIdentity             , &
       &                                                                         logRatioChabrier        , spreadChabrier
  integer         (c_size_t                                   )               :: i

  call displayVerbositySet  (verbosityLevelStandard)
  call eventsHooksInitialize(                      )
  call Functions_Global_Set (                      )
  parameters=inputParameters('testSuite/parameters/outputAnalysisIMFConversion.xml')
  call Unit_Tests_Begin_Group("IMF conversion in output analyses")
  ! Build the model (Chabrier 2001) and data (Salpeter 1955) IMFs, and the other objects required.
  outputTimes_             => outputTimes        (parameters)
  initialMassFunctionModel => initialMassFunction(parameters)
  stellarAstrophysics_     => stellarAstrophysics(parameters)
  stellarFeedback_         => stellarFeedback    (parameters)
  supernovaeTypeIa_        => supernovaeTypeIa   (parameters)
  allocate(initialMassFunctionData)
  initialMassFunctionData=initialMassFunctionSalpeter1955()
  conversionMass             =outputAnalysisPropertyOperatorIMFConversion(imfConversionQuantityMass                     ,var_str('2MASS_Ks'),var_str('Galex_FUV'),initialMassFunctionModel,initialMassFunctionData ,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_)
  conversionStarFormationRate=outputAnalysisPropertyOperatorIMFConversion(imfConversionQuantityStarFormationRate        ,var_str('2MASS_Ks'),var_str('Galex_FUV'),initialMassFunctionModel,initialMassFunctionData ,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_)
  conversionSpecific         =outputAnalysisPropertyOperatorIMFConversion(imfConversionQuantitySpecificStarFormationRate,var_str('2MASS_Ks'),var_str('Galex_FUV'),initialMassFunctionModel,initialMassFunctionData ,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_)
  conversionIdentity         =outputAnalysisPropertyOperatorIMFConversion(imfConversionQuantityMass                     ,var_str('2MASS_Ks'),var_str('Galex_FUV'),initialMassFunctionModel,initialMassFunctionModel,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_)
  ! A separately-constructed Chabrier (2003) IMF, with its parameters given explicitly, as used for the data IMF by many analyses.
  ! It must be recognized as identical to the model IMF (built from parameters, with default values).
  allocate(initialMassFunctionChabrier)
  initialMassFunctionChabrier=initialMassFunctionChabrier2001(massLower=0.1d0,massTransition=1.0d0,massUpper=125.0d0,exponent=-2.3d0,massCharacteristic=0.08d0,sigma=0.69d0)
  conversionChabrier         =outputAnalysisPropertyOperatorIMFConversion(imfConversionQuantityMass                     ,var_str('2MASS_Ks'),var_str('Galex_FUV'),initialMassFunctionModel,initialMassFunctionChabrier,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_)
  ! Find the conversions (in dex) at each output (z=0 and z=4), by applying each operator to log₁₀ of a property.
  do i=1,2
     propertyType=outputAnalysisPropertyTypeLog10
     logRatioMass             (i)=conversionMass             %operate(10.0d0,propertyType=propertyType,outputIndex=i)-10.0d0
     propertyType=outputAnalysisPropertyTypeLog10
     logRatioStarFormationRate(i)=conversionStarFormationRate%operate( 0.0d0,propertyType=propertyType,outputIndex=i)
     propertyType=outputAnalysisPropertyTypeLog10
     logRatioSpecific         (i)=conversionSpecific         %operate( 0.0d0,propertyType=propertyType,outputIndex=i)
     propertyType=outputAnalysisPropertyTypeLog10
     logRatioIdentity         (i)=conversionIdentity         %operate(10.0d0,propertyType=propertyType,outputIndex=i)-10.0d0
     spreadMass               (i)=conversionMass             %spread (                                 outputIndex=i)
     spreadIdentity           (i)=conversionIdentity         %spread (                                 outputIndex=i)
     propertyType=outputAnalysisPropertyTypeLog10
     logRatioChabrier         (i)=conversionChabrier         %operate(10.0d0,propertyType=propertyType,outputIndex=i)-10.0d0
     spreadChabrier           (i)=conversionChabrier         %spread (                                 outputIndex=i)
  end do
  write (*,'(a,2f8.4)') 'Δlog₁₀ M         (z=0,4): ',logRatioMass
  write (*,'(a,2f8.4)') 'σ(Δlog₁₀ M)      (z=0,4): ',spreadMass
  write (*,'(a,2f8.4)') 'Δlog₁₀ SFR       (z=0,4): ',logRatioStarFormationRate
  write (*,'(a,2f8.4)') 'Δlog₁₀ sSFR      (z=0,4): ',logRatioSpecific
  ! With the same IMF for model and data, the conversion must be the identity, with no scatter.
  call Assert('same IMF: no conversion'                  ,logRatioIdentity,[0.0d0,0.0d0],absTol=1.0d-12)
  call Assert('same IMF: no scatter'                     ,spreadIdentity  ,[0.0d0,0.0d0],absTol=1.0d-12)
  ! The same holds for an identical IMF constructed separately: it is recognized as identical, so the conversion is exactly zero.
  call Assert('identical IMF: no conversion'             ,logRatioChabrier,[0.0d0,0.0d0],absTol=0.0d0  )
  call Assert('identical IMF: no scatter'                ,spreadChabrier  ,[0.0d0,0.0d0],absTol=0.0d0  )
  ! Chabrier (2001) to Salpeter (1955): stellar masses are increased by a factor of 1.6-1.8 (e.g. Madau & Dickinson 2014 adopt a
  ! factor of 1/0.61=1.64, i.e. 0.215 dex), and star formation rates by a similar factor (1/0.63=1.59, i.e. 0.20 dex). The
  ! conversion here depends on the star formation history (through the mass returned to the ISM, and the age-dependence of the
  ! light) so a range is allowed.
  call Assert('Chabrier→Salpeter: stellar mass'          ,logRatioMass             ,[0.215d0,0.215d0],absTol=0.05d0)
  call Assert('Chabrier→Salpeter: star formation rate'   ,logRatioStarFormationRate,[0.200d0,0.200d0],absTol=0.05d0)
  ! The specific star formation rate conversion is the difference of the two.
  call Assert('Chabrier→Salpeter: specific SFR'          ,logRatioSpecific         ,logRatioStarFormationRate-logRatioMass,absTol=1.0d-12)
  ! The scatter over star formation histories is small, but non-zero.
  call Assert('Chabrier→Salpeter: scatter is small'      ,all(spreadMass > 0.0d0 .and. spreadMass < 0.05d0),.true.)
  ! Linear properties are multiplied by the same factor.
  propertyType=outputAnalysisPropertyTypeLinear
  call Assert('Chabrier→Salpeter: linear stellar mass'   ,conversionMass%operate(1.0d10,propertyType=propertyType,outputIndex=1_c_size_t),1.0d10*10.0d0**logRatioMass(1),relTol=1.0d-12)
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Test_Output_Analyses_IMF_Conversion
