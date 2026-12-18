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
Contains a program to test stellar population luminosities.
!!}

program Test_Stellar_Populations_Luminosities
  !!{RST
  Tests of stellar population luminosities.
  !!}
  use :: Abundances_Structure                      , only : abs                                           , abundances                               , max                 , Abundances_Initialize
  use :: Cosmology_Functions                       , only : cosmologyFunctionsMatterLambda
  use :: Cosmology_Parameters                      , only : cosmologyParametersSimple
  use :: Display                                   , only : displayVerbositySet                           , verbosityLevelWorking
  use :: Events_Hooks                              , only : eventsHooksInitialize
  use :: File_Utilities                            , only : Directory_Make
  use :: Input_Paths                               , only : inputPath                                     , pathTypeDataDynamic                      , pathTypeDataStatic
  use :: ISO_Varying_String                        , only : char                                          , operator(//)                             , var_str             , varying_string   , &
       &                                                    assignment(=)
  use :: Input_Parameters                          , only : inputParameters
  use :: Instruments_Filters                       , only : Filter_Get_Index
  use :: Stellar_Astrophysics                      , only : stellarAstrophysics                           , stellarAstrophysicsFile
  use :: Stellar_Astrophysics_Tracks               , only : stellarTracksFile
  use :: Stellar_Astrophysics_Winds                , only : stellarWindsLeitherer1992
  use :: Stellar_Feedback                          , only : stellarFeedbackStandard
  use :: Stellar_Population_Broad_Band_Luminosities, only : stellarPopulationBroadBandLuminositiesStandard
  use :: Stellar_Population_Spectra                , only : stellarPopulationSpectraFile
  use :: Stellar_Population_Alpha_To_Iron_Statistics, only : alphaToIronStatisticsCounts
  use :: Stellar_Population_Spectra_Postprocess    , only : stellarPopulationSpectraPostprocessorIdentity , stellarPopulationSpectraPostprocessorList
  use :: Stellar_Populations                       , only : stellarPopulationStandard
  use :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunctionChabrier2001
  use :: Supernovae_Population_III                 , only : supernovaePopulationIIIHegerWoosley2002
  use :: Supernovae_Type_Ia                        , only : supernovaeTypeIaNagashima2005
  use :: Unit_Tests                                , only : Assert                                        , Unit_Tests_Begin_Group                   , Unit_Tests_End_Group, Unit_Tests_Finish
  use :: Numerical_Constants_Astronomical          , only : metallicitySolar
  use :: Kind_Numbers                              , only : kind_int8
  implicit none
  type            (inputParameters                               ), target        :: parameters
  type            (stellarPopulationSpectraPostprocessorList     ), dimension( 2) :: stellarPopulationSpectraPostprocessorList_
  type            (stellarPopulationSpectraPostprocessorIdentity ), target        :: stellarPopulationSpectraPostprocessor_
  double precision                                                , dimension( 2) :: redshift                                       , age                                        , &
       &                                                                             luminosity                                     , magnitude
  double precision                                                , dimension(15) :: columns
  integer                                                         , dimension( 2) :: luminosityIndex                                , filterIndex
  type            (abundances                                    )                :: abundances_
  type            (initialMassFunctionChabrier2001               )                :: initialMassFunction_
  type            (stellarAstrophysicsFile                       )                :: stellarAstrophysics_
  type            (stellarPopulationStandard                     )                :: stellarPopulation_
  type            (stellarFeedbackStandard                       )                :: stellarFeedback_
  type            (stellarTracksFile                             )                :: stellarTracks_
  type            (stellarWindsLeitherer1992                     )                :: stellarWinds_
  type            (supernovaeTypeIaNagashima2005                 )                :: supernovaeTypeIa_
  type            (supernovaePopulationIIIHegerWoosley2002       )                :: supernovaePopulationIII_
  type            (stellarPopulationSpectraFile                  )                :: stellarPopulationSpectra_
  type            (cosmologyParametersSimple                     )                :: cosmologyParameters_
  type            (cosmologyFunctionsMatterLambda                )                :: cosmologyFunctions_
  type            (stellarPopulationBroadBandLuminositiesStandard)                :: stellarPopulationBroadBandLuminosities_
  type            (varying_string                                )                :: fileNameBruzualCharlot                         , fileNameCompilation                        , &
       &                                                                             fileNameTracks                                 , fileNameSpectra                            , &
       &                                                                             pathStore                                      , filterName
  character       (len=1024                                      )                :: line
  integer                                                                         :: bc2003                                         , i                                          , &
       &                                                                             status
  double precision                                                                :: metallicity                                    , OmegaMatter                                , &
       &                                                                             OmegaDarkEnergy                                , HubbleConstant                             , &
       &                                                                             distanceModulus                                , differenceMaximumMagnitudeAbsoluteRestFrame, &
       &                                                                             differenceMaximumMagnitudeAbsoluteObservedFrame, differenceMaximumMagnitudeApparent

  parameters=inputParameters()
  call eventsHooksInitialize()
  call displayVerbositySet  (verbosityLevelWorking)
  fileNameBruzualCharlot=inputPath(pathTypeDataStatic )//"stellarPopulations/bc2003_lr_m72_salp_ssp.magnitude_F121.txt"
  ! Begin parsing the Bruzual & Charlot model file.
  open(newunit=bc2003,file=char(fileNameBruzualCharlot),status='old',form='formatted',iostat=status)
  do i=1,6
     read (bc2003,'(a)',iostat=status) line
  end do
  i=index(line,"Z=")
  read (line(i+2:),*)  metallicity
  do i=1,22
     read (bc2003,'(a)',iostat=status) line
  end do
  i=index(line,"Ho =  ")
  read (line(i+6:),*)  HubbleConstant
  i=index(line,"Omega = ")
  read (line(i+8:),*)  OmegaMatter
  i=index(line,"Omega_lambda = ")
  read (line(i+15:),*)  OmegaDarkEnergy
  do while (line(1:6) /= "#0.000")
     read (bc2003,'(a)',iostat=status) line
  end do
  fileNameCompilation=inputPath(pathTypeDataStatic )//'stellarAstrophysics/stellarPropertiesCompilationStandard.xml' 
  fileNameTracks     =inputPath(pathTypeDataStatic )//'stellarAstrophysics/Stellar_Tracks_Padova.hdf5'
  fileNameSpectra    =inputPath(pathTypeDataStatic )//'stellarPopulations/SSP_Spectra_BC2003_lowResolution_imfSalpeter.hdf5'
  pathStore          =inputPath(pathTypeDataDynamic)//'stellarPopulations'
  call Directory_Make(pathStore)
  ! Construct cosmology and stellar populations.
  cosmologyParameters_                   =cosmologyParametersSimple                     (                                                                 &
       &                                                                                 OmegaMatter                          =OmegaMatter              , &
       &                                                                                 OmegaBaryon                          =0.0d0                    , &
       &                                                                                 OmegaDarkEnergy                      =OmegaDarkEnergy          , &
       &                                                                                 temperatureCMB                       =2.7d0                    , &
       &                                                                                 HubbleConstant                       =HubbleConstant             &
       &                                                                                )
  cosmologyFunctions_                    =cosmologyFunctionsMatterLambda                (                                                                 &
       &                                                                                 cosmologyParameters_                 =cosmologyParameters_       &
       &                                                                                 )
  initialMassFunction_                   =initialMassFunctionChabrier2001               (                                                                 &
       &                                                                                 massLower                            =+0.10d0                  , &
       &                                                                                 massTransition                       =+1.00d0                  , &
       &                                                                                 massUpper                            =+1.25d2                  , &
       &                                                                                 exponent                             =-2.30d0                  , &
       &                                                                                 massCharacteristic                   =+0.08d0                  , &
       &                                                                                 sigma                                =+0.69d0                    &
       &                                                                                )
  stellarAstrophysics_                   =stellarAstrophysicsFile                       (                                                                 &
       &                                                                                 fileName                             =char(fileNameCompilation), &
       &                                                                                 initialMassForSupernovaeTypeII       =8.0d0                      &
       &                                                                                )
  stellarTracks_                         =stellarTracksFile                             (                                                                 &
       &                                                                                 fileName                             =char(fileNameTracks     )  &
       &                                                                                )
  stellarWinds_                          =stellarWindsLeitherer1992                     (                                                                 &
       &                                                                                 stellarTracks_                       =stellarTracks_             &
       &                                                                                )
  supernovaeTypeIa_                      =supernovaeTypeIaNagashima2005                 (                                                                 &
       &                                                                                 stellarAstrophysics_                 =stellarAstrophysics_     , &
       &                                                                                 fileName                             =char(inputPath(pathTypeDataStatic))//'stellarAstrophysics/Supernovae_Type_Ia_Yields.xml'  &
       &                                                                                )
  supernovaePopulationIII_               =supernovaePopulationIIIHegerWoosley2002       (                                                                 &
       &                                                                                 stellarAstrophysics_                 =stellarAstrophysics_       &
       &                                                                                )
  stellarFeedback_                       =stellarFeedbackStandard                       (                                                                 &
       &                                                                                 supernovaEnergy                      =1.0d51                   , &
       &                                                                                 supernovaeTypeIa_                    =supernovaeTypeIa_        , &
       &                                                                                 supernovaePopulationIII_             =supernovaePopulationIII_ , &
       &                                                                                 stellarWinds_                        =stellarWinds_            , &
       &                                                                                 stellarAstrophysics_                 =stellarAstrophysics_       &
       &                                                                                )
  stellarPopulationSpectra_              =stellarPopulationSpectraFile                  (                                                                 &
       &                                                                                 forceZeroMetallicity                 =.false.                  , &
       &                                                                                 fileName                             =char(fileNameSpectra)    , &
       &                                                                                 alphaToIronFallback                  =0.0d0                    , &
       &                                                                                 alphaToIronLimit                     =1.0d0                      &
       &                                                                                )
  stellarPopulation_                     =stellarPopulationStandard                     (                                                                 &
       &                                                                                 instantaneousRecyclingApproximation  =.false.                  , &
       &                                                                                 instantaneousYieldApproximation      =.false.                  , &
       &                                                                                 instantaneousEnergyInputApproximation=.false.                  , &
       &                                                                                 massLongLived                        =1.0d0                    , &
       &                                                                                 ageEffective                         =1.0d1                    , &
       &                                                                                 initialMassFunction_                 =initialMassFunction_     , &
       &                                                                                 stellarAstrophysics_                 =stellarAstrophysics_     , &
       &                                                                                 stellarFeedback_                     =stellarFeedback_         , &
       &                                                                                 supernovaeTypeIa_                    =supernovaeTypeIa_        , &
       &                                                                                 stellarPopulationSpectra_            =stellarPopulationSpectra_  &
       &                                                                                )
  stellarPopulationSpectraPostprocessor_ =stellarPopulationSpectraPostprocessorIdentity (                                                                 &
       &                                                                                )
  stellarPopulationBroadBandLuminosities_=stellarPopulationBroadBandLuminositiesStandard(                                                                 &
       &                                                                                 integrationToleranceRelative         =4.0d-3                   , &
       &                                                                                 integrationToleranceDegrade          =.false.                  , &
       &                                                                                 maximumAgeExceededIsFatal            =.true.                   , &
       &                                                                                 storeToFile                          =.true.                   , &
       &                                                                                 storeDirectory                       =pathStore                  &
       &                                                                                )
  ! Create a list of stellar population spectra postprocessors.
  stellarPopulationSpectraPostprocessorList_(1)%stellarPopulationSpectraPostprocessor_ => stellarPopulationSpectraPostprocessor_
  stellarPopulationSpectraPostprocessorList_(2)%stellarPopulationSpectraPostprocessor_ => stellarPopulationSpectraPostprocessor_
  ! Initialize filters and metallicities.
  call abundances_%metallicitySet(metallicity)
  filterName='SDSS_g_1.3airmass'
  luminosityIndex   =1
  filterIndex    (1)=Filter_Get_Index(filterName)
  filterIndex    (2)=Filter_Get_Index(filterName)
  ! Initialize variables to track maximum differences from Bruzual & Charlot results.
  differenceMaximumMagnitudeAbsoluteRestFrame    =0.0d0
  differenceMaximumMagnitudeAbsoluteObservedFrame=0.0d0
  differenceMaximumMagnitudeApparent             =0.0d0
  ! Compute magnitudes at each age tabulated in the Bruzual & Charlot model file.
  do while (status == 0)
     read (bc2003,'(a)',iostat=status) line
     if (status     /= 0    ) exit ! Finish if we reach the end of the file.
     read (line,*) columns
     if (columns(3) == 0.0d0) exit ! Finish if we reach zero age.
     ! Construct band properties and evaluate luminosities. Increment the observed frame luminosity index by 1 to ensure it is treated as a new band.
     luminosityIndex(2)=luminosityIndex(2)+1
     redshift          =[0.0d0,columns(1)]
     age               =       columns(3)
     luminosity        =stellarPopulationBroadBandLuminosities_%luminosities(luminosityIndex,filterIndex,stellarPopulationSpectraPostprocessorList_,stellarPopulation_,abundances_,age,redshift)
     magnitude         =-2.5d0*log10(      luminosity) &
          &             -2.5d0*log10(1.0d0+redshift  )   ! Bruzual & Charlot observed frame absolute magnitudes include the factor for compression of photon frequencies.
     distanceModulus   =+25.0d0                                                              &
          &             + 5.0d0                                                              &
          &             *log10(                                                              &
          &                    cosmologyFunctions_%distanceLuminosity         (              &
          &                    cosmologyFunctions_%cosmicTime                  (             &
          &                    cosmologyFunctions_%expansionFactorFromRedshift  (            &
          &                                                                      redshift(2) &
          &                                                                     )            &
          &                                                                    )             &
          &                                                                   )              &
          &                   )
     ! Compute maximum difference from Bruzual & Charlot.
     differenceMaximumMagnitudeAbsoluteRestFrame    =max(differenceMaximumMagnitudeAbsoluteRestFrame    ,abs(magnitude(1)                -columns( 9)))
     differenceMaximumMagnitudeAbsoluteObservedFrame=max(differenceMaximumMagnitudeAbsoluteObservedFrame,abs(magnitude(2)                -columns(11)))
     differenceMaximumMagnitudeApparent             =max(differenceMaximumMagnitudeApparent             ,abs(magnitude(2)+distanceModulus-columns(12)))
  end do
  close(bc2003)
  call Unit_Tests_Begin_Group("Stellar population luminosities"              )
  call Unit_Tests_Begin_Group("Comparison with Bruzual & Charlot (2003) code")
  call Assert('rest-frame absolute magnitude'    ,differenceMaximumMagnitudeAbsoluteRestFrame    ,0.0d0,absTol=0.03d0)
  call Assert('observed-frame absolute magnitude',differenceMaximumMagnitudeAbsoluteObservedFrame,0.0d0,absTol=0.03d0)
  call Assert('apparent magnitude'               ,differenceMaximumMagnitudeApparent             ,0.0d0,absTol=0.05d0)
  call Unit_Tests_End_Group  ()
  call testAlphaToIron       ()
  call Unit_Tests_End_Group  ()
  call Unit_Tests_Finish     ()
  call parameters%destroy()

contains

  subroutine testAlphaToIron()
    !!{RST
    Test interpolation of stellar population spectra and broad band luminosities in :math:`[\alpha/\mathrm{Fe}]`. Synthetic
    spectra files are written in which the luminosity is proportional to :math:`1+5[\alpha/\mathrm{Fe}]`, so that linear
    interpolation in :math:`[\alpha/\mathrm{Fe}]` is exact.
    !!}
    implicit none
    double precision                                                , dimension( 3  ), parameter   :: alphaToIronTable    =[0.0d0,0.2d0,0.4d0]
    double precision                                                , dimension( 3  ), parameter   :: agesTable           =[1.0d-3,1.0d0,1.4d1]
    double precision                                                , dimension( 2  ), parameter   :: metallicitiesTable  =[-1.0d0,0.0d0]
    ! Reference mass abundances (O, Ne, Fe) defining [α/Fe]=0 in the synthetic file.
    double precision                                                , dimension( 3  ), parameter   :: referenceAbundances =[5.0d-3,1.0d-3,1.2d-3]
    double precision                                                , dimension( 1  )              :: luminosityAlpha                            , luminosityReference  , &
         &                                                                                            ageAlpha                                   , redshiftAlpha
    double precision                                                , dimension(:   ), allocatable :: alphaToIronTabulated                       , agesTracks
    double precision                                                , dimension(: ,:), allocatable :: tracksAlpha                                , tracksReference
    integer                                                         , dimension( 1  )              :: luminosityIndexAlpha                       , filterIndexAlpha
    double precision                                                , dimension(19  )              :: wavelengthsTable
    type            (stellarPopulationSpectraFile                  )                               :: spectraFormat1                             , spectraFormat2
    ! The stellar population is saved so that it is not finalized on return: its destructor would deallocate the (non-pointer)
    ! spectra object which it references.
    type            (stellarPopulationStandard                     ), save                         :: stellarPopulationAlpha_
    type            (stellarPopulationBroadBandLuminositiesStandard)                               :: broadBandAlpha_                            , broadBandAlphaStored_
    type            (inputParameters                               )                               :: parametersAbundances
    type            (abundances                                    )                               :: abundancesSolar                            , abundancesEnhanced   , &
         &                                                                                            abundancesDepleted
    type            (varying_string                                )                               :: fileNameFormat1                            , fileNameFormat2      , &
         &                                                                                            pathStoreAlpha
    integer                                                                                        :: alphaToIronCount                           , i
    integer         (kind_int8                                     )                               :: countEvaluation0                           , countBelowRange0     , &
         &                                                                                            countAboveRange0                           , countEvaluation1     , &
         &                                                                                            countBelowRange1                           , countAboveRange1
    double precision                                                                               :: base                                       , wavelength

    call Unit_Tests_Begin_Group("[α/Fe] interpolation")
    ! Track C, N, O, and Fe, so that [α/Fe] can be found from abundances.
    parametersAbundances=inputParameters(var_str('testSuite/parameters/abundances/testAbundances.xml'))
    call Abundances_Initialize(parametersAbundances)
    ! Write synthetic spectra files.
    wavelengthsTable=[(1.0d3+5.0d2*dble(i-1),i=1,19)]
    fileNameFormat1 =inputPath(pathTypeDataDynamic)//'stellarPopulations/testSpectraAlphaToIronFormat1.hdf5'
    fileNameFormat2 =inputPath(pathTypeDataDynamic)//'stellarPopulations/testSpectraAlphaToIronFormat2.hdf5'
    call writeSpectra(fileNameFormat1,1)
    call writeSpectra(fileNameFormat2,2)
    spectraFormat1=stellarPopulationSpectraFile(forceZeroMetallicity=.false.,fileName=char(fileNameFormat1),alphaToIronFallback=0.0d0,alphaToIronLimit=1.0d0)
    spectraFormat2=stellarPopulationSpectraFile(forceZeroMetallicity=.false.,fileName=char(fileNameFormat2),alphaToIronFallback=0.0d0,alphaToIronLimit=1.0d0)
    ! Construct abundances at Solar metallicity, with the reference O/Fe ([α/Fe]=0), and with O enhanced by 0.2 dex ([α/Fe]=+0.2).
    call abundancesSolar   %deserialize([metallicitySolar,1.0d-3,1.0d-3,referenceAbundances(1)              ,referenceAbundances(3)])
    call abundancesEnhanced%deserialize([metallicitySolar,1.0d-3,1.0d-3,referenceAbundances(1)*10.0d0**0.2d0,referenceAbundances(3)])
    ! Construct abundances with O depleted by 0.2 dex ([α/Fe]=-0.2), below the tabulated range.
    call abundancesDepleted%deserialize([metallicitySolar,1.0d-3,1.0d-3,referenceAbundances(1)/10.0d0**0.2d0,referenceAbundances(3)])
    ! Spectra.
    call Unit_Tests_Begin_Group("spectra")
    call spectraFormat2%tabulationAlphaToIron(alphaToIronCount,alphaToIronTabulated)
    call Assert('format 2: [α/Fe] tabulation size'           ,alphaToIronCount                               ,3                              )
    call Assert('format 2: [α/Fe] tabulation'                ,alphaToIronTabulated                           ,alphaToIronTable               )
    call Assert('format 2: [α/Fe] from abundances (reference)',spectraFormat2%alphaToIron(abundancesSolar   ),0.0d0           ,absTol=1.0d-12)
    call Assert('format 2: [α/Fe] from abundances (enhanced)' ,spectraFormat2%alphaToIron(abundancesEnhanced),0.2d0           ,relTol=1.0d-12)
    wavelength=wavelengthsTable(7)
    base      =baseLuminosity(7,2,2)
    call Assert('format 2: node'                       ,spectraFormat2%luminosity (abundancesSolar   ,agesTable(2),wavelength,alphaToIron=+0.4d0),3.0d0*base,relTol=1.0d-12)
    call Assert('format 2: interpolated'               ,spectraFormat2%luminosity (abundancesSolar   ,agesTable(2),wavelength,alphaToIron=+0.1d0),1.5d0*base,relTol=1.0d-12)
    call Assert('format 2: clamped below'              ,spectraFormat2%luminosity (abundancesSolar   ,agesTable(2),wavelength,alphaToIron=-1.0d0),1.0d0*base,relTol=1.0d-12)
    call Assert('format 2: clamped above'              ,spectraFormat2%luminosity (abundancesSolar   ,agesTable(2),wavelength,alphaToIron=+1.0d0),3.0d0*base,relTol=1.0d-12)
    call Assert('format 2: from abundances (reference)',spectraFormat2%luminosity (abundancesSolar   ,agesTable(2),wavelength                   ),1.0d0*base,relTol=1.0d-12)
    call Assert('format 2: from abundances (enhanced)' ,spectraFormat2%luminosity (abundancesEnhanced,agesTable(2),wavelength                   ),2.0d0*base,relTol=1.0d-12)
    call spectraFormat1%tabulationAlphaToIron(alphaToIronCount,alphaToIronTabulated)
    call Assert('format 1: [α/Fe] tabulation size'     ,alphaToIronCount                                                                         ,1                        )
    call Assert('format 1: [α/Fe] tabulation'          ,alphaToIronTabulated                                                                     ,[0.0d0]                  )
    call Assert('format 1: [α/Fe] from abundances'     ,spectraFormat1%alphaToIron(abundancesEnhanced                                           ),0.0d0     ,absTol=1.0d-12)
    call Assert('format 1: [α/Fe] ignored'             ,spectraFormat1%luminosity (abundancesEnhanced,agesTable(2),wavelength,alphaToIron=+0.4d0),1.0d0*base,relTol=1.0d-12)
    call Unit_Tests_End_Group()
    ! Broad band luminosities.
    call Unit_Tests_Begin_Group("broad band luminosities")
    stellarPopulationAlpha_=stellarPopulationStandard(                                                            &
         &                                            instantaneousRecyclingApproximation  =.false.             , &
         &                                            instantaneousYieldApproximation      =.false.             , &
         &                                            instantaneousEnergyInputApproximation=.false.             , &
         &                                            massLongLived                        =1.0d0               , &
         &                                            ageEffective                         =1.0d1               , &
         &                                            initialMassFunction_                 =initialMassFunction_, &
         &                                            stellarAstrophysics_                 =stellarAstrophysics_, &
         &                                            stellarFeedback_                     =stellarFeedback_    , &
         &                                            supernovaeTypeIa_                    =supernovaeTypeIa_   , &
         &                                            stellarPopulationSpectra_            =spectraFormat2        &
         &                                           )
    pathStoreAlpha=inputPath(pathTypeDataDynamic)//'stellarPopulations/testsAlphaToIron'
    call Directory_Make(pathStoreAlpha)
    broadBandAlpha_      =stellarPopulationBroadBandLuminositiesStandard(integrationToleranceRelative=4.0d-3,integrationToleranceDegrade=.false.,maximumAgeExceededIsFatal=.true.,storeToFile=.true.,storeDirectory=pathStoreAlpha)
    broadBandAlphaStored_=stellarPopulationBroadBandLuminositiesStandard(integrationToleranceRelative=4.0d-3,integrationToleranceDegrade=.false.,maximumAgeExceededIsFatal=.true.,storeToFile=.true.,storeDirectory=pathStoreAlpha)
    luminosityIndexAlpha=[1]
    filterIndexAlpha    =[Filter_Get_Index(var_str('SDSS_g_1.3airmass'))]
    ageAlpha            =[agesTable(2)]
    redshiftAlpha       =[0.0d0]
    luminosityReference=broadBandAlpha_%luminosities(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesSolar,ageAlpha,redshiftAlpha,alphaToIron=0.0d0)
    luminosityAlpha    =broadBandAlpha_%luminosities(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesSolar,ageAlpha,redshiftAlpha,alphaToIron=0.2d0)
    call Assert('node ratio'                                 ,luminosityAlpha/luminosityReference,[2.0d0],relTol=1.0d-9)
    luminosityAlpha    =broadBandAlpha_%luminosities(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesSolar,ageAlpha,redshiftAlpha,alphaToIron=0.1d0)
    call Assert('interpolated ratio'                         ,luminosityAlpha/luminosityReference,[1.5d0],relTol=1.0d-9)
    luminosityAlpha    =broadBandAlpha_%luminosities(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesSolar,ageAlpha,redshiftAlpha,alphaToIron=9.0d0)
    call Assert('clamped ratio'                              ,luminosityAlpha/luminosityReference,[3.0d0],relTol=1.0d-9)
    luminosityAlpha    =broadBandAlpha_%luminosities(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesEnhanced,ageAlpha,redshiftAlpha)
    call Assert('ratio from abundances'                      ,luminosityAlpha/luminosityReference,[2.0d0],relTol=1.0d-9)
    call broadBandAlpha_%luminosityTracks(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesSolar,redshiftAlpha,agesTracks,tracksReference,alphaToIron=0.0d0)
    call broadBandAlpha_%luminosityTracks(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesSolar,redshiftAlpha,agesTracks,tracksAlpha    ,alphaToIron=0.1d0)
    call Assert('tracks interpolated ratio'                  ,tracksAlpha(:,1)/tracksReference(:,1),spread(1.5d0,1,size(agesTracks)),relTol=1.0d-9)
    ! A second object reads the tabulation stored to file by the first.
    luminosityAlpha    =broadBandAlphaStored_%luminosities(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesSolar,ageAlpha,redshiftAlpha,alphaToIron=0.1d0)
    call Assert('stored tabulation'                          ,luminosityAlpha/luminosityReference,[1.5d0],relTol=1.0d-9)
    call Unit_Tests_End_Group()
    ! Statistics of clamping. Evaluations of spectra at [α/Fe] found from abundances, and lookups of broad band luminosities, are
    ! counted. Evaluations of spectra at explicitly given [α/Fe] are not.
    call Unit_Tests_Begin_Group("clamping statistics")
    call alphaToIronStatisticsCounts(countEvaluation0,countBelowRange0,countAboveRange0)
    call Assert('spectra: clamped from abundances'           ,spectraFormat2%luminosity(abundancesDepleted,agesTable(2),wavelength)                ,1.0d0*base,relTol=1.0d-12)
    call Assert('spectra: clamped explicitly'                ,spectraFormat2%luminosity(abundancesSolar,agesTable(2),wavelength,alphaToIron=-1.0d0),1.0d0*base,relTol=1.0d-12)
    luminosityAlpha    =broadBandAlpha_%luminosities(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesSolar   ,ageAlpha,redshiftAlpha,alphaToIron=9.0d0)
    luminosityAlpha    =broadBandAlpha_%luminosities(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesDepleted,ageAlpha,redshiftAlpha                  )
    call Assert('broad band: clamped from abundances'        ,luminosityAlpha/luminosityReference,[1.0d0],relTol=1.0d-9)
    luminosityAlpha    =broadBandAlpha_%luminosities(luminosityIndexAlpha,filterIndexAlpha,stellarPopulationSpectraPostprocessorList_(1:1),stellarPopulationAlpha_,abundancesSolar   ,ageAlpha,redshiftAlpha,alphaToIron=0.1d0)
    call alphaToIronStatisticsCounts(countEvaluation1,countBelowRange1,countAboveRange1)
    call Assert('evaluations counted'                        ,int(countEvaluation1-countEvaluation0),4)
    call Assert('evaluations below range counted'            ,int(countBelowRange1-countBelowRange0),2)
    call Assert('evaluations above range counted'            ,int(countAboveRange1-countAboveRange0),1)
    call Unit_Tests_End_Group()
    call Unit_Tests_End_Group()
    return
  end subroutine testAlphaToIron

  double precision function baseLuminosity(iWavelength,iAge,iMetallicity)
    !!{RST
    The luminosity of the synthetic spectra at :math:`[\alpha/\mathrm{Fe}]=0`.
    !!}
    implicit none
    integer, intent(in   ) :: iWavelength, iAge, iMetallicity

    baseLuminosity=1.0d-3*dble(iWavelength)*dble(iAge)*dble(iMetallicity+1)
    return
  end function baseLuminosity

  subroutine writeSpectra(fileName,fileFormat)
    !!{RST
    Write a synthetic stellar population spectra file in the given format. Format 1 has no :math:`[\alpha/\mathrm{Fe}]` axis
    (and so holds the :math:`[\alpha/\mathrm{Fe}]=0` spectra), while format 2 tabulates spectra at three values of
    :math:`[\alpha/\mathrm{Fe}]`, with luminosity proportional to :math:`1+5[\alpha/\mathrm{Fe}]`.
    !!}
    use :: IO_HDF5, only : hdf5File, hdf5Dataset
    implicit none
    type            (varying_string), intent(in   )                 :: fileName
    integer                         , intent(in   )                 :: fileFormat
    double precision                , dimension(19,3,2  )           :: spectra
    double precision                , dimension(19,3,2,3)           :: spectraAlphaToIron
    type            (hdf5File      )                                :: file
    type            (hdf5Dataset   )                                :: dataset
    double precision                , dimension(3       ), parameter :: alphaToIronValues=[0.0d0,0.2d0,0.4d0]
    integer                                                         :: iWavelength       , iAge, iMetallicity, iAlphaToIron

    do iWavelength=1,19
       do iAge=1,3
          do iMetallicity=1,2
             spectra(iWavelength,iAge,iMetallicity)=baseLuminosity(iWavelength,iAge,iMetallicity)
             do iAlphaToIron=1,3
                spectraAlphaToIron(iWavelength,iAge,iMetallicity,iAlphaToIron)=+baseLuminosity(iWavelength,iAge,iMetallicity) &
                     &                                                         *(1.0d0+5.0d0*alphaToIronValues(iAlphaToIron))
             end do
          end do
       end do
    end do
    file=hdf5File(char(fileName),overWrite=.true.,readOnly=.false.)
    call file%writeAttribute(fileFormat                  ,'fileFormat'                                 )
    call file%writeDataset  ([(1.0d3+5.0d2*dble(iWavelength-1),iWavelength=1,19)],'wavelengths')
    call file%writeDataset  ([1.0d-3,1.0d0,1.4d1]        ,'ages'                                       )
    call file%writeDataset  ([-1.0d0,0.0d0]              ,'metallicities'                              )
    if (fileFormat == 1) then
       call file   %writeDataset  (spectra               ,'spectra'                                    )
    else
       call file   %writeDataset  (spectraAlphaToIron    ,'spectra'                                    )
       call file   %writeDataset  (alphaToIronValues     ,'alphaToIron'        ,datasetReturned=dataset)
       call dataset%writeAttribute(['O ','Ne']           ,'alphaElements'      )
       call dataset%writeAttribute(['O ','Ne','Fe']      ,'referenceElements'  )
       call dataset%writeAttribute([5.0d-3,1.0d-3,1.2d-3],'referenceAbundances')
    end if
    return
  end subroutine writeSpectra

end program Test_Stellar_Populations_Luminosities


