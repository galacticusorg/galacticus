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
Contains a program to test the HII region absorption stellar population spectra postprocessor.
!!}

program Test_HII_Region_Absorption
  !!{RST
  Tests the :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption` postprocessor: that it applies
  the escape fraction shortward of the Lyman limit and (with no tabulation of the transmission through HII regions)
  nothing longward of it, that it does not depend on redshift, and that it composes with an age window in a sequence without
  spoiling the sharpness of that window. Then, using a synthetic tabulation of the transmission written by this test, that
  longward of the Lyman limit it applies the escape fraction plus the transmitted fraction of the remaining light, with the
  transmission averaged over HII regions weighted by their incident light, and interpolated in age, metallicity, and
  wavelength; and that, when coupled to birth clouds, the transmitted fraction of populations younger than the lifetime of
  birth clouds is multiplied by :math:`\exp[\tau_\mathrm{HII}(\mathrm{V}) k(\lambda)/k(\mathrm{V})]`, and that it reports
  its treatment of dust within HII regions correctly. Finally, using a synthetic tabulation with an :math:`[\alpha/\mathrm{Fe}]`
  axis, that the transmission is interpolated linearly in the :math:`[\alpha/\mathrm{Fe}]` of the population (clamped to the
  tabulated range, and zero if not given), including when the postprocessor is part of a sequence.
  !!}
  use :: Display                               , only : displayVerbositySet                      , verbosityLevelStandard
  use :: Dust_Attenuation_Descriptors          , only : enumerationHiiRegionDustCouplingType     , hiiRegionDustCouplingNone                                , hiiRegionDustCouplingUncoupled             , hiiRegionDustCouplingCoupled
  use :: Dust_Extinction_Curves                , only : dustExtinctionCurvePowerLaw              , wavelengthVBand
  use :: HII_Region_Density_Distributions      , only : hiiRegionDensityDistributionDeltaFunction
  use :: HII_Region_Escape_Fraction            , only : hiiRegionEscapeFractionFixed
  use :: HII_Region_Luminosity_Functions       , only : hiiRegionLuminosityFunctionPowerLaw
  use :: HII_Region_Mass_Functions             , only : hiiRegionMassFunctionRosolowsky2021
  use :: IO_HDF5                               , only : hdf5File                                 , hdf5Dataset                                              , hdf5Group
  use :: ISO_Varying_String                    , only : var_str                                  , varying_string                                           , char
  use :: Numerical_Constants_Astronomical      , only : metallicitySolar
  use :: Numerical_Constants_Atomic            , only : lymanSeriesLimitWavelengthHydrogen_atomic
  use :: Stellar_Population_Spectra_Postprocess, only : postprocessorList                        , stellarPopulationSpectraPostprocessorHIIRegionAbsorption, stellarPopulationSpectraPostprocessorRecent, stellarPopulationSpectraPostprocessorSequence
  use :: Unit_Tests                            , only : Assert                                   , Unit_Tests_Begin_Group                                  , Unit_Tests_End_Group                       , Unit_Tests_Finish
  implicit none
  ! An escape fraction of 0.1 for HII regions younger than 10 Myr, and unity thereafter.
  double precision                                                          , parameter :: escapeFraction          =0.1d0 , ageLimit  =1.0d-2
  double precision                                                          , parameter :: ageYoung                =5.0d-3, ageOld    =2.0d-2
  ! A metallicity (by mass) at which to evaluate multipliers - it has no effect without a tabulation of the transmission.
  double precision                                                          , parameter :: metallicity             =2.0d-2
  type            (hiiRegionEscapeFractionFixed                            ), pointer   :: hiiRegionEscapeFraction_
  type            (hiiRegionLuminosityFunctionPowerLaw                     ), pointer   :: hiiRegionLuminosityFunction_
  type            (hiiRegionMassFunctionRosolowsky2021                     ), pointer   :: hiiRegionMassFunction_
  type            (hiiRegionDensityDistributionDeltaFunction               ), pointer   :: hiiRegionDensityDistribution_
  type            (stellarPopulationSpectraPostprocessorHIIRegionAbsorption), pointer   :: absorption_
  type            (stellarPopulationSpectraPostprocessorRecent             ), pointer   :: recent_
  type            (stellarPopulationSpectraPostprocessorSequence           ), pointer   :: sequence_
  type            (postprocessorList                                       ), pointer   :: members
  double precision                                                                      :: ageMinimum                     , ageMaximum
  ! A synthetic tabulation of the transmission through HII regions.
  character       (len=*                                                   ), parameter :: fileNameTable           ='testSuite/outputs/hiiRegionTransmission.hdf5'
  double precision                                                          , parameter :: deltaMass               =10.0d0
  double precision                                          , dimension(2)  , parameter :: ages                    =[1.0d-3,1.0d-2], metallicities=[0.1d0,1.0d0], &
       &                                                                                   masses                  =[1.0d4 ,1.0d5 ], densities    =[1.0d1,1.0d2], &
       &                                                                                   wavelengths             =[1.0d3 ,6.0d3 ]
  ! Dependence of the transmission on the HII region mass and density. Regions of the first density are absent from the
  ! population (the density distribution is a delta function at the second density), so should receive no weight.
  double precision                                          , dimension(2,2), parameter :: factorRegion            =reshape([0.0d0,0.0d0,0.5d0,1.0d0],[2,2])
  double precision                                          , dimension(2,2,2,2,2)      :: transmission
  type            (stellarPopulationSpectraPostprocessorHIIRegionAbsorption), pointer   :: absorptionTabulated_           , absorptionCoupled_
  type            (dustExtinctionCurvePowerLaw                             ), pointer   :: dustExtinctionCurve_
  ! Lifetime of birth clouds (shorter than the age limit of the escape fraction, so that the coupling can be seen to switch off
  ! at this age).
  double precision                                                          , parameter :: timescaleBirthCloud     =3.0d-3, ageEmbedded=2.0d-3
  type            (enumerationHiiRegionDustCouplingType                    )            :: coupling
  type            (varying_string                                          )            :: descriptorExtinctionCurve
  double precision                                                                      :: timescale                      , depthOpticalV
  double precision                                          , dimension(2)              :: fractionMass
  double precision                                                                      :: factorRegionMean               , factorLinear
  integer                                                                               :: i                              , j            , &
       &                                                                                   k                              , l            , &
       &                                                                                   m                              , n
  ! A synthetic tabulation with an [α/Fe] axis: the transmission of the tabulation above multiplied by 1-[α/Fe], tabulated at
  ! [α/Fe]=0 and 0.4.
  character       (len=*                                                   ), parameter :: fileNameTableAlphaToIron='testSuite/outputs/hiiRegionTransmissionAlphaToIron.hdf5'
  double precision                                          , dimension(2)  , parameter :: alphaToIrons            =[0.0d0,0.4d0]
  double precision                                          , dimension(2,2,2,2,2,2)    :: transmissionAlphaToIron
  type            (stellarPopulationSpectraPostprocessorHIIRegionAbsorption), pointer   :: absorptionAlphaToIron_
  type            (stellarPopulationSpectraPostprocessorSequence           ), pointer   :: sequenceAlphaToIron_
  type            (postprocessorList                                       ), pointer   :: membersAlphaToIron
  double precision                                                                      :: multiplierZero

  call displayVerbositySet(verbosityLevelStandard)
  allocate(hiiRegionEscapeFraction_     )
  allocate(hiiRegionLuminosityFunction_ )
  allocate(hiiRegionMassFunction_       )
  allocate(hiiRegionDensityDistribution_)
  allocate(absorption_                  )
  allocate(recent_                      )
  allocate(sequence_                    )
  !![
  <referenceConstruct object="hiiRegionEscapeFraction_"      constructor="hiiRegionEscapeFractionFixed             (escapeFraction,ageLimit                       )"/>
  <referenceConstruct object="hiiRegionLuminosityFunction_"  constructor="hiiRegionLuminosityFunctionPowerLaw      (1.0d48        ,huge(0.0d0),1.73d0             )"/>
  <referenceConstruct object="hiiRegionMassFunction_"        constructor="hiiRegionMassFunctionRosolowsky2021      (1.0d4         ,1.0d8      ,4.7d6,-1.2d0,3.0d-2)"/>
  <referenceConstruct object="hiiRegionDensityDistribution_" constructor="hiiRegionDensityDistributionDeltaFunction(100.0d0                                       )"/>
  <referenceConstruct object="absorption_"                   constructor="stellarPopulationSpectraPostprocessorHIIRegionAbsorption(var_str('none'),var_str('none'),hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_)"/>
  <referenceConstruct object="recent_"                       constructor="stellarPopulationSpectraPostprocessorRecent             (ageYoung)"/>
  !!]
  call Unit_Tests_Begin_Group("HII region absorption postprocessor")

  call Unit_Tests_Begin_Group("Multiplier")
  call Assert("ionizing light from a young population is reduced to the escape fraction",absorption_%multiplier(        5.0d2                                    ,ageYoung,metallicity,0.0d0),escapeFraction,relTol=1.0d-12)
  call Assert("ionizing light just shortward of the Lyman limit is reduced"             ,absorption_%multiplier(0.999d0*lymanSeriesLimitWavelengthHydrogen_atomic,ageYoung,metallicity,0.0d0),escapeFraction,relTol=1.0d-12)
  call Assert("light at the Lyman limit is untouched"                                   ,absorption_%multiplier(        lymanSeriesLimitWavelengthHydrogen_atomic,ageYoung,metallicity,0.0d0),1.0d0         ,relTol=1.0d-12)
  call Assert("non-ionizing light from a young population is untouched"                 ,absorption_%multiplier(        1.5d3                                    ,ageYoung,metallicity,0.0d0),1.0d0         ,relTol=1.0d-12)
  call Assert("ionizing light from an old population escapes"                           ,absorption_%multiplier(        5.0d2                                    ,ageOld  ,metallicity,0.0d0),1.0d0         ,relTol=1.0d-12)
  call Assert("the multiplier does not depend on redshift"                              ,absorption_%multiplier(        5.0d2                                    ,ageYoung,metallicity,3.0d0),escapeFraction,relTol=1.0d-12)
  call Unit_Tests_End_Group()

  call Unit_Tests_Begin_Group("Flags")
  call absorption_%ageRange(ageMinimum,ageMaximum)
  call Assert("is not redshift dependent"      ,absorption_%isRedshiftDependent   (),.false.)
  call Assert("is not metallicity dependent"   ,absorption_%isMetallicityDependent(),.false.)
  call Assert("reports a sharp age window"     ,absorption_%ageWindowIsSharp      (),.true. )
  call Assert("reports an unbounded age range" ,ageMinimum == 0.0d0 .and. ageMaximum == huge(0.0d0),.true.)
  call Unit_Tests_End_Group()

  call Unit_Tests_Begin_Group("In a sequence with an age window")
  allocate(members     )
  allocate(members%next)
  members     %postprocessor_ => absorption_
  members%next%postprocessor_ => recent_
  !![
  <referenceConstruct object="sequence_" constructor="stellarPopulationSpectraPostprocessorSequence(members)"/>
  !!]
  call sequence_%ageRange(ageMinimum,ageMaximum)
  call Assert("the window remains sharp"                               ,sequence_%ageWindowIsSharp(),.true.)
  call Assert("the window is that of the age window"                   ,[ageMinimum,ageMaximum],[0.0d0,ageYoung],absTol=1.0d-15)
  call Assert("young ionizing light is reduced to the escape fraction" ,sequence_%multiplier(5.0d2,0.5d0*ageYoung,metallicity,0.0d0),escapeFraction,relTol=1.0d-12)
  call Assert("ionizing light older than the window is suppressed"     ,sequence_%multiplier(5.0d2,2.0d0*ageYoung,metallicity,0.0d0),0.0d0         ,absTol=1.0d-15)
  call Unit_Tests_End_Group()

  call Unit_Tests_Begin_Group("With a tabulated transmission")
  ! Build the tabulation. The transmission is linear in age, metallicity, and wavelength (so that linear interpolation is
  ! exact), multiplied by a factor depending on HII region mass and density.
  do i=1,2
     do j=1,2
        do k=1,2
           do l=1,2
              do m=1,2
                 transmission(i,j,k,l,m)=transmissionLinear(ages(i),metallicities(j),wavelengths(m))*factorRegion(k,l)
              end do
           end do
        end do
     end do
  end do
  tableWrite: block
    type(hdf5File   ) :: file
    type(hdf5Group  ) :: continuum
    type(hdf5Dataset) :: dataset
    file=hdf5File(fileNameTable,overWrite=.true.,readOnly=.false.)
    call file     %writeDataset  (ages         ,'age'            ,datasetReturned=dataset)
    call dataset  %writeAttribute(0            ,'index'                                  )
    call file     %writeDataset  (metallicities,'metallicity'    ,datasetReturned=dataset)
    call dataset  %writeAttribute(1            ,'index'                                  )
    call file     %writeDataset  (masses       ,'massStellar'    ,datasetReturned=dataset)
    call dataset  %writeAttribute(2            ,'index'                                  )
    call file     %writeDataset  (densities    ,'densityHydrogen',datasetReturned=dataset)
    call dataset  %writeAttribute(3            ,'index'                                  )
    continuum=file%openGroup('continuum')
    call continuum%writeDataset  (wavelengths  ,'wavelength'                             )
    call continuum%writeDataset  (transmission ,'transmission'                           )
  end block tableWrite
  allocate(absorptionTabulated_)
  !![
  <referenceConstruct object="absorptionTabulated_" constructor="stellarPopulationSpectraPostprocessorHIIRegionAbsorption(var_str(fileNameTable),var_str('none'),hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_)"/>
  !!]
  ! Find the expected mean of the mass- and density-dependent factor: weighted by the number of HII regions in each mass
  ! interval, multiplied by their mass (to which their incident luminosity is proportional).
  do k=1,2
     fractionMass(k)=hiiRegionMassFunction_%cumulativeDistributionFunction(masses(k)/sqrt(deltaMass),masses(k)*sqrt(deltaMass))
  end do
  factorRegionMean=sum(fractionMass*masses*factorRegion(:,2))/sum(fractionMass*masses)
  factorLinear    =transmissionLinear(5.0d-3,0.5d0,3.0d3)
  call Assert("is metallicity dependent"                                     ,absorptionTabulated_%isMetallicityDependent(),.true.)
  call Assert("the escape fraction plus the transmitted fraction of the rest",absorptionTabulated_%multiplier(3.0d3,5.0d-3,0.5d0*metallicitySolar,0.0d0),escapeFraction+(1.0d0-escapeFraction)*factorLinear*factorRegionMean                          ,relTol=1.0d-09)
  call Assert("the transmission at the longest wavelength is used beyond it" ,absorptionTabulated_%multiplier(2.0d4,5.0d-3,0.5d0*metallicitySolar,0.0d0),escapeFraction+(1.0d0-escapeFraction)*transmissionLinear(5.0d-3,0.5d0,6.0d3)*factorRegionMean,relTol=1.0d-09)
  call Assert("ionizing light is reduced to the escape fraction"             ,absorptionTabulated_%multiplier(5.0d2,5.0d-3,0.5d0*metallicitySolar,0.0d0),escapeFraction                                                                               ,relTol=1.0d-12)
  call Assert("all light from an old population escapes"                     ,absorptionTabulated_%multiplier(3.0d3,2.0d-2,0.5d0*metallicitySolar,0.0d0),1.0d0                                                                                        ,relTol=1.0d-12)
  coupling=absorption_         %hiiRegionDustCoupling(timescale,descriptorExtinctionCurve)
  call Assert("with no tabulation, no dust within HII regions is reported"   ,coupling == hiiRegionDustCouplingNone     ,.true.)
  coupling=absorptionTabulated_%hiiRegionDustCoupling(timescale,descriptorExtinctionCurve)
  call Assert("without coupling, dust within HII regions is uncoupled"       ,coupling == hiiRegionDustCouplingUncoupled,.true.)
  call Unit_Tests_End_Group()

  call Unit_Tests_Begin_Group("Coupled to birth clouds")
  ! A power-law extinction curve normalized in the V-band, so that its value is known analytically.
  allocate(dustExtinctionCurve_)
  allocate(absorptionCoupled_  )
  !![
  <referenceConstruct object="dustExtinctionCurve_" constructor="dustExtinctionCurvePowerLaw(0.7d0,wavelengthVBand)"/>
  <referenceConstruct object="absorptionCoupled_"   constructor="stellarPopulationSpectraPostprocessorHIIRegionAbsorption(var_str(fileNameTable),var_str('none'),hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_,timescaleBirthCloud,dustExtinctionCurve_)"/>
  !!]
  ! The V-band optical depth of the HII regions follows from the transmission in the V-band, which is exactly linear in
  ! wavelength between the tabulated wavelengths.
  depthOpticalV=-log(transmissionLinear(ageEmbedded,0.5d0,wavelengthVBand)*factorRegionMean)
  factorLinear =     transmissionLinear(ageEmbedded,0.5d0,3.0d3          )
  call Assert(                                                                                                                          &
       &      "the transmitted fraction of embedded populations is multiplied by exp[tau_HII(V) k(lambda)/k(V)]"                      , &
       &      absorptionCoupled_%multiplier(3.0d3,ageEmbedded,0.5d0*metallicitySolar,0.0d0)                                           , &
       &      escapeFraction+(1.0d0-escapeFraction)*factorLinear*factorRegionMean*exp(depthOpticalV*(3.0d3/wavelengthVBand)**(-0.7d0)), &
       &      relTol=1.0d-9                                                                                                             &
       &     )
  call Assert(                                                                                                                          &
       &      "in the V-band the transmission through the HII regions is exactly cancelled"                                           , &
       &      absorptionCoupled_%multiplier(wavelengthVBand,ageEmbedded,0.5d0*metallicitySolar,0.0d0)                                 , &
       &      1.0d0                                                                                                                   , &
       &      relTol=1.0d-9                                                                                                             &
       &     )
  call Assert(                                                                                                                          &
       &      "populations older than the lifetime of birth clouds are not coupled"                                                   , &
       &      absorptionCoupled_%multiplier(3.0d3,5.0d-3,0.5d0*metallicitySolar,0.0d0)                                                , &
       &      absorptionTabulated_%multiplier(3.0d3,5.0d-3,0.5d0*metallicitySolar,0.0d0)                                              , &
       &      relTol=1.0d-12                                                                                                            &
       &     )
  call Assert("ionizing light is reduced to the escape fraction"             ,absorptionCoupled_%multiplier(5.0d2,ageEmbedded,0.5d0*metallicitySolar,0.0d0),escapeFraction,relTol=1.0d-12)
  coupling=absorptionCoupled_%hiiRegionDustCoupling(timescale,descriptorExtinctionCurve)
  call Assert("coupling is reported"                                         ,coupling == hiiRegionDustCouplingCoupled                                      ,.true.                                       )
  call Assert("the lifetime of birth clouds is reported"                     ,timescale                                                                     ,timescaleBirthCloud,relTol=1.0d-12           )
  call Assert("the extinction curve is reported"                             ,char(descriptorExtinctionCurve)                                               ,char(dustExtinctionCurve_%hashedDescriptor()))
  call Unit_Tests_End_Group()

  call Unit_Tests_Begin_Group("Tabulated in [alpha/Fe]")
  ! Build the tabulation, with [α/Fe] as the fifth dimension, before wavelength.
  do n=1,2
     transmissionAlphaToIron(:,:,:,:,n,:)=transmission*(1.0d0-alphaToIrons(n))
  end do
  tableWriteAlphaToIron: block
    type(hdf5File   ) :: file
    type(hdf5Group  ) :: continuum
    type(hdf5Dataset) :: dataset
    file=hdf5File(fileNameTableAlphaToIron,overWrite=.true.,readOnly=.false.)
    call file     %writeAttribute(2                      ,'fileFormat'                             )
    call file     %writeDataset  (ages                   ,'age'            ,datasetReturned=dataset)
    call dataset  %writeAttribute(0                      ,'index'                                  )
    call file     %writeDataset  (metallicities          ,'metallicity'    ,datasetReturned=dataset)
    call dataset  %writeAttribute(1                      ,'index'                                  )
    call file     %writeDataset  (masses                 ,'massStellar'    ,datasetReturned=dataset)
    call dataset  %writeAttribute(2                      ,'index'                                  )
    call file     %writeDataset  (densities              ,'densityHydrogen',datasetReturned=dataset)
    call dataset  %writeAttribute(3                      ,'index'                                  )
    call file     %writeDataset  (alphaToIrons           ,'alphaToIron'    ,datasetReturned=dataset)
    call dataset  %writeAttribute(4                      ,'index'                                  )
    continuum=file%openGroup('continuum')
    call continuum%writeDataset  (wavelengths            ,'wavelength'                             )
    call continuum%writeDataset  (transmissionAlphaToIron,'transmission'                           )
  end block tableWriteAlphaToIron
  allocate(absorptionAlphaToIron_)
  allocate(sequenceAlphaToIron_  )
  allocate(membersAlphaToIron    )
  !![
  <referenceConstruct object="absorptionAlphaToIron_" constructor="stellarPopulationSpectraPostprocessorHIIRegionAbsorption(var_str(fileNameTableAlphaToIron),var_str('none'),hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_)"/>
  !!]
  membersAlphaToIron%postprocessor_ => absorptionAlphaToIron_
  !![
  <referenceConstruct object="sequenceAlphaToIron_" constructor="stellarPopulationSpectraPostprocessorSequence(membersAlphaToIron)"/>
  !!]
  ! The transmitted fraction of the light which does not escape, at [α/Fe]=0.
  multiplierZero=(1.0d0-escapeFraction)*transmissionLinear(5.0d-3,0.5d0,3.0d3)*factorRegionMean
  call Assert("is [alpha/Fe] dependent"                                ,absorptionAlphaToIron_%isAlphaToIronDependent(),.true. )
  call Assert("without an [alpha/Fe] axis, is not [alpha/Fe] dependent",absorptionTabulated_  %isAlphaToIronDependent(),.false.)
  call Assert("a sequence is [alpha/Fe] dependent if a member is"      ,sequenceAlphaToIron_  %isAlphaToIronDependent(),.true. )
  call Assert("a sequence is not [alpha/Fe] dependent if no member is" ,sequence_             %isAlphaToIronDependent(),.false.)
  call Assert("with no [alpha/Fe] given, [alpha/Fe]=0 is used"         ,absorptionAlphaToIron_%multiplier(3.0d3,5.0d-3,0.5d0*metallicitySolar,0.0d0                    ),absorptionTabulated_%multiplier(3.0d3,5.0d-3,0.5d0*metallicitySolar,0.0d0),relTol=1.0d-12)
  call Assert("the transmission is interpolated linearly in [alpha/Fe]",absorptionAlphaToIron_%multiplier(3.0d3,5.0d-3,0.5d0*metallicitySolar,0.0d0,alphaToIron=+0.1d0),escapeFraction+0.9d0*multiplierZero                                         ,relTol=1.0d-09)
  call Assert("[alpha/Fe] above the tabulated range is clamped"        ,absorptionAlphaToIron_%multiplier(3.0d3,5.0d-3,0.5d0*metallicitySolar,0.0d0,alphaToIron=+1.0d0),escapeFraction+0.6d0*multiplierZero                                         ,relTol=1.0d-09)
  call Assert("[alpha/Fe] below the tabulated range is clamped"        ,absorptionAlphaToIron_%multiplier(3.0d3,5.0d-3,0.5d0*metallicitySolar,0.0d0,alphaToIron=-0.3d0),escapeFraction+1.0d0*multiplierZero                                         ,relTol=1.0d-09)
  call Assert("ionizing light is reduced to the escape fraction"       ,absorptionAlphaToIron_%multiplier(5.0d2,5.0d-3,0.5d0*metallicitySolar,0.0d0,alphaToIron=+0.1d0),escapeFraction                                                              ,relTol=1.0d-12)
  call Assert("a sequence passes [alpha/Fe] to its members"            ,sequenceAlphaToIron_  %multiplier(3.0d3,5.0d-3,0.5d0*metallicitySolar,0.0d0,alphaToIron=+0.1d0),escapeFraction+0.9d0*multiplierZero                                         ,relTol=1.0d-09)
  call Assert("the redshift-independent factor depends on [alpha/Fe]"  ,sequenceAlphaToIron_  %multiplierAge(3.0d3,5.0d-3,0.5d0*metallicitySolar,alphaToIron=+0.1d0)    ,escapeFraction+0.9d0*multiplierZero                                         ,relTol=1.0d-09)
  call Assert("the postprocessor remains separable"                    ,sequenceAlphaToIron_  %isSeparable(),.true.)
  call Unit_Tests_End_Group()

  call Unit_Tests_End_Group()
  !![
  <objectDestructor name="sequenceAlphaToIron_"         />
  <objectDestructor name="absorptionAlphaToIron_"       />
  <objectDestructor name="absorptionCoupled_"           />
  <objectDestructor name="dustExtinctionCurve_"         />
  <objectDestructor name="absorptionTabulated_"         />
  <objectDestructor name="sequence_"                    />
  <objectDestructor name="recent_"                      />
  <objectDestructor name="absorption_"                  />
  <objectDestructor name="hiiRegionEscapeFraction_"     />
  <objectDestructor name="hiiRegionLuminosityFunction_" />
  <objectDestructor name="hiiRegionMassFunction_"       />
  <objectDestructor name="hiiRegionDensityDistribution_"/>
  !!]
  call Unit_Tests_Finish()

contains

  double precision function transmissionLinear(age,metallicity,wavelength)
    !!{RST
    The part of the synthetic transmission which is linear in age (in Gyr), metallicity (relative to Solar), and wavelength (in Å).
    !!}
    implicit none
    double precision, intent(in   ) :: age, metallicity, wavelength

    transmissionLinear=+0.2d0                    &
         &             +0.1d0*age        /1.0d-2 &
         &             +0.2d0*metallicity        &
         &             +0.1d0*wavelength /5.0d+3
    return
  end function transmissionLinear

end program Test_HII_Region_Absorption
