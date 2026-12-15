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
Implements an output analysis property operator class which converts stellar masses and star formation rates from the initial
mass function of the model to that assumed in the analysis of observational data.
!!}

  use :: Output_Times                              , only : outputTimesClass
  use :: Stellar_Astrophysics                      , only : stellarAstrophysicsClass
  use :: Stellar_Feedback                          , only : stellarFeedbackClass
  use :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunctionClass
  use :: Supernovae_Type_Ia                        , only : supernovaeTypeIaClass
  use :: ISO_Varying_String                        , only : varying_string

  !![
  <enumeration docformat="rst">
   <name>imfConversionQuantity</name>
   <description>
   Enumeration of the quantities which may be converted between initial mass functions by the
   :galacticus-class:`outputAnalysisPropertyOperatorIMFConversion` output analysis property operator.
   </description>
   <encodeFunction>yes</encodeFunction>
   <validator>yes</validator>
   <visibility>public</visibility>
   <entry label="mass"                     />
   <entry label="starFormationRate"        />
   <entry label="specificStarFormationRate"/>
  </enumeration>
  !!]

  !![
  <outputAnalysisPropertyOperator name="outputAnalysisPropertyOperatorIMFConversion" docformat="rst">
   <description>
   An output analysis property operator class which converts a stellar mass, star formation rate, or specific star formation
   rate from the initial mass function (IMF) of the model to that assumed in the analysis of the observational data. Observed
   stellar masses and star formation rates are not measured directly, but are inferred from luminosities, using a
   mass-to-light ratio, or a luminosity per unit star formation rate, computed for some assumed IMF. A model galaxy of stellar
   mass :math:`M` would therefore be assigned a mass :math:`M (M/L)_\mathrm{data}/(M/L)_\mathrm{model}` by the observational
   analysis, where :math:`(M/L)_\mathrm{model}` and :math:`(M/L)_\mathrm{data}` are the mass-to-light ratios of a stellar
   population with the model and data IMFs respectively. Similarly, a star formation rate, :math:`\dot{M}`, would be assigned
   a rate :math:`\dot{M} (L/\dot{M})_\mathrm{model}/(L/\dot{M})_\mathrm{data}`.

   These ratios are computed, at the time of each output, for simple stellar populations of solar metallicity with the model
   IMF (``[initialMassFunction]``) and the data IMF (``[initialMassFunction]`` in the ``[dataAnalysis]`` subparameters),
   using spectra computed by the FSPS code :cite:p:`conroy_propagation_2009` for both, so that differences between spectral
   synthesis models do not enter. Luminosities are rest-frame, and are found in the ``[filterNameMass]`` band (for masses) and
   the ``[filterNameStarFormationRate]`` band (for star formation rates), with no dust attenuation.

   * **Stellar mass:** the mass is the mass formed minus the mass returned to the ISM by stellar evolution (computed by a
     :galacticus-class:`stellarPopulationStandard` population, without the instantaneous recycling approximation). The ratio
     is found for a family of star formation histories, :math:`\psi(t)`, beginning at :math:`t=0` and ending at the time of the
     output: exponentially declining, :math:`\psi(t) \propto \exp(-t/\tau)`, and delayed, :math:`\psi(t) \propto t
     \exp(-t/\tau)`, each with :math:`\tau = 0.1`, 0.3, 1, 3, and 10 Gyr, and a constant star formation rate.
   * **Star formation rate:** the luminosity per unit star formation rate is found for a constant star formation rate lasting
     0.01, 0.03, 0.1, 0.3, and 1 Gyr (or the age of the universe at the output, if that is less).
   * **Specific star formation rate:** the ratio of the star formation rate and stellar mass conversions.

   The conversion applied is the mean of :math:`\log_{10}` of the ratio over the family of star formation histories (or
   durations), and the standard deviation of that quantity is available through the ``spread()`` method. As star formation
   histories differ between galaxies, that spread is a scatter in the conversion between galaxies, which may be included in the
   random errors of an analysis using the :galacticus-class:`outputAnalysisDistributionOperatorRandomErrorIMF` distribution
   operator. Linear and :math:`\log_{10}` properties are supported.

   If the model and data IMFs are identical (i.e. they have the same descriptor), no conversion is needed: the conversion and
   its spread are then zero, and no stellar populations are computed. Analyses can therefore always include this operator, with
   the IMF of their data, and the conversion is applied only when the model IMF differs from it.
   </description>
  </outputAnalysisPropertyOperator>
  !!]
  type, extends(outputAnalysisPropertyOperatorClass) :: outputAnalysisPropertyOperatorIMFConversion
     !!{RST
     An output analysis property operator class which converts stellar masses and star formation rates between initial mass
     functions.
     !!}
     private
     class           (initialMassFunctionClass                ), pointer                   :: initialMassFunctionModel    => null(), initialMassFunctionData => null()
     class           (stellarAstrophysicsClass                ), pointer                   :: stellarAstrophysics_        => null()
     class           (stellarFeedbackClass                    ), pointer                   :: stellarFeedback_            => null()
     class           (supernovaeTypeIaClass                   ), pointer                   :: supernovaeTypeIa_           => null()
     class           (outputTimesClass                        ), pointer                   :: outputTimes_                => null()
     type            (enumerationImfConversionQuantityType    )                            :: quantity
     type            (varying_string                          )                            :: filterNameMass                       , filterNameStarFormationRate
     double precision                                          , allocatable, dimension(:) :: logRatio                             , logRatioSpread
   contains
     !![
     <methods docformat="rst">
       <method description="Return the spread (the standard deviation in dex) of the conversion over the family of star formation histories at the given output." method="spread" />
     </methods>
     !!]
     final     ::                      imfConversionDestructor
     procedure :: operate           => imfConversionOperate
     procedure :: isOutputDependent => imfConversionIsOutputDependent
     procedure :: spread            => imfConversionSpread
  end type outputAnalysisPropertyOperatorIMFConversion

  interface outputAnalysisPropertyOperatorIMFConversion
     !!{RST
     Constructors for the :galacticus-class:`outputAnalysisPropertyOperatorIMFConversion` output analysis property operator class.
     !!}
     module procedure imfConversionConstructorParameters
     module procedure imfConversionConstructorInternal
  end interface outputAnalysisPropertyOperatorIMFConversion

  ! Parameters of the families of star formation histories: the timescales (in Gyr) of the exponential and delayed histories used
  ! for stellar masses, and the durations (in Gyr) of the constant star formation rate histories used for star formation rates.
  double precision, dimension(5), parameter :: imfConversionTimescales=[0.10d0,0.30d0,1.0d0,3.0d0,10.0d0]
  double precision, dimension(5), parameter :: imfConversionDurations =[0.01d0,0.03d0,0.1d0,0.3d0, 1.0d0]

  !![
  <enumeration docformat="rst">
   <name>imfConversionHistory</name>
   <description>
   Enumeration of the types of star formation history used in computing conversions between initial mass functions.
   </description>
   <entry label="exponential" description="An exponentially declining star formation rate, :math:`\exp(-t/\tau)`."/>
   <entry label="delayed"     description="A delayed exponential star formation rate, :math:`t \exp(-t/\tau)`."   />
   <entry label="constant"    description="A constant star formation rate."                                       />
  </enumeration>
  !!]

contains

  function imfConversionConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisPropertyOperatorIMFConversion` output analysis property operator class
    which takes a parameter set as input.
    !!}
    use :: Input_Parameters  , only : inputParameter, inputParameters
    use :: ISO_Varying_String, only : var_str
    implicit none
    type (outputAnalysisPropertyOperatorIMFConversion)                :: self
    type (inputParameters                            ), intent(inout) :: parameters
    class(initialMassFunctionClass                   ), pointer       :: initialMassFunctionModel   , initialMassFunctionData
    class(stellarAstrophysicsClass                   ), pointer       :: stellarAstrophysics_
    class(stellarFeedbackClass                       ), pointer       :: stellarFeedback_
    class(supernovaeTypeIaClass                      ), pointer       :: supernovaeTypeIa_
    class(outputTimesClass                           ), pointer       :: outputTimes_
    type (inputParameters                            )                :: dataAnalysisParameters
    type (varying_string                             )                :: quantity                   , filterNameMass         , &
         &                                                               filterNameStarFormationRate

    !![
    <inputParameter docformat="rst">
      <name>quantity</name>
      <source>parameters</source>
      <description>
      The quantity to convert: ``mass``, ``starFormationRate``, or ``specificStarFormationRate``.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>filterNameMass</name>
      <source>parameters</source>
      <defaultValue>var_str('2MASS_Ks')</defaultValue>
      <description>
      The name of the (rest-frame) filter in which mass-to-light ratios are computed.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>filterNameStarFormationRate</name>
      <source>parameters</source>
      <defaultValue>var_str('Galex_FUV')</defaultValue>
      <description>
      The name of the (rest-frame) filter in which luminosities per unit star formation rate are computed.
      </description>
    </inputParameter>
    !!]
    dataAnalysisParameters=parameters%subParameters('dataAnalysis',requirePresent=.false.,requireValue=.false.)
    !![
    <objectBuilder class="outputTimes"         name="outputTimes_"             source="parameters"            />
    <objectBuilder class="initialMassFunction" name="initialMassFunctionModel" source="parameters"            />
    <objectBuilder class="initialMassFunction" name="initialMassFunctionData"  source="dataAnalysisParameters"/>
    <objectBuilder class="stellarAstrophysics" name="stellarAstrophysics_"     source="parameters"            />
    <objectBuilder class="stellarFeedback"     name="stellarFeedback_"         source="parameters"            />
    <objectBuilder class="supernovaeTypeIa"    name="supernovaeTypeIa_"        source="parameters"            />
    !!]
    self=outputAnalysisPropertyOperatorIMFConversion(enumerationImfConversionQuantityEncode(char(quantity),includesPrefix=.false.),filterNameMass,filterNameStarFormationRate,initialMassFunctionModel,initialMassFunctionData,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="outputTimes_"            />
    <objectDestructor name="initialMassFunctionModel"/>
    <objectDestructor name="initialMassFunctionData" />
    <objectDestructor name="stellarAstrophysics_"    />
    <objectDestructor name="stellarFeedback_"        />
    <objectDestructor name="supernovaeTypeIa_"       />
    !!]
    return
  end function imfConversionConstructorParameters

  function imfConversionConstructorInternal(quantity,filterNameMass,filterNameStarFormationRate,initialMassFunctionModel,initialMassFunctionData,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`outputAnalysisPropertyOperatorIMFConversion` output analysis property
    operator class.
    !!}
    use            :: Abundances_Structure                      , only : abundances                                    , metallicityTypeLinearByMassSolar
    use            :: Error                                     , only : Error_Report
    use            :: Input_Paths                               , only : inputPath                                     , pathTypeDataDynamic
    use            :: Instruments_Filters                       , only : Filter_Get_Index
    use, intrinsic :: ISO_C_Binding                             , only : c_size_t
    use            :: ISO_Varying_String                        , only : operator(==)
    use            :: Numerical_Interpolation                   , only : interpolator
    use            :: Stellar_Population_Broad_Band_Luminosities, only : stellarPopulationBroadBandLuminositiesStandard
    use            :: Stellar_Population_Spectra                , only : stellarPopulationSpectraFSPS
    use            :: Stellar_Population_Spectra_Postprocess    , only : stellarPopulationSpectraPostprocessorIdentity , stellarPopulationSpectraPostprocessorList
    use            :: Stellar_Populations                       , only : stellarPopulationStandard
    use            :: Table_Labels                              , only : extrapolationTypeFix
    implicit none
    type            (outputAnalysisPropertyOperatorIMFConversion   )                                                              :: self
    type            (enumerationImfConversionQuantityType          ), intent(in   )                                               :: quantity
    type            (varying_string                                ), intent(in   )                                               :: filterNameMass                        , filterNameStarFormationRate
    class           (initialMassFunctionClass                      ), intent(in   )                              , target         :: initialMassFunctionModel              , initialMassFunctionData
    class           (stellarAstrophysicsClass                      ), intent(in   )                              , target         :: stellarAstrophysics_
    class           (stellarFeedbackClass                          ), intent(in   )                              , target         :: stellarFeedback_
    class           (supernovaeTypeIaClass                         ), intent(in   )                              , target         :: supernovaeTypeIa_
    class           (outputTimesClass                              ), intent(in   )                              , target         :: outputTimes_
    type            (stellarPopulationSpectraFSPS                  ), pointer                                                     :: stellarPopulationSpectraModel         , stellarPopulationSpectraData
    type            (stellarPopulationStandard                     ), pointer                                                     :: stellarPopulationModel                , stellarPopulationData
    type            (stellarPopulationSpectraPostprocessorIdentity ), pointer                                                     :: stellarPopulationSpectraPostprocessor_
    type            (stellarPopulationBroadBandLuminositiesStandard), pointer                                                     :: stellarPopulationBroadBandLuminosities_
    type            (stellarPopulationSpectraPostprocessorList     ), dimension(2  )                                              :: postprocessors
    double precision                                                , dimension(:  )                              , allocatable   :: agesModel                             , agesData
    double precision                                                , dimension(:,:)                              , allocatable   :: luminositiesModel                     , luminositiesData
    double precision                                                , dimension(2*size(imfConversionTimescales)+1)                :: logRatioMass
    double precision                                                , dimension(  size(imfConversionDurations )  )                :: logRatioStarFormationRate
    type            (abundances                                    )                                                              :: abundancesStellar
    type            (interpolator                                  )                                                              :: interpolatorMassModel                 , interpolatorMassData             , &
         &                                                                                                                           interpolatorStarFormationRateModel    , interpolatorStarFormationRateData
    integer         (c_size_t                                      )                                                              :: indexOutput
    integer                                                                                                                       :: i                                     , countDurations
    double precision                                                                                                              :: timeOutput                            , duration                         , &
         &                                                                                                                           meanMass                              , meanStarFormationRate            , &
         &                                                                                                                           spreadMass                            , spreadStarFormationRate
    logical                                                                                                                       :: initialMassFunctionsIdentical
    !![
    <constructorAssign variables="quantity, filterNameMass, filterNameStarFormationRate, *initialMassFunctionModel, *initialMassFunctionData, *stellarAstrophysics_, *stellarFeedback_, *supernovaeTypeIa_, *outputTimes_"/>
    !!]

    ! If the model and data IMFs are identical no conversion is needed, so the conversion and its spread are set to zero. (The
    ! descriptors are compared in an assignment, rather than in the condition of the `if` statement, since gfortran does not free
    ! the varying_string function results made in such a condition, which are then reported as memory leaks.)
    allocate(self%logRatio      (self%outputTimes_%count()))
    allocate(self%logRatioSpread(self%outputTimes_%count()))
    initialMassFunctionsIdentical=self%initialMassFunctionModel%hashedDescriptor() == self%initialMassFunctionData%hashedDescriptor()
    if (initialMassFunctionsIdentical) then
       self%logRatio      =0.0d0
       self%logRatioSpread=0.0d0
       return
    end if
    ! Build stellar populations, with spectra from FSPS, for the model and data IMFs.
    allocate(stellarPopulationSpectraModel          )
    allocate(stellarPopulationSpectraData           )
    allocate(stellarPopulationModel                 )
    allocate(stellarPopulationData                  )
    allocate(stellarPopulationSpectraPostprocessor_ )
    allocate(stellarPopulationBroadBandLuminosities_)
    !![
    <referenceConstruct object="stellarPopulationSpectraModel"          constructor="stellarPopulationSpectraFSPS                 (forceZeroMetallicity=.false.,initialMassFunction_=initialMassFunctionModel)"/>
    <referenceConstruct object="stellarPopulationSpectraData"           constructor="stellarPopulationSpectraFSPS                 (forceZeroMetallicity=.false.,initialMassFunction_=initialMassFunctionData )"/>
    <referenceConstruct object="stellarPopulationSpectraPostprocessor_" constructor="stellarPopulationSpectraPostprocessorIdentity(                                                                          )"/>
    <referenceConstruct object="stellarPopulationModel">
     <constructor>
      stellarPopulationStandard(                                                                     &amp;
       &amp;                    instantaneousRecyclingApproximation  =.false.                      , &amp;
       &amp;                    instantaneousYieldApproximation      =.false.                      , &amp;
       &amp;                    instantaneousEnergyInputApproximation=.false.                      , &amp;
       &amp;                    massLongLived                        = 1.0d0                       , &amp;
       &amp;                    ageEffective                         =13.8d0                       , &amp;
       &amp;                    initialMassFunction_                 =initialMassFunctionModel     , &amp;
       &amp;                    stellarAstrophysics_                 =stellarAstrophysics_         , &amp;
       &amp;                    stellarFeedback_                     =stellarFeedback_             , &amp;
       &amp;                    supernovaeTypeIa_                    =supernovaeTypeIa_            , &amp;
       &amp;                    stellarPopulationSpectra_            =stellarPopulationSpectraModel  &amp;
       &amp;                   )
     </constructor>
    </referenceConstruct>
    <referenceConstruct object="stellarPopulationData">
     <constructor>
      stellarPopulationStandard(                                                                     &amp;
       &amp;                    instantaneousRecyclingApproximation  =.false.                      , &amp;
       &amp;                    instantaneousYieldApproximation      =.false.                      , &amp;
       &amp;                    instantaneousEnergyInputApproximation=.false.                      , &amp;
       &amp;                    massLongLived                        = 1.0d0                       , &amp;
       &amp;                    ageEffective                         =13.8d0                       , &amp;
       &amp;                    initialMassFunction_                 =initialMassFunctionData      , &amp;
       &amp;                    stellarAstrophysics_                 =stellarAstrophysics_         , &amp;
       &amp;                    stellarFeedback_                     =stellarFeedback_             , &amp;
       &amp;                    supernovaeTypeIa_                    =supernovaeTypeIa_            , &amp;
       &amp;                    stellarPopulationSpectra_            =stellarPopulationSpectraData   &amp;
       &amp;                   )
     </constructor>
    </referenceConstruct>
    <referenceConstruct object="stellarPopulationBroadBandLuminosities_">
     <constructor>
      stellarPopulationBroadBandLuminositiesStandard(                                                                                   &amp;
       &amp;                                         integrationToleranceRelative=4.0d-3                                              , &amp;
       &amp;                                         integrationToleranceDegrade =.false.                                             , &amp;
       &amp;                                         maximumAgeExceededIsFatal   =.false.                                             , &amp;
       &amp;                                         storeToFile                 =.true.                                              , &amp;
       &amp;                                         storeDirectory              =inputPath(pathTypeDataDynamic)//'stellarPopulations'  &amp;
       &amp;                                        )
     </constructor>
    </referenceConstruct>
    !!]
    ! Find rest-frame luminosity tracks, per unit mass formed, at Solar metallicity, in both filters, for both IMFs.
    postprocessors(1)%stellarPopulationSpectraPostprocessor_ => stellarPopulationSpectraPostprocessor_
    postprocessors(2)%stellarPopulationSpectraPostprocessor_ => stellarPopulationSpectraPostprocessor_
    call abundancesStellar%metallicitySet(1.0d0,metallicityType=metallicityTypeLinearByMassSolar)
    call stellarPopulationBroadBandLuminosities_%luminosityTracks([1,2],[Filter_Get_Index(filterNameMass),Filter_Get_Index(filterNameStarFormationRate)],postprocessors,stellarPopulationModel,abundancesStellar,[0.0d0,0.0d0],agesModel,luminositiesModel)
    call stellarPopulationBroadBandLuminosities_%luminosityTracks([1,2],[Filter_Get_Index(filterNameMass),Filter_Get_Index(filterNameStarFormationRate)],postprocessors,stellarPopulationData ,abundancesStellar,[0.0d0,0.0d0],agesData ,luminositiesData )
    ! Build interpolators in the luminosity tracks, linear in the logarithm of age. Luminosities at ages beyond the tabulated range
    ! are fixed to those at the nearest tabulated age.
    if (agesModel(1) <= 0.0d0 .or. agesData(1) <= 0.0d0) call Error_Report('luminosity tracks must be tabulated at positive ages'//{introspection:location})
    interpolatorMassModel             =interpolator(log(agesModel),luminositiesModel(:,1),extrapolationType=extrapolationTypeFix)
    interpolatorMassData              =interpolator(log(agesData ),luminositiesData (:,1),extrapolationType=extrapolationTypeFix)
    interpolatorStarFormationRateModel=interpolator(log(agesModel),luminositiesModel(:,2),extrapolationType=extrapolationTypeFix)
    interpolatorStarFormationRateData =interpolator(log(agesData ),luminositiesData (:,2),extrapolationType=extrapolationTypeFix)
    ! Compute the conversion at each output.
    do indexOutput=1,self%outputTimes_%count()
       timeOutput=self%outputTimes_%time(indexOutput)
       ! Stellar mass: log₁₀ of the ratio of the mass-to-light ratios for the data and model IMFs.
       do i=1,size(imfConversionTimescales)
          logRatioMass(i                              )=+log10(massToLight(stellarPopulationData ,interpolatorMassData ,imfConversionHistoryExponential,imfConversionTimescales(i))) &
               &                                        -log10(massToLight(stellarPopulationModel,interpolatorMassModel,imfConversionHistoryExponential,imfConversionTimescales(i)))
          logRatioMass(i+size(imfConversionTimescales))=+log10(massToLight(stellarPopulationData ,interpolatorMassData ,imfConversionHistoryDelayed    ,imfConversionTimescales(i))) &
               &                                        -log10(massToLight(stellarPopulationModel,interpolatorMassModel,imfConversionHistoryDelayed    ,imfConversionTimescales(i)))
       end do
       logRatioMass(size(logRatioMass))=+log10(massToLight(stellarPopulationData ,interpolatorMassData ,imfConversionHistoryConstant,0.0d0)) &
            &                           -log10(massToLight(stellarPopulationModel,interpolatorMassModel,imfConversionHistoryConstant,0.0d0))
       meanMass  =     sum( logRatioMass             )/dble(size(logRatioMass))
       spreadMass=sqrt(sum((logRatioMass-meanMass)**2)/dble(size(logRatioMass)))
       ! Star formation rate: log₁₀ of the ratio of the luminosities per unit star formation rate for the model and data IMFs. Durations
       ! longer than the age of the universe at the output are omitted, and replaced by that age.
       countDurations=0
       do i=1,size(imfConversionDurations)
          duration      =min(imfConversionDurations(i),timeOutput)
          countDurations=countDurations+1
          logRatioStarFormationRate(countDurations)=+log10(luminosityPerRate(interpolatorStarFormationRateModel,duration)) &
               &                                    -log10(luminosityPerRate(interpolatorStarFormationRateData ,duration))
          if (duration < imfConversionDurations(i)) exit
       end do
       meanStarFormationRate  =     sum( logRatioStarFormationRate(1:countDurations)                          )/dble(countDurations)
       spreadStarFormationRate=sqrt(sum((logRatioStarFormationRate(1:countDurations)-meanStarFormationRate)**2)/dble(countDurations))
       select case (self%quantity%ID)
       case (imfConversionQuantityMass                     %ID)
          self%logRatio      (indexOutput)=     meanMass
          self%logRatioSpread(indexOutput)=     spreadMass
       case (imfConversionQuantityStarFormationRate        %ID)
          self%logRatio      (indexOutput)=     meanStarFormationRate
          self%logRatioSpread(indexOutput)=     spreadStarFormationRate
       case (imfConversionQuantitySpecificStarFormationRate%ID)
          self%logRatio      (indexOutput)=     meanStarFormationRate     -meanMass
          self%logRatioSpread(indexOutput)=sqrt(spreadStarFormationRate**2+spreadMass**2)
       case default
          call Error_Report('unknown quantity'//{introspection:location})
       end select
    end do
    !![
    <objectDestructor name="stellarPopulationSpectraModel"          />
    <objectDestructor name="stellarPopulationSpectraData"           />
    <objectDestructor name="stellarPopulationModel"                 />
    <objectDestructor name="stellarPopulationData"                  />
    <objectDestructor name="stellarPopulationSpectraPostprocessor_" />
    <objectDestructor name="stellarPopulationBroadBandLuminosities_"/>
    !!]
    return

  contains

    double precision function massToLight(stellarPopulation_,interpolatorLuminosity,historyType,timescale)
      !!{RST
      Return the mass-to-light ratio of a population with the given star formation history, ending at the time of the current
      output. The mass is the mass formed minus the mass returned to the ISM.
      !!}
      use :: Numerical_Integration_Tabulated, only : integrateTrapezoidal
      use :: Numerical_Ranges               , only : Make_Range          , rangeTypeLogarithmic
      implicit none
      type            (stellarPopulationStandard           ), intent(inout)                       :: stellarPopulation_
      type            (interpolator                        ), intent(inout)                       :: interpolatorLuminosity
      type            (enumerationImfConversionHistoryType ), intent(in   )                       :: historyType
      double precision                                      , intent(in   )                       :: timescale
      integer                                               , parameter                           :: countAges             =1000
      double precision                                      , parameter                           :: ageMinimum            =1.0d-6
      double precision                                                     , dimension(countAges) :: agesIntegral                 , rate           , &
           &                                                                                         luminosity                   , massRemaining
      double precision                                                                            :: mass                         , luminosityTotal
      integer                                                                                     :: j

      agesIntegral=Make_Range(ageMinimum,timeOutput,countAges,rangeTypeLogarithmic)
      do j=1,countAges
         rate         (j)=+imfConversionStarFormationHistory(timeOutput-agesIntegral(j),historyType,timescale)
         luminosity   (j)=+interpolatorLuminosity%interpolate(log(agesIntegral(j)))
         massRemaining(j)=+1.0d0                                                                     &
              &           -stellarPopulation_%rateRecycling(abundancesStellar,0.0d0,agesIntegral(j)) &
              &           *                                                         agesIntegral(j)
      end do
      mass           =integrateTrapezoidal(agesIntegral,rate*massRemaining)
      luminosityTotal=integrateTrapezoidal(agesIntegral,rate*luminosity   )
      massToLight    =mass/luminosityTotal
      return
    end function massToLight

    double precision function luminosityPerRate(interpolatorLuminosity,duration)
      !!{RST
      Return the luminosity per unit star formation rate of a population which has formed stars at a constant rate for the given
      duration.
      !!}
      use :: Numerical_Integration_Tabulated, only : integrateTrapezoidal
      use :: Numerical_Ranges               , only : Make_Range          , rangeTypeLogarithmic
      implicit none
      type            (interpolator), intent(inout)          :: interpolatorLuminosity
      double precision              , intent(in   )          :: duration
      integer                       , parameter              :: countAges             =1000
      double precision              , parameter              :: ageMinimum            =1.0d-6
      double precision              , dimension(countAges)   :: agesIntegral                 , luminosity
      integer                                                :: j

      agesIntegral=Make_Range(ageMinimum,duration,countAges,rangeTypeLogarithmic)
      do j=1,countAges
         luminosity(j)=interpolatorLuminosity%interpolate(log(agesIntegral(j)))
      end do
      luminosityPerRate=integrateTrapezoidal(agesIntegral,luminosity)
      return
    end function luminosityPerRate

  end function imfConversionConstructorInternal

  double precision function imfConversionStarFormationHistory(time,historyType,timescale)
    !!{RST
    Return the (unnormalized) star formation rate at the given time (since the onset of star formation) for the given type of
    history.
    !!}
    use :: Error, only : Error_Report
    implicit none
    double precision                                     , intent(in   ) :: time       , timescale
    type            (enumerationImfConversionHistoryType), intent(in   ) :: historyType

    select case (historyType%ID)
    case (imfConversionHistoryExponential%ID)
       imfConversionStarFormationHistory=     exp(-time/timescale)
    case (imfConversionHistoryDelayed    %ID)
       imfConversionStarFormationHistory=time*exp(-time/timescale)
    case (imfConversionHistoryConstant   %ID)
       imfConversionStarFormationHistory=1.0d0
    case default
       imfConversionStarFormationHistory=0.0d0
       call Error_Report('unknown star formation history'//{introspection:location})
    end select
    return
  end function imfConversionStarFormationHistory

  subroutine imfConversionDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`outputAnalysisPropertyOperatorIMFConversion` output analysis property operator class.
    !!}
    implicit none
    type(outputAnalysisPropertyOperatorIMFConversion), intent(inout) :: self

    !![
    <objectDestructor name="self%initialMassFunctionModel"/>
    <objectDestructor name="self%initialMassFunctionData" />
    <objectDestructor name="self%stellarAstrophysics_"    />
    <objectDestructor name="self%stellarFeedback_"        />
    <objectDestructor name="self%supernovaeTypeIa_"       />
    <objectDestructor name="self%outputTimes_"            />
    !!]
    return
  end subroutine imfConversionDestructor

  double precision function imfConversionOperate(self,propertyValue,node,propertyType,outputIndex)
    !!{RST
    Implement an IMF conversion output analysis property operator.
    !!}
    use :: Error                  , only : Error_Report
    use :: Output_Analyses_Options, only : outputAnalysisPropertyTypeLinear, outputAnalysisPropertyTypeLog10
    implicit none
    class           (outputAnalysisPropertyOperatorIMFConversion), intent(inout)           :: self
    double precision                                             , intent(in   )           :: propertyValue
    type            (treeNode                                   ), intent(inout), optional :: node
    type            (enumerationOutputAnalysisPropertyTypeType  ), intent(inout), optional :: propertyType
    integer         (c_size_t                                   ), intent(in   ), optional :: outputIndex
    !$GLC attributes unused :: node

    if (.not.present(outputIndex )) call Error_Report('outputIndex is required' //{introspection:location})
    if (.not.present(propertyType)) call Error_Report('propertyType is required'//{introspection:location})
    select case (propertyType%ID)
    case (outputAnalysisPropertyTypeLinear%ID)
       imfConversionOperate=+propertyValue*10.0d0**self%logRatio(outputIndex)
    case (outputAnalysisPropertyTypeLog10 %ID)
       ! Do not modify out-of-range values (e.g. the logarithm of zero).
       if (abs(propertyValue) < huge(0.0d0)) then
          imfConversionOperate=+propertyValue+self%logRatio(outputIndex)
       else
          imfConversionOperate=+propertyValue
       end if
    case default
       imfConversionOperate=+0.0d0
       call Error_Report('unsupported property type'//{introspection:location})
    end select
    return
  end function imfConversionOperate

  logical function imfConversionIsOutputDependent(self) result(isOutputDependent)
    !!{RST
    This operator requires an output index, which sets the epoch at which the conversion is computed.
    !!}
    implicit none
    class(outputAnalysisPropertyOperatorIMFConversion), intent(inout) :: self
    !$GLC attributes unused :: self

    isOutputDependent=.true.
    return
  end function imfConversionIsOutputDependent

  double precision function imfConversionSpread(self,outputIndex)
    !!{RST
    Return the spread (the standard deviation in dex) of the IMF conversion over the family of star formation histories at the
    given output.
    !!}
    implicit none
    class  (outputAnalysisPropertyOperatorIMFConversion), intent(inout) :: self
    integer(c_size_t                                   ), intent(in   ) :: outputIndex

    imfConversionSpread=self%logRatioSpread(outputIndex)
    return
  end function imfConversionSpread
