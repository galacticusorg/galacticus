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

!+    Contributions to this file made by: Claude.

  !!{RST
  Implements an output analysis class that computes subhalo radial distributions.
  !!}
  
  use :: Cosmology_Functions     , only : cosmologyFunctionsClass
  use :: Dark_Matter_Profiles_DMO, only : darkMatterProfileDMOClass

  !![
  <outputAnalysis name="outputAnalysisSubhaloRadialDistribution" docformat="rst">
   <description>
   Computes the radial distribution of subhalos as a function of fractional host-halo radius at a given redshift, with
   configurable mass threshold (absolute or as virial mass ratio), fractional radius bins, and negative binomial scatter in
   likelihood calculations. A target file gives the mean number of subhalos per bin per host, and must give the number of hosts
   over which that mean is taken as a ``countHosts`` attribute; the likelihood is that of the total number over those hosts. Hosts
   are counted as all isolated halos at the output time, so the analysis is intended for merger trees rooted at the analysis
   redshift: if trees are rooted at a lower redshift every isolated progenitor of the root will also be counted as a host.

   The model covariance includes host-to-host scatter: the count in each bin in a single host is taken to follow the same negative
   binomial distribution as is assumed in the likelihood, and the likelihood includes the sampling uncertainty in the model mean
   which results from the finite number of model hosts (written as the ``countHostsEffective`` attribute).
   </description>
   <deepCopy>
    <functionClass variables="volumeFunctionsSubHalos, volumeFunctionsHostHalos"/>
   </deepCopy>
   <stateStorable>
    <functionClass variables="volumeFunctionsSubHalos, volumeFunctionsHostHalos"/>
   </stateStorable>
   <runTimeFileDependencies paths="fileName"/>
  </outputAnalysis>
  !!]
  type, extends(outputAnalysisClass) :: outputAnalysisSubhaloRadialDistribution
     !!{RST
     An output analysis class for subhalo radial distributions.
     !!}
     private
     class           (cosmologyFunctionsClass       ), pointer                     :: cosmologyFunctions_               => null()
     class           (outputTimesClass              ), pointer                     :: outputTimes_                      => null()
     class           (virialDensityContrastClass    ), pointer                     :: virialDensityContrast_            => null(), virialDensityContrastDefinition_   => null()
     class           (cosmologyParametersClass      ), pointer                     :: cosmologyParameters_              => null()
     class           (darkMatterProfileDMOClass     ), pointer                     :: darkMatterProfileDMO_             => null()
     type            (outputAnalysisVolumeFunction1D), pointer                     :: volumeFunctionsSubHalos           => null(), volumeFunctionsHostHalos           => null()
     double precision                                , allocatable, dimension(:  ) :: radiiFractional                            , radialDistribution                          , &
          &                                                                           radialDistributionTarget
     double precision                                , allocatable, dimension(:,:) :: covariance                                 , radialDistributionCovarianceTarget
     type            (varying_string                )                              :: labelTarget                                , fileName
     double precision                                                              :: negativeBinomialScatterFractional                                                        , &
          &                                                                           radiusFractionMinimum                      , radiusFractionMaximum                       , &
          &                                                                           redshift                                   , massThreshold                               , &
          &                                                                           countHostsEffective
     integer         (c_size_t                      )                              :: countRadiiFractional 
     integer                                                                       :: countHostsTarget
     logical                                                                       :: finalized                                  , thresholdIsRatio
   contains
     !![
     <methods docformat="rst">
       <method description="Finalize analysis." method="finalizeAnalysis" />
     </methods>
     !!]
     final     ::                     subhaloRadialDistributionDestructor
     procedure :: analyze          => subhaloRadialDistributionAnalyze
     procedure :: finalize         => subhaloRadialDistributionFinalize
     procedure :: finalizeAnalysis => subhaloRadialDistributionFinalizeAnalysis
     procedure :: reduce           => subhaloRadialDistributionReduce
     procedure :: logLikelihood    => subhaloRadialDistributionLogLikelihood
  end type outputAnalysisSubhaloRadialDistribution

  interface outputAnalysisSubhaloRadialDistribution
     !!{RST
     Constructors for the :galacticus-class:`outputAnalysisSubhaloRadialDistribution` output analysis class.
     !!}
     module procedure subhaloRadialDistributionConstructorParameters
     module procedure subhaloRadialDistributionConstructorFile
     module procedure subhaloRadialDistributionConstructorInternal
  end interface outputAnalysisSubhaloRadialDistribution

contains

  function subhaloRadialDistributionConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisSubhaloRadialDistribution` output analysis class which takes a parameter set as input.
    !!}
    use :: Input_Parameters       , only : inputParameter            , inputParameters
    use :: Output_Times           , only : outputTimesClass
    use :: Virial_Density_Contrast, only : virialDensityContrastClass
    implicit none
    type            (outputAnalysisSubhaloRadialDistribution)                :: self
    type            (inputParameters                        ), intent(inout) :: parameters
    class           (cosmologyParametersClass               ), pointer       :: cosmologyParameters_
    class           (cosmologyFunctionsClass                ), pointer       :: cosmologyFunctions_
    class           (darkMatterProfileDMOClass              ), pointer       :: darkMatterProfileDMO_
    class           (outputTimesClass                       ), pointer       :: outputTimes_
    class           (virialDensityContrastClass             ), pointer       :: virialDensityContrastDefinition_ , virialDensityContrast_
    double precision                                                         :: radiusFractionMinimum            , radiusFractionMaximum            , &
         &                                                                      redshift                         , negativeBinomialScatterFractional, &
         &                                                                      massThreshold
    logical                                                                  :: thresholdIsRatio
    integer         (c_size_t                               )                :: countRadiiFractional
    type            (varying_string                         )                :: fileName

    if (parameters%isPresent('fileName')) then
       !![
       <inputParameter docformat="rst">
         <name>fileName</name>
         <source>parameters</source>
         <description>
         The name of the file from which to read the target dataset.
         </description>
       </inputParameter>
       !!]
    else
       !![
       <inputParameter docformat="rst">
         <name>radiusFractionMinimum</name>
         <source>parameters</source>
         <defaultValue>1.0d-4</defaultValue>
         <description>
         The minimum fractional radius to consider.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>radiusFractionMaximum</name>
         <source>parameters</source>
         <defaultValue>1.0d0</defaultValue>
         <description>
         The maximum fractional radius to consider.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>countRadiiFractional</name>
         <source>parameters</source>
         <defaultValue>10_c_size_t</defaultValue>
         <description>
         The number of bins in fractional radius to use.
         </description>
       </inputParameter>
      <inputParameter docformat="rst">
         <name>massThreshold</name>
         <source>parameters</source>
         <defaultValue>0.0d0</defaultValue>
         <description>
         The minimum satellite bound mass (or mass ratio---see the ``[thresholdIsRatio]`` parameter) to include in the radial distribution function.
         </description>
       </inputParameter>
      <inputParameter docformat="rst">
         <name>thresholdIsRatio</name>
         <source>parameters</source>
         <defaultValue>.true.</defaultValue>
         <description>
         If true, the ``[massThreshold]`` parameter is interpreted as a ratio with the virial mass of the host halo.
         </description>
       </inputParameter>
       !!]
    end if
    !![
    <inputParameter docformat="rst">
      <name>redshift</name>
      <source>parameters</source>
      <defaultValue>0.0d0</defaultValue>
      <description>
      The redshift at which to compute the subhalo radial distribution.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>negativeBinomialScatterFractional</name>
      <source>parameters</source>
      <defaultValue>0.18d0</defaultValue>
      <defaultSource>
      :cite:p:`boylan-kolchin_theres_2010`
      </defaultSource>
      <description>
      The fractional scatter (relative to the Poisson scatter) in the negative binomial distribution of subhalo counts in a single
      host, used in likelihood calculations and to include host-to-host scatter in the model covariance.
      </description>
    </inputParameter>
    <objectBuilder class="outputTimes"           name="outputTimes_"                     source="parameters"                                                />
    <objectBuilder class="cosmologyParameters"   name="cosmologyParameters_"             source="parameters"                                                />
    <objectBuilder class="cosmologyFunctions"    name="cosmologyFunctions_"              source="parameters"                                                />
    <objectBuilder class="virialDensityContrast" name="virialDensityContrast_          " source="parameters"                                                />
    <objectBuilder class="darkMatterProfileDMO"  name="darkMatterProfileDMO_"            source="parameters"                                                />
    <objectBuilder class="virialDensityContrast" name="virialDensityContrastDefinition_" source="parameters" parameterName="virialDensityContrastDefinition"/>
    !!]
    if (parameters%isPresent('fileName')) then
       !![
       <conditionalCall>
        <call>self=outputAnalysisSubhaloRadialDistribution(darkMatterProfileDMO_,outputTimes_,virialDensityContrastDefinition_,cosmologyParameters_,cosmologyFunctions_,virialDensityContrast_,fileName,negativeBinomialScatterFractional{conditions})</call>
         <argument name="redshift" value="redshift" parameterPresent="parameters"/>
       </conditionalCall>
       !!]
    else
       self=outputAnalysisSubhaloRadialDistribution(darkMatterProfileDMO_,outputTimes_,virialDensityContrastDefinition_,cosmologyParameters_,cosmologyFunctions_,virialDensityContrast_,cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshift)),radiusFractionMinimum,radiusFractionMaximum,countRadiiFractional,massThreshold,thresholdIsRatio,negativeBinomialScatterFractional)
    end if
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="outputTimes_"                    />
    <objectDestructor name="cosmologyParameters_"            />
    <objectDestructor name="cosmologyFunctions_"             />
    <objectDestructor name="darkMatterProfileDMO_"           />
    <objectDestructor name="virialDensityContrast_"          />
    <objectDestructor name="virialDensityContrastDefinition_"/>
    !!]
    return
  end function subhaloRadialDistributionConstructorParameters
  
  function subhaloRadialDistributionConstructorFile(darkMatterProfileDMO_,outputTimes_,virialDensityContrastDefinition_,cosmologyParameters_,cosmologyFunctions_,virialDensityContrast_,fileName,negativeBinomialScatterFractional,redshift) result (self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisSubhaloRadialDistribution` output analysis class for internal use.
    !!}
    use :: HDF5_Access            , only : hdf5Access
    use :: IO_HDF5                , only : hdf5File                  , hdf5Group
    use :: Output_Times           , only : outputTimesClass
    use :: Cosmology_Functions    , only : cosmologyFunctionsClass
    use :: Display                , only : displayGreen              , displayReset
    use :: Error                  , only : Error_Report
    use :: Virial_Density_Contrast, only : virialDensityContrastClass
    implicit none
    type            (outputAnalysisSubhaloRadialDistribution)                                :: self
    type            (varying_string                         ), intent(in   )                 :: fileName
    double precision                                         , intent(in   )                 :: negativeBinomialScatterFractional
    class           (outputTimesClass                       ), intent(inout), target         :: outputTimes_
    class           (virialDensityContrastClass             ), intent(in   ), target         :: virialDensityContrast_            , virialDensityContrastDefinition_
    class           (cosmologyParametersClass               ), intent(inout), target         :: cosmologyParameters_
    class           (cosmologyFunctionsClass                ), intent(inout), target         :: cosmologyFunctions_
    class           (darkMatterProfileDMOClass              ), intent(inout), target         :: darkMatterProfileDMO_
    double precision                                         , intent(in   ), optional       :: redshift
    double precision                                         , allocatable  , dimension(:  ) :: radiiFractionalTarget             , radialDistributionTarget         , &
         &                                                                                      radialDistributionErrorTarget
    double precision                                         , allocatable  , dimension(:,:) :: radialDistributionCovarianceTarget
    double precision                                                                         :: radiusFractionMinimum             , radiusFractionMaximum            , &
         &                                                                                      time                              , redshift_                        , &
         &                                                                                      massThreshold
    integer         (c_size_t                                 )                              :: countRadiiFractional              , i
    integer                                                                                  :: countHostsTarget
    type            (varying_string                           )                              :: labelTarget
    type            (hdf5File                                 )                              :: file
    type            (hdf5Group                                )                              :: radialDistributionGroup
    logical                                                                                  :: thresholdIsRatio
    
    ! Read properties from the file.
    !$ call hdf5Access%set()
    file=hdf5File(fileName,readOnly=.true.)
    call    file                   %readAttribute('label'                  ,         labelTarget                  )
    call    file                   %readAttribute('redshift'               ,         redshift_                    )
    if (.not.file%hasAttribute('countHosts'))                                                                                                                              &
         & call Error_Report(                                                                                                                                              &
         &                   'target file "'//fileName//'" has no "countHosts" attribute'                                                                     //char(10)// &
         &                   displayGreen()//'HELP:'//displayReset()//' the attribute gives the number of hosts over which the subhalo counts are averaged - '          // &
         &                   'update your datasets repository, or add the attribute to your file'                                                                       // &
         &                   {introspection:location}                                                                                                                      &
         &                  )
    call    file                   %readAttribute('countHosts'             ,         countHostsTarget             )
    radialDistributionGroup=file                   %openGroup   ('radialDistribution')
    thresholdIsRatio       =radialDistributionGroup%hasAttribute('massRatioMinimum'  )
    call    radialDistributionGroup%readDataset  ('radiusFractional'       ,         radiiFractionalTarget        )
    call    radialDistributionGroup%readDataset  ('radialDistribution'     ,         radialDistributionTarget     )
    call    radialDistributionGroup%readDataset  ('radialDistributionError',         radialDistributionErrorTarget)
    if (thresholdIsRatio) then
       call radialDistributionGroup%readAttribute('massRatioMinimum'       ,         massThreshold                )
    else
       call radialDistributionGroup%readAttribute('massMinimum'            ,         massThreshold                )
    end if
    !$ call hdf5Access%unset()
    ! Override the redshift if one is provided.
    if (present(redshift)) redshift_=redshift
    ! Construct the radial distribution.
    time                 =cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshift_))
    countRadiiFractional =size(radiiFractionalTarget)
    radiusFractionMinimum=radiiFractionalTarget(                   1)
    radiusFractionMaximum=radiiFractionalTarget(countRadiiFractional)
    allocate(radialDistributionCovarianceTarget(countRadiiFractional,countRadiiFractional))
    radialDistributionCovarianceTarget=0.0d0
    do i=1_c_size_t,countRadiiFractional
       radialDistributionCovarianceTarget(i,i)=radialDistributionErrorTarget(i)**2
    end do
    self=outputAnalysisSubhaloRadialDistribution(darkMatterProfileDMO_,outputTimes_,virialDensityContrastDefinition_,cosmologyParameters_,cosmologyFunctions_,virialDensityContrast_,time,radiusFractionMinimum,radiusFractionMaximum,countRadiiFractional,massThreshold,thresholdIsRatio,negativeBinomialScatterFractional,radialDistributionTarget,radialDistributionCovarianceTarget,labelTarget,countHostsTarget)
    !![
    <constructorAssign variables="fileName, redshift"/>
    !!]
    return
  end function subhaloRadialDistributionConstructorFile

  function subhaloRadialDistributionConstructorInternal(darkMatterProfileDMO_,outputTimes_,virialDensityContrastDefinition_,cosmologyParameters_,cosmologyFunctions_,virialDensityContrast_,time,radiusFractionMinimum,radiusFractionMaximum,countRadiiFractional,massThreshold,thresholdIsRatio,negativeBinomialScatterFractional,radialDistributionTarget,radialDistributionCovarianceTarget,labelTarget,countHostsTarget) result (self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisSubhaloRadialDistribution` output analysis class for internal use.
    !!}
    use :: Error                                   , only : Error_Report
    use :: Galactic_Filters                        , only : filterList                                  , galacticFilterAll                  , galacticFilterHaloIsolated, galacticFilterHaloNotIsolated     , &
          &                                                 galacticFilterHighPass
    use :: Node_Property_Extractors                , only : nodePropertyExtractorHostNode               , nodePropertyExtractorMassBound     , nodePropertyExtractorRatio, nodePropertyExtractorRadiusOrbital, &
          &                                                 nodePropertyExtractorRadiusVirial
    use :: Numerical_Comparison                    , only : Values_Agree
    use :: Numerical_Ranges                        , only : Make_Range                                  , rangeTypeLinear
    use :: Output_Analyses_Options                 , only : outputAnalysisCovarianceModelPoisson
    use :: Output_Analysis_Distribution_Operators  , only : outputAnalysisDistributionOperatorIdentity
    use :: Output_Analysis_Distribution_Normalizers, only : outputAnalysisDistributionNormalizerIdentity
    use :: Output_Analysis_Property_Operators      , only : outputAnalysisPropertyOperatorAntiLog10     , outputAnalysisPropertyOperatorLog10
    use :: Output_Analysis_Weight_Operators        , only : outputAnalysisWeightOperatorSubsampling
    use :: Output_Times                            , only : outputTimesClass
    use :: Virial_Density_Contrast                 , only : virialDensityContrastClass
    implicit none
    type            (outputAnalysisSubhaloRadialDistribution     )                                          :: self
    double precision                                              , intent(in   )                           :: negativeBinomialScatterFractional               , radiusFractionMinimum            , &
         &                                                                                                     radiusFractionMaximum                           , time                             , &
         &                                                                                                     massThreshold
    logical                                                       , intent(in   )                           :: thresholdIsRatio
    integer         (c_size_t                                    ), intent(in   )                           :: countRadiiFractional
    class           (outputTimesClass                            ), intent(inout), target                   :: outputTimes_
    class           (virialDensityContrastClass                  ), intent(in   ), target                   :: virialDensityContrast_                          , virialDensityContrastDefinition_
    class           (cosmologyParametersClass                    ), intent(in   ), target                   :: cosmologyParameters_
    class           (cosmologyFunctionsClass                     ), intent(in   ), target                   :: cosmologyFunctions_
    class           (darkMatterProfileDMOClass                   ), intent(inout), target                   :: darkMatterProfileDMO_
    double precision                                              , intent(in   ), dimension(:)  , optional :: radialDistributionTarget
    double precision                                              , intent(in   ), dimension(:,:), optional :: radialDistributionCovarianceTarget
    type            (varying_string                              ), intent(in   )                , optional :: labelTarget
    integer                                                       , intent(in   )                , optional :: countHostsTarget
    type            (nodePropertyExtractorMassBound              )               , pointer                  :: nodePropertyExtractorMassBound_
    type            (nodePropertyExtractorHostNode               )               , pointer                  :: nodePropertyExtractorHost_                     , nodePropertyExtractorMassHost_
    type            (nodePropertyExtractorMassHalo               )               , pointer                  :: nodePropertyExtractorMassHalo_
    type            (nodePropertyExtractorRadiusOrbital          )               , pointer                  :: nodePropertyExtractorRadiusOrbital_
    type            (nodePropertyExtractorRadiusVirial           )               , pointer                  :: nodePropertyExtractorRadiusVirial_
    type            (nodePropertyExtractorRatio                  )               , pointer                  :: nodePropertyExtractor_                         , nodePropertyExtractorMassRatio_
    type            (outputAnalysisPropertyOperatorLog10         )               , pointer                  :: outputAnalysisPropertyOperator_
    type            (outputAnalysisPropertyOperatorAntiLog10     )               , pointer                  :: outputAnalysisPropertyUnoperator_
    type            (outputAnalysisWeightOperatorSubsampling     )               , pointer                  :: outputAnalysisWeightOperator_
    type            (outputAnalysisDistributionNormalizerIdentity)               , pointer                  :: outputAnalysisDistributionNormalizer_
    type            (outputAnalysisDistributionOperatorIdentity  )               , pointer                  :: outputAnalysisDistributionOperator_
    type            (galacticFilterHaloIsolated                  )               , pointer                  :: galacticFilterHosts_
    type            (galacticFilterHaloNotIsolated               )               , pointer                  :: galacticFilterIsSubhalo_
    type            (galacticFilterHighPass                      ), pointer                                 :: galacticFilterMass_
    type            (galacticFilterAll                           ), pointer                                 :: galacticFilterSubhalos_
    type            (filterList                                  ), pointer                                 :: filters_
    double precision                                              , allocatable  , dimension(:  )           :: radiiFractional                                 , massesHosts
    double precision                                              , allocatable  , dimension(:,:)           :: outputWeightSubhalos                            , outputWeightHosts
    integer         (c_size_t                                    ), parameter                               :: binCountHosts                        =2_c_size_t
    double precision                                              , parameter                               :: massHostLogarithmicMaximum           =1.0d2
    integer         (c_size_t                                    )                                          :: i
    !![
    <constructorAssign variables="massThreshold, thresholdIsRatio, negativeBinomialScatterFractional, countRadiiFractional, radiusFractionMinimum, radiusFractionMaximum, radialDistributionTarget, radialDistributionCovarianceTarget, labelTarget, countHostsTarget, *cosmologyFunctions_, *darkMatterProfileDMO_, *outputTimes_, *cosmologyParameters_, *virialDensityContrast_, *virialDensityContrastDefinition_"/>
    !!]

    ! Initialize.
    if (present(radialDistributionTarget) .and. .not.present(countHostsTarget)) call Error_Report('the number of target hosts must be given with a target'//{introspection:location})
    self%finalized=.false.
    self%redshift =self%cosmologyFunctions_%redshiftFromExpansionFactor(self%cosmologyFunctions_%expansionFactor(time))
    self%fileName =''
    ! Construct mass bins.
    allocate(radiiFractional(self%countRadiiFractional))
    allocate(massesHosts    (                        2))
    radiiFractional=Make_Range(log10(self%radiusFractionMinimum),log10(radiusFractionMaximum     ),int(self%countRadiiFractional),rangeTypeLinear)
    massesHosts    =Make_Range(                           0.0d0 ,      massHostLogarithmicMaximum ,int(     binCountHosts       ),rangeTypeLinear)
    ! Create a mass ratio property extractor.
    allocate(nodePropertyExtractorRadiusOrbital_)
    allocate(nodePropertyExtractorRadiusVirial_ )
    allocate(nodePropertyExtractorHost_         )
    allocate(nodePropertyExtractor_             )
    allocate(nodePropertyExtractorMassBound_    )
    !![
    <referenceConstruct object="nodePropertyExtractorMassBound_"     constructor="nodePropertyExtractorMassBound    (                                                                                                                                           )"/>
    !!]
    if (self%thresholdIsRatio) then
       allocate(nodePropertyExtractorMassHalo_ )
       allocate(nodePropertyExtractorMassHost_ )
       allocate(nodePropertyExtractorMassRatio_)
       !![
       <referenceConstruct object="nodePropertyExtractorMassHalo_"      constructor="nodePropertyExtractorMassHalo     (.false.,cosmologyFunctions_,cosmologyParameters_,darkMatterProfileDMO_,virialDensityContrast_,virialDensityContrastDefinition_             )"/>
       <referenceConstruct object="nodePropertyExtractorMassHost_"      constructor="nodePropertyExtractorHostNode     (nodePropertyExtractorMassHalo_                                                                                                             )"/>
       <referenceConstruct object="nodePropertyExtractorMassRatio_"     constructor="nodePropertyExtractorRatio        ('massRatio'     ,'Ratio of subhalo to host mass'                        ,nodePropertyExtractorMassBound_    ,nodePropertyExtractorMassHost_)"/>
       !!]
    else
       nullify(nodePropertyExtractorMassHalo_ )
       nullify(nodePropertyExtractorMassHost_ )
       nullify(nodePropertyExtractorMassRatio_)
    end if
    !![
    <referenceConstruct object="nodePropertyExtractorRadiusOrbital_" constructor="nodePropertyExtractorRadiusOrbital(                                                                                                                                           )"/>
    <referenceConstruct object="nodePropertyExtractorRadiusVirial_"  constructor="nodePropertyExtractorRadiusVirial (.false.,cosmologyFunctions_,cosmologyParameters_,darkMatterProfileDMO_,virialDensityContrast_,virialDensityContrastDefinition_             )"/>
    <referenceConstruct object="nodePropertyExtractorHost_"          constructor="nodePropertyExtractorHostNode     (nodePropertyExtractorRadiusVirial_                                                                                                         )"/>
    <referenceConstruct object="nodePropertyExtractor_"              constructor="nodePropertyExtractorRatio        ('radiusFraction','Ratio of subhalo orbital radius to host virial radius',nodePropertyExtractorRadiusOrbital_,nodePropertyExtractorHost_    )"/>
    !!]
    ! Create property operators and unoperators to perform conversion to/from logarithmic mass ratio.
    allocate(outputAnalysisPropertyOperator_  )
    !![
    <referenceConstruct object="outputAnalysisPropertyOperator_"   constructor="outputAnalysisPropertyOperatorLog10    ()"/>
    !!]
    allocate(outputAnalysisPropertyUnoperator_)
    !![
    <referenceConstruct object="outputAnalysisPropertyUnoperator_" constructor="outputAnalysisPropertyOperatorAntiLog10()"/>
    !!]
    ! Create an identity weight operator.
    allocate(outputAnalysisWeightOperator_)
    !![
    <referenceConstruct object="outputAnalysisWeightOperator_" constructor="outputAnalysisWeightOperatorSubsampling    ()"/>
    !!]
    ! Build filters which select subhalos/hosts.
    allocate(galacticFilterHosts_    )
    !![
    <referenceConstruct object="galacticFilterHosts_"     constructor="galacticFilterHaloIsolated   (                                             )"/>
    !!]
    allocate(galacticFilterIsSubhalo_)
    !![
    <referenceConstruct object="galacticFilterIsSubhalo_" constructor="galacticFilterHaloNotIsolated(                                             )"/>
    !!]
    allocate(galacticFilterMass_     )
    if (self%thresholdIsRatio) then
       !![
       <referenceConstruct object="galacticFilterMass_"      constructor="galacticFilterHighPass       (massThreshold,nodePropertyExtractorMassRatio_)"/>
       !!]
    else
       !![
       <referenceConstruct object="galacticFilterMass_"      constructor="galacticFilterHighPass       (massThreshold,nodePropertyExtractorMassBound_)"/>
       !!]
    end if
    allocate(galacticFilterSubhalos_     )
    allocate(filters_                    )
    allocate(filters_               %next)
    filters_     %filter_ => galacticFilterIsSubhalo_
    filters_%next%filter_ => galacticFilterMass_
    !![
    <referenceConstruct object="galacticFilterSubhalos_"  constructor="galacticFilterAll            (filters_                                     )"/>
    !!]
    ! Build an identity distribution operator.
    allocate(outputAnalysisDistributionOperator_)
    !![
    <referenceConstruct object="outputAnalysisDistributionOperator_" constructor="outputAnalysisDistributionOperatorIdentity()"/>
    !!]
    ! Build an identity distribution normalizers for hosts and subhalos.
    allocate(outputAnalysisDistributionNormalizer_)
    !![
    <referenceConstruct object="outputAnalysisDistributionNormalizer_" constructor="outputAnalysisDistributionNormalizerIdentity()"/>
    !!]
    ! Compute weights that apply to each output redshift.
    allocate(outputWeightSubhalos(self%countRadiiFractional,outputTimes_%count()))
    allocate(outputWeightHosts  (binCountHosts,outputTimes_%count()))
    do i=1_c_size_t,outputTimes_%count()
       if (Values_Agree(outputTimes_%time(i),time,absTol=1.0d-6)) then
          outputWeightSubhalos(:,i)=1.0d0
          outputWeightHosts   (:,i)=1.0d0
       else
          outputWeightSubhalos(:,i)=0.0d0
          outputWeightHosts   (:,i)=0.0d0
       end if
    end do
    ! Construct the volume function 1D objects.
    allocate(self%volumeFunctionsSubHalos )
    allocate(self%volumeFunctionsHostHalos)
    !![
    <referenceConstruct isResult="yes" owner="self" object="volumeFunctionsSubHalos">
     <constructor>
      outputAnalysisVolumeFunction1D(                                                                   &amp;
       &amp;                         var_str('subhaloRadialDistribution')                             , &amp;
       &amp;                         var_str('Subhalo radial distribution')                           , &amp;
       &amp;                         var_str('radiusFractional')                                      , &amp;
       &amp;                         var_str('Ratio of subhalo radial position to host virial radius'), &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         .false.                                                          , &amp;
       &amp;                         1.0d0                                                            , &amp;
       &amp;                         var_str('radialDistribution')                                    , &amp;
       &amp;                         var_str('Differential subhalo radial distribution')              , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         .false.                                                          , &amp;
       &amp;                         1.0d0                                                            , &amp;
       &amp;                         radiiFractional                                                  , &amp;
       &amp;                         0_c_size_t                                                       , &amp;
       &amp;                         outputWeightSubhalos                                             , &amp;
       &amp;                         nodePropertyExtractor_                                           , &amp;
       &amp;                         outputAnalysisPropertyOperator_                                  , &amp;
       &amp;                         outputAnalysisPropertyUnoperator_                                , &amp;
       &amp;                         outputAnalysisWeightOperator_                                    , &amp;
       &amp;                         outputAnalysisDistributionOperator_                              , &amp;
       &amp;                         outputAnalysisDistributionNormalizer_                            , &amp;
       &amp;                         galacticFilterSubhalos_                                          , &amp;
       &amp;                         outputTimes_                                                     , &amp;
       &amp;                         outputAnalysisCovarianceModelPoisson                               &amp;
       &amp;                        )
     </constructor>
    </referenceConstruct>
    <referenceConstruct isResult="yes" owner="self" object="volumeFunctionsHostHalos">
     <constructor>
      outputAnalysisVolumeFunction1D(                                                                   &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         .false.                                                          , &amp;
       &amp;                         1.0d0                                                            , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         var_str(' ')                                                     , &amp;
       &amp;                         .false.                                                          , &amp;
       &amp;                         1.0d0                                                            , &amp;
       &amp;                         massesHosts                                                      , &amp;
       &amp;                         0_c_size_t                                                       , &amp;
       &amp;                         outputWeightHosts                                                , &amp;
       &amp;                         nodePropertyExtractorMassBound_                                  , &amp;
       &amp;                         outputAnalysisPropertyOperator_                                  , &amp;
       &amp;                         outputAnalysisPropertyUnoperator_                                , &amp;
       &amp;                         outputAnalysisWeightOperator_                                    , &amp;
       &amp;                         outputAnalysisDistributionOperator_                              , &amp;
       &amp;                         outputAnalysisDistributionNormalizer_                            , &amp;
       &amp;                         galacticFilterHosts_                                             , &amp;
       &amp;                         outputTimes_                                                     , &amp;
       &amp;                         outputAnalysisCovarianceModelPoisson                               &amp;
       &amp;                        )
     </constructor>
    </referenceConstruct>
    <objectDestructor name="nodePropertyExtractorMassBound_"      />
    <objectDestructor name="nodePropertyExtractorRadiusOrbital_"  />
    <objectDestructor name="nodePropertyExtractorRadiusVirial_"   />
    <objectDestructor name="nodePropertyExtractorHost_"           />
    <objectDestructor name="nodePropertyExtractor_"               />
    <objectDestructor name="outputAnalysisPropertyOperator_"      />
    <objectDestructor name="outputAnalysisPropertyUnoperator_"    />
    <objectDestructor name="outputAnalysisWeightOperator_"        />
    <objectDestructor name="outputAnalysisDistributionOperator_"  />
    <objectDestructor name="galacticFilterHosts_"                 />
    <objectDestructor name="galacticFilterSubhalos_"              />
    <objectDestructor name="galacticFilterIsSubhalo_"             />
    <objectDestructor name="galacticFilterMass_"                  />
    <objectDestructor name="outputAnalysisDistributionNormalizer_"/>
    !!]
    if (self%thresholdIsRatio) then
       !![
       <objectDestructor name="nodePropertyExtractorMassHalo_" />
       <objectDestructor name="nodePropertyExtractorMassHost_" />
       <objectDestructor name="nodePropertyExtractorMassRatio_"/>
       !!]
    end if
    nullify(filters_)
    return
  end function subhaloRadialDistributionConstructorInternal

  subroutine subhaloRadialDistributionDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`outputAnalysisSubhaloRadialDistribution` output analysis class.
    !!}
    implicit none
    type(outputAnalysisSubhaloRadialDistribution), intent(inout) :: self

    !![
    <objectDestructor name="self%volumeFunctionsSubHalos"         />
    <objectDestructor name="self%volumeFunctionsHostHalos"        />
    <objectDestructor name="self%cosmologyFunctions_"             />
    <objectDestructor name="self%outputTimes_"                    />
    <objectDestructor name="self%cosmologyParameters_"            />
    <objectDestructor name="self%darkMatterProfileDMO_"           />
    <objectDestructor name="self%virialDensityContrast_"          />
    <objectDestructor name="self%virialDensityContrastDefinition_"/>
    !!]
    return
  end subroutine subhaloRadialDistributionDestructor

  subroutine subhaloRadialDistributionAnalyze(self,node,iOutput)
    !!{RST
    Implement a ``subhaloRadialDistribution`` output analysis.
    !!}
    implicit none
    class  (outputAnalysisSubhaloRadialDistribution), intent(inout) :: self
    type   (treeNode                         ), intent(inout) :: node
    integer(c_size_t                         ), intent(in   ) :: iOutput

    ! Analyze for both volume functions.
    call self%volumeFunctionsSubHalos %analyze(node,iOutput)
    call self%volumeFunctionsHostHalos%analyze(node,iOutput)
    return
  end subroutine subhaloRadialDistributionAnalyze

  subroutine subhaloRadialDistributionReduce(self,reduced)
    !!{RST
    Implement a ``subhaloRadialDistribution`` output analysis reduction.
    !!}
    use :: Error             , only : Error_Report
    use :: ISO_Varying_String, only : char
    implicit none
    class(outputAnalysisSubhaloRadialDistribution), intent(inout) :: self
    class(outputAnalysisClass              ), intent(inout) :: reduced

    select type (reduced)
    class is (outputAnalysisSubhaloRadialDistribution)
       call self%volumeFunctionsSubHalos %reduce(reduced%volumeFunctionsSubHalos )
       call self%volumeFunctionsHostHalos%reduce(reduced%volumeFunctionsHostHalos)
    class default
       call Error_Report('object is not of [outputAnalysisSubhaloRadialDistribution] class, but of ['//char(reduced%objectType())//'] class'//{introspection:location})
    end select
    return
  end subroutine subhaloRadialDistributionReduce

  subroutine subhaloRadialDistributionFinalizeAnalysis(self)
    !!{RST
    Finalize analysis of a ``subhaloRadialDistribution`` output analysis.
    !!}
    implicit none
    class           (outputAnalysisSubhaloRadialDistribution), intent(inout)                 :: self
    double precision                                         , allocatable  , dimension(:  ) :: radialDistributionHosts
    double precision                                         , allocatable  , dimension(:,:) :: covarianceHosts
    double precision                                                                         :: weight                 , weightSquared
    integer                                                                                  :: i

    ! If already finalized, no need to do anything.
    if (self%finalized) return
    self%finalized=.true.
    ! Retrieve results from our 1-D volume functions.
    call self%volumeFunctionsSubHalos %results(binCenter=self%radiiFractional,functionValue=self%radialDistribution     ,functionCovariance=self%covariance     )
    call self%volumeFunctionsHostHalos%results(                               functionValue=     radialDistributionHosts,functionCovariance=     covarianceHosts)
    ! Find the effective number of hosts, (Σw)²/Σw², for hosts of weight w. Under the Poisson covariance model the variance of the
    ! host count in each bin is the sum of the squared weights of the hosts in that bin.
    weight       =sum(          radialDistributionHosts)
    weightSquared=0.0d0
    do i=1,size(radialDistributionHosts)
       weightSquared=+weightSquared        &
            &        +covarianceHosts(i,i)
    end do
    if (weightSquared > 0.0d0) then
       self%countHostsEffective=+weight**2     &
            &                   /weightSquared
    else
       self%countHostsEffective=+0.0d0
    end if
    ! Normalize the radial distribution.
    if (weight > 0.0d0) then
       self%radialDistribution=+self%radialDistribution/weight
       self%covariance        =+self%covariance        /weight/weight
       ! The covariance accumulated above is Poisson: μ/m for a mean count per host of μ over m effective hosts. Add the
       ! host-to-host scatter, so that the variance of the count in a single host is that of the negative binomial distribution
       ! assumed in the likelihood, μ(1+s²μ), and the variance of the mean over hosts is μ(1+s²μ)/m.
       if (self%countHostsEffective > 0.0d0) then
          do i=1,size(self%radialDistribution)
             self%covariance(i,i)=+self%covariance                       (i,i)    &
                  &               +self%negativeBinomialScatterFractional     **2 &
                  &               *self%radialDistribution               (i  )**2 &
                  &               /self%countHostsEffective
          end do
       end if
    else
       self%radialDistribution=0.0d0
       self%covariance        =0.0d0
    end if
    return
  end subroutine subhaloRadialDistributionFinalizeAnalysis

  subroutine subhaloRadialDistributionFinalize(self,groupName)
    !!{RST
    Implement a ``subhaloRadialDistribution`` output analysis finalization.
    !!}
    use :: Output_HDF5                     , only : outputFile
    use :: HDF5_Access                     , only : hdf5Access
    use :: IO_HDF5                         , only : hdf5File  , hdf5Group, hdf5Dataset
    use :: Numerical_Constants_Astronomical, only : massSolar
    use :: Units_MetaData                  , only : unitType
    implicit none
    class(outputAnalysisSubhaloRadialDistribution), intent(inout)           :: self
    type (varying_string                         ), intent(in   ), optional :: groupName
    type (hdf5Group                              )               , target   :: analysesGroup, subGroup
    type (hdf5Group                              )               , pointer  :: inGroup
    type (hdf5Group                              )                          :: analysisGroup
    type (hdf5Dataset                            )                          :: dataset

    ! Finalize analysis.
    call self%finalizeAnalysis()
    !$ call hdf5Access%set()
    analysesGroup =  outputFile   %openGroup('analyses'                         )
    inGroup       => analysesGroup
    if (present(groupName)) then
       subGroup   =  analysesGroup%openGroup(char(groupName)                    )
       inGroup    => subGroup
    end if
    analysisGroup=inGroup%openGroup('subhaloRadialDistribution','Analysis of subhalo radial distributions')
    call analysisGroup   %writeAttribute('Subhalo radial distribution'            ,'description'                                                                                               )
    call analysisGroup   %writeAttribute('function1D'                             ,'type'                                                                                                      )
    call analysisGroup   %writeAttribute('$R_\mathrm{sub}/R_\mathrm{vir,host}$'   ,'xAxisLabel'                                                                                                )
    call analysisGroup   %writeAttribute('$N(R_\mathrm{sub}/R_\mathrm{vir,host})$','yAxisLabel'                                                                                                )
    call analysisGroup   %writeAttribute(.true.                                   ,'xAxisIsLog'                                                                                                )
    call analysisGroup   %writeAttribute(.true.                                   ,'yAxisIsLog'                                                                                                )
    call analysisGroup   %writeAttribute('radiusFractional'                       ,'xDataset'                                                                                                  )
    call analysisGroup   %writeAttribute('radialDistribution'                     ,'yDataset'                                                                                                  )
    call analysisGroup   %writeAttribute('radialDistributionCovariance'           ,'yCovariance'                                                                                               )
    call analysisGroup   %writeDataset  (self%radiiFractional                     ,'radiusFractional'                   ,'Fractional radius at the bin center'         ,datasetReturned=dataset)
    call dataset         %writeAttribute(unitType(1.0d0),'units'                                                                                                                               )
    call analysisGroup   %writeDataset  (self%radialDistribution                  ,'radialDistribution'                ,'Subhalo number per bin [model]'                                       )
    call analysisGroup   %writeDataset  (self%covariance                          ,'radialDistributionCovariance'      ,'Subhalo number per bin [model; covariance]'                           )
    call analysisGroup   %writeAttribute(self%countHostsEffective                 ,'countHostsEffective'                                                                                       )
    if (allocated(self%radialDistributionTarget)) then
       call analysisGroup%writeAttribute(self%logLikelihood                     (),'logLikelihood'                                                                                             )
       call analysisGroup%writeAttribute('radialDistributionTarget'               ,'yDatasetTarget'                                                                                            )
       call analysisGroup%writeAttribute('radialDistributionCovarianceTarget'     ,'yCovarianceTarget'                                                                                         )
       call analysisGroup%writeAttribute(char(self%labelTarget)                   ,'targetLabel'                                                                                               )
       call analysisGroup%writeAttribute(self%countHostsTarget                    ,'targetCountHosts'                                                                                          )
       call analysisGroup%writeDataset  (self%radialDistributionTarget            ,'radialDistributionTarget'          ,'Subhalo number per bin [observed]'                                    )
       call analysisGroup%writeDataset  (self%radialDistributionCovarianceTarget  ,'radialDistributionCovarianceTarget','Subhalo number per bin [observed; covariance]'                        )
    end if
    !$ call hdf5Access%unset()
    return
  end subroutine subhaloRadialDistributionFinalize

  double precision function subhaloRadialDistributionLogLikelihood(self)
    !!{RST
    Return the log-likelihood of a ``subhaloRadialDistribution`` output analysis. The target is the mean number of subhalos per
    bin per host over a number of hosts, and the likelihood of the total number over those hosts is computed assuming that the
    number in any given radial bin in a single host follows a negative binomial distribution, as was found for dark matter
    subhalos :cite:p:`boylan-kolchin_theres_2010` (see ``Subhalo_Counts_Log_Likelihood()``). This has been confirmed by
    examining the results of many tree realizations, although it in principle could be model-dependent.
    !!}
    use :: Error                         , only : Error_Report
    use :: Output_Analyses_Subhalo_Counts, only : Subhalo_Counts_Log_Likelihood
    implicit none
    class(outputAnalysisSubhaloRadialDistribution), intent(inout) :: self

    if (.not.allocated(self%radialDistributionTarget)) call Error_Report('no target data present - set [fileName] to compute a likelihood'//{introspection:location})
    call self%finalizeAnalysis()
    subhaloRadialDistributionLogLikelihood=Subhalo_Counts_Log_Likelihood(self%radialDistribution,self%radialDistributionTarget,self%countHostsTarget,self%countHostsEffective,self%negativeBinomialScatterFractional,ignoreEmptyModelBins=.false.)
    return
  end function subhaloRadialDistributionLogLikelihood
