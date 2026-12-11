!! Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
!!           2019, 2020, 2021, 2022, 2023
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
Contains a module which implements an output analysis class for the distribution of dark matter halo formation redshifts.
!!}

  !![
  <outputAnalysis name="outputAnalysisFormationTimeDistribution" docformat="rst">
   <description>
   An output analysis class which computes the distribution of formation redshifts of dark matter halos. Halos are selected at
   the output at redshift ``[redshiftParent]``: they must be isolated, have halo mass (under the
   ``[virialDensityContrastDefinition]`` definition) in the range [``[massParentMinimum]``, ``[massParentMaximum]``), and, if
   ``[alwaysIsolatedOnly]`` is true, must always have been isolated (which requires the :galacticus-class:`nodeOperatorHierarchy`
   node operator to be included in the model). The formation time of each halo is that recorded by a
   node operator (typically :galacticus-class:`nodeOperatorNodeFormationTimeMassFraction`, which must therefore be included
   in the model), and is converted to a formation redshift. The distribution is normalized per unit redshift and per selected
   halo - halos whose formation redshift lies outside of the tabulated range are counted in the normalization - so that it
   matches the distribution computed from N-body simulations by :galacticus-class:`nbodyOperatorTimeFormation`.

   The target distribution can be read from a file written by :galacticus-class:`nbodyOperatorTimeFormation` (``[fileName]``,
   with the parent mass bin selected by ``[indexParent]``), in which case the formation redshift bins, parent mass range, and
   redshift of the parent halos are all read from that file. Otherwise, these are given by parameters, and a target
   distribution may optionally be provided.
   </description>
  </outputAnalysis>
  !!]
  type, extends(outputAnalysisVolumeFunction1D) :: outputAnalysisFormationTimeDistribution
     !!{RST
     An output analysis class for the distribution of dark matter halo formation redshifts.
     !!}
     private
     class           (cosmologyFunctionsClass   ), pointer                   :: cosmologyFunctions_              => null()
     class           (cosmologyParametersClass  ), pointer                   :: cosmologyParameters_             => null()
     class           (virialDensityContrastClass), pointer                   :: virialDensityContrastDefinition_ => null(), virialDensityContrast_  => null()
     double precision                            , allocatable, dimension(:) :: rootVarianceTargetFractional
     double precision                                                        :: massParentMinimum                         , massParentMaximum               , &
          &                                                                     timeParent                                , redshiftParent                  , &
          &                                                                     weightParents                             , redshiftFormationMinimum        , &
          &                                                                     redshiftFormationMaximum
     integer                                                                 :: indexParent
     integer         (c_size_t                  )                            :: countRedshiftFormation                    , indexOutput
     logical                                                                 :: alwaysIsolatedOnly                        , covarianceDiagonalize           , &
          &                                                                     covarianceTargetOnly                      , weightsFinalized
     type            (varying_string            )                            :: fileName
   contains
     final     ::                     formationTimeDistributionDestructor
     procedure :: analyze          => formationTimeDistributionAnalyze
     procedure :: reduce           => formationTimeDistributionReduce
     procedure :: finalizeAnalysis => formationTimeDistributionFinalizeAnalysis
     procedure :: logLikelihood    => formationTimeDistributionLogLikelihood
  end type outputAnalysisFormationTimeDistribution

  interface outputAnalysisFormationTimeDistribution
     !!{RST
     Constructors for the "formationTimeDistribution" output analysis class.
     !!}
     module procedure formationTimeDistributionConstructorParameters
     module procedure formationTimeDistributionConstructorFile
     module procedure formationTimeDistributionConstructorInternal
  end interface outputAnalysisFormationTimeDistribution

contains

  function formationTimeDistributionConstructorParameters(parameters) result (self)
    !!{RST
    Constructor for the "formationTimeDistribution" output analysis class which takes a parameter set as input.
    !!}
    use :: Cosmology_Functions    , only : cosmologyFunctionsClass
    use :: Error                  , only : Error_Report
    use :: Input_Parameters       , only : inputParameter            , inputParameters
    use :: ISO_Varying_String     , only : char
    use :: Virial_Density_Contrast, only : virialDensityContrastClass
    implicit none
    type            (outputAnalysisFormationTimeDistribution)                              :: self
    type            (inputParameters                        ), intent(inout)               :: parameters
    class           (cosmologyFunctionsClass                ), pointer                     :: cosmologyFunctions_
    class           (cosmologyParametersClass               ), pointer                     :: cosmologyParameters_
    class           (outputTimesClass                       ), pointer                     :: outputTimes_
    class           (virialDensityContrastClass             ), pointer                     :: virialDensityContrastDefinition_, virialDensityContrast_
    double precision                                         , dimension(:  ), allocatable :: functionValueTarget             , functionCovarianceTarget1D, &
         &                                                                                    rootVarianceTargetFractional
    double precision                                         , dimension(:,:), allocatable :: functionCovarianceTarget
    double precision                                                                       :: massParentMinimum               , massParentMaximum         , &
         &                                                                                    redshiftParent                  , redshiftFormationMinimum  , &
         &                                                                                    redshiftFormationMaximum
    integer         (c_size_t                               )                              :: countRedshiftFormation
    integer                                                                                :: indexParent
    type            (varying_string                         )                              :: label                           , comment                   , &
         &                                                                                    targetLabel                     , fileName
    logical                                                                                :: alwaysIsolatedOnly              , covarianceDiagonalize     , &
         &                                                                                    covarianceTargetOnly

    allocate(rootVarianceTargetFractional(max(1,parameters%count('rootVarianceTargetFractional',zeroIfNotPresent=.true.))))
    !![
    <objectBuilder class="cosmologyParameters"   name="cosmologyParameters_"             source="parameters"                                                />
    <objectBuilder class="cosmologyFunctions"    name="cosmologyFunctions_"              source="parameters"                                                />
    <objectBuilder class="virialDensityContrast" name="virialDensityContrast_"           source="parameters"                                                />
    <objectBuilder class="outputTimes"           name="outputTimes_"                     source="parameters"                                                />
    <objectBuilder class="virialDensityContrast" name="virialDensityContrastDefinition_" source="parameters" parameterName="virialDensityContrastDefinition"/>
    <inputParameter docformat="rst">
      <name>covarianceDiagonalize</name>
      <source>parameters</source>
      <description>
      If true, all off-diagonal elements of the covariance matrix are set to zero.
      </description>
      <defaultValue>.false.</defaultValue>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>covarianceTargetOnly</name>
      <source>parameters</source>
      <description>
      If true, only the covariance of the target dataset is accounted for (otherwise the model covariance is added).
      </description>
      <defaultValue>.false.</defaultValue>
    </inputParameter>
    !!]
    if (parameters%isPresent('rootVarianceTargetFractional')) then
       if (parameters%count('rootVarianceTargetFractional') == 1) then
          ! For a single value, read as a scalar to allow processing of math in the parameter value.
          !![
          <inputParameter docformat="rst">
            <name>rootVarianceTargetFractional</name>
            <variable>rootVarianceTargetFractional(1)</variable>
            <source>parameters</source>
            <description>
            The covariance matrix is increased by :math:`f_i f_j y_i y_j`, where :math:`f_i` is this fraction and :math:`y_i` is
            the target value in bin :math:`i`. This may be a list of values corresponding to each element of the target dataset.
            If the list is shorter than the target dataset the final value in the list is applied to all remaining elements in
            the target dataset.
            </description>
          </inputParameter>
          !!]
       else
          !![
          <inputParameter docformat="rst">
            <name>rootVarianceTargetFractional</name>
            <source>parameters</source>
            <description>
            The covariance matrix is increased by :math:`f_i f_j y_i y_j`, where :math:`f_i` is this fraction and :math:`y_i` is
            the target value in bin :math:`i`. This may be a list of values corresponding to each element of the target dataset.
            If the list is shorter than the target dataset the final value in the list is applied to all remaining elements in
            the target dataset.
            </description>
          </inputParameter>
          !!]
       end if
    else
       rootVarianceTargetFractional=0.0d0
    end if
    !![
    <inputParameter docformat="rst">
      <name>alwaysIsolatedOnly</name>
      <source>parameters</source>
      <description>
      If true, include only halos which have always been isolated.
      </description>
      <defaultValue>.false.</defaultValue>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>label</name>
      <source>parameters</source>
      <description>
      A label for this analysis.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>comment</name>
      <source>parameters</source>
      <description>
      A comment describing this analysis.
      </description>
    </inputParameter>
    !!]
    if (parameters%isPresent('fileName')) then
       !![
       <inputParameter docformat="rst">
         <name>fileName</name>
         <source>parameters</source>
         <description>
         The name of a file, written by :galacticus-class:`nbodyOperatorTimeFormation`, from which to read the target
         distribution of formation redshifts.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>indexParent</name>
         <source>parameters</source>
         <description>
         The (zero-based) index of the parent mass bin in the file to use.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>targetLabel</name>
         <source>parameters</source>
         <description>
         Label for the target dataset.
         </description>
       </inputParameter>
       !!]
       self=outputAnalysisFormationTimeDistribution(char(fileName),label,comment,targetLabel,indexParent,alwaysIsolatedOnly,covarianceDiagonalize,covarianceTargetOnly,rootVarianceTargetFractional,cosmologyFunctions_,cosmologyParameters_,virialDensityContrast_,virialDensityContrastDefinition_,outputTimes_)
    else
       !![
       <inputParameter docformat="rst">
         <name>redshiftParent</name>
         <source>parameters</source>
         <description>
         The redshift at which halos are selected, and their formation redshifts measured. This must correspond to an output.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>massParentMinimum</name>
         <source>parameters</source>
         <description>
         The minimum halo mass (in :math:`\mathrm{M}_\odot`) of the selected halos.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>massParentMaximum</name>
         <source>parameters</source>
         <description>
         The maximum halo mass (in :math:`\mathrm{M}_\odot`) of the selected halos.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>redshiftFormationMinimum</name>
         <source>parameters</source>
         <description>
         The center of the lowest formation redshift bin.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>redshiftFormationMaximum</name>
         <source>parameters</source>
         <description>
         The center of the highest formation redshift bin.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>countRedshiftFormation</name>
         <source>parameters</source>
         <description>
         The number of formation redshift bins, which are spaced linearly in redshift.
         </description>
       </inputParameter>
       !!]
       if (parameters%isPresent('targetLabel')) then
          !![
          <inputParameter docformat="rst">
            <name>targetLabel</name>
            <source>parameters</source>
            <description>
            Label for the target dataset.
            </description>
          </inputParameter>
          !!]
       end if
       if (parameters%isPresent('functionValueTarget')) then
          if (parameters%isPresent('functionCovarianceTarget')) then
             allocate(functionValueTarget       (parameters%count('functionValueTarget'     )))
             allocate(functionCovarianceTarget1D(parameters%count('functionCovarianceTarget')))
             !![
             <inputParameter docformat="rst">
               <name>functionValueTarget</name>
               <source>parameters</source>
               <description>
               The target distribution for likelihood calculations.
               </description>
             </inputParameter>
             <inputParameter docformat="rst">
               <name>functionCovarianceTarget</name>
               <source>parameters</source>
               <variable>functionCovarianceTarget1D</variable>
               <description>
               The target distribution covariance for likelihood calculations.
               </description>
             </inputParameter>
             !!]
             if (size(functionCovarianceTarget1D) == size(functionValueTarget)**2) then
                allocate(functionCovarianceTarget(size(functionValueTarget),size(functionValueTarget)))
                functionCovarianceTarget=reshape(functionCovarianceTarget1D,shape(functionCovarianceTarget))
             else
                call Error_Report('[functionCovarianceTarget] has wrong size'//{introspection:location})
             end if
          else
             call Error_Report('[functionCovarianceTarget] must be specified if [functionValueTarget] is present'//{introspection:location})
          end if
       else
          if (parameters%isPresent('functionCovarianceTarget')) call Error_Report('[functionValueTarget] must be specified if [functionCovarianceTarget] is present'//{introspection:location})
       end if
       !![
       <conditionalCall>
        <call>
          self=outputAnalysisFormationTimeDistribution(                                                                                             &amp;
          &amp;                                    label                                                                                          , &amp;
          &amp;                                    comment                                                                                        , &amp;
          &amp;                                    redshiftFormationMinimum                                                                       , &amp;
          &amp;                                    redshiftFormationMaximum                                                                       , &amp;
          &amp;                                    countRedshiftFormation                                                                         , &amp;
          &amp;                                    massParentMinimum                                                                              , &amp;
          &amp;                                    massParentMaximum                                                                              , &amp;
          &amp;                                    cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshiftParent)), &amp;
          &amp;                                    alwaysIsolatedOnly                                                                             , &amp;
          &amp;                                    covarianceDiagonalize                                                                          , &amp;
          &amp;                                    covarianceTargetOnly                                                                           , &amp;
          &amp;                                    rootVarianceTargetFractional                                                                   , &amp;
          &amp;                                    cosmologyParameters_                                                                           , &amp;
          &amp;                                    cosmologyFunctions_                                                                            , &amp;
          &amp;                                    virialDensityContrast_                                                                         , &amp;
          &amp;                                    virialDensityContrastDefinition_                                                               , &amp;
          &amp;                                    outputTimes_                                                                                     &amp;
          &amp;                                    {conditions}                                                                                     &amp;
          &amp;                                   )
        </call>
        <argument name="targetLabel"              value="targetLabel"              parameterPresent="parameters"/>
        <argument name="functionValueTarget"      value="functionValueTarget"      parameterPresent="parameters"/>
        <argument name="functionCovarianceTarget" value="functionCovarianceTarget" parameterPresent="parameters"/>
       </conditionalCall>
       !!]
    end if
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"             />
    <objectDestructor name="cosmologyParameters_"            />
    <objectDestructor name="virialDensityContrast_"          />
    <objectDestructor name="outputTimes_"                    />
    <objectDestructor name="virialDensityContrastDefinition_"/>
    !!]
    return
  end function formationTimeDistributionConstructorParameters

  function formationTimeDistributionConstructorFile(fileName,label,comment,targetLabel,indexParent,alwaysIsolatedOnly,covarianceDiagonalize,covarianceTargetOnly,rootVarianceTargetFractional,cosmologyFunctions_,cosmologyParameters_,virialDensityContrast_,virialDensityContrastDefinition_,outputTimes_) result(self)
    !!{RST
    Constructor for the "formationTimeDistribution" output analysis class which reads the target distribution, formation
    redshift bins, parent mass range, and redshift of the parent halos from a file written by
    :galacticus-class:`nbodyOperatorTimeFormation`.
    !!}
    use :: Cosmology_Functions    , only : cosmologyFunctionsClass
    use :: Error                  , only : Error_Report
    use :: File_Utilities         , only : File_Name_Expand
    use :: HDF5_Access            , only : hdf5Access
    use :: IO_HDF5                , only : hdf5File                  , hdf5Group
    use :: Virial_Density_Contrast, only : virialDensityContrastClass
    implicit none
    type            (outputAnalysisFormationTimeDistribution)                                             :: self
    character       (len=*                                  ), intent(in   )                              :: fileName
    type            (varying_string                         ), intent(in   )                              :: label                           , targetLabel             , &
         &                                                                                                   comment
    integer                                                  , intent(in   )                              :: indexParent
    double precision                                         , intent(in   ), allocatable, dimension(:  ) :: rootVarianceTargetFractional
    logical                                                  , intent(in   )                              :: covarianceDiagonalize           , covarianceTargetOnly    , &
         &                                                                                                   alwaysIsolatedOnly
    class           (cosmologyFunctionsClass                ), intent(inout), target                      :: cosmologyFunctions_
    class           (cosmologyParametersClass               ), intent(inout), target                      :: cosmologyParameters_
    class           (outputTimesClass                       ), intent(inout), target                      :: outputTimes_
    class           (virialDensityContrastClass             ), intent(in   ), target                      :: virialDensityContrastDefinition_, virialDensityContrast_
    double precision                                                        , allocatable, dimension(:  ) :: functionValueTarget             , redshiftsFormation      , &
         &                                                                                                   massesParent
    double precision                                                        , allocatable, dimension(:,:) :: functionCovarianceTarget        , functionValuesTarget
    integer         (c_size_t                               )               , allocatable, dimension(:,:) :: functionCountsTarget
    double precision                                                                                      :: massParentMinimum               , massParentMaximum       , &
         &                                                                                                   redshiftParent                  , timeParent              , &
         &                                                                                                   massParentRatioBin
    type            (hdf5File                               )                                             :: dataFile
    type            (hdf5Group                              )                                             :: formationTimeGroup
    integer         (c_size_t                               )                                             :: i

    ! Read the distribution as written by the "timeFormation" N-body operator.
    !$ call hdf5Access%set  ()
    dataFile          =hdf5File(char(File_Name_Expand(fileName)),readOnly=.true.)
    formationTimeGroup=dataFile          %openGroup    ('simulation0001/timeFormation'                    )
    call               formationTimeGroup%readDataset  ('massParent'                  ,massesParent        )
    call               formationTimeGroup%readDataset  ('redshiftFormation'           ,redshiftsFormation  )
    call               formationTimeGroup%readDataset  ('distribution'                ,functionValuesTarget)
    call               formationTimeGroup%readDataset  ('count'                       ,functionCountsTarget)
    call               formationTimeGroup%readAttribute('redshiftParent'              ,redshiftParent      )
    !$ call hdf5Access%unset()
    ! Validate.
    if (indexParent < 0 .or. indexParent >= size(massesParent)) call Error_Report('[indexParent] is out of range'                    //{introspection:location})
    if (size(massesParent      ) < 2                          ) call Error_Report('at least two parent mass bins are required'       //{introspection:location})
    if (size(redshiftsFormation) < 2                          ) call Error_Report('at least two formation redshift bins are required'//{introspection:location})
    ! Extract the parent mass range. Parent mass bins are tabulated at their centers, spaced logarithmically.
    massParentRatioBin=sqrt(massesParent(2)/massesParent(1))
    massParentMinimum =massesParent(indexParent+1)/massParentRatioBin
    massParentMaximum =massesParent(indexParent+1)*massParentRatioBin
    ! Extract the target distribution for this parent mass bin.
    allocate(functionValueTarget(size(redshiftsFormation)))
    functionValueTarget=functionValuesTarget(indexParent+1,:)
    ! Compute a (diagonal) covariance matrix from the counts, assuming Poisson statistics.
    allocate(functionCovarianceTarget(size(functionValueTarget),size(functionValueTarget)))
    functionCovarianceTarget=0.0d0
    do i=1,size(functionValueTarget)
       if (functionCountsTarget(indexParent+1,i) > 0_c_size_t) &
            & functionCovarianceTarget(i,i)=functionValueTarget(i)**2/dble(functionCountsTarget(indexParent+1,i))
    end do
    ! Convert the redshift of the parent halos to a time.
    timeParent=cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshiftParent))
    ! Build the object.
    self=outputAnalysisFormationTimeDistribution(label,comment,redshiftsFormation(1),redshiftsFormation(size(redshiftsFormation)),size(redshiftsFormation,kind=c_size_t),massParentMinimum,massParentMaximum,timeParent,alwaysIsolatedOnly,covarianceDiagonalize,covarianceTargetOnly,rootVarianceTargetFractional,cosmologyParameters_,cosmologyFunctions_,virialDensityContrast_,virialDensityContrastDefinition_,outputTimes_,targetLabel,functionValueTarget,functionCovarianceTarget)
    !![
    <constructorAssign variables="fileName, indexParent"/>
    !!]
    return
  end function formationTimeDistributionConstructorFile

  function formationTimeDistributionConstructorInternal(label,comment,redshiftFormationMinimum,redshiftFormationMaximum,countRedshiftFormation,massParentMinimum,massParentMaximum,timeParent,alwaysIsolatedOnly,covarianceDiagonalize,covarianceTargetOnly,rootVarianceTargetFractional,cosmologyParameters_,cosmologyFunctions_,virialDensityContrast_,virialDensityContrastDefinition_,outputTimes_,targetLabel,functionValueTarget,functionCovarianceTarget) result(self)
    !!{RST
    Internal constructor for the "formationTimeDistribution" output analysis class.
    !!}
    use :: Error                                   , only : Error_Report
    use :: Galactic_Filters                        , only : filterList                                  , galacticFilterHaloAlwaysIsolated             , galacticFilterHaloIsolated, galacticFilterHaloMassRange, &
         &                                                  galacticFilterAll
    use :: Node_Property_Extractors                , only : nodePropertyExtractorNodeFormationTime
    use :: Numerical_Comparison                    , only : Values_Agree
    use :: Numerical_Ranges                        , only : Make_Range                                  , rangeTypeLinear
    use :: Output_Analysis_Distribution_Normalizers, only : outputAnalysisDistributionNormalizerBinWidth
    use :: Output_Analysis_Distribution_Operators  , only : outputAnalysisDistributionOperatorIdentity
    use :: Output_Analysis_Weight_Operators        , only : outputAnalysisWeightOperatorSubsampling
    use :: Output_Analysis_Property_Operators      , only : outputAnalysisPropertyOperatorIdentity      , outputAnalysisPropertyOperatorRedshiftFromTime
    use :: Output_Analyses_Options                 , only : outputAnalysisCovarianceModelPoisson
    use :: Output_Analysis_Target_Data             , only : outputAnalysisTargetDataStandard
    use :: Virial_Density_Contrast                 , only : virialDensityContrastClass
    implicit none
    type            (outputAnalysisFormationTimeDistribution       )                                          :: self
    type            (varying_string                                ), intent(in   )                           :: label                                           , comment
    double precision                                                , intent(in   )                           :: massParentMinimum                               , massParentMaximum                       , &
         &                                                                                                       timeParent                                      , redshiftFormationMinimum                , &
         &                                                                                                       redshiftFormationMaximum
    double precision                                                , intent(in   )          , dimension(:  ) :: rootVarianceTargetFractional
    integer         (c_size_t                                      ), intent(in   )                           :: countRedshiftFormation
    logical                                                         , intent(in   )                           :: alwaysIsolatedOnly                              , covarianceDiagonalize                   , &
         &                                                                                                       covarianceTargetOnly
    class           (cosmologyParametersClass                      ), intent(inout), target                   :: cosmologyParameters_
    class           (cosmologyFunctionsClass                       ), intent(inout), target                   :: cosmologyFunctions_
    class           (outputTimesClass                              ), intent(inout), target                   :: outputTimes_
    class           (virialDensityContrastClass                    ), intent(in   ), target                   :: virialDensityContrastDefinition_                , virialDensityContrast_
    type            (varying_string                                ), intent(in   ), optional                 :: targetLabel
    double precision                                                , intent(in   ), optional, dimension(:  ) :: functionValueTarget
    double precision                                                , intent(in   ), optional, dimension(:,:) :: functionCovarianceTarget
    double precision                                                , parameter                               :: timeTolerance                        =1.0d-04
    integer                                                         , parameter                               :: covarianceBinomialBinsPerDecade      =2
    double precision                                                , parameter                               :: covarianceBinomialMassHaloMinimum    =3.0d+11   , covarianceBinomialMassHaloMaximum=1.0d15
    integer         (c_size_t                                      ), parameter                               :: bufferCount                          =0_c_size_t
    double precision                                                , allocatable            , dimension(:  ) :: redshiftsFormation
    double precision                                                , allocatable            , dimension(:,:) :: outputWeight
    type            (galacticFilterAll                             ), pointer                                 :: galacticFilter_
    type            (galacticFilterHaloIsolated                    ), pointer                                 :: galacticFilterHaloIsolated_
    type            (galacticFilterHaloMassRange                   ), pointer                                 :: galacticFilterHaloMassRange_
    type            (galacticFilterHaloAlwaysIsolated              ), pointer                                 :: galacticFilterHaloAlwaysIsolated_
    type            (filterList                                    ), pointer                                 :: filters_
    type            (nodePropertyExtractorNodeFormationTime        ), pointer                                 :: nodePropertyExtractorNodeFormationTime_
    type            (outputAnalysisDistributionNormalizerBinWidth  ), pointer                                 :: outputAnalysisDistributionNormalizerBinWidth_
    type            (outputAnalysisWeightOperatorSubsampling       ), pointer                                 :: outputAnalysisWeightOperatorSubsampling_
    type            (outputAnalysisPropertyOperatorRedshiftFromTime), pointer                                 :: outputAnalysisPropertyOperatorRedshiftFromTime_
    type            (outputAnalysisPropertyOperatorIdentity        ), pointer                                 :: outputAnalysisPropertyOperatorIdentity_
    type            (outputAnalysisDistributionOperatorIdentity    ), pointer                                 :: outputAnalysisDistributionOperatorIdentity_
    type            (outputAnalysisTargetDataStandard              )                                          :: outputAnalysisTargetData_
    integer         (c_size_t                                      )                                          :: iOutput
    type            (varying_string                                )                                          :: message
    character       (len=10                                        )                                          :: timeLabel
    !![
    <constructorAssign variables="redshiftFormationMinimum, redshiftFormationMaximum, countRedshiftFormation, massParentMinimum, massParentMaximum, timeParent, alwaysIsolatedOnly, covarianceDiagonalize, covarianceTargetOnly, rootVarianceTargetFractional, *cosmologyParameters_, *cosmologyFunctions_, *virialDensityContrast_, *virialDensityContrastDefinition_"/>
    !!]

    ! Validate.
    if (countRedshiftFormation   <  2                       ) call Error_Report('at least two formation redshift bins are required'                //{introspection:location})
    if (redshiftFormationMaximum <= redshiftFormationMinimum) call Error_Report('[redshiftFormationMaximum] must exceed [redshiftFormationMinimum]'//{introspection:location})
    if (massParentMaximum        <= massParentMinimum       ) call Error_Report('[massParentMaximum] must exceed [massParentMinimum]'              //{introspection:location})
    ! Initialize state.
    self%weightsFinalized=.false.
    self%weightParents   =0.0d0
    ! Find the redshift of the parent halos.
    self%redshiftParent=self%cosmologyFunctions_%redshiftFromExpansionFactor(self%cosmologyFunctions_%expansionFactor(timeParent))
    ! Build the grid of formation redshifts (the centers of the bins).
    allocate(redshiftsFormation(countRedshiftFormation))
    redshiftsFormation=Make_Range(redshiftFormationMinimum,redshiftFormationMaximum,int(countRedshiftFormation),rangeType=rangeTypeLinear)
    ! Find the output corresponding to the parent halos - only this output contributes to the distribution.
    allocate(outputWeight(countRedshiftFormation,outputTimes_%count()))
    outputWeight    = 0.0d0
    self%indexOutput=-1_c_size_t
    do iOutput=1_c_size_t,outputTimes_%count()
       if (Values_Agree(outputTimes_%time(iOutput),timeParent,absTol=timeTolerance)) then
          outputWeight(:,iOutput)=1.0d0
          self%indexOutput=iOutput
       end if
    end do
    if (self%indexOutput < 0_c_size_t) then
       message='no matching output time found - seeking '
       write (timeLabel,'(f9.3)') timeParent
       message=message//trim(adjustl(timeLabel))//' in ['
       do iOutput=1_c_size_t,outputTimes_%count()
          write (timeLabel,'(f9.3)') outputTimes_%time(iOutput)
          message=message//' '//trim(adjustl(timeLabel))
          if (iOutput < outputTimes_%count()) message=message//','
       end do
       message=message//' ]'
       call Error_Report(message//{introspection:location})
    end if
    ! Build a filter which selects isolated halos in the required mass range, and, optionally, which have always been isolated.
    allocate(galacticFilterHaloIsolated_ )
    allocate(galacticFilterHaloMassRange_)
    allocate(filters_                    )
    allocate(filters_%next               )
    filters_     %filter_ => galacticFilterHaloIsolated_
    filters_%next%filter_ => galacticFilterHaloMassRange_
    !![
    <referenceConstruct object="galacticFilterHaloIsolated_"  constructor="galacticFilterHaloIsolated (                                                                                                                                    )"/>
    <referenceConstruct object="galacticFilterHaloMassRange_" constructor="galacticFilterHaloMassRange(massParentMinimum,massParentMaximum,cosmologyFunctions_,cosmologyParameters_,virialDensityContrast_,virialDensityContrastDefinition_)"/>
    !!]
    if (self%alwaysIsolatedOnly) then
       allocate(galacticFilterHaloAlwaysIsolated_)
       allocate(filters_%next%next               )
       filters_%next%next%filter_ => galacticFilterHaloAlwaysIsolated_
       !![
       <referenceConstruct object="galacticFilterHaloAlwaysIsolated_" constructor="galacticFilterHaloAlwaysIsolated()"/>
       !!]
    else
       nullify(galacticFilterHaloAlwaysIsolated_)
    end if
    allocate(galacticFilter_)
    !![
    <referenceConstruct object="galacticFilter_" constructor="galacticFilterAll(filters_)"/>
    !!]
    ! Build a node property extractor for the formation time, and a property operator which converts it to a formation redshift.
    allocate(nodePropertyExtractorNodeFormationTime_        )
    allocate(outputAnalysisPropertyOperatorRedshiftFromTime_)
    allocate(outputAnalysisPropertyOperatorIdentity_        )
    !![
    <referenceConstruct object="nodePropertyExtractorNodeFormationTime_"         constructor="nodePropertyExtractorNodeFormationTime        (                   )"/>
    <referenceConstruct object="outputAnalysisPropertyOperatorRedshiftFromTime_" constructor="outputAnalysisPropertyOperatorRedshiftFromTime(cosmologyFunctions_)"/>
    <referenceConstruct object="outputAnalysisPropertyOperatorIdentity_"         constructor="outputAnalysisPropertyOperatorIdentity        (                   )"/>
    !!]
    ! Build a distribution normalizer which normalizes to bin width. Normalization per selected halo is applied when the analysis
    ! is finalized.
    allocate(outputAnalysisDistributionNormalizerBinWidth_)
    !![
    <referenceConstruct object="outputAnalysisDistributionNormalizerBinWidth_" constructor="outputAnalysisDistributionNormalizerBinWidth()"/>
    !!]
    ! Build an identity distribution operator.
    allocate(outputAnalysisDistributionOperatorIdentity_)
    !![
    <referenceConstruct object="outputAnalysisDistributionOperatorIdentity_" constructor="outputAnalysisDistributionOperatorIdentity()"/>
    !!]
    ! Build a weight operator that accounts for subsampling weights.
    allocate(outputAnalysisWeightOperatorSubsampling_)
    !![
    <referenceConstruct object="outputAnalysisWeightOperatorSubsampling_" constructor="outputAnalysisWeightOperatorSubsampling()"/>
    !!]
    ! Construct the object.
    outputAnalysisTargetData_=outputAnalysisTargetDataStandard(                                                                          &
         &                                                     xAxisLabel      =var_str('$z_\mathrm{formation}$'                      ), &
         &                                                     yAxisLabel      =var_str('$\mathrm{d}p/\mathrm{d}z_\mathrm{formation}$'), &
         &                                                     xAxisIsLog      =.false.                                                , &
         &                                                     yAxisIsLog      =.true.                                                 , &
         &                                                     targetLabel     =targetLabel                                            , &
         &                                                     valueTarget     =functionValueTarget                                    , &
         &                                                     covarianceTarget=functionCovarianceTarget                                 &
         &                                                    )
    self%outputAnalysisVolumeFunction1D=                                                                             &
         & outputAnalysisVolumeFunction1D(                                                                           &
         &                                var_str('formationTimeDistribution')//label                              , &
         &                                comment                                                                  , &
         &                                var_str('redshiftFormation'                                             ), &
         &                                var_str('Formation redshift at the bin center'                          ), &
         &                                var_str('dimensionless'                                                 ), &
         &                                var_str(' '                                                             ), &
         &                                .false.                                                                  , &
         &                                1.0d0                                                                    , &
         &                                var_str('formationRedshiftDistribution'                                 ), &
         &                                var_str('Distribution of formation redshifts per unit redshift per halo'), &
         &                                var_str('dimensionless'                                                 ), &
         &                                var_str(' '                                                             ), &
         &                                .false.                                                                  , &
         &                                1.0d0                                                                    , &
         &                                redshiftsFormation                                                       , &
         &                                bufferCount                                                              , &
         &                                outputWeight                                                             , &
         &                                nodePropertyExtractorNodeFormationTime_                                  , &
         &                                outputAnalysisPropertyOperatorRedshiftFromTime_                          , &
         &                                outputAnalysisPropertyOperatorIdentity_                                  , &
         &                                outputAnalysisWeightOperatorSubsampling_                                 , &
         &                                outputAnalysisDistributionOperatorIdentity_                              , &
         &                                outputAnalysisDistributionNormalizerBinWidth_                            , &
         &                                galacticFilter_                                                          , &
         &                                outputTimes_                                                             , &
         &                                outputAnalysisCovarianceModelPoisson                                     , &
         &                                covarianceBinomialBinsPerDecade                                          , &
         &                                covarianceBinomialMassHaloMinimum                                        , &
         &                                covarianceBinomialMassHaloMaximum                                        , &
         &                                .false.                                                                  , &
         &                                outputAnalysisTargetData_                                                  &
         &                               )
    !![
    <objectDestructor name="galacticFilterHaloIsolated_"                    />
    <objectDestructor name="galacticFilterHaloMassRange_"                   />
    <objectDestructor name="galacticFilter_"                                />
    <objectDestructor name="nodePropertyExtractorNodeFormationTime_"        />
    <objectDestructor name="outputAnalysisPropertyOperatorRedshiftFromTime_"/>
    <objectDestructor name="outputAnalysisPropertyOperatorIdentity_"        />
    <objectDestructor name="outputAnalysisDistributionNormalizerBinWidth_"  />
    <objectDestructor name="outputAnalysisDistributionOperatorIdentity_"    />
    <objectDestructor name="outputAnalysisWeightOperatorSubsampling_"       />
    !!]
    if (self%alwaysIsolatedOnly) then
       !![
       <objectDestructor name="galacticFilterHaloAlwaysIsolated_"/>
       !!]
    end if
    nullify(filters_)
    return
  end function formationTimeDistributionConstructorInternal

  subroutine formationTimeDistributionDestructor(self)
    !!{RST
    Destructor for the "formationTimeDistribution" output analysis class.
    !!}
    implicit none
    type(outputAnalysisFormationTimeDistribution), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyFunctions_"             />
    <objectDestructor name="self%cosmologyParameters_"            />
    <objectDestructor name="self%virialDensityContrast_"          />
    <objectDestructor name="self%virialDensityContrastDefinition_"/>
    !!]
    return
  end subroutine formationTimeDistributionDestructor

  subroutine formationTimeDistributionAnalyze(self,node,iOutput)
    !!{RST
    Analyze a node, and accumulate the weight of selected halos, which normalizes the distribution.
    !!}
    implicit none
    class  (outputAnalysisFormationTimeDistribution), intent(inout) :: self
    type   (treeNode                               ), intent(inout) :: node
    integer(c_size_t                               ), intent(in   ) :: iOutput

    call self%outputAnalysisVolumeFunction1D%analyze(node,iOutput)
    ! Accumulate the weight of every selected halo, including those whose formation redshift lies outside of the tabulated range.
    if (iOutput /= self%indexOutput .or. .not.self%galacticFilter_%passes(node)) return
    self%weightParents=+self%weightParents                                                                 &
         &             +self%outputWeight                (1,iOutput)                                       &
         &             *self%outputAnalysisWeightOperator_%operate(                                        &
         &                                                         node%hostTree%volumeWeight            , &
         &                                                         node                                  , &
         &                                                         0.0d0                                 , &
         &                                                         0.0d0                                 , &
         &                                                         self%nodePropertyExtractor_%type    (), &
         &                                                         self%nodePropertyExtractor_%quantity(), &
         &                                                         iOutput                                 &
         &                                                        )
    return
  end subroutine formationTimeDistributionAnalyze

  subroutine formationTimeDistributionReduce(self,reduced)
    !!{RST
    Implement reduction over formation time distributions.
    !!}
    use :: Error             , only : Error_Report
    use :: ISO_Varying_String, only : char
    implicit none
    class(outputAnalysisFormationTimeDistribution), intent(inout) :: self
    class(outputAnalysisClass                    ), intent(inout) :: reduced

    select type (reduced)
    class is (outputAnalysisFormationTimeDistribution)
       !$ call reduced%accumulateLock%set()
       reduced%weightParents=+reduced%weightParents &
            &                +self   %weightParents
       !$ call reduced%accumulateLock%unset()
    class default
       call Error_Report('object is not of [outputAnalysisFormationTimeDistribution] class, but of ['//char(reduced%objectType())//'] class'//{introspection:location})
    end select
    call self%outputAnalysisVolumeFunction1D%reduce(reduced)
    return
  end subroutine formationTimeDistributionReduce

  subroutine formationTimeDistributionFinalizeAnalysis(self)
    !!{RST
    Implement analysis finalization for formation time distributions. The distribution is normalized by the accumulated weight of
    selected halos.
    !!}
#ifdef USEMPI
    use :: MPI_Utilities, only : mpiSelf
#endif
    implicit none
    class(outputAnalysisFormationTimeDistribution), intent(inout) :: self

    call self%outputAnalysisVolumeFunction1D%finalizeAnalysis()
    ! If already finalized, no need to do anything.
    if (self%weightsFinalized) return
    self%weightsFinalized=.true.
#ifdef USEMPI
    ! If running under MPI, perform a summation reduction of the weights of selected halos across all processes.
    self%weightParents=mpiSelf%sum(self%weightParents)
#endif
    if (self%weightParents > 0.0d0) then
       self%functionValue     =+self%functionValue      &
            &                  /self%weightParents
       self%functionCovariance=+self%functionCovariance &
            &                  /self%weightParents      &
            &                  /self%weightParents
    end if
    return
  end subroutine formationTimeDistributionFinalizeAnalysis

  double precision function formationTimeDistributionLogLikelihood(self)
    !!{RST
    Return the log-likelihood of a formation time distribution, assuming a multivariate normal distribution. The covariance is
    that of the target (plus that of the model unless ``[covarianceTargetOnly]`` is true), increased by
    :math:`f_i f_j y_i y_j` (where :math:`f_i` is ``[rootVarianceTargetFractional]`` and :math:`y_i` is the target value in bin
    :math:`i`), with off-diagonal terms set to zero if ``[covarianceDiagonalize]`` is true. Bins with zero variance (no data in
    either the model or the target) are excluded.
    !!}
    use :: Error                    , only : Error_Report
    use :: Models_Likelihoods_Constants, only : logImprobable
    use :: Output_Analysis_Utilities, only : Output_Analysis_Log_Likelihood_Normal
    implicit none
    class           (outputAnalysisFormationTimeDistribution), intent(inout)                 :: self
    double precision                                         , allocatable  , dimension(:,:) :: covarianceCombined, covarianceUsed
    double precision                                         , allocatable  , dimension(:  ) :: differenceUsed
    integer         (c_size_t                               ), allocatable  , dimension(:  ) :: indexUsed
    integer         (c_size_t                               )                                :: i                 , j

    if (.not.self%targetData_%hasTarget()) then
       formationTimeDistributionLogLikelihood=0.0d0
       call Error_Report('no target distribution was provided for likelihood calculation'//{introspection:location})
    end if
    call self%finalizeAnalysis()
    ! If the model is everywhere zero return an improbable likelihood.
    if (all(self%functionValue == 0.0d0)) then
       formationTimeDistributionLogLikelihood=logImprobable
       return
    end if
    ! Construct the combined covariance.
    allocate(covarianceCombined(self%binCount,self%binCount))
    covarianceCombined=self%targetData_%covarianceTarget
    if (.not.self%covarianceTargetOnly) covarianceCombined=covarianceCombined+self%functionCovariance
    do i=1,self%binCount
       do j=1,self%binCount
          covarianceCombined(i,j)=+covarianceCombined(i,j)                                                                         &
               &                  +self%rootVarianceTargetFractional(min(i,size(self%rootVarianceTargetFractional,kind=c_size_t))) &
               &                  *self%rootVarianceTargetFractional(min(j,size(self%rootVarianceTargetFractional,kind=c_size_t))) &
               &                  *self%targetData_%valueTarget(i)                                                                 &
               &                  *self%targetData_%valueTarget(j)
          if (self%covarianceDiagonalize .and. i /= j) covarianceCombined(i,j)=0.0d0
       end do
    end do
    ! Exclude bins with zero variance.
    indexUsed=pack([(i,i=1,self%binCount)],[(covarianceCombined(i,i) > 0.0d0,i=1,self%binCount)])
    if (size(indexUsed) == 0) then
       formationTimeDistributionLogLikelihood=logImprobable
       return
    end if
    differenceUsed=+self%functionValue          (indexUsed) &
         &         -self%targetData_%valueTarget(indexUsed)
    covarianceUsed=covarianceCombined(indexUsed,indexUsed)
    formationTimeDistributionLogLikelihood=Output_Analysis_Log_Likelihood_Normal(differenceUsed,covarianceUsed,self%likelihoodNormalize)
    return
  end function formationTimeDistributionLogLikelihood
