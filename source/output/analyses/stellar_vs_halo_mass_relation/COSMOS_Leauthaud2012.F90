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
  Implements a stellar vs halo mass relation analysis class.
  !!}

  use, intrinsic :: ISO_C_Binding                             , only : c_size_t
  use            :: Dark_Matter_Profiles_DMO                  , only : darkMatterProfileDMOClass
  use            :: Stellar_Astrophysics                      , only : stellarAstrophysicsClass
  use            :: Stellar_Feedback                          , only : stellarFeedbackClass
  use            :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunctionClass
  use            :: Supernovae_Type_Ia                        , only : supernovaeTypeIaClass

  !![
  <outputAnalysis name="outputAnalysisStellarVsHaloMassRelationLeauthaud2012" docformat="rst">
   <description>
   Computes the stellar mass--halo mass relation (mean or scatter) for one of three COSMOS redshift intervals from
   :cite:t:`leauthaud_new_2011`, with optional single-bin likelihood and likelihood normalization, and systematic error polynomial
   coefficients for both stellar and halo masses. Stellar masses of model galaxies are first converted from the initial mass
   function (IMF) of the model to the :cite:t:`chabrier_galactic_2003` IMF assumed by :cite:t:`leauthaud_new_2011` (see
   :galacticus-class:`outputAnalysisPropertyOperatorIMFConversion`; no conversion is made if the model IMF is the same). The
   scatter in that conversion is not included in the computed relation or its scatter.
   </description>
  </outputAnalysis>
  !!]
  type, extends(outputAnalysisClass) :: outputAnalysisStellarVsHaloMassRelationLeauthaud2012
     !!{RST
     A stellar vs halo mass relation output analysis class.
     !!}
     private
     class           (outputAnalysisClass       ), pointer                     :: outputAnalysis_                        => null()
     class           (cosmologyParametersClass  ), pointer                     :: cosmologyParameters_                   => null()
     class           (cosmologyFunctionsClass   ), pointer                     :: cosmologyFunctions_                    => null()
     class           (darkMatterProfileDMOClass ), pointer                     :: darkMatterProfileDMO_                  => null()
     class           (virialDensityContrastClass), pointer                     :: virialDensityContrast_                 => null()
     class           (outputTimesClass          ), pointer                     :: outputTimes_                           => null()
     class           (initialMassFunctionClass  ), pointer                     :: initialMassFunction_                   => null()
     class           (stellarAstrophysicsClass  ), pointer                     :: stellarAstrophysics_                   => null()
     class           (stellarFeedbackClass      ), pointer                     :: stellarFeedback_                       => null()
     class           (supernovaeTypeIaClass     ), pointer                     :: supernovaeTypeIa_                      => null()
     logical                                                                   :: computeScatter                                  , likelihoodNormalize
     integer         (c_size_t                  ), allocatable, dimension(:  ) :: likelihoodBins
     integer                                                                   :: redshiftInterval
     double precision                            , allocatable, dimension(:  ) :: systematicErrorPolynomialCoefficient            , systematicErrorMassHaloPolynomialCoefficient, &
          &                                                                       massStellarLogarithmicTarget
     double precision                            , allocatable, dimension(:,:) :: massStellarLogarithmicCovarianceTarget
     type            (varying_string            )                              :: analysisLabel
   contains
     final     ::                  stellarVsHaloMassRelationLeauthaud2012Destructor
     procedure :: analyze       => stellarVsHaloMassRelationLeauthaud2012Analyze
     procedure :: finalize      => stellarVsHaloMassRelationLeauthaud2012Finalize
     procedure :: reduce        => stellarVsHaloMassRelationLeauthaud2012Reduce
     procedure :: logLikelihood => stellarVsHaloMassRelationLeauthaud2012LogLikelihood
  end type outputAnalysisStellarVsHaloMassRelationLeauthaud2012

  interface outputAnalysisStellarVsHaloMassRelationLeauthaud2012
     !!{RST
     Constructors for the :galacticus-class:`outputAnalysisStellarVsHaloMassRelationLeauthaud2012` output analysis class.
     !!}
     module procedure stellarVsHaloMassRelationLeauthaud2012ConstructorParameters
     module procedure stellarVsHaloMassRelationLeauthaud2012ConstructorInternal
  end interface outputAnalysisStellarVsHaloMassRelationLeauthaud2012

contains

  function stellarVsHaloMassRelationLeauthaud2012ConstructorParameters(parameters) result (self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisStellarVsHaloMassRelationLeauthaud2012` output analysis class which takes a parameter set as input.
    !!}
    use :: Cosmology_Functions     , only : cosmologyFunctionsClass
    use :: Cosmology_Parameters    , only : cosmologyParametersClass
    use :: Virial_Density_Contrast , only : virialDensityContrastClass
    use :: Input_Parameters        , only : inputParameters
    implicit none
    type            (outputAnalysisStellarVsHaloMassRelationLeauthaud2012)                              :: self
    type            (inputParameters                                     ), intent(inout)               :: parameters
    double precision                                                      , allocatable  , dimension(:) :: systematicErrorPolynomialCoefficient, systematicErrorMassHaloPolynomialCoefficient
    class           (cosmologyParametersClass                            ), pointer                     :: cosmologyParameters_
    class           (cosmologyFunctionsClass                             ), pointer                     :: cosmologyFunctions_
    class           (darkMatterProfileDMOClass                           ), pointer                     :: darkMatterProfileDMO_
    class           (virialDensityContrastClass                          ), pointer                     :: virialDensityContrast_
    class           (outputTimesClass                                    ), pointer                     :: outputTimes_
    class           (initialMassFunctionClass                            ), pointer                     :: initialMassFunction_
    class           (stellarAstrophysicsClass                            ), pointer                     :: stellarAstrophysics_
    class           (stellarFeedbackClass                                ), pointer                     :: stellarFeedback_
    class           (supernovaeTypeIaClass                               ), pointer                     :: supernovaeTypeIa_
    integer                                                                                             :: redshiftInterval
    logical                                                                                             :: computeScatter                      , likelihoodNormalize
    integer         (c_size_t                                            ), allocatable  , dimension(:) :: likelihoodBins

    ! Check and read parameters.
    if (parameters%isPresent('systematicErrorPolynomialCoefficient')) then
       allocate(systematicErrorPolynomialCoefficient        (parameters%count('systematicErrorPolynomialCoefficient'        )))
    else
       allocate(systematicErrorPolynomialCoefficient        (1                                                               ))
    end if
    if (parameters%isPresent('systematicErrorMassHaloPolynomialCoefficient')) then
       allocate(systematicErrorMassHaloPolynomialCoefficient(parameters%count('systematicErrorMassHaloPolynomialCoefficient')))
    else
       allocate(systematicErrorMassHaloPolynomialCoefficient(1                                                               ))
    end if
    if (parameters%isPresent('likelihoodBins')) then
       allocate(likelihoodBins(parameters%count('likelihoodBins')))
       !![
       <inputParameter docformat="rst">
	 <name>likelihoodBins</name>
	 <source>parameters</source>
	 <description>
	 If :math:`&gt;0` then use only the mass bin given by this value in the likelihood calculation.
	 </description>
       </inputParameter>
       !!]
    else
       allocate(likelihoodBins(               0                  ))
    end if
    !![
    <inputParameter docformat="rst">
      <name>redshiftInterval</name>
      <source>parameters</source>
      <variable>redshiftInterval</variable>
      <description>
      The redshift interval (1, 2, or 3) to use.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>likelihoodNormalize</name>
      <source>parameters</source>
      <variable>likelihoodNormalize</variable>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, then normalize the likelihood to make it a probability density.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>computeScatter</name>
      <source>parameters</source>
      <variable>computeScatter</variable>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, the scatter in log10(stellar mass) is computed. Otherwise, the mean is computed.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>systematicErrorPolynomialCoefficient</name>
      <source>parameters</source>
      <variable>systematicErrorPolynomialCoefficient</variable>
      <defaultValue>[0.0d0]</defaultValue>
      <description>
      The coefficients of the systematic error polynomial for stellar mass in the stellar vs halo mass relation.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>systematicErrorMassHaloPolynomialCoefficient</name>
      <source>parameters</source>
      <variable>systematicErrorMassHaloPolynomialCoefficient</variable>
      <defaultValue>[0.0d0]</defaultValue>
      <description>
      The coefficients of the systematic error polynomial for halo mass in the stellar vs halo mass relation.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyParameters"   name="cosmologyParameters_"   source="parameters"/>
    <objectBuilder class="cosmologyFunctions"    name="cosmologyFunctions_"    source="parameters"/>
    <objectBuilder class="darkMatterProfileDMO"  name="darkMatterProfileDMO_"  source="parameters"/>
    <objectBuilder class="virialDensityContrast" name="virialDensityContrast_" source="parameters"/>
    <objectBuilder class="outputTimes"           name="outputTimes_"           source="parameters"/>
    <objectBuilder class="initialMassFunction"   name="initialMassFunction_"   source="parameters"/>
    <objectBuilder class="stellarAstrophysics"   name="stellarAstrophysics_"   source="parameters"/>
    <objectBuilder class="stellarFeedback"       name="stellarFeedback_"       source="parameters"/>
    <objectBuilder class="supernovaeTypeIa"      name="supernovaeTypeIa_"      source="parameters"/>
    !!]
    ! Build the object.
    self=outputAnalysisStellarVsHaloMassRelationLeauthaud2012(redshiftInterval,likelihoodBins,likelihoodNormalize,computeScatter,systematicErrorPolynomialCoefficient,systematicErrorMassHaloPolynomialCoefficient,cosmologyParameters_,cosmologyFunctions_,darkMatterProfileDMO_,virialDensityContrast_,outputTimes_,initialMassFunction_,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_)
    !![
    <inputParametersValidate source="parameters" />
    <objectDestructor name="cosmologyParameters_"  />
    <objectDestructor name="cosmologyFunctions_"   />
    <objectDestructor name="darkMatterProfileDMO_" />
    <objectDestructor name="virialDensityContrast_"/>
    <objectDestructor name="outputTimes_"          />
    <objectDestructor name="initialMassFunction_"  />
    <objectDestructor name="stellarAstrophysics_"  />
    <objectDestructor name="stellarFeedback_"      />
    <objectDestructor name="supernovaeTypeIa_"     />
    !!]
    return
  end function stellarVsHaloMassRelationLeauthaud2012ConstructorParameters

  function stellarVsHaloMassRelationLeauthaud2012ConstructorInternal(redshiftInterval,likelihoodBins,likelihoodNormalize,computeScatter,systematicErrorPolynomialCoefficient,systematicErrorMassHaloPolynomialCoefficient,cosmologyParameters_,cosmologyFunctions_,darkMatterProfileDMO_,virialDensityContrast_,outputTimes_,initialMassFunction_,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_) result (self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisStellarVsHaloMassRelationLeauthaud2012` output analysis class for internal use.
    !!}
    use :: Cosmology_Functions                       , only : cosmologyFunctionsClass                    , cosmologyFunctionsMatterLambda
    use :: Cosmology_Parameters                      , only : cosmologyParametersClass                   , cosmologyParametersSimple
    use :: Galactic_Filters                          , only : filterList                                 , galacticFilterAll                              , galacticFilterHaloIsolated            , galacticFilterStellarMass
    use :: Error                                     , only : Error_Report
    use :: Input_Paths                               , only : inputPath                                  , pathTypeDataStatic
    use :: Geometry_Surveys                          , only : surveyGeometryFullSky
    use :: HDF5_Access                               , only : hdf5Access
    use :: IO_HDF5                                   , only : hdf5File                                   , hdf5Group
    use :: ISO_Varying_String                        , only : var_str                                    , varying_string
    use :: Node_Property_Extractors                  , only : nodePropertyExtractorMassHalo              , nodePropertyExtractorMassStellar
    use :: Numerical_Constants_Astronomical          , only : massSolar
    use :: Numerical_Interpolation                   , only : gsl_interp_cspline
    use :: Numerical_Ranges                          , only : Make_Range                                 , rangeTypeLinear
    use :: Output_Analyses_Options                   , only : outputAnalysisCovarianceModelPoisson
    use :: Output_Analysis_Distribution_Operators    , only : outputAnalysisDistributionOperatorIdentity
    use :: Output_Analysis_Target_Data               , only : outputAnalysisTargetDataStandard
    use :: Output_Analysis_Property_Operators        , only : outputAnalysisPropertyOperatorAntiLog10    , outputAnalysisPropertyOperatorCsmlgyLmnstyDstnc, propertyOperatorList                  , outputAnalysisPropertyOperatorLog10               , &
          &                                                   outputAnalysisPropertyOperatorIMFConversion, imfConversionQuantityMass                      , outputAnalysisPropertyOperatorSequence, outputAnalysisPropertyOperatorSystematicPolynomial
    use :: Output_Analysis_Utilities                 , only : Output_Analysis_Output_Weight_Survey_Volume
    use :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunctionChabrier2001
    use :: Output_Analysis_Weight_Operators          , only : outputAnalysisWeightOperatorIdentity
    use :: String_Handling                           , only : operator(//)
    use :: Tables                                    , only : table                                      , table1DGeneric
    use :: Virial_Density_Contrast                   , only : fixedDensityTypeMean                       , virialDensityContrastClass                     , virialDensityContrastFixed
    implicit none
    type            (outputAnalysisStellarVsHaloMassRelationLeauthaud2012)                                :: self
    integer                                                               , intent(in   )                 :: redshiftInterval
    logical                                                               , intent(in   )                 :: computeScatter                                                , likelihoodNormalize
    integer         (c_size_t                                            ), intent(in   ), dimension(:  ) :: likelihoodBins
    double precision                                                      , intent(in   ), dimension(:  ) :: systematicErrorPolynomialCoefficient                          , systematicErrorMassHaloPolynomialCoefficient
    class           (cosmologyParametersClass                            ), intent(in   ), target         :: cosmologyParameters_
    class           (cosmologyFunctionsClass                             ), intent(inout), target         :: cosmologyFunctions_
    class           (darkMatterProfileDMOClass                           ), intent(inout), target         :: darkMatterProfileDMO_
    class           (virialDensityContrastClass                          ), intent(in   ), target         :: virialDensityContrast_
    class           (outputTimesClass                                    ), intent(inout), target         :: outputTimes_
    class           (initialMassFunctionClass                            ), intent(in   ), target         :: initialMassFunction_
    class           (stellarAstrophysicsClass                            ), intent(in   ), target         :: stellarAstrophysics_
    class           (stellarFeedbackClass                                ), intent(in   ), target         :: stellarFeedback_
    class           (supernovaeTypeIaClass                               ), intent(in   ), target         :: supernovaeTypeIa_
    integer         (c_size_t                                            ), parameter                     :: massHaloCount                                         =26
    double precision                                                      , allocatable  , dimension(:  ) :: massHalo                                                      , massStellarDataLogarithmic                                         , &
         &                                                                                                   massHaloMeanDataLogarithmic                                   , massHaloLowDataLogarithmic                                         , &
         &                                                                                                   massHaloHighDataLogarithmic                                   , massHaloErrorDataLogarithmic                                       , &
         &                                                                                                   massStellarLogarithmicTarget                                  , massHaloHighData                                                   , &
         &                                                                                                   massHaloMeanData                                              , massHaloLowData                                                    , &
         &                                                                                                   massStellarData
    double precision                                                      , allocatable  , dimension(:,:) :: outputWeight                                                  , massStellarLogarithmicCovarianceTarget
    type            (galacticFilterStellarMass                           ), pointer                       :: galacticFilterStellarMass_
    type            (galacticFilterHaloIsolated                          ), pointer                       :: galacticFilterHaloIsolated_
    type            (galacticFilterAll                                   ), pointer                       :: galacticFilterAll_
    type            (filterList                                          ), pointer                       :: filters_
    type            (outputAnalysisDistributionOperatorIdentity          ), pointer                       :: outputAnalysisDistributionOperator_
    type            (outputAnalysisWeightOperatorIdentity                ), pointer                       :: outputAnalysisWeightOperator_
    type            (outputAnalysisPropertyOperatorLog10                 ), pointer                       :: outputAnalysisPropertyOperatorLog10_                         , outputAnalysisWeightPropertyOperatorLog10_                          , &
         &                                                                                                   outputAnalysisWeightPropertyOperatorLog10Second_
    type            (outputAnalysisPropertyOperatorAntiLog10             ), pointer                       :: outputAnalysisPropertyUnoperator_                            , outputAnalysisWeightPropertyOperatorAntiLog10_
    type            (outputAnalysisPropertyOperatorSequence              ), pointer                       :: outputAnalysisWeightPropertyOperator_                        , outputAnalysisPropertyOperator_
    type            (outputAnalysisPropertyOperatorCsmlgyLmnstyDstnc     ), pointer                       :: outputAnalysisWeightPropertyOperatorCsmlgyLmnstyDstnc_
    type            (outputAnalysisPropertyOperatorIMFConversion         ), pointer                       :: outputAnalysisWeightPropertyOperatorIMF_
    type            (initialMassFunctionChabrier2001                     ), pointer                       :: initialMassFunctionData
    type            (outputAnalysisPropertyOperatorSystematicPolynomial  ), pointer                       :: outputAnalysisWeightPropertyOperatorSystematicPolynomial_       , outputAnalysisPropertyOperatorSystematicPolynomial_
    type            (nodePropertyExtractorMassHalo                       ), pointer                       :: nodePropertyExtractor_
    type            (nodePropertyExtractorMassStellar                    ), pointer                       :: outputAnalysisWeightPropertyExtractor_
    type            (propertyOperatorList                                ), pointer                       :: propertyOperators_                                           , propertyOperatorsMassHalo_
    type            (cosmologyParametersSimple                           ), pointer                       :: cosmologyParametersData
    type            (cosmologyFunctionsMatterLambda                      ), pointer                       :: cosmologyFunctionsData
    type            (virialDensityContrastFixed                          ), pointer                       :: virialDensityContrastDefinition_
    type            (surveyGeometryFullSky                               ), pointer                       :: surveyGeometry_
    double precision                                                      , parameter                     :: errorPolynomialZeroPoint                              =11.3d0, errorPolynomialMassHaloZeroPoint                             =12.0d0
    double precision                                                      , parameter                     :: covarianceLarge                                       = 1.0d4
    double precision                                                      , parameter                     :: massStellarLimit                                      = 1.0d0 ! A minimal stellar mass to consider (to avoid attempting to analyze galaxies with non-positive masses).
    integer         (c_size_t                                            )                                :: iBin
    double precision                                                                                      :: widthFilter                                                   , redshiftMinimum                                                   , &
         &                                                                                                   redshiftMaximum                                               , massHaloMinimum                                                   , &
         &                                                                                                   massHaloMaximum
    type            (varying_string                                      )                                :: analysisLabel                                                 , weightPropertyLabel                                               , &
         &                                                                                                   weightPropertyDescription                                     , groupRedshiftName                                                 , &
         &                                                                                                   targetDataFileName
    type            (hdf5File                                            )                                :: fileData
    type            (hdf5Group                                           )                                :: groupRedshift
    type            (table1DGeneric                                      )                                :: interpolator
    character       (len=4                                               )                                :: redshiftMinimumLabel                                          , redshiftMaximumLabel
    type            (outputAnalysisTargetDataStandard)                              :: outputAnalysisTargetData_
    !![
    <constructorAssign variables="redshiftInterval, likelihoodBins, likelihoodNormalize, computeScatter, systematicErrorPolynomialCoefficient, systematicErrorMassHaloPolynomialCoefficient, *cosmologyParameters_, *cosmologyFunctions_, *darkMatterProfileDMO_, *virialDensityContrast_, *outputTimes_, *initialMassFunction_, *stellarAstrophysics_, *stellarFeedback_, *supernovaeTypeIa_"/>
    !!]

    ! Construct survey geometry.
    select case (redshiftInterval)
    case (1)
       redshiftMinimum=0.22d0
       redshiftMaximum=0.48d0
    case (2)
       redshiftMinimum=0.48d0
       redshiftMaximum=0.74d0
    case (3)
       redshiftMinimum=0.74d0
       redshiftMaximum=1.00d0
    case default
       call Error_Report('redshiftInterval ∈ {1,2,3}'//{introspection:location})
    end select
    widthFilter=0.05d0
    write (redshiftMinimumLabel,'(f4.2)') redshiftMinimum
    write (redshiftMaximumLabel,'(f4.2)') redshiftMaximum
    allocate(surveyGeometry_)
    !![
    <referenceConstruct object="surveyGeometry_" constructor="surveyGeometryFullSky(redshiftMinimum=redshiftMinimum,redshiftMaximum=redshiftMaximum,cosmologyFunctions_=cosmologyFunctions_)"/>
    !!]
    ! Create output time weights.
    allocate(outputWeight(massHaloCount,outputTimes_%count()))
    outputWeight(1,:)=Output_Analysis_Output_Weight_Survey_Volume(surveyGeometry_,cosmologyFunctions_,outputTimes_,massStellarLimit,allowSingleEpoch=.true.)
    forall(iBin=2:massHaloCount)
       outputWeight(iBin,:)=outputWeight(1,:)
    end forall
    ! Create cosmological model in which data were analyzed.
    allocate(cosmologyParametersData)
    allocate(cosmologyFunctionsData )
    !![
    <referenceConstruct object="cosmologyParametersData">
     <constructor>
      cosmologyParametersSimple     (                            &amp;
         &amp;                       OmegaMatter    = 0.25800d0, &amp;
         &amp;                       OmegaDarkEnergy= 0.74200d0, &amp;
         &amp;                       HubbleConstant =72.00000d0, &amp;
         &amp;                       temperatureCMB = 2.72548d0, &amp;
         &amp;                       OmegaBaryon    = 0.04385d0  &amp;
         &amp;                      )
     </constructor>
    </referenceConstruct>
    <referenceConstruct object="cosmologyFunctionsData">
     <constructor>
      cosmologyFunctionsMatterLambda(                            &amp;
         &amp;                       cosmologyParametersData     &amp;
         &amp;                      )
     </constructor>
    </referenceConstruct>
    !!]
    ! Read observational data and convert masses to logarithmic.
    !$ call hdf5Access%set()
    targetDataFileName=inputPath(pathTypeDataStatic)//"observations/stellarHaloMassRelation/stellarHaloMassRelation_COSMOS_Leauthaud2012.hdf5"
    fileData=hdf5File(targetDataFileName,readOnly=.true.)
    groupRedshiftName=var_str('redshiftInterval')//redshiftInterval
    groupRedshift=fileData%openGroup(char(groupRedshiftName))
    call groupRedshift%readDataset('massStellar' ,massStellarData )
    call groupRedshift%readDataset('massHaloMean',massHaloMeanData)
    call groupRedshift%readDataset('massHaloLow' ,massHaloLowData )
    call groupRedshift%readDataset('massHaloHigh',massHaloHighData)
    !$ call hdf5Access%unset()
    ! Create bins in halo mass.
    massHaloMinimum=massHaloMeanData(1                     )
    massHaloMaximum=massHaloMeanData(size(massHaloMeanData))
    massHalo       =Make_Range(log10(massHaloMinimum),log10(massHaloMaximum),int(massHaloCount),rangeType=rangeTypeLinear)
    ! Find a spline fit to the observed data, and compute the uncertainty in logarithm of halo mass.
    allocate(massHaloErrorDataLogarithmic(size(massStellarData)))
    massStellarDataLogarithmic  =log(massStellarData )
    massHaloMeanDataLogarithmic =log(massHaloMeanData)
    massHaloLowDataLogarithmic  =log(massHaloLowData )
    massHaloHighDataLogarithmic =log(massHaloHighData)
    massHaloErrorDataLogarithmic=+0.5d0                         &
         &                       *(                             &
         &                         +massHaloHighDataLogarithmic &
         &                         -massHaloLowDataLogarithmic  &
         &                        )
    call interpolator%create  (massHaloMeanDataLogarithmic ,tableCount=2,interpolationType=gsl_interp_cspline)
    call interpolator%populate(massStellarDataLogarithmic  ,table     =1                                     )
    call interpolator%populate(massHaloErrorDataLogarithmic,table     =2                                     )
    ! Interpolate observational data to model points.
    allocate(massStellarLogarithmicTarget          (massHaloCount              ))
    allocate(massStellarLogarithmicCovarianceTarget(massHaloCount,massHaloCount))
    massStellarLogarithmicCovarianceTarget=0.0d0
    do iBin=1,massHaloCount
       massStellarLogarithmicTarget          (iBin     )=+  interpolator%interpolate        (massHalo(iBin)*log(10.0d0),table=1)
       massStellarLogarithmicCovarianceTarget(iBin,iBin)=+(                                                                      &
            &                                              +interpolator%interpolateGradient(massHalo(iBin)*log(10.0d0),table=1) &
            &                                              *interpolator%interpolate        (massHalo(iBin)*log(10.0d0),table=2) &
            &                                             )**2
    end do
    call interpolator%destroy()
    massStellarLogarithmicTarget          =massStellarLogarithmicTarget          /log(10.0d0)
    massStellarLogarithmicCovarianceTarget=massStellarLogarithmicCovarianceTarget/log(10.0d0)**2
    if (size(self%likelihoodBins) > 0) then
       ! Assume that only a subset of bins of the relation are to be populated. Set the target dataset in all other bins to zero
       ! so that they do not contribute to the likelihood.
       if (any(self%likelihoodBins > massHaloCount .or. self%likelihoodBins < 1_c_size_t)) call Error_Report('likelihoodBins is out of range'//{introspection:location})
       do iBin=1,massHaloCount
          if (.not.any(self%likelihoodBins == iBin)) then
             massStellarLogarithmicTarget          (iBin     )=0.0d0
             massStellarLogarithmicCovarianceTarget(iBin,iBin)=covarianceLarge
          end if
       end do
    end if
    allocate(self%massStellarLogarithmicTarget          ,source=massStellarLogarithmicTarget          )
    allocate(self%massStellarLogarithmicCovarianceTarget,source=massStellarLogarithmicCovarianceTarget)
    ! Build a filter which select central galaxies with stellar mass above some coarse lower limit suitable for this sample.
    allocate(galacticFilterStellarMass_      )
    allocate(galacticFilterHaloIsolated_     )
    allocate(galacticFilterAll_              )
    allocate(filters_                        )
    allocate(filters_                   %next)
    filters_                        %filter_ => galacticFilterHaloIsolated_
    filters_                   %next%filter_ => galacticFilterStellarMass_
    !![
    <referenceConstruct object="galacticFilterStellarMass_"  constructor="galacticFilterStellarMass  (massThreshold=massStellarLimit)"/>
    <referenceConstruct object="galacticFilterHaloIsolated_" constructor="galacticFilterHaloIsolated (                              )"/>
    <referenceConstruct object="galacticFilterAll_"          constructor="galacticFilterAll          (              filters_        )"/>
    !!]
    ! Build identity distribution operator.
    allocate   (outputAnalysisDistributionOperator_                          )
    !![
    <referenceConstruct object="outputAnalysisDistributionOperator_"                           constructor="outputAnalysisDistributionOperatorIdentity            (                                                                                                                              )"/>
    !!]
    ! Build a sequence (log10(), polynomial systematic) property operator.
    allocate   (outputAnalysisPropertyOperatorSystematicPolynomial_             )
    !![
    <referenceConstruct object="outputAnalysisPropertyOperatorSystematicPolynomial_"              constructor="outputAnalysisPropertyOperatorSystematicPolynomial       (errorPolynomialMassHaloZeroPoint,systematicErrorMassHaloPolynomialCoefficient                                                 )"/>
    !!]
    allocate   (outputAnalysisPropertyOperatorLog10_                         )
    !![
    <referenceConstruct object="outputAnalysisPropertyOperatorLog10_"                          constructor="outputAnalysisPropertyOperatorLog10                   (                                                                                                                              )"/>
    !!]
    allocate(propertyOperatorsMassHalo_     )
    allocate(propertyOperatorsMassHalo_%next)
    propertyOperatorsMassHalo_     %operator_ => outputAnalysisPropertyOperatorLog10_
    propertyOperatorsMassHalo_%next%operator_ => outputAnalysisPropertyOperatorSystematicPolynomial_
    allocate(outputAnalysisPropertyOperator_                          )
    !![
    <referenceConstruct object="outputAnalysisPropertyOperator_"                               constructor="outputAnalysisPropertyOperatorSequence                (propertyOperatorsMassHalo_                                                                                                    )"/>
    !!]    
    ! Build a sequence (log10, IMF conversion, polynomial systematic, anti-log10, cosmological luminosity distance) of weight property operators.
    !! Conversion from the model IMF to the Chabrier (2003) IMF assumed by Leauthaud et al. (2012). This is represented by the
    !! "chabrier2001" IMF class with its default parameters, which follow Chabrier (2003). If the model IMF is identical no
    !! conversion is made.
    allocate(initialMassFunctionData                 )
    allocate(outputAnalysisWeightPropertyOperatorIMF_)
    !![
    <referenceConstruct object="initialMassFunctionData" constructor="initialMassFunctionChabrier2001(massLower=0.1d0,massTransition=1.0d0,massUpper=125.0d0,exponent=-2.3d0,massCharacteristic=0.08d0,sigma=0.69d0)"/>
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorIMF_">
     <constructor>
      outputAnalysisPropertyOperatorIMFConversion(                                                       &amp;
        &amp;                                     quantity                   =imfConversionQuantityMass, &amp;
        &amp;                                     filterNameMass             =var_str('2MASS_Ks' )     , &amp;
        &amp;                                     filterNameStarFormationRate=var_str('Galex_FUV')     , &amp;
        &amp;                                     initialMassFunctionModel   =initialMassFunction_     , &amp;
        &amp;                                     initialMassFunctionData    =initialMassFunctionData  , &amp;
        &amp;                                     stellarAstrophysics_       =stellarAstrophysics_     , &amp;
        &amp;                                     stellarFeedback_           =stellarFeedback_         , &amp;
        &amp;                                     supernovaeTypeIa_          =supernovaeTypeIa_        , &amp;
        &amp;                                     outputTimes_               =outputTimes_               &amp;
        &amp;                                    )
     </constructor>
    </referenceConstruct>
    !!]
    allocate   (outputAnalysisWeightPropertyOperatorCsmlgyLmnstyDstnc_       )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorCsmlgyLmnstyDstnc_"        constructor="outputAnalysisPropertyOperatorCsmlgyLmnstyDstnc       (cosmologyFunctions_     ,cosmologyFunctionsData              ,outputTimes_                                                    )"/>
    !!]
    allocate   (outputAnalysisWeightPropertyOperatorSystematicPolynomial_       )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorSystematicPolynomial_"        constructor="outputAnalysisPropertyOperatorSystematicPolynomial       (errorPolynomialZeroPoint,systematicErrorPolynomialCoefficient                                                                 )"/>
    !!]
    allocate   (outputAnalysisWeightPropertyOperatorLog10_                   )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorLog10_"                    constructor="outputAnalysisPropertyOperatorLog10                   (                                                                                                                              )"/>
    !!]
    allocate   (outputAnalysisWeightPropertyOperatorLog10Second_             )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorLog10Second_"              constructor="outputAnalysisPropertyOperatorLog10                   (                                                                                                                              )"/>
    !!]
    allocate   (outputAnalysisWeightPropertyOperatorAntiLog10_               )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorAntiLog10_"                constructor="outputAnalysisPropertyOperatorAntiLog10               (                                                                                                                              )"/>
    !!]
    allocate(propertyOperators_                              )
    allocate(propertyOperators_          %next               )
    allocate(propertyOperators_          %next%next          )
    allocate(propertyOperators_          %next%next%next     )
    allocate(propertyOperators_          %next%next%next%next)
    allocate(propertyOperators_          %next%next%next%next%next)
    propertyOperators_                                   %operator_ => outputAnalysisWeightPropertyOperatorLog10_
    propertyOperators_          %next                    %operator_ => outputAnalysisWeightPropertyOperatorIMF_
    propertyOperators_          %next%next               %operator_ => outputAnalysisWeightPropertyOperatorSystematicPolynomial_
    propertyOperators_          %next%next%next          %operator_ => outputAnalysisWeightPropertyOperatorAntiLog10_
    propertyOperators_          %next%next%next%next     %operator_ => outputAnalysisWeightPropertyOperatorCsmlgyLmnstyDstnc_
    propertyOperators_          %next%next%next%next%next%operator_ => outputAnalysisWeightPropertyOperatorLog10Second_
    ! Create a stellar mass weight property extractor.
    allocate(outputAnalysisWeightPropertyExtractor_                          )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyExtractor_"                        constructor="nodePropertyExtractorMassStellar                      (                                                                                                                              )"/>
    !!]
    allocate(outputAnalysisWeightPropertyOperator_                 )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperator_"                         constructor="outputAnalysisPropertyOperatorSequence                (propertyOperators_                                                                                                            )"/>
    !!]
    ! Build weight operator.
    allocate   (outputAnalysisWeightOperator_                                )
    !![
    <referenceConstruct object="outputAnalysisWeightOperator_"                                 constructor="outputAnalysisWeightOperatorIdentity                  (                                                                                                                              )"/>
    !!]
    ! Build anti-log10() property operator.
    allocate(outputAnalysisPropertyUnoperator_                               )
    !![
    <referenceConstruct object="outputAnalysisPropertyUnoperator_"                             constructor="outputAnalysisPropertyOperatorAntiLog10               (                                                                                                                              )"/>
    !!]
    ! Create a halo mass weight property extractor.
    allocate(virialDensityContrastDefinition_                                )
    !![
    <referenceConstruct object="virialDensityContrastDefinition_"                              constructor="virialDensityContrastFixed                            (200.0d0,fixedDensityTypeMean,2.0d0,cosmologyParameters_,cosmologyFunctions_                                                   )"/>
    !!]
    allocate(nodePropertyExtractor_                                          )
    !![
    <referenceConstruct object="nodePropertyExtractor_"                                        constructor="nodePropertyExtractorMassHalo                         (.false.,cosmologyFunctions_,cosmologyParameters_,darkMatterProfileDMO_,virialDensityContrast_,virialDensityContrastDefinition_)"/>
    !!]
    ! Build the object.
    if (computeScatter) then
       analysisLabel            =var_str('stellarHaloMassRelationScatterLeauthaud2012z')//redshiftInterval
       weightPropertyLabel      =var_str('massStellarLog10Scatter'                     )
       weightPropertyDescription=var_str('σ_{log₁₀(Stellar mass/M☉)}'                  )
       allocate(outputAnalysisScatterFunction1D :: self%outputAnalysis_)
       ! For the scatter we need to set an appropriate target and covariance for likelihood calculation. This measurement is based
       ! on the constraint on σ_{log₁₀L}=0.16±0.04 from More et al. (2009; MNRAS; 392; 801) for SDSS galaxies.
       do iBin=1,massHaloCount
          if (size(self%likelihoodBins) == 0 .or. any(self%likelihoodBins == iBin)) then
             massStellarLogarithmicTarget          (iBin     )=0.16d0
             massStellarLogarithmicCovarianceTarget(iBin,iBin)=0.04d0**2
          end if
       end do
    else
       analysisLabel            =var_str('stellarHaloMassRelationLeauthaud2012z'       )//redshiftInterval
       weightPropertyLabel      =var_str('massStellarLog10'                            )
       weightPropertyDescription=var_str('⟨log₁₀(Stellar mass/M☉)⟩'                    )
       allocate(outputAnalysisMeanFunction1D    :: self%outputAnalysis_)
    end if
    self%analysisLabel=analysisLabel
    ! Construct the analysis objects. Note that we use a "Poisson" model for the covariance here, not the "binomial" model which
    ! is appropriate to counting analyses (e.g. mass functions), but not to this type of mean or scatter analysis.
    select type (outputAnalysis_ => self%outputAnalysis_)
    type is (outputAnalysisScatterFunction1D)
       outputAnalysisTargetData_=outputAnalysisTargetDataStandard(                                                                            &
          &                                                       xAxisLabel      =var_str('$M_\mathrm{halo}/\mathrm{M}_\odot$'            ), &
          &                                                       yAxisLabel      =var_str('$\sigma_{\log_{10}(M_\star/\mathrm{M}_\odot)}$'), &
          &                                                       xAxisIsLog      =.true.                                                   , &
          &                                                       yAxisIsLog      =.false.                                                  , &
          &                                                       targetLabel     =var_str('More et al. (2009)'                            ), &
          &                                                       valueTarget     =massStellarLogarithmicTarget                             , &
          &                                                       covarianceTarget=massStellarLogarithmicCovarianceTarget                     &
          &                                                      )
       !![
       <referenceConstruct isResult="yes" object="outputAnalysis_">
        <constructor>
         outputAnalysisScatterFunction1D(                                                                                                                                                 &amp;
          &amp;                                                  analysisLabel                                                                                                          , &amp;
          &amp;                                                  var_str('Scatter in stellar-halo mass relation for $')//redshiftMinimumLabel//' \le z &lt; '//redshiftMaximumLabel//'$', &amp;
          &amp;                                                  var_str('massHalo'                                    )                                                                , &amp;
          &amp;                                                  var_str('Halo mass'                                   )                                                                , &amp;
          &amp;                                                  var_str('M☉'                                          )                                                                , &amp;
          &amp;                                                  var_str('solMass'                                     )                                                                , &amp;
          &amp;                                                  .false.                                                                                                                , &amp;
          &amp;                                                  massSolar                                                                                                              , &amp;
          &amp;                                                  weightPropertyLabel                                                                                                    , &amp;
          &amp;                                                  weightPropertyDescription                                                                                              , &amp;
          &amp;                                                  var_str(' '                                           )                                                                , &amp;
          &amp;                                                  var_str(' '                                           )                                                                , &amp;
          &amp;                                                  .false.                                                                                                                , &amp;
          &amp;                                                  0.0d0                                                                                                                  , &amp;
          &amp;                                                  massHalo                                                                                                               , &amp;
          &amp;                                                  0_c_size_t                                                                                                             , &amp;
          &amp;                                                  outputWeight                                                                                                           , &amp;
          &amp;                                                  nodePropertyExtractor_                                                                                                 , &amp;
          &amp;                                                  outputAnalysisWeightPropertyExtractor_                                                                                 , &amp;
          &amp;                                                  outputAnalysisPropertyOperator_                                                                                        , &amp;
          &amp;                                                  outputAnalysisWeightPropertyOperator_                                                                                  , &amp;
          &amp;                                                  outputAnalysisPropertyUnoperator_                                                                                      , &amp;
          &amp;                                                  outputAnalysisWeightOperator_                                                                                          , &amp;
          &amp;                                                  outputAnalysisDistributionOperator_                                                                                    , &amp;
          &amp;                                                  galacticFilterAll_                                                                                                     , &amp;
          &amp;                                                  outputTimes_                                                                                                           , &amp;
          &amp;                                                  outputAnalysisCovarianceModelPoisson                                                                                   , &amp;
          &amp;                          likelihoodNormalize    =likelihoodNormalize                                                                                                    , &amp;
          &amp;                          targetData_            =outputAnalysisTargetData_                                                                                                &amp;
          &amp;                         )
        </constructor>
       </referenceConstruct>
       !!]
    type is (outputAnalysisMeanFunction1D   )
       outputAnalysisTargetData_=outputAnalysisTargetDataStandard(                                                                   &
          &                                                       xAxisLabel      =var_str('$M_\mathrm{halo}/\mathrm{M}_\odot$'   ), &
          &                                                       yAxisLabel      =var_str('$\log_{10}(M_\star/\mathrm{M}_\odot)$'), &
          &                                                       xAxisIsLog      =.true.                                          , &
          &                                                       yAxisIsLog      =.false.                                         , &
          &                                                       targetLabel     =var_str('Leauthaud et al. (2012)'              ), &
          &                                                       valueTarget     =massStellarLogarithmicTarget                    , &
          &                                                       covarianceTarget=massStellarLogarithmicCovarianceTarget            &
          &                                                      )
       !![
       <referenceConstruct isResult="yes" object="outputAnalysis_">
        <constructor>
         outputAnalysisMeanFunction1D   (                                                                                                                                   &amp;
          &amp;                                               analysisLabel                                                                                               , &amp;
          &amp;                                               var_str('Stellar-halo mass relation for $')//redshiftMinimumLabel//' \le z &lt; '//redshiftMaximumLabel//'$', &amp;
          &amp;                                               var_str('massHalo'                             )                                                            , &amp;
          &amp;                                               var_str('Halo mass'                            )                                                            , &amp;
          &amp;                                               var_str('M☉'                                   )                                                            , &amp;
          &amp;                                               var_str('solMass'                              )                                                            , &amp;
          &amp;                                               .false.                                                                                                     , &amp;
          &amp;                                               massSolar                                                                                                   , &amp;
          &amp;                                               weightPropertyLabel                                                                                         , &amp;
          &amp;                                               weightPropertyDescription                                                                                   , &amp;
          &amp;                                               var_str(' '                                    )                                                            , &amp;
          &amp;                                               var_str(' '                                    )                                                            , &amp;
          &amp;                                               .false.                                                                                                     , &amp;
          &amp;                                               0.0d0                                                                                                       , &amp;
          &amp;                                               massHalo                                                                                                    , &amp;
          &amp;                                               0_c_size_t                                                                                                  , &amp;
          &amp;                                               outputWeight                                                                                                , &amp;
          &amp;                                               nodePropertyExtractor_                                                                                      , &amp;
          &amp;                                               outputAnalysisWeightPropertyExtractor_                                                                      , &amp;
          &amp;                                               outputAnalysisPropertyOperator_                                                                             , &amp;
          &amp;                                               outputAnalysisWeightPropertyOperator_                                                                       , &amp;
          &amp;                                               outputAnalysisPropertyUnoperator_                                                                           , &amp;
          &amp;                                               outputAnalysisWeightOperator_                                                                               , &amp;
          &amp;                                               outputAnalysisDistributionOperator_                                                                         , &amp;
          &amp;                                               galacticFilterAll_                                                                                          , &amp;
          &amp;                                               outputTimes_                                                                                                , &amp;
          &amp;                                               outputAnalysisCovarianceModelPoisson                                                                        , &amp;
          &amp;                          likelihoodNormalize =likelihoodNormalize                                                                                         , &amp;
          &amp;                          targetData_         =outputAnalysisTargetData_                                                                                     &amp;
          &amp;                         )
        </constructor>
       </referenceConstruct>
       !!]
    end select
    ! Clean up.
    !![
    <objectDestructor name="surveyGeometry_"                                          />
    <objectDestructor name="cosmologyParametersData"                                  />
    <objectDestructor name="cosmologyFunctionsData"                                   />
    <objectDestructor name="galacticFilterStellarMass_"                               />
    <objectDestructor name="galacticFilterHaloIsolated_"                              />
    <objectDestructor name="galacticFilterAll_"                                       />
    <objectDestructor name="outputAnalysisDistributionOperator_"                      />
    <objectDestructor name="outputAnalysisWeightOperator_"                            />
    <objectDestructor name="outputAnalysisPropertyOperatorLog10_"                     />
    <objectDestructor name="outputAnalysisPropertyOperatorSystematicPolynomial_"      />
    <objectDestructor name="outputAnalysisPropertyOperator_"                          />
    <objectDestructor name="outputAnalysisWeightPropertyOperatorCsmlgyLmnstyDstnc_"   />
    <objectDestructor name="outputAnalysisWeightPropertyOperatorSystematicPolynomial_"/>
    <objectDestructor name="outputAnalysisWeightPropertyOperatorLog10_"               />
    <objectDestructor name="outputAnalysisWeightPropertyOperatorLog10Second_"         />
    <objectDestructor name="outputAnalysisWeightPropertyOperatorAntiLog10_"           />
    <objectDestructor name="outputAnalysisWeightPropertyOperator_"                    />
    <objectDestructor name="outputAnalysisPropertyUnoperator_"                        />
    <objectDestructor name="outputAnalysisWeightPropertyExtractor_"                   />
    <objectDestructor name="virialDensityContrastDefinition_"                         />
    <objectDestructor name="nodePropertyExtractor_"                                   />
    <objectDestructor name="outputAnalysisWeightPropertyOperatorIMF_"                 />
    <objectDestructor name="initialMassFunctionData"                                  />
    !!]
    nullify(propertyOperatorsMassHalo_)
    nullify(propertyOperators_        )
    nullify(filters_                  )
    return
  end function stellarVsHaloMassRelationLeauthaud2012ConstructorInternal

  subroutine stellarVsHaloMassRelationLeauthaud2012Analyze(self,node,iOutput)
    !!{RST
    Implement a stellarVsHaloMassRelationLeauthaud2012 output analysis.
    !!}
    implicit none
    class  (outputAnalysisStellarVsHaloMassRelationLeauthaud2012), intent(inout) :: self
    type   (treeNode                                            ), intent(inout) :: node
    integer(c_size_t                                            ), intent(in   ) :: iOutput

    call self%outputAnalysis_%analyze(node,iOutput)
    return
  end subroutine stellarVsHaloMassRelationLeauthaud2012Analyze

  subroutine stellarVsHaloMassRelationLeauthaud2012Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`outputAnalysisStellarVsHaloMassRelationLeauthaud2012` output analysis class.
    !!}
    implicit none
    type(outputAnalysisStellarVsHaloMassRelationLeauthaud2012), intent(inout) :: self

    !![
    <objectDestructor name="self%outputAnalysis_"       />
    <objectDestructor name="self%cosmologyParameters_"  />
    <objectDestructor name="self%cosmologyFunctions_"   />
    <objectDestructor name="self%darkMatterProfileDMO_" />
    <objectDestructor name="self%virialDensityContrast_"/>
    <objectDestructor name="self%outputTimes_"          />
    <objectDestructor name="self%initialMassFunction_"  />
    <objectDestructor name="self%stellarAstrophysics_"  />
    <objectDestructor name="self%stellarFeedback_"      />
    <objectDestructor name="self%supernovaeTypeIa_"     />
    !!]
    return
  end subroutine stellarVsHaloMassRelationLeauthaud2012Destructor

  subroutine stellarVsHaloMassRelationLeauthaud2012Reduce(self,reduced)
    !!{RST
    Implement reduction for the ``stellarVsHaloMassRelationLeauthaud2012`` output analysis class.
    !!}
    use :: Error             , only : Error_Report
    use :: ISO_Varying_String, only : char
    implicit none
    class(outputAnalysisStellarVsHaloMassRelationLeauthaud2012), intent(inout) :: self
    class(outputAnalysisClass                                 ), intent(inout) :: reduced

    select type (reduced)
    class is (outputAnalysisStellarVsHaloMassRelationLeauthaud2012)
       call self%outputAnalysis_%reduce(reduced%outputAnalysis_)
    class default
       call Error_Report('object is not of [outputAnalysisStellarVsHaloMassRelationLeauthaud2012] class, but of ['//char(reduced%objectType())//'] class'//{introspection:location})
    end select
    return
  end subroutine stellarVsHaloMassRelationLeauthaud2012Reduce

  subroutine stellarVsHaloMassRelationLeauthaud2012Finalize(self,groupName)
    !!{RST
    Implement a ``stellarVsHaloMassRelationLeauthaud2012`` output analysis finalization.
    !!}
    use :: Output_Analysis_Utilities, only : Output_Analysis_Log_Likelihood_Write
    implicit none
    class(outputAnalysisStellarVsHaloMassRelationLeauthaud2012), intent(inout)           :: self
    type (varying_string                                      ), intent(in   ), optional :: groupName

    call self%outputAnalysis_%finalize(groupName)
    ! Overwrite the log-likelihood - this allows us to handle cases where the model is zero everywhere.
    call Output_Analysis_Log_Likelihood_Write(self%analysisLabel,self%logLikelihood(),groupName)
    return
  end subroutine stellarVsHaloMassRelationLeauthaud2012Finalize

  double precision function stellarVsHaloMassRelationLeauthaud2012LogLikelihood(self) result(logLikelihood)
    !!{RST
    Return the log-likelihood of a ``stellarVsHaloMassRelationLeauthaud2012`` output analysis.
    !!}
    use :: Output_Analysis_Utilities, only : Output_Analysis_Log_Likelihood_Relation
    implicit none
    class           (outputAnalysisStellarVsHaloMassRelationLeauthaud2012), intent(inout)                 :: self
    double precision                                                      , parameter                     :: massStellarLogarithmicTiny      =1.0d-3
    double precision                                                      , allocatable  , dimension(:,:) :: massStellarLogarithmicCovariance, massStellarLogarithmicCovarianceTarget
    double precision                                                      , allocatable  , dimension(:  ) :: massStellarLogarithmic          , massStellarLogarithmicTarget
    integer                                                                                               :: i

    select type (outputAnalysis_ => self%outputAnalysis_)
    class is (outputAnalysisMeanFunction1D   )
       ! Retrieve the results of the analysis.
       call outputAnalysis_%results(   meanValue=massStellarLogarithmic,   meanCovariance=massStellarLogarithmicCovariance)
       allocate(massStellarLogarithmicTarget          ,source=self%massStellarLogarithmicTarget          )
       allocate(massStellarLogarithmicCovarianceTarget,source=self%massStellarLogarithmicCovarianceTarget)
    class is (outputAnalysisScatterFunction1D)
       ! Retrieve the results of the analysis.
       call outputAnalysis_%results(scatterValue=massStellarLogarithmic,scatterCovariance=massStellarLogarithmicCovariance)
       allocate(massStellarLogarithmicTarget          ,mold  =self%massStellarLogarithmicTarget          )
       allocate(massStellarLogarithmicCovarianceTarget,mold  =self%massStellarLogarithmicCovarianceTarget)
       massStellarLogarithmicCovarianceTarget=0.0d0
       do i=1,size(massStellarLogarithmicTarget)
          massStellarLogarithmicTarget          (i  )=0.16d0
          massStellarLogarithmicCovarianceTarget(i,i)=0.04d0**2
       end do
    class default
       logLikelihood=+outputAnalysis_%logLikelihood()
       return
    end select
    logLikelihood=Output_Analysis_Log_Likelihood_Relation(massStellarLogarithmic,massStellarLogarithmicCovariance,massStellarLogarithmicTarget,massStellarLogarithmicCovarianceTarget,self%likelihoodBins,.false.,massStellarLogarithmicTiny,self%likelihoodNormalize)
    return
  end function stellarVsHaloMassRelationLeauthaud2012LogLikelihood
