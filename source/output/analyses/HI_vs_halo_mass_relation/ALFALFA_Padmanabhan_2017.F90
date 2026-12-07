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
  Implements an HI vs halo mass relation analysis class.
  !!}

  use, intrinsic :: ISO_C_Binding           , only : c_size_t
  use            :: Dark_Matter_Profiles_DMO, only : darkMatterProfileDMOClass

  !![
  <outputAnalysis name="outputAnalysisHIVsHaloMassRelationPadmanabhan2017" docformat="rst">
   <description>
   Computes the HI gas mass to dark matter halo mass relation for comparison with the :cite:t:`padmanabhan_halo_2017` ALFALFA observational constraints, with systematic and random error polynomial coefficients and optional single-bin likelihood evaluation.
   </description>
   <allowedParameters>
    <object name="darkMatterProfileDMO"           source="parameters"/>
    <object name="cosmologyParameters"            source="parameters"/>
    <object name="cosmologyFunctions"             source="parameters"/>
    <object name="darkMatterHaloScale"            source="parameters"/>
    <object name="darkMatterProfileConcentration" source="parameters"/>
    <object name="darkMatterProfileShape"         source="parameters"/>
   </allowedParameters>
  </outputAnalysis>
  !!]
  type, extends(outputAnalysisMeanFunction1D) :: outputAnalysisHIVsHaloMassRelationPadmanabhan2017
     !!{RST
     An HI vs halo mass relation output analysis class.
     !!}
     private
     class           (cosmologyParametersClass         ), pointer                     :: cosmologyParameters_                 => null()
     class           (cosmologyFunctionsClass          ), pointer                     :: cosmologyFunctions_                  => null()
     class           (outputAnalysisMolecularRatioClass), pointer                     :: outputAnalysisMolecularRatio_        => null()
     class           (virialDensityContrastClass       ), pointer                     :: virialDensityContrast_               => null()
     class           (darkMatterProfileDMOClass        ), pointer                     :: darkMatterProfileDMO_                => null()
     double precision                                   , allocatable  , dimension(:) :: systematicErrorPolynomialCoefficient
     integer         (c_size_t                         )                              :: likelihoodBin
     double precision                                                                 :: uncertaintySystematic
   contains
     final     ::                  hiVsHaloMassRelationPadmanabhan2017Destructor
     procedure :: logLikelihood => hiVsHaloMassRelationPadmanabhan2017LogLikelihood
  end type outputAnalysisHIVsHaloMassRelationPadmanabhan2017
  
  interface outputAnalysisHIVsHaloMassRelationPadmanabhan2017
     !!{RST
     Constructors for the :galacticus-class:`outputAnalysisHIVsHaloMassRelationPadmanabhan2017` output analysis class.
     !!}
     module procedure hiVsHaloMassRelationPadmanabhan2017ConstructorParameters
     module procedure hiVsHaloMassRelationPadmanabhan2017ConstructorInternal
  end interface outputAnalysisHIVsHaloMassRelationPadmanabhan2017

contains

  function hiVsHaloMassRelationPadmanabhan2017ConstructorParameters(parameters) result (self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisHIVsHaloMassRelationPadmanabhan2017` output analysis class which takes a parameter set as input.
    !!}
    use :: Cosmology_Functions             , only : cosmologyFunctions                                      , cosmologyFunctionsClass
    use :: Cosmology_Parameters            , only : cosmologyParameters                                     , cosmologyParametersClass
    use :: Functions_Global                , only : Virial_Density_Contrast_Percolation_Objects_Constructor_
    use :: Input_Parameters                , only : inputParameter                                          , inputParameters
    use :: Output_Analysis_Molecular_Ratios, only : outputAnalysisMolecularRatio                            , outputAnalysisMolecularRatioClass
    implicit none
    type            (outputAnalysisHIVsHaloMassRelationPadmanabhan2017)                              :: self
    type            (inputParameters                                  ), intent(inout)               :: parameters
    double precision                                                   , allocatable  , dimension(:) :: systematicErrorPolynomialCoefficient
    class           (cosmologyFunctionsClass                          ), pointer                     :: cosmologyFunctions_
    class           (outputTimesClass                                 ), pointer                     :: outputTimes_
    class           (cosmologyParametersClass                         ), pointer                     :: cosmologyParameters_
    class           (virialDensityContrastClass                       ), pointer                     :: virialDensityContrast_
    class           (outputAnalysisMolecularRatioClass                ), pointer                     :: outputAnalysisMolecularRatio_
    class           (darkMatterProfileDMOClass                        ), pointer                     :: darkMatterProfileDMO_
    class           (*                                                ), pointer                     :: percolationObjects_
    integer         (c_size_t                                         )                              :: likelihoodBin
    double precision                                                                                 :: uncertaintySystematic

    ! Check and read parameters.
    if (parameters%isPresent('systematicErrorPolynomialCoefficient')) then
       allocate(systematicErrorPolynomialCoefficient(parameters%count('systematicErrorPolynomialCoefficient')))
    else
       allocate(systematicErrorPolynomialCoefficient(1                                                      ))
    end if
    !![
    <inputParameter docformat="rst">
      <name>systematicErrorPolynomialCoefficient</name>
      <source>parameters</source>
      <variable>systematicErrorPolynomialCoefficient</variable>
      <defaultValue>[0.0d0]</defaultValue>
      <description>
      The coefficients of the systematic error polynomial for HI vs halo mass relation.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>likelihoodBin</name>
      <source>parameters</source>
      <defaultValue>0_c_size_t</defaultValue>
      <description>
      If :math:`&gt;0` then use only the mass bin given by this value in the likelihood calculation.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>uncertaintySystematic</name>
      <source>parameters</source>
      <defaultValue>0.2d0</defaultValue>
      <description>
      A systematic uncertainty (in dex) in the mean :math:`M_\mathrm{HI}(M_\mathrm{halo})` relation, added in quadrature,
      independently in each bin, to the covariance of the target. The covariance propagated from the uncertainties of the fit
      parameters allows only those departures from the relation which a change of the fit parameters can produce, and is
      small (:math:`\approx 0.05`--:math:`0.07` dex between :math:`10^{11}` and :math:`10^{12}\mathrm{M}_\odot`). The fits
      of the same functional form to different data by :cite:t:`padmanabhan_constraining_2017` and
      :cite:t:`padmanabhan_halo_2017` differ by :math:`0.2`--:math:`0.3` dex at these masses, which sets the default value.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyParameters"          name="cosmologyParameters_"          source="parameters"/>
    <objectBuilder class="cosmologyFunctions"           name="cosmologyFunctions_"           source="parameters"/>
    <objectBuilder class="outputTimes"                  name="outputTimes_"                  source="parameters"/>
    <objectBuilder class="outputAnalysisMolecularRatio" name="outputAnalysisMolecularRatio_" source="parameters"/>
    <objectBuilder class="darkMatterProfileDMO"         name="darkMatterProfileDMO_"         source="parameters"/>
    <objectBuilder class="virialDensityContrast"        name="virialDensityContrast_"        source="parameters"/>
    !!]
    percolationObjects_ => Virial_Density_Contrast_Percolation_Objects_Constructor_(parameters)
    self                =  outputAnalysisHIVsHaloMassRelationPadmanabhan2017(likelihoodBin,uncertaintySystematic,systematicErrorPolynomialCoefficient,darkMatterProfileDMO_,cosmologyParameters_,cosmologyFunctions_,virialDensityContrast_,outputAnalysisMolecularRatio_,outputTimes_,percolationObjects_)
    !![
    <inputParametersValidate source="parameters" extraAllowedNames="tolerateDefinitionConversionFailure"/>
    <objectDestructor name="cosmologyParameters_"         />
    <objectDestructor name="cosmologyFunctions_"          />
    <objectDestructor name="outputTimes_"                 />
    <objectDestructor name="darkMatterProfileDMO_"        />
    <objectDestructor name="outputAnalysisMolecularRatio_"/>
    <objectDestructor name="virialDensityContrast_"       />
    !!]
    return
  end function hiVsHaloMassRelationPadmanabhan2017ConstructorParameters

  function hiVsHaloMassRelationPadmanabhan2017ConstructorInternal(likelihoodBin,uncertaintySystematic,systematicErrorPolynomialCoefficient,darkMatterProfileDMO_,cosmologyParameters_,cosmologyFunctions_,virialDensityContrast_,outputAnalysisMolecularRatio_,outputTimes_,percolationObjects_) result (self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisHIVsHaloMassRelationPadmanabhan2017` output analysis class for internal use.
    !!}
    use :: Cosmology_Functions                   , only : cosmologyFunctionsClass                           , cosmologyFunctionsMatterLambda
    use :: Cosmology_Parameters                  , only : cosmologyParametersClass                          , cosmologyParametersSimple                      , hubbleUnitsLittleH
    use :: Dark_Matter_Halo_Scales               , only : darkMatterHaloScaleVirialDensityContrastDefinition
    use :: Galactic_Filters                      , only : filterList                                        , galacticFilterAll                              , galacticFilterHaloIsolated                     , galacticFilterISMMass
    use :: Error                                 , only : Error_Report
    use :: Galacticus_Nodes                      , only : nodeComponentBasic                                , treeNode
    use :: Geometry_Surveys                      , only : surveyGeometryMartin2010ALFALFA
    use :: ISO_Varying_String                    , only : var_str
    use :: Node_Property_Extractors              , only : nodePropertyExtractorMassHalo                     , nodePropertyExtractorMassISM
    use :: Numerical_Constants_Astronomical      , only : massSolar
    use :: Numerical_Ranges                      , only : Make_Range                                        , rangeTypeLinear
    use :: Output_Analyses_Options               , only : outputAnalysisCovarianceModelBinomial
    use :: Output_Analysis_Target_Data           , only : outputAnalysisTargetDataStandard
    use :: Output_Analysis_Distribution_Operators, only : outputAnalysisDistributionOperatorIdentity
    use :: Output_Analysis_Molecular_Ratios      , only : outputAnalysisMolecularRatioClass
    use :: Output_Analysis_Property_Operators    , only : outputAnalysisPropertyOperatorAntiLog10           , outputAnalysisPropertyOperatorCsmlgyLmnstyDstnc, outputAnalysisPropertyOperatorFilterHighPass   , outputAnalysisPropertyOperatorHIMass, &
          &                                               outputAnalysisPropertyOperatorLog10               , outputAnalysisPropertyOperatorSequence         , outputAnalysisPropertyOperatorSystematicPolynomial, propertyOperatorList
    use :: Output_Analysis_Utilities             , only : Output_Analysis_Output_Weight_Survey_Volume
    use :: Output_Analysis_Weight_Operators      , only : outputAnalysisWeightOperatorIdentity
    use :: Output_Times                          , only : outputTimesClass
    use :: Virial_Density_Contrast               , only : virialDensityContrastBryanNorman1998              , virialDensityContrastPercolation
    implicit none
    type            (outputAnalysisHIVsHaloMassRelationPadmanabhan2017 )                                :: self
    integer         (c_size_t                                          ), intent(in   )                 :: likelihoodBin
    double precision                                                    , intent(in   )                 :: uncertaintySystematic
    double precision                                                    , intent(in   ), dimension(:  ) :: systematicErrorPolynomialCoefficient
    class           (cosmologyParametersClass                          ), intent(inout), target         :: cosmologyParameters_
    class           (cosmologyFunctionsClass                           ), intent(inout), target         :: cosmologyFunctions_
    class           (virialDensityContrastClass                        ), intent(in   ), target         :: virialDensityContrast_
    class           (outputTimesClass                                  ), intent(inout), target         :: outputTimes_
    class           (outputAnalysisMolecularRatioClass                 ), intent(in   ), target         :: outputAnalysisMolecularRatio_
    class           (darkMatterProfileDMOClass                         ), intent(inout), target         :: darkMatterProfileDMO_
    class           (*                                                 ), intent(in   ), target         :: percolationObjects_
    integer         (c_size_t                                          ), parameter                     :: massHaloCount                                         =26
    double precision                                                    , parameter                     :: massHaloMinimum                                       = 1.0d10, massHaloMaximum                                     =1.0d15
    integer                                                             , parameter                     :: covarianceBinomialBinsPerDecade                       =10
    double precision                                                    , parameter                     :: covarianceBinomialMassHaloMinimum                     = 1.0d08        , covarianceBinomialMassHaloMaximum           =1.0d16
    double precision                                                    , allocatable  , dimension(:  ) :: massHalo                                                              , massHILogarithmicTarget                              , &
         &                                                                                                 massHaloLogarithmic
    double precision                                                    , allocatable  , dimension(:,:) :: outputWeight                                                          , massHILogarithmicCovarianceTarget
    type            (galacticFilterISMMass                             ), pointer                       :: galacticFilterISMMass_
    type            (galacticFilterHaloIsolated                        ), pointer                       :: galacticFilterHaloIsolated_
    type            (galacticFilterAll                                 ), pointer                       :: galacticFilterAll_
    type            (filterList                                        ), pointer                       :: filters_
    type            (outputAnalysisDistributionOperatorIdentity        ), pointer                       :: outputAnalysisDistributionOperator_
    type            (outputAnalysisWeightOperatorIdentity              ), pointer                       :: outputAnalysisWeightOperator_
    type            (outputAnalysisPropertyOperatorHIMass              ), pointer                       :: outputAnalysisWeightPropertyOperatorHIMass_
    type            (outputAnalysisPropertyOperatorLog10               ), pointer                       :: outputAnalysisPropertyOperator_                                      , outputAnalysisWeightPropertyOperatorLog10_            , &
         &                                                                                                 outputAnalysisWeightPropertyOperatorLog10Second_
    type            (outputAnalysisPropertyOperatorAntiLog10           ), pointer                       :: outputAnalysisPropertyUnoperator_                                    , outputAnalysisWeightPropertyOperatorAntiLog10_
    type            (outputAnalysisPropertyOperatorSequence            ), pointer                       :: outputAnalysisWeightPropertyOperator_
    type            (outputAnalysisPropertyOperatorCsmlgyLmnstyDstnc   ), pointer                       :: outputAnalysisWeightPropertyOperatorCsmlgyLmnstyDstnc_
    type            (outputAnalysisPropertyOperatorSystematicPolynomial   ), pointer                       :: outputAnalysisWeightPropertyOperatorSystematicPolynomial_
    type            (outputAnalysisPropertyOperatorFilterHighPass      ), pointer                       :: outputAnalysisWeightPropertyOperatorFilterHighPass_
    type            (nodePropertyExtractorMassHalo                     ), pointer                       :: nodePropertyExtractor_
    type            (nodePropertyExtractorMassISM                      ), pointer                       :: outputAnalysisWeightPropertyExtractor_
    type            (propertyOperatorList                              ), pointer                       :: propertyOperators_
    type            (cosmologyParametersSimple                         ), pointer                       :: cosmologyParametersData
    type            (cosmologyFunctionsMatterLambda                    ), pointer                       :: cosmologyFunctionsData
    type            (virialDensityContrastPercolation                  ), pointer                       :: virialDensityContrastDefinition_
    type            (virialDensityContrastBryanNorman1998              ), pointer                       :: virialDensityContrastData
    type            (darkMatterHaloScaleVirialDensityContrastDefinition), pointer                       :: darkMatterHaloScaleData
    type            (surveyGeometryMartin2010ALFALFA                   ), pointer                       :: surveyGeometry_
    type            (treeNode                                          ), pointer                       :: nodeWork
    class           (nodeComponentBasic                                ), pointer                       :: basicWork
    double precision                                                    , parameter                     :: errorPolynomialZeroPoint                              =10.0d00
    double precision                                                    , parameter                     :: massHILimit                                           = 1.0d06
    logical                                                             , parameter                     :: likelihoodNormalize                                   =.false.
    ! Best-fit parameters, and their uncertainties, from Table 3 of Padmanabhan, Refregier & Amara (2017). That work omits the
    ! upper cut-off in virial velocity, v_c1, used in earlier fits, as those found it to be very large (∼10⁴ km/s).
    double precision                                                    , parameter                     :: alphaFit                                              =+0.09d0       , betaFit                                      =-0.58d0, &
         &                                                                                                 log10Velocity0Fit                                     =+1.56d0       , massReferenceFit                             =+1.0d11, &
         &                                                                                                 errorAlphaFit                                         =+0.01d0       , errorBetaFit                                 =+0.06d0, &
         &                                                                                                 errorLog10Velocity0Fit                                =+0.04d0
    ! Primordial helium mass fraction of the cosmological model used by Padmanabhan, Refregier & Amara (2017). (This is not given
    ! in that paper, which takes its cosmological model from Padmanabhan, Choudhury & Refregier (2016), where it is stated.)
    double precision                                                    , parameter                     :: heliumByMassPrimordialData                            =+0.24d0
    integer                                                             , parameter                     :: countParameters                                       =3
    double precision                                                    , dimension(countParameters   ) :: errorParameters
    double precision                                                    , allocatable  , dimension(:,:) :: jacobian
    double precision                                                                                    :: velocityVirial                                                       , fractionHydrogenCosmic                               , &
         &                                                                                                 velocity0Fit
    integer         (c_size_t                                          )                                :: iBin                                                                  , jBin
    type            (outputAnalysisTargetDataStandard)                              :: outputAnalysisTargetData_
    !![
    <constructorAssign variables="systematicErrorPolynomialCoefficient, *cosmologyParameters_, *cosmologyFunctions_, *darkMatterProfileDMO_, *virialDensityContrast_, *outputAnalysisMolecularRatio_"/>
    !!]
    
    ! Construct survey geometry.
    allocate(surveyGeometry_)
    !![
    <referenceConstruct object="surveyGeometry_" constructor="surveyGeometryMartin2010ALFALFA(cosmologyParameters_)"/>
    !!]
    ! Create output time weights.
    allocate(outputWeight(massHaloCount,outputTimes_%count()))
    outputWeight(1,:)=Output_Analysis_Output_Weight_Survey_Volume(surveyGeometry_,cosmologyFunctions_,outputTimes_,massHILimit,allowSingleEpoch=.true.)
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
         &amp;                       OmegaMatter    = 0.28100d0, &amp;
         &amp;                       OmegaDarkEnergy= 0.71900d0, &amp;
         &amp;                       HubbleConstant =71.00000d0, &amp;
         &amp;                       temperatureCMB = 2.72548d0, &amp;
         &amp;                       OmegaBaryon    = 0.04620d0  &amp;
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
    ! Create bins in halo mass.
    massHaloLogarithmic=Make_Range(log10(massHaloMinimum),log10(massHaloMaximum),int(massHaloCount),rangeType=rangeTypeLinear)
    massHalo           =10.0d0**massHaloLogarithmic
    ! Build a filter which select central galaxies with HI mass above some coarse lower limit suitable for this sample.
    allocate(galacticFilterISMMass_          )
    allocate(galacticFilterHaloIsolated_     )
    allocate(galacticFilterAll_              )
    allocate(filters_                        )
    allocate(filters_                   %next)
    filters_     %filter_ => galacticFilterHaloIsolated_
    filters_%next%filter_ => galacticFilterISMMass_
    !![
    <referenceConstruct object="galacticFilterISMMass_"      constructor="galacticFilterISMMass      (massThreshold=1.0d4   )"/>
    <referenceConstruct object="galacticFilterHaloIsolated_" constructor="galacticFilterHaloIsolated (                      )"/>
    <referenceConstruct object="galacticFilterAll_"          constructor="galacticFilterAll          (              filters_)"/>
    !!]
    ! Build identity distribution operator.
    allocate(outputAnalysisDistributionOperator_                   )
    !![
    <referenceConstruct object="outputAnalysisDistributionOperator_"                    constructor="outputAnalysisDistributionOperatorIdentity            (                                                                                  )"/>
    !!]
    ! Build identity weight operator.
    allocate(outputAnalysisWeightOperator_                         )
    !![
    <referenceConstruct object="outputAnalysisWeightOperator_"                          constructor="outputAnalysisWeightOperatorIdentity                  (                                                                                  )"/>
    !!]
    ! Build log10() property operator.
    allocate(outputAnalysisPropertyOperator_                       )
    !![
    <referenceConstruct object="outputAnalysisPropertyOperator_"                        constructor="outputAnalysisPropertyOperatorLog10                   (                                                                                  )"/>
    !!]
    ! Build a sequence (HI mass, log10, polynomial systematic, anti-log10, cosmological luminosity distance, high-pass filter) of weight property operators.
    allocate(outputAnalysisWeightPropertyOperatorFilterHighPass_)
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorFilterHighPass_"    constructor="outputAnalysisPropertyOperatorFilterHighPass          (log10(massHILimit)                                                                )"/>
    !!]
    allocate(outputAnalysisWeightPropertyOperatorCsmlgyLmnstyDstnc_)
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorCsmlgyLmnstyDstnc_" constructor="outputAnalysisPropertyOperatorCsmlgyLmnstyDstnc       (cosmologyFunctions_          ,cosmologyFunctionsData              ,outputTimes_   )"/>
    !!]
    allocate(outputAnalysisWeightPropertyOperatorSystematicPolynomial_)
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorSystematicPolynomial_" constructor="outputAnalysisPropertyOperatorSystematicPolynomial       (errorPolynomialZeroPoint     ,systematicErrorPolynomialCoefficient                )"/>
    !!]
    allocate(outputAnalysisWeightPropertyOperatorHIMass_           )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorHIMass_"            constructor="outputAnalysisPropertyOperatorHIMass                  (outputAnalysisMolecularRatio_                                                     )"/>
    !!]
    allocate(outputAnalysisWeightPropertyOperatorLog10_            )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorLog10_"             constructor="outputAnalysisPropertyOperatorLog10                   (                                                                                  )"/>
    !!]
    allocate(outputAnalysisWeightPropertyOperatorLog10Second_      )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorLog10Second_"       constructor="outputAnalysisPropertyOperatorLog10                   (                                                                                  )"/>
    !!]
    allocate(outputAnalysisWeightPropertyOperatorAntiLog10_        )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperatorAntiLog10_"         constructor="outputAnalysisPropertyOperatorAntiLog10               (                                                                                  )"/>
    !!]
    allocate(propertyOperators_                              )
    allocate(propertyOperators_%next                         )
    allocate(propertyOperators_%next%next                    )
    allocate(propertyOperators_%next%next%next               )
    allocate(propertyOperators_%next%next%next%next          )
    allocate(propertyOperators_%next%next%next%next%next     )
    allocate(propertyOperators_%next%next%next%next%next%next)
    propertyOperators_                              %operator_ => outputAnalysisWeightPropertyOperatorHIMass_
    propertyOperators_%next                         %operator_ => outputAnalysisWeightPropertyOperatorLog10_
    propertyOperators_%next%next                    %operator_ => outputAnalysisWeightPropertyOperatorSystematicPolynomial_
    propertyOperators_%next%next%next               %operator_ => outputAnalysisWeightPropertyOperatorAntiLog10_
    propertyOperators_%next%next%next%next          %operator_ => outputAnalysisWeightPropertyOperatorCsmlgyLmnstyDstnc_
    propertyOperators_%next%next%next%next%next     %operator_ => outputAnalysisWeightPropertyOperatorLog10Second_
    propertyOperators_%next%next%next%next%next%next%operator_ => outputAnalysisWeightPropertyOperatorFilterHighPass_
    allocate(outputAnalysisWeightPropertyOperator_                 )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyOperator_"                  constructor="outputAnalysisPropertyOperatorSequence                (propertyOperators_                                                                                                             )"/>
    !!]
    ! Build anti-log10() property operator.
    allocate(outputAnalysisPropertyUnoperator_                     )
    !![
    <referenceConstruct object="outputAnalysisPropertyUnoperator_"                      constructor="outputAnalysisPropertyOperatorAntiLog10               (                                                                                                                               )"/>
    !!]
    ! Create an HI mass weight property extractor.
    allocate(outputAnalysisWeightPropertyExtractor_                )
    !![
    <referenceConstruct object="outputAnalysisWeightPropertyExtractor_"                 constructor="nodePropertyExtractorMassISM                          (                                                                                                                               )"/>
    !!]
    ! Create a halo mass weight property extractor. The virial density contrast is chosen to equal that expected for a
    ! friends-of-friends algorithm with linking length parameter b=0.2 since that is what was used by Sheth, Mo & Tormen (2001) in
    ! their original calibration of their halo mass function (as used by Padmanabhan & Refregier 2017).
    allocate(virialDensityContrastDefinition_                                )
    !![
    <referenceConstruct object="virialDensityContrastDefinition_"                       constructor="virialDensityContrastPercolation                      (0.2d0                        ,cosmologyFunctions_       ,percolationObjects_                                                  )"/>
    !!]
    allocate(nodePropertyExtractor_                       )
    !![
    <referenceConstruct object="nodePropertyExtractor_"                                 constructor="nodePropertyExtractorMassHalo                         (.false.,cosmologyFunctions_,cosmologyParameters_,darkMatterProfileDMO_,virialDensityContrast_,virialDensityContrastDefinition_)"/>
    !!]
    ! Create a halo scale object from which to compute virial velocities. Padmanabhan & Refrigier use the Bryan & Norman (1998)
    ! virial density contrast definition. However (Padmanabhan, private communication), they assume it gives the density contrast
    ! relative to mean density, instead of critical density (as was used by Bryan & Norman). This means that virial velocities are
    ! lower by a factor Ωₘ^⅙ than they should be. We explicitly account for this factor when computing virial velocity below.
    allocate(virialDensityContrastData                             )
    !![
    <referenceConstruct object="virialDensityContrastData"                              constructor="virialDensityContrastBryanNorman1998                  (.false.,cosmologyParametersData      ,cosmologyFunctionsData                              )"/>
    !!]
    allocate(darkMatterHaloScaleData)
    !![
    <referenceConstruct object="darkMatterHaloScaleData"                                constructor="darkMatterHaloScaleVirialDensityContrastDefinition    (       cosmologyParametersData      ,cosmologyFunctionsData    ,virialDensityContrastData)"/>
    !!]
    ! Generate the target dataset.
    allocate(massHILogarithmicTarget          (massHaloCount              ))
    allocate(massHILogarithmicCovarianceTarget(massHaloCount,massHaloCount))
    nodeWork  => treeNode      (                 )
    basicWork => nodeWork%basic(autoCreate=.true.)
    call basicWork%timeSet            (cosmologyFunctionsData%cosmicTime(expansionFactor=1.0d0))
    call basicWork%timeLastIsolatedSet(cosmologyFunctionsData%cosmicTime(expansionFactor=1.0d0))
    ! The cosmic hydrogen fraction, f_H,c = (1-Yₚ) Ω_b/Ω_m, as defined by Padmanabhan, Choudhury & Refregier (2016).
    fractionHydrogenCosmic           =+(1.0d0-heliumByMassPrimordialData)      &
         &                            *cosmologyParametersData%OmegaBaryon() &
         &                            /cosmologyParametersData%OmegaMatter()
    velocity0Fit                     =+10.0d0**log10Velocity0Fit
    allocate(jacobian(massHaloCount,countParameters))
    do iBin=1,massHaloCount
       call basicWork%massSet(massHalo(iBin))
       ! Reset memoized calculations of the halo scale: the work node keeps its unique ID as its mass changes, so would
       ! otherwise be given the virial velocity computed for the first bin.
       call darkMatterHaloScaleData%calculationReset(nodeWork,nodeWork%uniqueID())
       ! Compute virial velocity, including the extra factor of Ωₘ^⅙ to correct for incorrect definition of virial density
       ! contrast used by Padmanabhan & Refrigier (2017).
       velocityVirial               =+darkMatterHaloScaleData%velocityVirial(nodeWork)                &
            &                        *cosmologyParametersData%OmegaMatter   (        )**(1.0d0/6.0d0)
       massHILogarithmicTarget(iBin)=+alphaFit                                                       &
            &                        *fractionHydrogenCosmic                                         &
            &                        *  massHalo(iBin)                                               &
            &                        *(                                                              &
            &                          +  massHalo(iBin)                                             &
            &                          /(                                                            &
            &                            +massReferenceFit                                           &
            &                            /cosmologyParametersData%HubbleConstant(hubbleUnitsLittleH) &
            &                           )                                                            &
            &                         )**betaFit                                                     &
            &                        *exp(-(velocity0Fit  /velocityVirial)**3)
       ! Derivatives of log₁₀(M_HI) with respect to the parameters (α, β, log₁₀v_c0).
       jacobian(iBin,1)=+1.0d0/alphaFit/log(10.0d0)
       jacobian(iBin,2)=+log10(massHalo(iBin)/(massReferenceFit/cosmologyParametersData%HubbleConstant(hubbleUnitsLittleH)))
       jacobian(iBin,3)=-3.0d0*(velocity0Fit/velocityVirial)**3
       massHILogarithmicTarget(iBin)=+log10(massHILogarithmicTarget(iBin))
    end do
    ! Construct the covariance of the target. The parameter uncertainties are propagated as J C Jᵀ, where J is the Jacobian above
    ! and C the covariance of the parameters. Padmanabhan, Refregier & Amara (2017) give no correlations between the parameters,
    ! so C is taken to be diagonal. J C Jᵀ is then of rank 3 - the target permits only those departures from the relation which
    ! a change of the fit parameters can produce - so a systematic uncertainty is added to the diagonal to allow for departures
    ! from its functional form, and for the differences between fits to different data.
    errorParameters=[errorAlphaFit,errorBetaFit,errorLog10Velocity0Fit]
    do iBin=1,massHaloCount
       do jBin=1,massHaloCount
          massHILogarithmicCovarianceTarget(iBin,jBin)=sum(jacobian(iBin,:)*jacobian(jBin,:)*errorParameters**2)
       end do
       massHILogarithmicCovarianceTarget(iBin,iBin)=+massHILogarithmicCovarianceTarget(iBin,iBin) &
            &                                       +uncertaintySystematic                  **2
    end do
    call nodeWork%destroy()
    deallocate(nodeWork)
    self%likelihoodBin        =likelihoodBin
    self%uncertaintySystematic=uncertaintySystematic
    if (self%likelihoodBin > massHaloCount) call Error_Report('likelihoodBin is out of range'//{introspection:location})
    ! Build the object.
    outputAnalysisTargetData_=outputAnalysisTargetDataStandard(                                                                         &
         &                                                     xAxisLabel      =var_str('$M_\mathrm{halo}/\mathrm{M}_\odot$'         ), &
         &                                                     yAxisLabel      =var_str('$\log_{10}(M_\mathrm{HI}/\mathrm{M}_\odot)$'), &
         &                                                     xAxisIsLog      =.true.                                                , &
         &                                                     yAxisIsLog      =.false.                                               , &
         &                                                     targetLabel     =var_str('Padmanabhan \\& Refrigier (2017)'           ), &
         &                                                     valueTarget     =massHILogarithmicTarget                               , &
         &                                                     covarianceTarget=massHILogarithmicCovarianceTarget                       &
         &                                                    )
    self%outputAnalysisMeanFunction1D=outputAnalysisMeanFunction1D(                                                        &
         &                                                         var_str('hiHaloMassRelationPadmanabhan2017'          ), &
         &                                                         var_str('HI vs. halo mass relation'                  ), &
         &                                                         var_str('massHalo'                                   ), &
         &                                                         var_str('Halo mass'                                  ), &
         &                                                         var_str('M☉'                                         ), &
         &                                                         var_str('solMass'                                    ), &
         &                                                         .false.                                               , &
         &                                                         massSolar                                             , &
         &                                                         var_str('massHILog10'                                ), &
         &                                                         var_str('⟨log₁₀(HI mass/M☉)⟩'                        ), &
         &                                                         var_str(' '                                          ), &
         &                                                         var_str(' '                                          ), &
         &                                                         .false.                                               , &
         &                                                         1.0d0                                                 , &
         &                                                         massHaloLogarithmic                                   , &
         &                                                         0_c_size_t                                            , &
         &                                                         outputWeight                                          , &
         &                                                         nodePropertyExtractor_                                , &
         &                                                         outputAnalysisWeightPropertyExtractor_                , &
         &                                                         outputAnalysisPropertyOperator_                       , &
         &                                                         outputAnalysisWeightPropertyOperator_                 , &
         &                                                         outputAnalysisPropertyUnoperator_                     , &
         &                                                         outputAnalysisWeightOperator_                         , &
         &                                                         outputAnalysisDistributionOperator_                   , &
         &                                                         galacticFilterAll_                                    , &
         &                                                         outputTimes_                                          , &
         &                                                         outputAnalysisCovarianceModelBinomial                 , &
         &                                                         covarianceBinomialBinsPerDecade                       , &
         &                                                         covarianceBinomialMassHaloMinimum                     , &
         &                                                         covarianceBinomialMassHaloMaximum                     , &
         &                                                         likelihoodNormalize                                   , &
         &                                                         outputAnalysisTargetData_                               &
         &                                                        )
    ! Clean up.
    !![
    <objectDestructor name="surveyGeometry_"                                       />
    <objectDestructor name="galacticFilterAll_"                                    />
    <objectDestructor name="galacticFilterISMMass_"                                />
    <objectDestructor name="galacticFilterHaloIsolated_"                           />
    <objectDestructor name="outputAnalysisDistributionOperator_"                   />
    <objectDestructor name="outputAnalysisWeightOperator_"                         />
    <objectDestructor name="outputAnalysisPropertyOperator_"                       />
    <objectDestructor name="outputAnalysisPropertyUnoperator_"                     />
    <objectDestructor name="outputAnalysisWeightPropertyOperator_"                 />
    <objectDestructor name="outputAnalysisWeightPropertyExtractor_"                />
    <objectDestructor name="nodePropertyExtractor_"                                />
    <objectDestructor name="outputAnalysisWeightPropertyOperatorFilterHighPass_"   />
    <objectDestructor name="outputAnalysisWeightPropertyOperatorCsmlgyLmnstyDstnc_"/>
    <objectDestructor name="outputAnalysisWeightPropertyOperatorSystematicPolynomial_"/>
    <objectDestructor name="outputAnalysisWeightPropertyOperatorHIMass_"           />
    <objectDestructor name="outputAnalysisWeightPropertyOperatorLog10_"            />
    <objectDestructor name="outputAnalysisWeightPropertyOperatorLog10Second_"      />
    <objectDestructor name="outputAnalysisWeightPropertyOperatorAntiLog10_"        />
    <objectDestructor name="cosmologyParametersData"                               />
    <objectDestructor name="cosmologyFunctionsData"                                />
    <objectDestructor name="virialDensityContrastDefinition_"                      />
    <objectDestructor name="virialDensityContrastData"                             />
    <objectDestructor name="darkMatterHaloScaleData"                               />
    !!]
    nullify(filters_          )
    nullify(propertyOperators_)
    return
  end function hiVsHaloMassRelationPadmanabhan2017ConstructorInternal

  subroutine hiVsHaloMassRelationPadmanabhan2017Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`outputAnalysisHIVsHaloMassRelationPadmanabhan2017` output analysis class.
    !!}
    implicit none
    type(outputAnalysisHIVsHaloMassRelationPadmanabhan2017), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyParameters_"         />
    <objectDestructor name="self%cosmologyFunctions_"          />
    <objectDestructor name="self%outputAnalysisMolecularRatio_"/>
    <objectDestructor name="self%darkMatterProfileDMO_"        />
    <objectDestructor name="self%virialDensityContrast_"       />
    !!]
    return
  end subroutine hiVsHaloMassRelationPadmanabhan2017Destructor

  double precision function hiVsHaloMassRelationPadmanabhan2017LogLikelihood(self) result(logLikelihood)
    !!{RST
    Return the log-likelihood of an :galacticus-class:`outputAnalysisHIVsHaloMassRelationPadmanabhan2017` output analysis. Only
    those bins which the model populates are included (and, if ``[likelihoodBin]`` is set, only that bin): a bin in which the
    model has no halos has no mean HI mass to compare with the target.
    !!}
    use :: Models_Likelihoods_Constants, only : logImprobable
    use :: Output_Analysis_Utilities   , only : Output_Analysis_Log_Likelihood_Normal
    implicit none
    class           (outputAnalysisHIVsHaloMassRelationPadmanabhan2017), intent(inout)                 :: self
    double precision                                                   , allocatable  , dimension(:,:) :: covarianceCombined
    double precision                                                   , allocatable  , dimension(:  ) :: difference
    logical                                                            , allocatable  , dimension(:  ) :: isIncluded
    integer         (c_size_t                                         ), allocatable  , dimension(:  ) :: indices
    integer         (c_size_t                                         )                                :: i

    call self%finalizeAnalysis()
    ! Find the bins to include. A bin which the model does not populate has a mean of zero. (Populated bins have a positive mean,
    ! since only galaxies with HI masses above 10⁶M☉ are included in the analysis.)
    allocate(isIncluded(size(self%meanValue)))
    isIncluded=self%meanValue /= 0.0d0
    if (self%likelihoodBin > 0_c_size_t) then
       do i=1,size(isIncluded)
          if (i /= self%likelihoodBin) isIncluded(i)=.false.
       end do
    end if
    if (.not.any(isIncluded)) then
       ! No bin is populated, so the model can not match the target.
       logLikelihood=logImprobable
       return
    end if
    indices           =pack([(i,i=1_c_size_t,size(isIncluded,kind=c_size_t))],isIncluded)
    difference        =+self%meanValue                  (indices        ) &
         &             -self%targetData_%valueTarget     (indices        )
    covarianceCombined=+self%meanCovariance             (indices,indices) &
         &             +self%targetData_%covarianceTarget(indices,indices)
    logLikelihood     =Output_Analysis_Log_Likelihood_Normal(difference,covarianceCombined,self%likelihoodNormalize)
    return
  end function hiVsHaloMassRelationPadmanabhan2017LogLikelihood
