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
Implements a stellar mass function output analysis class for the ZFOURGE survey of :cite:t:`tomczak_galaxy_2014`.
!!}


  use :: Stellar_Astrophysics                      , only : stellarAstrophysicsClass
  use :: Stellar_Feedback                          , only : stellarFeedbackClass
  use :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunctionClass
  use :: Supernovae_Type_Ia                        , only : supernovaeTypeIaClass

  !![
  <outputAnalysis name="outputAnalysisMassFunctionStellarZFOURGE" docformat="rst">
   <description>
   A ZFOURGE stellar mass function output analysis class, for :math:`0.2 &lt; z &lt; 3` galaxies measured by
   :cite:t:`tomczak_galaxy_2014`.

   Given a Galacticus model, total stellar masses of model galaxies are adjusted using:

   .. math::

      M_\star \rightarrow \mathbf{C} \mathbf{L} \mathbf{G} \mathbf{S} \mathbf{I} M_\star,

   where the :math:`\mathbf{I}` operator converts masses from the initial mass function (IMF) of the model to the
   :cite:t:`chabrier_galactic_2003` IMF assumed by :cite:t:`tomczak_galaxy_2014` (see
   :galacticus-class:`outputAnalysisPropertyOperatorIMFConversion`; no conversion is made if the model IMF is the same), the
   :math:`\mathbf{S}` operator is a multiplicative factor accounting for systematic errors in stellar mass determination and is
   equal to :cite:p:`behroozi_comprehensive_2010`

   .. math::

      \log_\mathrm{10} S = \sum_{i=0}^N s_i \log_\mathrm{10}^i \left({M_\star \over 10^{11.3}\mathrm{M}_\odot}\right),

   where :math:`s=`\ ``[systematicErrorPolynomialCoefficient]``, the G operator is a multiplicative factor drawn from a log-normal
   distribution of width :math:`\sigma(M)` dex for each galaxy to mimic the effects of random errors on stellar masses (motivated
   by the discussion of :cite:t:`behroozi_comprehensive_2010`), the L operator accounts for gravitational lensing, and the C
   operator accounts for the difference between model and observed cosmologies. The random error model is given by:

   .. math::

      \sigma(M) = \hbox{min}\left[\sigma_\mathrm{max},\hbox{max}\left[\sigma_\mathrm{min},\sum_{i=0}^N r_i \log_\mathrm{10}^i \left({M_\star \over 10^{11.3}\mathrm{M}_\odot}\right)\right]\right],

   where :math:`r=`\ ``[randomErrorPolynomialCoefficient]``, :math:`\sigma_\mathrm{min}`\ =\ ``[randomErrorMinimum]``, and
   :math:`\sigma_\mathrm{max}`\ =\ ``[randomErrorMaximum]``. The scatter in the IMF conversion that arises from the range of star
   formation histories of galaxies is added, in quadrature, to this random error (see
   :galacticus-class:`outputAnalysisDistributionOperatorRandomErrorIMF`).
   </description>
  </outputAnalysis>
  !!]
  type, extends(outputAnalysisMassFunctionStellar) :: outputAnalysisMassFunctionStellarZFOURGE
     !!{RST
     A ZFOURGE stellar mass function output analysis class.
     !!}
     private
     class           (gravitationalLensingClass), pointer                   :: gravitationalLensing_            => null()
     class           (initialMassFunctionClass ), pointer                   :: initialMassFunction_             => null()
     class           (stellarAstrophysicsClass ), pointer                   :: stellarAstrophysics_             => null()
     class           (stellarFeedbackClass     ), pointer                   :: stellarFeedback_                 => null()
     class           (supernovaeTypeIaClass    ), pointer                   :: supernovaeTypeIa_                => null()
     double precision                           , allocatable, dimension(:) :: randomErrorPolynomialCoefficient          , systematicErrorPolynomialCoefficient
     double precision                                                       :: randomErrorMinimum                        , randomErrorMaximum                  , &
          &                                                                    sizeSourceLensing
     integer                                                                :: redshiftInterval
   contains
     final :: massFunctionStellarZFOURGEDestructor
  end type outputAnalysisMassFunctionStellarZFOURGE

  interface outputAnalysisMassFunctionStellarZFOURGE
     !!{RST
     Constructors for the :galacticus-class:`outputAnalysisMassFunctionStellarZFOURGE` output analysis class.
     !!}
     module procedure massFunctionStellarZFOURGEConstructorParameters
     module procedure massFunctionStellarZFOURGEConstructorInternal
  end interface outputAnalysisMassFunctionStellarZFOURGE

contains

  function massFunctionStellarZFOURGEConstructorParameters(parameters) result (self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisMassFunctionStellarZFOURGE` output analysis class which takes a parameter set as input.
    !!}
    use :: Gravitational_Lensing, only : gravitationalLensingClass
    use :: Input_Parameters     , only : inputParameter           , inputParameters
    implicit none
    type            (outputAnalysisMassFunctionStellarZFOURGE)                              :: self
    type            (inputParameters                         ), intent(inout)               :: parameters
    class           (cosmologyFunctionsClass                 ), pointer                     :: cosmologyFunctions_
    class           (outputTimesClass                        ), pointer                     :: outputTimes_
    class           (gravitationalLensingClass               ), pointer                     :: gravitationalLensing_
    class           (initialMassFunctionClass                ), pointer                     :: initialMassFunction_
    class           (stellarAstrophysicsClass                ), pointer                     :: stellarAstrophysics_
    class           (stellarFeedbackClass                    ), pointer                     :: stellarFeedback_
    class           (supernovaeTypeIaClass                   ), pointer                     :: supernovaeTypeIa_
    double precision                                          , allocatable  , dimension(:) :: randomErrorPolynomialCoefficient , systematicErrorPolynomialCoefficient
    integer                                                                                 :: covarianceBinomialBinsPerDecade  , redshiftInterval
    double precision                                                                        :: covarianceBinomialMassHaloMinimum, covarianceBinomialMassHaloMaximum   , &
         &                                                                                     randomErrorMinimum               , randomErrorMaximum                  , &
         &                                                                                     sizeSourceLensing

    ! Check and read parameters.
    if (parameters%isPresent(    'randomErrorPolynomialCoefficient')) then
       allocate(    randomErrorPolynomialCoefficient(parameters%count(    'randomErrorPolynomialCoefficient')))
    else
       allocate(    randomErrorPolynomialCoefficient(1                                                       ))
    end if
    if (parameters%isPresent('systematicErrorPolynomialCoefficient')) then
       allocate(systematicErrorPolynomialCoefficient(parameters%count('systematicErrorPolynomialCoefficient')))
    else
       allocate(systematicErrorPolynomialCoefficient(1                                                       ))
    end if
    !![
    <inputParameter docformat="rst">
      <name>redshiftInterval</name>
      <source>parameters</source>
      <variable>redshiftInterval</variable>
      <description>
      The redshift interval (0-7) to use.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>randomErrorMinimum</name>
      <source>parameters</source>
      <variable>randomErrorMinimum</variable>
      <defaultValue>0.1d0</defaultValue>
      <description>
      The minimum random error for ZFOURGE stellar masses.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>randomErrorMaximum</name>
      <source>parameters</source>
      <variable>randomErrorMaximum</variable>
      <defaultValue>0.1d0</defaultValue>
      <description>
      The minimum random error for ZFOURGE stellar masses.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>randomErrorPolynomialCoefficient</name>
      <source>parameters</source>
      <variable>randomErrorPolynomialCoefficient</variable>
      <defaultValue>[0.1d0]</defaultValue>
      <description>
      The coefficients of the random error polynomial for ZFOURGE stellar masses.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>systematicErrorPolynomialCoefficient</name>
      <source>parameters</source>
      <variable>systematicErrorPolynomialCoefficient</variable>
      <defaultValue>[0.0d0]</defaultValue>
      <description>
      The coefficients of the systematic error polynomial for ZFOURGE stellar masses.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>sizeSourceLensing</name>
      <source>parameters</source>
      <variable>sizeSourceLensing</variable>
      <defaultValue>2.0d-3</defaultValue>
      <description>
      The characteristic source size for gravitational lensing calculations.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>covarianceBinomialBinsPerDecade</name>
      <source>parameters</source>
      <variable>covarianceBinomialBinsPerDecade</variable>
      <defaultValue>10</defaultValue>
      <description>
      The number of bins per decade of halo mass to use when constructing ZFOURGE stellar mass function covariance matrices for main branch galaxies.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>covarianceBinomialMassHaloMinimum</name>
      <source>parameters</source>
      <variable>covarianceBinomialMassHaloMinimum</variable>
      <defaultValue>1.0d8</defaultValue>
      <description>
      The minimum halo mass to consider when constructing ZFOURGE stellar mass function covariance matrices for main branch galaxies.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>covarianceBinomialMassHaloMaximum</name>
      <source>parameters</source>
      <variable>covarianceBinomialMassHaloMaximum</variable>
      <defaultValue>1.0d16</defaultValue>
      <description>
      The maximum halo mass to consider when constructing ZFOURGE stellar mass function covariance matrices for main branch galaxies.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyFunctions"   name="cosmologyFunctions_"   source="parameters"/>
    <objectBuilder class="outputTimes"          name="outputTimes_"          source="parameters"/>
    <objectBuilder class="gravitationalLensing" name="gravitationalLensing_" source="parameters"/>
    <objectBuilder class="initialMassFunction"  name="initialMassFunction_"  source="parameters"/>
    <objectBuilder class="stellarAstrophysics"  name="stellarAstrophysics_"  source="parameters"/>
    <objectBuilder class="stellarFeedback"      name="stellarFeedback_"      source="parameters"/>
    <objectBuilder class="supernovaeTypeIa"     name="supernovaeTypeIa_"     source="parameters"/>
    !!]
    ! Build the object.
    self=outputAnalysisMassFunctionStellarZFOURGE(cosmologyFunctions_,gravitationalLensing_,initialMassFunction_,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_,redshiftInterval,randomErrorMinimum,randomErrorMaximum,randomErrorPolynomialCoefficient,systematicErrorPolynomialCoefficient,covarianceBinomialBinsPerDecade,covarianceBinomialMassHaloMinimum,covarianceBinomialMassHaloMaximum,sizeSourceLensing)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"  />
    <objectDestructor name="outputTimes_"         />
    <objectDestructor name="gravitationalLensing_"/>
    <objectDestructor name="initialMassFunction_" />
    <objectDestructor name="stellarAstrophysics_" />
    <objectDestructor name="stellarFeedback_"     />
    <objectDestructor name="supernovaeTypeIa_"    />
    !!]
    return
  end function massFunctionStellarZFOURGEConstructorParameters

  function massFunctionStellarZFOURGEConstructorInternal(cosmologyFunctions_,gravitationalLensing_,initialMassFunction_,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_,redshiftInterval,randomErrorMinimum,randomErrorMaximum,randomErrorPolynomialCoefficient,systematicErrorPolynomialCoefficient,covarianceBinomialBinsPerDecade,covarianceBinomialMassHaloMinimum,covarianceBinomialMassHaloMaximum,sizeSourceLensing) result (self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisMassFunctionStellarZFOURGE` output analysis class for internal use.
    !!}
    use :: Cosmology_Functions                       , only : cosmologyFunctionsClass                           , cosmologyFunctionsMatterLambda
    use :: Cosmology_Parameters                      , only : cosmologyParametersSimple
    use :: Galactic_Filters                          , only : galacticFilterStellarMass
    use :: Error                                     , only : Error_Report
    use :: Input_Paths                               , only : inputPath                                         , pathTypeDataStatic
    use :: Geometry_Surveys                          , only : surveyGeometryTomczak2014ZFOURGE
    use :: Gravitational_Lensing                     , only : gravitationalLensingClass
    use :: ISO_Varying_String                        , only : var_str                                           , varying_string
    use :: Output_Analysis_Distribution_Operators    , only : distributionOperatorList                          , outputAnalysisDistributionOperatorGravitationalLensing, outputAnalysisDistributionOperatorRandomErrorPolynomial, outputAnalysisDistributionOperatorSequence, &
         &                                                    outputAnalysisDistributionOperatorRandomErrorIMF
    use :: Output_Analysis_Property_Operators        , only : outputAnalysisPropertyOperatorSystematicPolynomial, outputAnalysisPropertyOperatorIMFConversion           , outputAnalysisPropertyOperatorSequence                 , propertyOperatorList                      , &
         &                                                    imfConversionQuantityMass
    use :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunctionChabrier2001
    use :: String_Handling                           , only : operator(//)
    implicit none
    type            (outputAnalysisMassFunctionStellarZFOURGE               )                              :: self
    class           (cosmologyFunctionsClass                                ), intent(in   ), target       :: cosmologyFunctions_
    class           (outputTimesClass                                       ), intent(inout), target       :: outputTimes_
    class           (gravitationalLensingClass                              ), intent(in   ), target       :: gravitationalLensing_
    class           (initialMassFunctionClass                               ), intent(in   ), target       :: initialMassFunction_
    class           (stellarAstrophysicsClass                               ), intent(in   ), target       :: stellarAstrophysics_
    class           (stellarFeedbackClass                                   ), intent(in   ), target       :: stellarFeedback_
    class           (supernovaeTypeIaClass                                  ), intent(in   ), target       :: supernovaeTypeIa_
    integer                                                                  , intent(in   )               :: redshiftInterval
    double precision                                                         , intent(in   )               :: randomErrorMinimum                                             , randomErrorMaximum                  , &
         &                                                                                                    sizeSourceLensing
    double precision                                                         , intent(in   ), dimension(:) :: randomErrorPolynomialCoefficient                               , systematicErrorPolynomialCoefficient
    integer                                                                  , intent(in   )               :: covarianceBinomialBinsPerDecade
    double precision                                                         , intent(in   )               :: covarianceBinomialMassHaloMinimum                              , covarianceBinomialMassHaloMaximum
    type            (galacticFilterStellarMass                              )               , pointer      :: galacticFilter_
    type            (surveyGeometryTomczak2014ZFOURGE                       )               , pointer      :: surveyGeometry_
    type            (outputAnalysisPropertyOperatorSystematicPolynomial     )               , pointer      :: outputAnalysisPropertyOperatorSystematicPolynomial_
    type            (outputAnalysisPropertyOperatorIMFConversion            )               , pointer      :: outputAnalysisPropertyOperatorIMFConversion_
    type            (outputAnalysisPropertyOperatorSequence                 )               , pointer      :: outputAnalysisPropertyOperator_
    type            (propertyOperatorList                                   )               , pointer      :: propertyOperatorSequence
    type            (outputAnalysisDistributionOperatorRandomErrorIMF       )               , pointer      :: outputAnalysisDistributionOperatorRandomErrorIMF_
    type            (initialMassFunctionChabrier2001                        )               , pointer      :: initialMassFunctionData
    type            (outputAnalysisDistributionOperatorRandomErrorPolynomial)               , pointer      :: outputAnalysisDistributionOperatorRandomErrorPolynomial_
    type            (outputAnalysisDistributionOperatorGravitationalLensing )               , pointer      :: outputAnalysisDistributionOperatorGravitationalLensing_
    type            (outputAnalysisDistributionOperatorSequence             )               , pointer      :: outputAnalysisDistributionOperator_
    type            (cosmologyParametersSimple                              )               , pointer      :: cosmologyParametersData
    type            (cosmologyFunctionsMatterLambda                         )               , pointer      :: cosmologyFunctionsData
    type            (distributionOperatorList                               )               , pointer      :: distributionOperatorSequence
    double precision                                                         , parameter                   :: errorPolynomialZeroPoint                                =11.3d+0
    type            (varying_string                                         )                              :: fileName
    double precision                                                                                       :: massThreshold
    character       (len=4                                                  )                              :: redshiftLabelLow                                                , redshiftLabelHigh
    !![
    <constructorAssign variables="redshiftInterval, randomErrorPolynomialCoefficient, systematicErrorPolynomialCoefficient, randomErrorMinimum, randomErrorMaximum, sizeSourceLensing, *gravitationalLensing_, *initialMassFunction_, *stellarAstrophysics_, *stellarFeedback_, *supernovaeTypeIa_"/>
    !!]
    
    ! Create cosmological model in which data were analyzed.
    allocate(cosmologyParametersData)
    allocate(cosmologyFunctionsData )
    !![
    <referenceConstruct object="cosmologyParametersData">
    <constructor>
    cosmologyParametersSimple     (                            &amp;
         &amp;                     OmegaMatter    = 0.30000d0, &amp;
         &amp;                     OmegaDarkEnergy= 0.70000d0, &amp;
         &amp;                     HubbleConstant =70.00000d0, &amp;
         &amp;                     temperatureCMB = 2.72548d0, &amp;
         &amp;                     OmegaBaryon    = 0.00000d0  &amp;
         &amp;                    )
     </constructor>
    </referenceConstruct>
    <referenceConstruct object="cosmologyFunctionsData">
    <constructor>
    cosmologyFunctionsMatterLambda(                            &amp;
         &amp;                     cosmologyParametersData     &amp;
         &amp;                    )
     </constructor>
    </referenceConstruct>
    !!]
    ! Determine the data file and mass threshold to use.
    select case (redshiftInterval)
    case (0)
       fileName         ='Stellar_Mass_Function_ZFOURGE_2014_z0.20_0.50.hdf5'
       massThreshold    =10.0d0**7.00d0
       redshiftLabelLow ='0.20'
       redshiftLabelHigh='0.50'
    case (1)
       fileName         ='Stellar_Mass_Function_ZFOURGE_2014_z0.50_0.75.hdf5'
       massThreshold    =10.0d0**7.25d0
       redshiftLabelLow ='0.50'
       redshiftLabelHigh='0.75'
    case (2)
       fileName         ='Stellar_Mass_Function_ZFOURGE_2014_z0.75_1.00.hdf5'
       massThreshold    =10.0d0**7.50d0
       redshiftLabelLow ='0.75'
       redshiftLabelHigh='1.00'
    case (3)
       fileName         ='Stellar_Mass_Function_ZFOURGE_2014_z1.00_1.25.hdf5'
       massThreshold    =10.0d0**7.75d0
       redshiftLabelLow ='1.00'
       redshiftLabelHigh='1.25'
    case (4)
       fileName         ='Stellar_Mass_Function_ZFOURGE_2014_z1.25_1.50.hdf5'
       massThreshold    =10.0d0**7.75d0
       redshiftLabelLow ='1.25'
       redshiftLabelHigh='1.50'
    case (5)
       fileName         ='Stellar_Mass_Function_ZFOURGE_2014_z1.50_2.00.hdf5'
       massThreshold    =10.0d0**8.00d0
       redshiftLabelLow ='1.50'
       redshiftLabelHigh='2.00'
    case (6)
       fileName         ='Stellar_Mass_Function_ZFOURGE_2014_z2.00_2.50.hdf5'
       massThreshold    =10.0d0**8.25d0
       redshiftLabelLow ='2.00'
       redshiftLabelHigh='2.50'
    case (7)
       fileName         ='Stellar_Mass_Function_ZFOURGE_2014_z2.50_3.00.hdf5'
       massThreshold    =10.0d0**8.50d0
       redshiftLabelLow ='2.50'
       redshiftLabelHigh='3.00'
    case default
       call Error_Report('0 ≤ redshiftInterval ≤ 7 is required'//{introspection:location})
    end select
    ! Build a filter which select galaxies with stellar mass above a threshold.
    allocate(galacticFilter_)
    !![
    <referenceConstruct object="galacticFilter_" constructor="galacticFilterStellarMass(massThreshold)"/>
    !!]
    ! Build the ZFOURGE survey geometry of Tomczak et al. (2014) with their imposed redshift limits.
    allocate(surveyGeometry_)
    !![
    <referenceConstruct object="surveyGeometry_" constructor="surveyGeometryTomczak2014ZFOURGE(redshiftBin=redshiftInterval,cosmologyFunctions_=cosmologyFunctions_)"/>
    !!]
    ! Create property operators.
    !! Conversion from the model IMF to the Chabrier (2003) IMF assumed by Tomczak et al. (2014). This is represented by the
    !! "chabrier2001" IMF class with its default parameters, which follow Chabrier (2003). If the model IMF is identical no
    !! conversion is made.
    allocate(initialMassFunctionData                     )
    allocate(outputAnalysisPropertyOperatorIMFConversion_)
    !![
    <referenceConstruct object="initialMassFunctionData" constructor="initialMassFunctionChabrier2001(massLower=0.1d0,massTransition=1.0d0,massUpper=125.0d0,exponent=-2.3d0,massCharacteristic=0.08d0,sigma=0.69d0)"/>
    <referenceConstruct object="outputAnalysisPropertyOperatorIMFConversion_">
    <constructor>
    outputAnalysisPropertyOperatorIMFConversion(                                                       &amp;
         &amp;                                  quantity                   =imfConversionQuantityMass, &amp;
         &amp;                                  filterNameMass             =var_str('2MASS_Ks' )     , &amp;
         &amp;                                  filterNameStarFormationRate=var_str('Galex_FUV')     , &amp;
         &amp;                                  initialMassFunctionModel   =initialMassFunction_     , &amp;
         &amp;                                  initialMassFunctionData    =initialMassFunctionData  , &amp;
         &amp;                                  stellarAstrophysics_       =stellarAstrophysics_     , &amp;
         &amp;                                  stellarFeedback_           =stellarFeedback_         , &amp;
         &amp;                                  supernovaeTypeIa_          =supernovaeTypeIa_        , &amp;
         &amp;                                  outputTimes_               =outputTimes_               &amp;
         &amp;                                 )
    </constructor>
    </referenceConstruct>
    !!]
    !! Systematic error model.
    allocate(outputAnalysisPropertyOperatorSystematicPolynomial_)
    !![
    <referenceConstruct object="outputAnalysisPropertyOperatorSystematicPolynomial_" constructor="outputAnalysisPropertyOperatorSystematicPolynomial(errorPolynomialZeroPoint,systematicErrorPolynomialCoefficient)"/>
    !!]
    !! Apply the IMF conversion first, so that the systematic error model is evaluated at masses for the data IMF.
    allocate(propertyOperatorSequence     )
    allocate(propertyOperatorSequence%next)
    propertyOperatorSequence     %operator_ => outputAnalysisPropertyOperatorIMFConversion_
    propertyOperatorSequence%next%operator_ => outputAnalysisPropertyOperatorSystematicPolynomial_
    allocate(outputAnalysisPropertyOperator_)
    !![
    <referenceConstruct object="outputAnalysisPropertyOperator_" constructor="outputAnalysisPropertyOperatorSequence(propertyOperatorSequence)"/>
    !!]
    ! Build a random error distribution operator.
    allocate(outputAnalysisDistributionOperatorRandomErrorPolynomial_)
    !![
    <referenceConstruct object="outputAnalysisDistributionOperatorRandomErrorPolynomial_">
    <constructor>
    outputAnalysisDistributionOperatorRandomErrorPolynomial(                                  &amp;
         &amp;                                              randomErrorMinimum              , &amp;
         &amp;                                              randomErrorMaximum              , &amp;
         &amp;                                              errorPolynomialZeroPoint        , &amp;
         &amp;                                              randomErrorPolynomialCoefficient  &amp;
         &amp;                                             )
     </constructor>
    </referenceConstruct>
    !!]
    ! Build a gravitational lensing distribution operator.
    allocate(outputAnalysisDistributionOperatorGravitationalLensing_)
    !![
    <referenceConstruct object="outputAnalysisDistributionOperatorGravitationalLensing_">
    <constructor>
    outputAnalysisDistributionOperatorGravitationalLensing(                                  &amp;
         &amp;                                             gravitationalLensing_           , &amp;
         &amp;                                             outputTimes_                    , &amp;
         &amp;                                             sizeSourceLensing                 &amp;
         &amp;                                            )
     </constructor>
    </referenceConstruct>
    !!]
    ! Build a random error distribution operator for the scatter in the IMF conversion.
    allocate(outputAnalysisDistributionOperatorRandomErrorIMF_)
    !![
    <referenceConstruct object="outputAnalysisDistributionOperatorRandomErrorIMF_" constructor="outputAnalysisDistributionOperatorRandomErrorIMF(outputAnalysisPropertyOperatorIMFConversion_,outputTimes_)"/>
    !!]
    ! Construct sequence distribution operator.
    allocate(distributionOperatorSequence          )
    allocate(distributionOperatorSequence     %next)
    allocate(distributionOperatorSequence%next%next)
    allocate(outputAnalysisDistributionOperator_   )
    distributionOperatorSequence          %operator_ => outputAnalysisDistributionOperatorRandomErrorPolynomial_
    distributionOperatorSequence     %next%operator_ => outputAnalysisDistributionOperatorRandomErrorIMF_
    distributionOperatorSequence%next%next%operator_ => outputAnalysisDistributionOperatorGravitationalLensing_
    !![
    <referenceConstruct object="outputAnalysisDistributionOperator_">
    <constructor>
    outputAnalysisDistributionOperatorSequence          (                                  &amp;
         &amp;                                           distributionOperatorSequence      &amp;
         &amp;                                          )
     </constructor>
    </referenceConstruct>
    !!]
    ! Build the object.
    self%outputAnalysisMassFunctionStellar=                                                                                                                              &
         & outputAnalysisMassFunctionStellar(                                                                                                                            &
         &                                   var_str('Tomczak2014ZFOURGEz')//redshiftInterval                                                                          , &
         &                                   var_str('$')//redshiftLabelLow//' < z < '//redshiftLabelHigh//'$ stellar mass function from ZFOURGE (Tomczak et al. 2014)', &
         &                                   char(inputPath(pathTypeDataStatic)//'/observations/massFunctionsStellar/'//fileName)                                      , &
         &                                   galacticFilter_                                                                                                           , &
         &                                   surveyGeometry_                                                                                                           , &
         &                                   cosmologyFunctions_                                                                                                       , &
         &                                   cosmologyFunctionsData                                                                                                    , &
         &                                   outputAnalysisPropertyOperator_                                                                                           , &
         &                                   outputAnalysisDistributionOperator_                                                                                       , &
         &                                   outputTimes_                                                                                                              , &
         &                                   covarianceBinomialBinsPerDecade                                                                                           , &
         &                                   covarianceBinomialMassHaloMinimum                                                                                         , &
         &                                   covarianceBinomialMassHaloMaximum                                                                                           &
         &                                  )
    ! Clean up.
    !![
    <objectDestructor name="surveyGeometry_"                                         />
    <objectDestructor name="galacticFilter_"                                         />
    <objectDestructor name="cosmologyParametersData"                                 />
    <objectDestructor name="cosmologyFunctionsData"                                  />
    <objectDestructor name="outputAnalysisPropertyOperator_"                         />
    <objectDestructor name="outputAnalysisPropertyOperatorIMFConversion_"            />
    <objectDestructor name="outputAnalysisPropertyOperatorSystematicPolynomial_"     />
    <objectDestructor name="initialMassFunctionData"                                 />
    <objectDestructor name="outputAnalysisDistributionOperatorRandomErrorIMF_"       />
    <objectDestructor name="outputAnalysisDistributionOperator_"                     />
    <objectDestructor name="outputAnalysisDistributionOperatorGravitationalLensing_" />
    <objectDestructor name="outputAnalysisDistributionOperatorRandomErrorPolynomial_"/>
    !!]
    nullify(distributionOperatorSequence)
    nullify(propertyOperatorSequence    )
    return
  end function massFunctionStellarZFOURGEConstructorInternal

  subroutine massFunctionStellarZFOURGEDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`outputAnalysisMassFunctionStellarZFOURGE` output analysis class.
    !!}
    implicit none
    type(outputAnalysisMassFunctionStellarZFOURGE), intent(inout) :: self

    !![
    <objectDestructor name="self%gravitationalLensing_"/>
    <objectDestructor name="self%initialMassFunction_" />
    <objectDestructor name="self%stellarAstrophysics_" />
    <objectDestructor name="self%stellarFeedback_"     />
    <objectDestructor name="self%supernovaeTypeIa_"    />
    !!]
    return
  end subroutine massFunctionStellarZFOURGEDestructor
