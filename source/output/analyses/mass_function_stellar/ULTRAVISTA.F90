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
Implements a stellar mass function output analysis class for the ULTRAVISTA survey of :cite:t:`muzzin_evolution_2013`.
!!}


  use :: Stellar_Astrophysics                      , only : stellarAstrophysicsClass
  use :: Stellar_Feedback                          , only : stellarFeedbackClass
  use :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunctionClass
  use :: Supernovae_Type_Ia                        , only : supernovaeTypeIaClass

  !![
  <outputAnalysis name="outputAnalysisMassFunctionStellarULTRAVISTA" docformat="rst">
   <description>
   An ULTRAVISTA stellar mass function output analysis class, for :math:`0.2 &lt; z&lt; 4.0` galaxies measured by
   :cite:t:`muzzin_evolution_2013`.

   Given a Galacticus model, total stellar masses of model galaxies are adjusted using:

   .. math::

      M_\star \rightarrow \mathbf{C} \mathbf{L} \mathbf{G} \mathbf{S} \mathbf{I} M_\star,

   where the :math:`\mathbf{I}` operator converts masses from the initial mass function (IMF) of the model to the
   :cite:t:`chabrier_galactic_2003` IMF for which :cite:t:`muzzin_evolution_2013` computed masses (see
   :galacticus-class:`outputAnalysisPropertyOperatorIMFConversion`; no conversion is made if the model IMF is the same), and then
   increases them by 0.04 dex, as :cite:t:`muzzin_evolution_2013` did to convert their masses to the
   :cite:t:`kroupa_variation_2001` IMF, the :math:`\mathbf{S}` operator is a multiplicative factor accounting for systematic
   errors in stellar mass determination and is equal to :cite:p:`behroozi_comprehensive_2010`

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
  type, extends(outputAnalysisMassFunctionStellar) :: outputAnalysisMassFunctionStellarULTRAVISTA
     !!{RST
     An ULTRAVISTA stellar mass function output analysis class.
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
     final :: massFunctionStellarULTRAVISTADestructor
  end type outputAnalysisMassFunctionStellarULTRAVISTA

  interface outputAnalysisMassFunctionStellarULTRAVISTA
     !!{RST
     Constructors for the :galacticus-class:`outputAnalysisMassFunctionStellarULTRAVISTA` output analysis class.
     !!}
     module procedure massFunctionStellarULTRAVISTAConstructorParameters
     module procedure massFunctionStellarULTRAVISTAConstructorInternal
  end interface outputAnalysisMassFunctionStellarULTRAVISTA

contains

  function massFunctionStellarULTRAVISTAConstructorParameters(parameters) result (self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisMassFunctionStellarULTRAVISTA` output analysis class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (outputAnalysisMassFunctionStellarULTRAVISTA)                              :: self
    type            (inputParameters                            ), intent(inout)               :: parameters
    class           (cosmologyFunctionsClass                    ), pointer                     :: cosmologyFunctions_
    class           (outputTimesClass                           ), pointer                     :: outputTimes_
    class           (gravitationalLensingClass                  ), pointer                     :: gravitationalLensing_
    class           (initialMassFunctionClass                   ), pointer                     :: initialMassFunction_
    class           (stellarAstrophysicsClass                   ), pointer                     :: stellarAstrophysics_
    class           (stellarFeedbackClass                       ), pointer                     :: stellarFeedback_
    class           (supernovaeTypeIaClass                      ), pointer                     :: supernovaeTypeIa_
    double precision                                             , allocatable  , dimension(:) :: randomErrorPolynomialCoefficient , systematicErrorPolynomialCoefficient
    integer                                                                                    :: covarianceBinomialBinsPerDecade  , redshiftInterval
    double precision                                                                           :: covarianceBinomialMassHaloMinimum, covarianceBinomialMassHaloMaximum   , &
         &                                                                                        randomErrorMinimum               , randomErrorMaximum                  , &
         &                                                                                        sizeSourceLensing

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
      The redshift interval (0-6) to use.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>randomErrorMinimum</name>
      <source>parameters</source>
      <variable>randomErrorMinimum</variable>
      <defaultValue>0.1d0</defaultValue>
      <description>
      The minimum random error for ULTRAVISTA stellar masses.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>randomErrorMaximum</name>
      <source>parameters</source>
      <variable>randomErrorMaximum</variable>
      <defaultValue>0.1d0</defaultValue>
      <description>
      The minimum random error for ULTRAVISTA stellar masses.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>randomErrorPolynomialCoefficient</name>
      <source>parameters</source>
      <variable>randomErrorPolynomialCoefficient</variable>
      <defaultValue>[0.1d0]</defaultValue>
      <description>
      The coefficients of the random error polynomial for ULTRAVISTA stellar masses.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>systematicErrorPolynomialCoefficient</name>
      <source>parameters</source>
      <variable>systematicErrorPolynomialCoefficient</variable>
      <defaultValue>[0.0d0]</defaultValue>
      <description>
      The coefficients of the systematic error polynomial for ULTRAVISTA stellar masses.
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
      The number of bins per decade of halo mass to use when constructing ULTRAVISTA stellar mass function covariance matrices for main branch galaxies.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>covarianceBinomialMassHaloMinimum</name>
      <source>parameters</source>
      <variable>covarianceBinomialMassHaloMinimum</variable>
      <defaultValue>1.0d8</defaultValue>
      <description>
      The minimum halo mass to consider when constructing ULTRAVISTA stellar mass function covariance matrices for main branch galaxies.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>covarianceBinomialMassHaloMaximum</name>
      <source>parameters</source>
      <variable>covarianceBinomialMassHaloMaximum</variable>
      <defaultValue>1.0d16</defaultValue>
      <description>
      The maximum halo mass to consider when constructing ULTRAVISTA stellar mass function covariance matrices for main branch galaxies.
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
    self=outputAnalysisMassFunctionStellarULTRAVISTA(cosmologyFunctions_,gravitationalLensing_,initialMassFunction_,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_,redshiftInterval,randomErrorMinimum,randomErrorMaximum,randomErrorPolynomialCoefficient,systematicErrorPolynomialCoefficient,covarianceBinomialBinsPerDecade,covarianceBinomialMassHaloMinimum,covarianceBinomialMassHaloMaximum,sizeSourceLensing)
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
  end function massFunctionStellarULTRAVISTAConstructorParameters

  function massFunctionStellarULTRAVISTAConstructorInternal(cosmologyFunctions_,gravitationalLensing_,initialMassFunction_,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,outputTimes_,redshiftInterval,randomErrorMinimum,randomErrorMaximum,randomErrorPolynomialCoefficient,systematicErrorPolynomialCoefficient,covarianceBinomialBinsPerDecade,covarianceBinomialMassHaloMinimum,covarianceBinomialMassHaloMaximum,sizeSourceLensing) result (self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisMassFunctionStellarULTRAVISTA` output analysis class for internal use.
    !!}
    use :: Cosmology_Functions                       , only : cosmologyFunctionsClass                           , cosmologyFunctionsMatterLambda
    use :: Cosmology_Parameters                      , only : cosmologyParametersSimple
    use :: Galactic_Filters                          , only : galacticFilterStellarMass
    use :: Error                                     , only : Error_Report
    use :: Input_Paths                               , only : inputPath                                         , pathTypeDataStatic
    use :: Geometry_Surveys                          , only : surveyGeometryMuzzin2013ULTRAVISTA
    use :: Gravitational_Lensing                     , only : gravitationalLensingClass
    use :: ISO_Varying_String                        , only : var_str                                           , varying_string
    use :: Output_Analysis_Distribution_Operators    , only : distributionOperatorList                          , outputAnalysisDistributionOperatorGravitationalLensing, outputAnalysisDistributionOperatorRandomErrorPolynomial, outputAnalysisDistributionOperatorSequence, &
         &                                                    outputAnalysisDistributionOperatorRandomErrorIMF
    use :: Output_Analysis_Property_Operators        , only : outputAnalysisPropertyOperatorSystematicPolynomial, outputAnalysisPropertyOperatorIMFConversion           , outputAnalysisPropertyOperatorSequence                 , propertyOperatorList                      , &
         &                                                    imfConversionQuantityMass
    use :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunctionChabrier2001
    use :: String_Handling                           , only : operator(//)
    implicit none
    type            (outputAnalysisMassFunctionStellarULTRAVISTA            )                              :: self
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
    type            (surveyGeometryMuzzin2013ULTRAVISTA                     )               , pointer      :: surveyGeometry_
    type            (outputAnalysisPropertyOperatorSystematicPolynomial     )               , pointer      :: outputAnalysisPropertyOperatorSystematicPolynomial_            , outputAnalysisPropertyOperatorKroupa_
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
    type            (varying_string                                         )                              :: fileName                                                        , description
    double precision                                                                                       :: massThreshold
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
         &amp;                     OmegaBaryon    = 0.04550d0  &amp;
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
    description=var_str('Stellar mass function for the Muzzin et al. (2013) ULTRAVISTA analysis, ')
    select case (redshiftInterval)
    case (0)
       fileName     ='Stellar_Mass_Function_ULTRAVISTA_2013_z0.20_0.50.hdf5'
       massThreshold=3.0d6
       description  =description//"$z=0.2$--$0.5$"
    case (1)
       fileName     ='Stellar_Mass_Function_ULTRAVISTA_2013_z0.50_1.00.hdf5'
       massThreshold=3.0d7
       description  =description//"$z=0.5$--$1.0$"
    case (2)
       fileName     ='Stellar_Mass_Function_ULTRAVISTA_2013_z1.00_1.50.hdf5'
       massThreshold=3.0d7
       description  =description//"$z=1.0$--$1.5$"
    case (3)
       fileName     ='Stellar_Mass_Function_ULTRAVISTA_2013_z1.50_2.00.hdf5'
       massThreshold=3.0d8
       description  =description//"$z=1.5$--$2.0$"
    case (4)
       fileName     ='Stellar_Mass_Function_ULTRAVISTA_2013_z2.00_2.50.hdf5'
       massThreshold=3.0d8
       description  =description//"$z=2.0$--$2.5$"
    case (5)
       fileName     ='Stellar_Mass_Function_ULTRAVISTA_2013_z2.50_3.00.hdf5'
       massThreshold=1.0d9
       description  =description//"$z=2.5$--$3.0$"
    case (6)
       fileName     ='Stellar_Mass_Function_ULTRAVISTA_2013_z3.00_4.00.hdf5'
       massThreshold=1.0d9
       description  =description//"$z=3.0$--$4.0$"
    case default
       call Error_Report('0 ≤ redshiftInterval ≤ 6 is required'//{introspection:location})
    end select
    ! Build a filter which select galaxies with stellar mass above a threshold.
    allocate(galacticFilter_)
    !![
    <referenceConstruct object="galacticFilter_" constructor="galacticFilterStellarMass(massThreshold)"/>
    !!]
    ! Build the ULTRAVISTA survey geometry of Muzzin et al. (2013) with their imposed redshift limits.
    allocate(surveyGeometry_)
    !![
    <referenceConstruct object="surveyGeometry_" constructor="surveyGeometryMuzzin2013ULTRAVISTA(redshiftBin=redshiftInterval,cosmologyFunctions_=cosmologyFunctions_)"/>
    !!]
    ! Create property operators.
    !! Muzzin et al. (2013) computed stellar masses for a Chabrier (2003) IMF, and then increased them by 0.04 dex to convert to a
    !! Kroupa (2001) IMF. We therefore first convert model masses from the model IMF to the Chabrier (2003) IMF, and then apply the
    !! same 0.04 dex shift. The Chabrier (2003) IMF is represented by the "chabrier2001" IMF class with its default parameters, which
    !! follow Chabrier (2003). If the model IMF is identical no conversion is made.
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
    !! The 0.04 dex shift from Chabrier (2003) to Kroupa (2001) masses applied by Muzzin et al. (2013).
    allocate(outputAnalysisPropertyOperatorKroupa_)
    !![
    <referenceConstruct object="outputAnalysisPropertyOperatorKroupa_" constructor="outputAnalysisPropertyOperatorSystematicPolynomial(errorPolynomialZeroPoint,[0.04d0])"/>
    !!]
    !! Systematic error model.
    allocate(outputAnalysisPropertyOperatorSystematicPolynomial_)
    !![
    <referenceConstruct object="outputAnalysisPropertyOperatorSystematicPolynomial_" constructor="outputAnalysisPropertyOperatorSystematicPolynomial(errorPolynomialZeroPoint,systematicErrorPolynomialCoefficient)"/>
    !!]
    !! Apply the IMF conversion and the shift to Kroupa (2001) masses first, so that the systematic error model is evaluated at
    !! masses as reported by Muzzin et al. (2013).
    allocate(propertyOperatorSequence          )
    allocate(propertyOperatorSequence%next     )
    allocate(propertyOperatorSequence%next%next)
    propertyOperatorSequence          %operator_ => outputAnalysisPropertyOperatorIMFConversion_
    propertyOperatorSequence%next     %operator_ => outputAnalysisPropertyOperatorKroupa_
    propertyOperatorSequence%next%next%operator_ => outputAnalysisPropertyOperatorSystematicPolynomial_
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
    self%outputAnalysisMassFunctionStellar=                                                                                        &
         & outputAnalysisMassFunctionStellar(                                                                                      &
         &                                   var_str('Muzzin2013ULTRAVISTAz')//redshiftInterval                                  , &
         &                                   description                                                                         , &
         &                                   char(inputPath(pathTypeDataStatic)//'/observations/massFunctionsStellar/'//fileName), &
         &                                   galacticFilter_                                                                     , &
         &                                   surveyGeometry_                                                                     , &
         &                                   cosmologyFunctions_                                                                 , &
         &                                   cosmologyFunctionsData                                                              , &
         &                                   outputAnalysisPropertyOperator_                                                     , &
         &                                   outputAnalysisDistributionOperator_                                                 , &
         &                                   outputTimes_           , &
         &                                   covarianceBinomialBinsPerDecade                                                     , &
         &                                   covarianceBinomialMassHaloMinimum                                                   , &
         &                                   covarianceBinomialMassHaloMaximum                                                     &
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
    <objectDestructor name="outputAnalysisPropertyOperatorKroupa_"                   />
    <objectDestructor name="outputAnalysisDistributionOperatorRandomErrorIMF_"       />
    <objectDestructor name="outputAnalysisDistributionOperator_"                     />
    <objectDestructor name="outputAnalysisDistributionOperatorGravitationalLensing_" />
    <objectDestructor name="outputAnalysisDistributionOperatorRandomErrorPolynomial_"/>
    !!]
    nullify(distributionOperatorSequence)
    nullify(propertyOperatorSequence    )
    return
  end function massFunctionStellarULTRAVISTAConstructorInternal

  subroutine massFunctionStellarULTRAVISTADestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`outputAnalysisMassFunctionStellarULTRAVISTA` output analysis class.
    !!}
    implicit none
    type(outputAnalysisMassFunctionStellarULTRAVISTA), intent(inout) :: self

    !![
    <objectDestructor name="self%gravitationalLensing_"/>
    <objectDestructor name="self%initialMassFunction_" />
    <objectDestructor name="self%stellarAstrophysics_" />
    <objectDestructor name="self%stellarFeedback_"     />
    <objectDestructor name="self%supernovaeTypeIa_"    />
    !!]
    return
  end subroutine massFunctionStellarULTRAVISTADestructor
