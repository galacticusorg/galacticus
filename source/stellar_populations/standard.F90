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
  Implements a standard stellar population class.
  !!}

  use :: Numerical_Interpolation                   , only : interpolator
  use :: Stellar_Astrophysics                      , only : stellarAstrophysics     , stellarAstrophysicsClass
  use :: Stellar_Feedback                          , only : stellarFeedback         , stellarFeedbackClass
  use :: Stellar_Population_Spectra                , only : stellarPopulationSpectra, stellarPopulationSpectraClass
  use :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunction     , initialMassFunctionClass
  use :: Supernovae_Type_Ia                        , only : supernovaeTypeIa        , supernovaeTypeIaClass
  use :: ISO_Varying_String                        , only : varying_string

  abstract interface
     !!{RST
     Interface for stellar population property integrands.
     !!}
     double precision function integrandTemplate(massInitial)
       double precision, intent(in   ) :: massInitial
     end function integrandTemplate
  end interface

  type :: populationTable
     !!{RST
     Table used to store properties of the stellar population as a function of age and metallicity.
     !!}
     type            (varying_string   )                              :: label
     procedure       (integrandTemplate), pointer    , nopass         :: integrand
     double precision                   , allocatable, dimension(:  ) :: age              , metallicity
     double precision                   , allocatable, dimension(:,:) :: property
     double precision                                                 :: toleranceAbsolute, toleranceRelative
     type            (interpolator     )                              :: interpolatorAge  , interpolatorMetallicity
     logical                                                          :: computed         , instantaneousApproximation
   contains
     !![
     <methods docformat="rst">
       <method method="assignment(=)" description="Assign postprocessor list objects."/>       
     </methods>
     !!]
     procedure ::                  populationTableAssign
     generic   :: assignment(=) => populationTableAssign
  end type populationTable

  interface populationTable
     !!{RST
     Constructors for the ``populationTable`` class.
     !!}
     module procedure populationTableConstructor
  end interface populationTable

  !![
  <stellarPopulation name="stellarPopulationStandard" docformat="rst">
    <description>
    A standard stellar population class, which uses a fully non-instantaneous, metal-dependent calculation of recycling, metal production and rates. These rates are determined from the :galacticus-class:`stellarPopulationClass` object provided by a :galacticus-class:`stellarPopulationSelectorClass`.

    It is possible to force this method to operate in the instantaneous recycling approximation limit (which can be useful for testing and comparison). Three parameters control this, independently, for the three quantities that are computed: ``instantaneousRecyclingApproximation`` (recycling of mass), ``instantaneousYieldApproximation`` (metal yields), and ``instantaneousEnergyInputApproximation`` (energy input). For example, to use the approximation for all three:

    .. code-block:: xml

       &lt;stellarPopulation value="standard"&gt;
         &lt;!-- Force the calculation of recycling to be done       --&gt;
         &lt;!-- assuming the instantaneous recycling approximation  --&gt;
         &lt;instantaneousRecyclingApproximation value="true"/&gt;
         &lt;!-- Force the calculation of yields to be done          --&gt;
         &lt;!-- assuming the instantaneous recycling approximation  --&gt;
         &lt;instantaneousYieldApproximation value="true"/&gt;
         &lt;!-- Force the calculation of energy input to be done    --&gt;
         &lt;!-- assuming the instantaneous recycling approximation  --&gt;
         &lt;instantaneousEnergyInputApproximation value="true"/&gt;
         &lt;!-- Set the mass of stars which should be used as the    --&gt;
         &lt;!-- dividing line between long-lived and instantaneously --&gt;
         &lt;!-- evolving in this approximation.                      --&gt;
         &lt;massLongLived value="1.0"/&gt;
         &lt;!-- Set the effective age of populations to use in this --&gt;
         &lt;!-- approximation when computing SNe numbers.           --&gt;
         &lt;ageEffective value="13.8"/&gt;
       &lt;/stellarPopulation&gt;

    In this approximation: recycling and the yields of isolated stars are computed assuming that all stars with mass greater than
    ``massLongLived`` evolve instantaneously and that less massive stars never evolve; the yield from, and mass returned by, Type
    Ia supernovae are computed for a population of age ``ageEffective``; energy input (from stellar winds and supernovae) is
    computed assuming that stars with mass greater than ``massLongLived`` instantaneously reach an age of ``ageEffective``, while
    less massive stars contribute nothing; and all populations are treated as having Solar metallicity.

    Separately, the recycled fraction and metal yield of a population in the instantaneous approximation (as returned by the ``recycledFractionInstantaneous`` and ``yieldInstantaneous`` methods, used, for example, by :galacticus-class:`posteriorSampleLikelihoodSEDFit`) can be specified directly:

    .. code-block:: xml

       &lt;stellarPopulation value="standard"&gt;
         &lt;!-- Set the recycled fraction and yield --&gt;
         &lt;recycledFraction value="0.35"/&gt;
         &lt;metalYield       value="0.02"/&gt;
       &lt;/stellarPopulation&gt;

    If they are not specified, they are computed by integrating the recycling and yield rates of a Solar metallicity population up to an age of ``ageEffective``. These parameters do not change the recycling and yield rates themselves, which are always computed as described above.
    </description>
   <stateStorable>
    <!-- Not stored: recycleFraction, energyOutput, yield - tables built on demand, and each records whether it has been built, so
         a restored object rebuilds them when needed. -->
    <exclude variables="recycleFraction, energyOutput, yield"/>
   </stateStorable>
  </stellarPopulation>
  !!]
  type, extends(stellarPopulationClass) :: stellarPopulationStandard
     !!{RST
     A standard stellar population class.
     !!}
     private
     logical                                                                    :: instantaneousRecyclingApproximation          , instantaneousYieldApproximation, &
         &                                                                         instantaneousEnergyInputApproximation        , metalYieldInitialized          , &
          &                                                                        recycledFractionInitialized
     double precision                                                           :: massLongLived                                , ageEffective                   , &
          &                                                                        recycledFraction_                            , metalYield_                    , &
          &                                                                        recycledFraction                             , metalYield
     class           (stellarAstrophysicsClass     ), pointer                   :: stellarAstrophysics_                => null()
     class           (initialMassFunctionClass     ), pointer                   :: initialMassFunction_                => null()
     class           (stellarFeedbackClass         ), pointer                   :: stellarFeedback_                    => null()
     class           (supernovaeTypeIaClass        ), pointer                   :: supernovaeTypeIa_                   => null()
     class           (stellarPopulationSpectraClass), pointer                   :: stellarPopulationSpectra_           => null()
     type            (populationTable              )                            :: recycleFraction
     type            (populationTable              )                            :: energyOutput
     type            (populationTable              ), allocatable, dimension(:) :: yield
   contains
     !![
     <methods docformat="rst">
       <method description="Return true if the star of given initial mass and metallicity has evolved off of the main sequence by the given age." method="starIsEvolved" />
       <method description="Interpolate in the given property to return the mean rate of production of that property from the stellar population between the given minimum and maximum ages." method="interpolate" />
     </methods>
     !!]
     final     ::                                  standardDestructor
     procedure :: rateRecycling                 => standardRateRecycling
     procedure :: rateYield                     => standardRateYield
     procedure :: rateEnergy                    => standardRateEnergy
     procedure :: recycledFractionInstantaneous => standardRecycledFractionInstantaneous
     procedure :: yieldInstantaneous            => standardYieldInstantaneous
     procedure :: starIsEvolved                 => standardStarIsEvolved
     procedure :: interpolate                   => standardInterpolate
     procedure :: spectra                       => standardSpectra
  end type stellarPopulationStandard

  interface stellarPopulationStandard
     !!{RST
     Constructors for the :galacticus-class:`stellarPopulationStandard` stellar population class.
     !!}
     module procedure standardConstructorParameters
     module procedure standardConstructorInternal
  end interface stellarPopulationStandard

  ! Module-scope variables used in integrations.
  class           (stellarPopulationStandard), pointer   :: self_
  double precision                                       :: lifetime_                     , metallicity_
  integer                                                :: indexElement_
  class           (stellarAstrophysicsClass ), pointer   :: stellarAstrophysics_
  class           (initialMassFunctionClass ), pointer   :: initialMassFunction_
  class           (stellarFeedbackClass     ), pointer   :: stellarFeedback_
  class           (supernovaeTypeIaClass    ), pointer   :: supernovaeTypeIa_
  logical                                                :: instantaneousApproximation
  !$omp threadprivate(indexElement_,self_,lifetime_,metallicity_,stellarAstrophysics_,initialMassFunction_,stellarFeedback_,supernovaeTypeIa_,instantaneousApproximation)

  ! Tabulation resolution.
  integer                                    , parameter :: tableMetallicityCount  =10
  integer                                    , parameter :: tableAgeCount          =50
  double precision                           , parameter :: tableMetallicityMinimum=1.0d-4
  double precision                           , parameter :: tableMetallicityMaximum=0.6d-1
  double precision                           , parameter :: tableAgeMinimum        =1.0d-3
  double precision                           , parameter :: tableAgeMaximum        =1.0d+2

  ! File format version. Version 2 marks tables computed after `stellarAstrophysicsFile` began to find turn-off masses by inverting
  ! its stellar lifetimes: tables of earlier versions used non-monotonic turn-off masses (which set the timing of Type Ia
  ! supernovae), and since that change does not alter the descriptor from which table file names are derived, they must be
  ! invalidated explicitly.
  integer                                    , parameter :: fileFormatCurrent      =2

contains

  function populationTableConstructor(label,integrand,toleranceAbsolute,toleranceRelative,instantaneousApproximation) result(self)
    !!{RST
    Constructor for the :galacticus-class:`stellarPopulationStandard` stellar population class which takes a parameter list as input.
    !!}
    implicit none
    type            (populationTable)                :: self
    character       (len=*          ), intent(in   ) :: label
    double precision                 , external      :: integrand
    double precision                 , intent(in   ) :: toleranceAbsolute         , toleranceRelative
    logical                          , intent(in   ) :: instantaneousApproximation
    !![
    <constructorAssign variables="label, *integrand, toleranceAbsolute, toleranceRelative, instantaneousApproximation"/>
    !!]

    self%computed=.false.
    return
  end function populationTableConstructor

  function standardConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`stellarPopulationStandard` stellar population class which takes a parameter list as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (stellarPopulationStandard    )                :: self
    type            (inputParameters              ), intent(inout) :: parameters
    class           (initialMassFunctionClass     ), pointer       :: initialMassFunction_
    class           (stellarAstrophysicsClass     ), pointer       :: stellarAstrophysics_
    class           (stellarFeedbackClass         ), pointer       :: stellarFeedback_
    class           (supernovaeTypeIaClass        ), pointer       :: supernovaeTypeIa_
    class           (stellarPopulationSpectraClass), pointer       :: stellarPopulationSpectra_
    logical                                                        :: instantaneousRecyclingApproximation  , instantaneousYieldApproximation, &
         &                                                            instantaneousEnergyInputApproximation
    double precision                                               :: massLongLived                        , ageEffective                   , &
         &                                                            recycledFraction                     , metalYield
    !$GLC attributes initialized :: self

    !![
    <inputParameter docformat="rst">
      <name>instantaneousRecyclingApproximation</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, then use an instantaneous recycling approximation when computing recycling rates.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>instantaneousYieldApproximation</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, then use an instantaneous recycling approximation when computing yield rates.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>instantaneousEnergyInputApproximation</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, then use an instantaneous recycling approximation when computing energy input rates.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massLongLived</name>
      <defaultValue>1.0d0</defaultValue>
      <description>
      The mass below which stars are assumed to be infinitely long-lived in the instantaneous approximation for stellar evolution.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>ageEffective</name>
      <defaultValue>13.8d0</defaultValue>
      <description>
      The effective age to use for computing SNeIa yield when using the instantaneous stellar evolution approximation.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>recycledFraction</name>
      <defaultValue>0.0d0</defaultValue>
      <description>
      The recycled fraction to use in the instantaneous stellar evolution approximation. (If not specified it will be computed internally.)
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>metalYield</name>
      <defaultValue>0.0d0</defaultValue>
      <description>
      The metal yield to use in the instantaneous stellar evolution approximation. (If not specified it will be computed internally.)
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="initialMassFunction"      name="initialMassFunction_"      source="parameters"/>
    <objectBuilder class="stellarAstrophysics"      name="stellarAstrophysics_"      source="parameters"/>
    <objectBuilder class="stellarFeedback"          name="stellarFeedback_"          source="parameters"/>
    <objectBuilder class="supernovaeTypeIa"         name="supernovaeTypeIa_"         source="parameters"/>
    <objectBuilder class="stellarPopulationSpectra" name="stellarPopulationSpectra_" source="parameters"/>
    <conditionalCall>
    <call>
     self=stellarPopulationStandard(                                                                  &amp;
      &amp;                                                    instantaneousRecyclingApproximation  , &amp;
      &amp;                                                    instantaneousYieldApproximation      , &amp;
      &amp;                                                    instantaneousEnergyInputApproximation, &amp;
      &amp;                                                    massLongLived                        , &amp;
      &amp;                                                    ageEffective                         , &amp;
      &amp;                          initialMassFunction_     =initialMassFunction_                 , &amp;
      &amp;                          stellarAstrophysics_     =stellarAstrophysics_                 , &amp;
      &amp;                          stellarFeedback_         =stellarFeedback_                     , &amp;
      &amp;                          supernovaeTypeIa_        =supernovaeTypeIa_                    , &amp;
      &amp;                          stellarPopulationSpectra_=stellarPopulationSpectra_              &amp;
      &amp;                          {conditions}                                                     &amp;
      &amp;                         )
     </call>
     <argument name="recycledFraction" value="recycledFraction" parameterPresent="parameters"/>
     <argument name="metalYield"       value="metalYield"       parameterPresent="parameters"/>
    </conditionalCall>
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="initialMassFunction_"     />
    <objectDestructor name="stellarAstrophysics_"     />
    <objectDestructor name="stellarFeedback_"         />
    <objectDestructor name="supernovaeTypeIa_"        />
    <objectDestructor name="stellarPopulationSpectra_"/>
    !!]
    return
  end function standardConstructorParameters

  function standardConstructorInternal(instantaneousRecyclingApproximation,instantaneousYieldApproximation,instantaneousEnergyInputApproximation,massLongLived,ageEffective,recycledFraction,metalYield,initialMassFunction_,stellarAstrophysics_,stellarFeedback_,supernovaeTypeIa_,stellarPopulationSpectra_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`stellarPopulationStandard` stellar population.
    !!}
    use :: Abundances_Structure, only : Abundances_Names, Abundances_Property_Count
    implicit none
    type            (stellarPopulationStandard    )                          :: self
    logical                                        , intent(in   )           :: instantaneousRecyclingApproximation  , instantaneousYieldApproximation, &
         &                                                                      instantaneousEnergyInputApproximation
    double precision                               , intent(in   )           :: massLongLived                        , ageEffective
    double precision                               , intent(in   ), optional :: recycledFraction                     , metalYield
    class           (initialMassFunctionClass     ), intent(in   ), target   :: initialMassFunction_
    class           (stellarAstrophysicsClass     ), intent(in   ), target   :: stellarAstrophysics_
    class           (stellarFeedbackClass         ), intent(in   ), target   :: stellarFeedback_
    class           (supernovaeTypeIaClass        ), intent(in   ), target   :: supernovaeTypeIa_
    class           (stellarPopulationSpectraClass), intent(in   ), target   :: stellarPopulationSpectra_
    integer                                                                  :: i                                    , countElements
    type       (varying_string                        )             :: abundancesName
    !![
    <constructorAssign variables="instantaneousRecyclingApproximation, instantaneousYieldApproximation, instantaneousEnergyInputApproximation, massLongLived, ageEffective, *initialMassFunction_, *stellarAstrophysics_, *stellarFeedback_, *supernovaeTypeIa_, *stellarPopulationSpectra_"/>
    !!]

    self%recycledFractionInitialized=present(recycledFraction)
    self%metalYieldInitialized      =present(metalYield      )
    if (self%recycledFractionInitialized) then
       self%recycledFraction_=recycledFraction
       self%recycledFraction =recycledFraction
    else
       self%recycledFraction_=-huge(0.0d0)
       self%recycledFraction =-huge(0.0d0)
    end if
    if (self%metalYieldInitialized      ) then
       self%metalYield_      =metalYield
       self%metalYield       =metalYield
    else
       self%metalYield_      =-huge(0.0d0)
       self%metalYield       = huge(0.0d0)
    end if
    countElements=Abundances_Property_Count()
    self   %recycleFraction   =populationTable('recycledFraction'  ,standardIntegrandRecycledFraction,toleranceAbsolute=1.0d-3,toleranceRelative=1.0d-4,instantaneousApproximation=instantaneousRecyclingApproximation  )
    self   %energyOutput      =populationTable('energyOutput'      ,standardIntegrandEnergyOutput    ,toleranceAbsolute=0.0d+0,toleranceRelative=1.0d-3,instantaneousApproximation=instantaneousEnergyInputApproximation)
    allocate(self%yield(countElements))
    do i=1,countElements
       abundancesName         ='yield'//Abundances_Names(i)
       self%yield          (i)=populationTable(char(abundancesName),standardIntegrandYield           ,toleranceAbsolute=1.0d-4,toleranceRelative=1.0d-5,instantaneousApproximation=instantaneousYieldApproximation      )
    end do
    return
  end function standardConstructorInternal

  subroutine standardDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`stellarPopulationStandard` stellar population class.
    !!}
    implicit none
    type(stellarPopulationStandard), intent(inout) :: self

    !![
    <objectDestructor name="self%initialMassFunction_"     />
    <objectDestructor name="self%stellarAstrophysics_"     />
    <objectDestructor name="self%stellarFeedback_"         />
    <objectDestructor name="self%supernovaeTypeIa_"        />
    <objectDestructor name="self%stellarPopulationSpectra_"/>
    !!]
    return
  end subroutine standardDestructor

  subroutine populationTableAssign(to,from)
    !!{RST
    Assignment operator for :galacticus-class:`populationTable` objects.
    !!}
    implicit none
    class(populationTable), intent(  out) :: to
    class(populationTable), intent(in   ) :: from

    if (allocated(to%age)) deallocate(to%age)
    if (allocated(to%metallicity)) deallocate(to%metallicity)
    if (allocated(to%property)) deallocate(to%property)
    if (allocated(from%age)) then
       allocate(to%age,mold=from%age)
       to%age=from%age
    end if
    if (allocated(from%metallicity)) then
       allocate(to%metallicity,mold=from%metallicity)
       to%metallicity=from%metallicity
    end if
    if (allocated(from%property)) then
       allocate(to%property,mold=from%property)
       to%property=from%property
    end if
    to%integrand                  => from%integrand
    to%label                      =  from%label
    to%toleranceAbsolute          =  from%toleranceAbsolute
    to%toleranceRelative          =  from%toleranceRelative
    to%interpolatorAge            =  from%interpolatorAge
    to%interpolatorMetallicity    =  from%interpolatorMetallicity
    to%computed                   =  from%computed
    to%instantaneousApproximation =  from%instantaneousApproximation
    return
  end subroutine populationTableAssign
  
  double precision function standardRateRecycling(self,abundances_,ageMinimum,ageMaximum)
    !!{RST
    Return the rate at which mass is being recycled from this stellar population. The mean recycling rate (i.e. the fraction of the population's mass returned to the :term:`ISM` per Gyr) is computed between the given ``ageMinimum`` and ``ageMaximum`` (in Gyr).
    !!}
    implicit none
    class           (stellarPopulationStandard), intent(inout) :: self
    double precision                           , intent(in   ) :: ageMinimum , ageMaximum
    type            (abundances               ), intent(in   ) :: abundances_

    standardRateRecycling=self%interpolate(abundances_,ageMinimum,ageMaximum,self%recycleFraction)
    return
  end function standardRateRecycling

  double precision function standardRateYield(self,abundances_,ageMinimum,ageMaximum,elementIndex)
    !!{RST
    Return the rate at which mass is being recycled from this stellar population. The mean recycling rate (i.e. the fraction of the population's mass returned to the :term:`ISM` per Gyr) is computed between the given ``ageMinimum`` and ``ageMaximum`` (in Gyr).
    !!}
    use :: Abundances_Structure, only : Abundances_Atomic_Index
    implicit none
    class           (stellarPopulationStandard), intent(inout)           :: self
    double precision                           , intent(in   )           :: ageMinimum  , ageMaximum
    type            (abundances               ), intent(in   )           :: abundances_
    integer                                    , intent(in   ), optional :: elementIndex
    !![
    <optionalArgument name="elementIndex" defaultsTo="1"/>
    !!]

    indexElement_    =Abundances_Atomic_Index(elementIndex_)
    standardRateYield=self%interpolate(abundances_,ageMinimum,ageMaximum,self%yield(elementIndex_))
    return
  end function standardRateYield

  double precision function standardRateEnergy(self,abundances_,ageMinimum,ageMaximum)
    !!{RST
    Return the rate at which energy is being output by this stellar population in (km/s)\ :math:`^2` Gyr\ :math:`^{-1}`. The mean energy output rate per Gyr is computed between the given ``ageMinimum`` and ``ageMaximum`` (in Gyr).
    !!}
    implicit none
    class           (stellarPopulationStandard), intent(inout) :: self
    double precision                           , intent(in   ) :: ageMinimum , ageMaximum
    type            (abundances               ), intent(in   ) :: abundances_

    standardRateEnergy=self%interpolate(abundances_,ageMinimum,ageMaximum,self%energyOutput)
    return
  end function standardRateEnergy

  double precision function standardInterpolate(self,abundances_,ageMinimum,ageMaximum,property)
    !!{RST
    Return the rate at which at cumulative property is being produced from this stellar population. The cumulative property is computed on a grid of age and metallicity. This is stored to file and will be read back in on subsequent runs. This is useful as computation of the table is relatively slow.
    !!}
    use            :: Abundances_Structure            , only : Abundances_Get_Metallicity
    use            :: Dates_and_Times                 , only : Formatted_Date_and_Time
    use            :: Display                         , only : displayCounter                   , displayCounterClear , displayIndent, displayUnindent, &
          &                                                    verbosityLevelWorking            , displayMessage
    use            :: File_Utilities                  , only : Directory_Make                   , File_Exists         , File_Lock    , File_Path      , &
          &                                                    File_Unlock                      , lockDescriptor      , File_Remove
    use            :: Error                           , only : Error_Report
    use            :: Input_Paths                     , only : inputPath                        , pathTypeDataDynamic
    use            :: HDF5_Access                     , only : hdf5Access
    use            :: IO_HDF5                         , only : hdf5File                         , hdf5Dataset
    use, intrinsic :: ISO_C_Binding                   , only : c_size_t
    use            :: Input_Parameters                , only : inputParameters
    use            :: Numerical_Constants_Astronomical, only : metallicitySolar
    use            :: Numerical_Integration2          , only : integratorCompositeGaussKronrod1D
    use            :: Numerical_Ranges                , only : Make_Range                       , rangeTypeLogarithmic
    use            :: Table_Labels                    , only : extrapolationTypeExtrapolate
    implicit none
    class           (stellarPopulationStandard        ), intent(inout), target :: self
    double precision                                   , intent(in   )         :: ageMinimum        , ageMaximum
    type            (abundances                       ), intent(in   )         :: abundances_
    type            (populationTable                  ), intent(inout)         :: property
    double precision                                   , dimension(2)          :: metallicityFactors, rate            , &
         &                                                                        propertyCumulative, age
    double precision                                   , dimension(0:1,2)      :: ageFactors
    type            (inputParameters                  ), save                  :: descriptor
    !$omp threadprivate(descriptor)
    integer         (c_size_t                         )                        :: metallicityIndex
    integer         (c_size_t                         ), dimension(2)          :: ageIndex
    type            (integratorCompositeGaussKronrod1D)                        :: integrator_
    integer                                                                    :: fileFormat        , iAge            , &
         &                                                                        iMetallicity      , loopCount       , &
         &                                                                        loopCountTotal    , i
    double precision                                                           :: maximumMass       , minimumMass     , &
         &                                                                        metallicity
    character       (len=20                           )                        :: progressMessage

    ! Compute the property if not already done.
    if (.not.property%computed) then
     coldPathScope: block
       type   (varying_string) :: fileName, descriptorString
       type   (lockDescriptor) :: lock
       logical                 :: makeFile
       ! Check for previously computed data.
       makeFile=.false.
       fileName=inputPath(pathTypeDataDynamic)//'stellarPopulations/'//property%label//'_'//self%hashedDescriptor(includeSourceDigest=.true.,includeFileModificationTimes=.true.)//'.hdf5'
       call Directory_Make(File_Path(fileName))
       ! Always obtain the file lock before the hdf5Access lock to avoid deadlocks between OpenMP threads.
       call File_Lock(fileName,lock,lockIsShared=.false.)
       if (File_Exists(fileName)) then
          ! Open the file containing cumulative property data.
          call displayIndent('Reading file: '//fileName,verbosityLevelWorking)
          !$ call hdf5Access%set()
          hdf5FormatScope: block
            type(hdf5File  ) :: file
            file=hdf5File(fileName,readOnly=.true.)
            if (file%hasAttribute('fileFormat')) then
               call file%readAttribute('fileFormat',fileFormat)
            else
               fileFormat=-1
            end if
            ! A file lacking the property is treated as stale. (Earlier versions created the file before tabulating the
            ! property, so left such a file if the run was interrupted during tabulation.)
            if (.not.file%hasDataset(char(property%label))) fileFormat=-1
          end block hdf5FormatScope
          !$ call hdf5Access%unset()
          if (fileFormat /= fileFormatCurrent) then
             ! The file is stale or incomplete - remove it so that it will be rebuilt.
             makeFile=.true.
             call File_Remove(fileName)
             call displayUnindent('done',verbosityLevelWorking)
          end if
       else
          makeFile=.true.
       end if
       if (.not.makeFile) then
          ! Read the cumulative property data from file.
          !$ call hdf5Access%set()
          hdf5ReadScope: block
            type(hdf5File  ) :: file
            file=hdf5File(fileName,readOnly=.true.)
            call file%readDataset("age"               ,property%age        )
            call file%readDataset("metallicity"       ,property%metallicity)
            call file%readDataset(char(property%label),property%property   )
          end block hdf5ReadScope
          !$ call hdf5Access%unset()
          call displayUnindent('done',verbosityLevelWorking)
       else
          allocate(property%age        (tableAgeCount                      ))
          allocate(property%metallicity(              tableMetallicityCount))
          allocate(property%property   (tableAgeCount,tableMetallicityCount))
          property%metallicity(1                              )=0.0d0
          property%metallicity(2:tableMetallicityCount)=Make_Range(tableMetallicityMinimum,tableMetallicityMaximum,tableMetallicityCount-1,rangeType=rangeTypeLogarithmic)
          property%age                                 =Make_Range(tableAgeMinimum        ,tableAgeMaximum        ,tableAgeCount          ,rangeType=rangeTypeLogarithmic)
          ! Loop over ages and metallicities and compute the property.
          call displayIndent('Tabulating property: '//char(property%label),verbosityLevelWorking)
          call displayCounter(0,.true.,verbosityLevelWorking)
          loopCountTotal             =  +tableMetallicityCount &
               &                        *tableAgeCount
          loopCount                  =   0
          self_                      =>  self
          instantaneousApproximation =   property%instantaneousApproximation
          !$omp parallel private (iAge,iMetallicity,progressMessage,minimumMass,maximumMass,integrator_) copyin(self_,indexElement_,instantaneousApproximation)
          allocate(stellarAstrophysics_,mold=self%stellarAstrophysics_)
          allocate(initialMassFunction_,mold=self%initialMassFunction_)
          allocate(stellarFeedback_    ,mold=self%stellarFeedback_    )
          allocate(supernovaeTypeIa_   ,mold=self%supernovaeTypeIa_   )
          !$omp critical(stellarPopulationsStandardDeepCopy)
          !![
          <deepCopyReset variables="self%stellarAstrophysics_ self%initialMassFunction_ self%stellarFeedback_ self%supernovaeTypeIa_"/>
          <deepCopy source="self%stellarAstrophysics_" destination="stellarAstrophysics_"/>
          <deepCopy source="self%initialMassFunction_" destination="initialMassFunction_"/>
          <deepCopy source="self%stellarFeedback_"     destination="stellarFeedback_"    />
          <deepCopy source="self%supernovaeTypeIa_"    destination="supernovaeTypeIa_"   />
          <deepCopyFinalize variables="stellarAstrophysics_ initialMassFunction_ stellarFeedback_ supernovaeTypeIa_"/>
          !!]
          !$omp end critical(stellarPopulationsStandardDeepCopy)
          !$omp barrier
          call integrator_%initialize  (24                        ,61                        )
          call integrator_%toleranceSet(property%toleranceAbsolute,property%toleranceRelative)
          call integrator_%integrandSet(property%integrand                                   )
          !$omp do schedule(dynamic)
          do i=0,loopCountTotal-1
             iMetallicity=mod( i                  ,tableMetallicityCount)+1
             iAge        =    (i-(iMetallicity-1))/tableMetallicityCount +1
             lifetime_   =property%age(iAge)
             ! Set the metallicity. If using the instantaneous recycling approximation, assume Solar metallicity always.
             if (instantaneousApproximation) then
                metallicity_=metallicitySolar
             else
                metallicity_=property%metallicity(iMetallicity)
             end if
             ! Find the minimum and maximum masses to integrate over for this IMF.
             minimumMass=self%initialMassFunction_%massMinimum()
             maximumMass=self%initialMassFunction_%massMaximum()
             ! Integrate ejected mass over the IMF between these limits.
             property%property(iAge,iMetallicity)=integrator_%evaluate(minimumMass,maximumMass)
             ! Update the counter.
             !$omp atomic
             loopCount=loopCount+1
             call displayCounter(                                                   &
                  &              int(100.0d0*dble(loopCount)/dble(loopCountTotal)), &
                  &              .false.                                          , &
                  &              verbosityLevelWorking                              &
                  &             )
          end do
          !$omp end do
          !![
          <objectDestructor name="stellarAstrophysics_"/>
          <objectDestructor name="initialMassFunction_"/>
          <objectDestructor name="stellarFeedback_"    />
          <objectDestructor name="supernovaeTypeIa_"   />
          !!]
          !$omp end parallel
          do iAge=1,tableAgeCount
             do iMetallicity=1,tableMetallicityCount
                ! Enforce monotonicity in the cumulative property. Non-monotonicity can arise due to the vagaries of
                ! interpolating stellar lifetimes in an irregular grid of stellar models.
                if (iAge > 1 )                                        &
                     & property%property       (iAge  ,iMetallicity)  &
                     &   =max(                                        &
                     &        property%property(iAge  ,iMetallicity), &
                     &        property%property(iAge-1,iMetallicity)  &
                     &       )
             end do
          end do
          call displayCounterClear(           verbosityLevelWorking)
          call displayUnindent    ('finished',verbosityLevelWorking)
          ! Write the tabulation to file. Everything is written only once the tabulation is complete, so that a run interrupted
          ! during tabulation leaves no file.
          descriptor=inputParameters()
          call self%descriptor(descriptor,includeClass=.true.)
          descriptorString=descriptor%serializeToString()
          call descriptor%destroy()
          !$ call hdf5Access%set()
          hdfWriteScope: block
            type(hdf5File   ) :: file
            type(hdf5Dataset) :: dataset
            file=hdf5File(fileName)
            call file   %writeAttribute(fileFormatCurrent                                                        ,'fileFormat'                                )
            call file   %writeAttribute(char(property%label           )                                          ,'description'                               )
            call file   %writeAttribute('Computed by Galacticus'                                                 ,'source'                                    )
            call file   %writeAttribute(char(Formatted_Date_and_Time())                                          ,'date'                                      )
            call file   %writeAttribute(char(descriptorString         )                                          ,'parameters'                                )
            call file   %writeDataset  (property%age                                                             ,'age'               ,datasetReturned=dataset)
            call dataset%writeAttribute('Age of the stellar population in Gyr'                                   ,'description'                               )
            call file   %writeDataset  (property%metallicity                                                     ,'metallicity'       ,datasetReturned=dataset)
            call dataset%writeAttribute('Metallicity (fractional mass of total metals) of the stellar population','description'                               )
            call file   %writeDataset  (property%property                                                        ,char(property%label)                        )
          end block hdfWriteScope
          !$ call hdf5Access%unset()
          call displayMessage('Storing to file: '//fileName,verbosityLevelWorking)
       end if
       call File_Unlock(lock)
       ! Build interpolators.
       property%interpolatorMetallicity=interpolator(property%metallicity                                               )
       property%interpolatorAge        =interpolator(property%age        ,extrapolationType=extrapolationTypeExtrapolate)
       ! Record that this IMF has now been tabulated.
       property%computed=.true.
     end block coldPathScope
    end if
    ! Interpolate to get the derivative in the property at two adjacent metallicities.
    metallicity=max(Abundances_Get_Metallicity(abundances_),0.0d0)
    if (metallicity > property%metallicity(size(property%metallicity))) then
       metallicityIndex=size(property%metallicity)
       metallicityFactors=[1.0d0,0.0d0]
    else
       call property%interpolatorMetallicity%linearFactors(metallicity,metallicityIndex,metallicityFactors)
    end if
    ! Interpolate in age at both metallicities. The age interpolator is linear
    ! (and constructed with no interpolationType override), so the locate+weights
    ! returned by linearFactors are sufficient to compute the result manually.
    ! Computing them once per age, then forming each metallicity slice as a cheap
    ! weighted sum, halves the number of interpolator method calls relative to
    ! calling %interpolate four times.
    age=[ageMinimum,ageMaximum]
    do iAge=1,2
       if (age(iAge) < property%age(1)) then
          ! Below the tabulated range interpolate linearly between zero (at zero age) and the first tabulated value. Linear
          ! extrapolation from the tabulated values would not, in general, go to zero at zero age, making the cumulative
          ! property discontinuous there - the mean rate over a very short interval beginning at zero age would then diverge.
          ageIndex  (  iAge)=1_c_size_t
          ageFactors(:,iAge)=[max(age(iAge),0.0d0)/property%age(1),0.0d0]
       else
          call property%interpolatorAge%linearFactors(age(iAge),ageIndex(iAge),ageFactors(:,iAge))
       end if
    end do
    do iMetallicity=0,1
       if (metallicityFactors(iMetallicity+1) /= 0.0d0) then
          ! Get average property between ageMinimum and ageMaximum.
          do iAge=1,2
             propertyCumulative(iAge)=+ageFactors(0,iAge)*property%property(ageIndex(iAge)  ,metallicityIndex+iMetallicity) &
                  &                   +ageFactors(1,iAge)*property%property(ageIndex(iAge)+1,metallicityIndex+iMetallicity)
          end do
          rate(iMetallicity+1)=+(+propertyCumulative(2)-propertyCumulative(1)) &
               &               /(+               age(2)-               age(1))
       else
          rate(iMetallicity+1)=0.0d0
       end if
    end do
    ! Interpolate in metallicity to get the actual rate.
    standardInterpolate=sum(metallicityFactors*rate)
    return
  end function standardInterpolate

  double precision function standardIntegrandRecycledFraction(massInitial)
    !!{RST
    Integrand used in evaluating recycled fractions. Includes the mass ejected by isolated stars, and the mass returned by Type
    Ia supernovae (beyond that already counted as ejected by isolated stars).
    !!}
    implicit none
    double precision, intent(in   ) :: massInitial
    double precision                :: sneIaLifetime

    ! Include mass ejected by isolated stars.
    if (self_%starIsEvolved(massInitial,metallicity_,lifetime_)) then
       standardIntegrandRecycledFraction=+initialMassFunction_%phi        (massInitial             ) &
            &                            *stellarAstrophysics_%massEjected(massInitial,metallicity_)
    else
       standardIntegrandRecycledFraction=+0.0d0
    end if
    ! Include mass returned by Type Ia supernovae.
    if (self_%instantaneousRecyclingApproximation) then
       ! In the instantaneous stellar evolution approximation use the effective age to compute the SNeIa mass returned.
       sneIaLifetime=self_%ageEffective
    else
       ! In the standard calculation simply use the current age.
       sneIaLifetime=lifetime_
    end if
    standardIntegrandRecycledFraction=+standardIntegrandRecycledFraction                                                             &
         &                            +initialMassFunction_%phi        (                     massInitial                           ) &
         &                            *supernovaeTypeIa_   %massEjected(initialMassFunction_,massInitial,sneIaLifetime,metallicity_)
    return
  end function standardIntegrandRecycledFraction

  double precision function standardIntegrandYield(massInitial)
    !!{RST
    Integrand used in evaluating metal yields.
    !!}
    implicit none
    double precision, intent(in   ) :: massInitial
    double precision                :: sneIaLifetime, yieldMass

    ! Include yields from isolated stars.
    if (self_%starIsEvolved(massInitial,metallicity_,lifetime_)) then
       select case (indexElement_)
       case (0)
          ! Total metallicity required.
          yieldMass=stellarAstrophysics_%massYield(massInitial,metallicity_              )
       case default
          ! Individual element required.
          yieldMass=stellarAstrophysics_%massYield(massInitial,metallicity_,indexElement_)
       end select
       standardIntegrandYield=+initialMassFunction_%phi(massInitial) &
            &                 *yieldMass
    else
       standardIntegrandYield=0.0d0
    end if
    ! Include yield from Type Ia supernovae.
    if (self_%instantaneousYieldApproximation) then
       ! In the instantaneous stellar evolution approximation use the effective age to compute the SneIa yield.
       sneIaLifetime=self_%ageEffective
    else
       ! In the standard calculation simply use the current age.
       sneIaLifetime=lifetime_
    end if
    select case (indexElement_)
    case (0)
       ! Total metallicity required.
       yieldMass=supernovaeTypeIa_%yield(initialMassFunction_,massInitial,sneIaLifetime,metallicity_              )
    case default
       yieldMass=supernovaeTypeIa_%yield(initialMassFunction_,massInitial,sneIaLifetime,metallicity_,indexElement_)
    end select
    standardIntegrandYield=+standardIntegrandYield                &
         &                 +initialMassFunction_%phi(massInitial) &
         &                 *yieldMass
    return
  end function standardIntegrandYield

  double precision function standardIntegrandEnergyOutput(massInitial)
    !!{RST
    Integrand used in evaluating energy output.
    !!}
    implicit none
    double precision, intent(in   ) :: massInitial
    double precision                :: lifetime

    if (self_%instantaneousEnergyInputApproximation) then
       ! In the instantaneous stellar evolution approximation, assume stars more massive than the long-lived star cut off
       ! contribute to the energy input (with an age equal to the specified effective age), while less massive stars contribute
       ! nothing.
       if (massInitial > self_%massLongLived) then
          lifetime=self_%ageEffective
       else
          lifetime=0.0d0
       end if
    else
       ! In the standard calculation, simply use the current lifetime.
       lifetime=lifetime_
    end if
    standardIntegrandEnergyOutput=+initialMassFunction_%phi                  (                     massInitial                      ) &
         &                        *stellarFeedback_    %energyInputCumulative(initialMassFunction_,massInitial,lifetime,metallicity_)
    return
  end function standardIntegrandEnergyOutput

  logical function standardStarIsEvolved(self,massInitial,metallicity,age)
    !!{RST
    Returns true if the specified star is evolved by the given ``age``.
    !!}
    implicit none
    class           (stellarPopulationStandard), intent(inout) :: self
    double precision                           , intent(in   ) :: age        , massInitial, &
         &                                                        metallicity

    if (instantaneousApproximation) then
       ! Instantaneous calculation - star is evolved if it is more massive that the specified mass of long-lived stars.
       standardStarIsEvolved=                                      massInitial              > self%massLongLived
    else
       ! Standard calculation - star is evolved if its lifetime is less than the supplied age.
       standardStarIsEvolved=stellarAstrophysics_%lifetime(massInitial,metallicity) < age
    end if
    return
  end function standardStarIsEvolved

  double precision function standardRecycledFractionInstantaneous(self)
    !!{RST
    Return the recycled fraction from the stellar population in the instantaneous approximation.
    !!}
    use :: Numerical_Constants_Astronomical, only : metallicitySolar
    implicit none
    class(stellarPopulationStandard), intent(inout) :: self
    type (abundances               )                :: abundances_

    if (.not.self%recycledFractionInitialized) then
       call abundances_%metallicitySet(metallicitySolar)
       self%recycledFraction_          =self%rateRecycling(abundances_,ageMinimum=0.0d0,ageMaximum=self%ageEffective)*self%ageEffective
       self%recycledFractionInitialized=.true.
    end if
    standardRecycledFractionInstantaneous=self%recycledFraction_
    return
  end function standardRecycledFractionInstantaneous

  double precision function standardYieldInstantaneous(self)
    !!{RST
    Return the metal yield from the stellar population in the instantaneous approximation.
    !!}
    use :: Numerical_Constants_Astronomical, only : metallicitySolar
    implicit none
    class(stellarPopulationStandard), intent(inout) :: self
    type (abundances               )                :: abundances_

    if (.not.self%metalYieldInitialized) then
       call abundances_%metallicitySet(metallicitySolar)
       self%metalYield_          =self%rateYield(abundances_,ageMinimum=0.0d0,ageMaximum=self%ageEffective)*self%ageEffective
       self%metalYieldInitialized=.true.
    end if
    standardYieldInstantaneous=self%metalYield_
    return
  end function standardYieldInstantaneous

  function standardSpectra(self) result(spectra)
    !!{RST
    Return the stellar spectra associated with this population.
    !!}
    implicit none
    class(stellarPopulationSpectraClass), pointer       :: spectra
    class(stellarPopulationStandard    ), intent(inout) :: self

    spectra => self%stellarPopulationSpectra_
    return
  end function standardSpectra
