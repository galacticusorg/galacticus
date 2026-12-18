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
  An implementation of halo profile concentrations using the algorithm of :cite:t:`schneider_structure_2015`.
  !!}

  use :: Cosmological_Density_Field, only : cosmologicalMassVarianceClass, criticalOverdensityClass
  use :: Cosmology_Functions       , only : cosmologyFunctionsClass
  use :: Galacticus_Nodes          , only : treeNode
  use :: Root_Finder               , only : rootFinder

  !![
  <darkMatterProfileConcentration name="darkMatterProfileConcentrationSchneider2015" docformat="rst">
   <description>
   A dark matter profile concentration class in which the concentration using the algorithm of :cite:t:`schneider_structure_2015`. Specifically, a reference model for concentrations in defined in a specific cosmological model. The concentration for a halo of given mass, :math:`M`, and redshift, :math:`z_0`, is then found by finding the redshift of collapse, :math:`z_\mathrm{c}` for the halo by solving:

   .. math::

      \delta_\mathrm{c}(z_\mathrm{c}) = \left( {\pi \over 2} \left[ \sigma^2(f M) - \sigma^2(M) \right]
      \right)^{1/2}+\delta_\mathrm{c}(z_0),

   where :math:`\delta_\mathrm{c}(z)` is the critical overdensity for collapse at redshift :math:`z`, and :math:`f` is the
   fraction of a halo's mass assembled at formation time (given by the ``[massFractionFormation]`` parameter). From this, the mass
   of a halo in the reference model with the same redshift of collapse is found, and the reference model is used to compute the
   concentration of a halo of that mass.

   For some halos no such reference mass exists. For example, for halos below the cut-off in a warm dark matter power spectrum,
   :math:`\sigma^2(f M) - \sigma^2(M) \rightarrow 0`, so that :math:`z_\mathrm{c} \rightarrow z_0`, while in the reference model only
   arbitrarily massive halos collapse at :math:`z_0`. In such cases (a collapse time within a fractional :math:`10^{-6}` of the
   time at which the halo is observed, or no halo in the reference model collapsing as late as :math:`z_\mathrm{c}`) the reference
   mass is set to :math:`10^{30}\mathrm{M}_\odot`, so that the reference model is evaluated far outside the range of masses for
   which it is calibrated. The resulting concentrations are therefore not meaningful (for example, the
   :galacticus-class:`darkMatterProfileConcentrationGao2008` class gives :math:`c \approx 0.04` for such a halo at :math:`z=0`). The
   abundances of such halos are expected to be strongly suppressed, but if they are present in a model the concentrations used to
   construct their density profiles should be limited to a plausible range, for example by using the
   :galacticus-class:`darkMatterProfileScaleRadiusConcentrationLimiter` class.

   The concentration is defined (e.g. relative to :math:`200 \rho_\mathrm{c}`) by the virial density contrast and dark matter
   profile definitions of the reference model, which are built with the reference cosmology. These definitions can be used (e.g.
   by the :galacticus-class:`darkMatterProfileScaleRadiusConcentration` class when ``[correctForConcentrationDefinition]`` is
   true) only if the reference and target models share the same background cosmology (the same cosmic time and matter density
   parameter as functions of expansion factor). Otherwise they would be evaluated in the reference cosmology at the cosmic time of
   the target model, which corresponds to a different redshift, so an error is reported if they are requested in that case.
   </description>
  </darkMatterProfileConcentration>
  !!]
  type, extends(darkMatterProfileConcentrationClass) :: darkMatterProfileConcentrationSchneider2015
     !!{RST
     A dark matter halo profile concentration class implementing the algorithm of :cite:t:`schneider_structure_2015`.
     !!}
     private
     class           (darkMatterProfileConcentrationClass), pointer :: referenceConcentration            => null()
     class           (cosmologyFunctionsClass            ), pointer :: referenceCosmologyFunctions       => null(), cosmologyFunctions_       => null()
     class           (criticalOverdensityClass           ), pointer :: referenceCriticalOverdensity      => null(), criticalOverdensity_      => null()
     class           (cosmologicalMassVarianceClass      ), pointer :: referenceCosmologicalMassVariance => null(), cosmologicalMassVariance_ => null()
     type            (rootFinder                         )          :: finder
     double precision                                               :: massFractionFormation
     logical                                                        :: backgroundCosmologyMatches
   contains
     !![
     <methods docformat="rst">
     <method method="concentrationCompute" description="Compute the concentration for the given ``node``"/>
     </methods>
     !!]
    final     ::                                   schneider2015Destructor
    procedure :: concentration                  => schneider2015Concentration
    procedure :: concentrationMean              => schneider2015ConcentrationMean
    procedure :: concentrationCompute           => schneider2015ConcentrationCompute
    procedure :: densityContrastDefinition      => schneider2015DensityContrastDefinition
    procedure :: darkMatterProfileDMODefinition => schneider2015DarkMatterProfileDefinition
 end type darkMatterProfileConcentrationSchneider2015

  interface darkMatterProfileConcentrationSchneider2015
     !!{RST
     Constructors for the :galacticus-class:`darkMatterProfileConcentrationSchneider2015` dark matter halo profile concentration class.
     !!}
     module procedure schneider2015ConstructorParameters
     module procedure schneider2015ConstructorInternal
  end interface darkMatterProfileConcentrationSchneider2015

  ! Module-scope variables for root finding.
  class           (darkMatterProfileConcentrationSchneider2015), pointer  :: self_
  type            (treeNode                                   ), pointer  :: node_
  double precision                                                        :: massReferencePrevious        , timeCollapseReference                  , &
       &                                                                     time_                        , referenceCollapseMassRootPrevious      , &
       &                                                                     timeNowReference             , timeReference_
  !$omp threadprivate(self_,node_,massReferencePrevious,timeCollapseReference,time_,timeNowReference,timeReference_,referenceCollapseMassRootPrevious)

  ! Upper limit to the reference mass used during root finding.
  double precision                                             , parameter :: massReferenceMinimum=1.0d-30, massReferenceMaximum             =1.0d30

contains

 function schneider2015ConstructorParameters(parameters) result(self)
    !!{RST
    Default constructor for the ``schneider2015`` dark matter halo profile concentration class.
    !!}
    use :: Error           , only : Error_Report
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (darkMatterProfileConcentrationSchneider2015)                :: self
    type            (inputParameters                            ), intent(inout) :: parameters
    type            (inputParameters                            )                :: referenceParameters
    class           (darkMatterProfileConcentrationClass        ), pointer       :: referenceConcentration
    class           (criticalOverdensityClass                   ), pointer       :: referenceCriticalOverdensity     , criticalOverdensity_
    class           (cosmologicalMassVarianceClass              ), pointer       :: referenceCosmologicalMassVariance, cosmologicalMassvariance_
    class           (cosmologyFunctionsClass                    ), pointer       :: referenceCosmologyFunctions      , cosmologyFunctions_
    double precision                                                             :: massFractionFormation

    if (.not.parameters%isPresent('reference',requireValue=.false.)) call Error_Report('parameters must contain a "reference" section'//{introspection:location})
    referenceParameters=parameters%subParameters('reference',requireValue=.false.)
    ! Check and read parameters.
    !![
    <inputParameter docformat="rst">
      <name>massFractionFormation</name>
      <source>parameters</source>
      <defaultValue>0.05d0</defaultValue>
      <description>
      The fraction of a halo's mass assembled at "formation" in the halo concentration algorithm of :cite:t:`schneider_structure_2015`.
      </description>
    </inputParameter>
    <objectBuilder class="darkMatterProfileConcentration" name="referenceConcentration"             source="referenceParameters"/>
    <objectBuilder class="criticalOverdensity"            name="referenceCriticalOverdensity"       source="referenceParameters"/>
    <objectBuilder class="criticalOverdensity"            name="         criticalOverdensity_"      source=         "parameters"/>
    <objectBuilder class="cosmologicalMassVariance"       name="referenceCosmologicalMassVariance"  source="referenceParameters"/>
    <objectBuilder class="cosmologicalMassVariance"       name="         cosmologicalMassVariance_" source=         "parameters"/>
    <objectBuilder class="cosmologyFunctions"             name="referenceCosmologyFunctions"        source="referenceParameters"/>
    <objectBuilder class="cosmologyFunctions"             name="         cosmologyFunctions_"       source=         "parameters"/>
    !!]
    self=darkMatterProfileConcentrationSchneider2015(massFractionFormation,referenceConcentration,referenceCriticalOverdensity,referenceCosmologicalMassVariance,referenceCosmologyFunctions,criticalOverdensity_,cosmologicalMassvariance_,cosmologyFunctions_)
    !![
    <inputParametersValidate source="parameters"         />
    <inputParametersValidate source="referenceParameters"/>
    <objectDestructor name="referenceConcentration"           />
    <objectDestructor name="referenceCriticalOverdensity"     />
    <objectDestructor name="criticalOverdensity_"             />
    <objectDestructor name="referenceCosmologicalMassVariance"/>
    <objectDestructor name="cosmologicalMassVariance_"        />
    <objectDestructor name="referenceCosmologyFunctions"      />
    <objectDestructor name="cosmologyFunctions_"              />
    !!]
    return
  end function schneider2015ConstructorParameters

  function schneider2015ConstructorInternal(massFractionFormation,referenceConcentration,referenceCriticalOverdensity,referenceCosmologicalMassVariance,referenceCosmologyFunctions,criticalOverdensity_,cosmologicalMassvariance_,cosmologyFunctions_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`darkMatterProfileConcentrationSchneider2015` dark matter halo profile concentration class.
    !!}
    use :: Numerical_Comparison, only : Values_Differ
    use :: Root_Finder         , only : rangeExpandMultiplicative, rangeExpandSignExpectNegative, rangeExpandSignExpectPositive
    implicit none
    type            (darkMatterProfileConcentrationSchneider2015)                          :: self
    class           (darkMatterProfileConcentrationClass        ), intent(in   ), target   :: referenceConcentration
    class           (criticalOverdensityClass                   ), intent(in   ), target   :: referenceCriticalOverdensity                                       , criticalOverdensity_
    class           (cosmologicalMassVarianceClass              ), intent(in   ), target   :: referenceCosmologicalMassVariance                                  , cosmologicalMassvariance_
    class           (cosmologyFunctionsClass                    ), intent(in   ), target   :: referenceCosmologyFunctions                                        , cosmologyFunctions_
    double precision                                             , intent(in   )           :: massFractionFormation
    double precision                                             , parameter               :: toleranceAbsolute                =0.0d0                            , toleranceRelative        =1.0d-6
    ! Expansion factors at which the background cosmologies of the reference and target models are compared.
    double precision                                             , parameter, dimension(5) :: expansionFactors                 =[0.05d0,0.1d0,0.25d0,0.5d0,1.0d0]
    double precision                                             , parameter               :: toleranceCosmology               =1.0d-6
    integer                                                                                :: i
    !![
    <constructorAssign variables="massFractionFormation, *referenceConcentration, *referenceCriticalOverdensity, *referenceCosmologicalMassVariance, *referenceCosmologyFunctions, *criticalOverdensity_, *cosmologicalMassvariance_, *cosmologyFunctions_"/>
    !!]

    ! Determine whether the reference and target models share the same background cosmology. If the cosmic time and the matter
    ! density parameter agree at all expansion factors then so do the Hubble parameter and the mean and critical densities, and
    ! so the virial density contrast and dark matter profile definitions of the reference model apply unchanged to the target.
    self%backgroundCosmologyMatches=.true.
    do i=1,size(expansionFactors)
       if     (                                                                                                         &
            &   Values_Differ(                                                                                          &
            &                 self%referenceCosmologyFunctions%cosmicTime        (                expansionFactors(i)), &
            &                 self%cosmologyFunctions_        %cosmicTime        (                expansionFactors(i)), &
            &                 relTol=toleranceCosmology                                                                 &
            &                )                                                                                          &
            &  .or.                                                                                                     &
            &   Values_Differ(                                                                                          &
            &                 self%referenceCosmologyFunctions%omegaMatterEpochal(expansionFactor=expansionFactors(i)), &
            &                 self%cosmologyFunctions_        %omegaMatterEpochal(expansionFactor=expansionFactors(i)), &
            &                 relTol=toleranceCosmology                                                                 &
            &                )                                                                                          &
            & ) self%backgroundCosmologyMatches=.false.
    end do
    ! The root function decreases with reference mass (more massive halos collapse later in a hierarchical reference model), so
    ! it is positive below the root and negative above it. Declaring these signs lets the finder expand only the end of the range
    ! that has not yet bracketed the root.
    self%finder=rootFinder(                                                                      &
         &                 rootFunction                 =schneider2015ReferenceCollapseMassRoot, &
         &                 toleranceAbsolute            =toleranceAbsolute                     , &
         &                 toleranceRelative            =toleranceRelative                     , &
         &                 rangeExpandUpward            =2.0d0                                 , &
         &                 rangeExpandDownward          =0.5d0                                 , &
         &                 rangeExpandType              =rangeExpandMultiplicative             , &
         &                 rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative         , &
         &                 rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive         , &
         &                 rangeUpwardLimit             =massReferenceMaximum                  , &
         &                 rangeDownwardLimit           =massReferenceMinimum                    &
         &                )
    return
  end function schneider2015ConstructorInternal

  subroutine schneider2015Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`darkMatterProfileConcentrationSchneider2015` dark matter halo profile concentration class.
    !!}
    implicit none
    type(darkMatterProfileConcentrationSchneider2015), intent(inout) :: self

    !![
    <objectDestructor name="self%referenceConcentration"           />
    <objectDestructor name="self%referenceCriticalOverdensity"     />
    <objectDestructor name="self%criticalOverdensity_"             />
    <objectDestructor name="self%referenceCosmologicalMassVariance"/>
    <objectDestructor name="self%cosmologicalMassVariance_"        />
    <objectDestructor name="self%referenceCosmologyFunctions"      />
    <objectDestructor name="self%cosmologyFunctions_"              />
    !!]
    return
  end subroutine schneider2015Destructor

  double precision function schneider2015Concentration(self,node) result(concentration)
    !!{RST
    Return the concentration of the dark matter halo profile of ``node`` using the algorithm of :cite:t:`schneider_structure_2015`.
    !!}
    implicit none
    class(darkMatterProfileConcentrationSchneider2015), intent(inout), target :: self
    type (treeNode                                   ), intent(inout), target :: node

    concentration=self%concentrationCompute(node,mean=.false.)
    return
  end function schneider2015Concentration
  
  double precision function schneider2015ConcentrationMean(self,node) result(concentration)
    !!{RST
    Return the mean concentration of the dark matter halo profile of ``node`` using the algorithm of :cite:t:`schneider_structure_2015`.
    !!}
    implicit none
    class(darkMatterProfileConcentrationSchneider2015), intent(inout)         :: self
    type (treeNode                                   ), intent(inout), target :: node

    concentration=self%concentrationCompute(node,mean=.true.)
    return
  end function schneider2015ConcentrationMean
  
  double precision function schneider2015ConcentrationCompute(self,node,mean) result(concentration)
    !!{RST
    Return the concentration of the dark matter halo profile of ``node`` using the algorithm of :cite:t:`schneider_structure_2015`.
    !!}
    use :: Calculations_Resets     , only : Calculations_Reset
    use :: Error                   , only : Error_Report      , errorStatusSuccess
    use :: Galacticus_Nodes        , only : nodeComponentBasic, treeNode
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    class           (darkMatterProfileConcentrationSchneider2015), intent(inout), target  :: self
    type            (treeNode                                   ), intent(inout), target  :: node
    logical                                                      , intent(in   )          :: mean
    class           (nodeComponentBasic                         )               , pointer :: basic
    double precision                                             , parameter              :: toleranceTimeRelative      =1.0d-6
    integer                                                                               :: status
    double precision                                                                      :: mass                                                , &
         &                                                                                   collapseCriticalOverdensity       , timeCollapse    , &
         &                                                                                   massReference                     , variance        , &
         &                                                                                   timeNow                           , timeLastIsolated

    ! Get the basic component and the halo mass and time.
    basic => node %basic()
    mass  =  basic%mass ()
    time_ =  basic%time ()
    ! Find critical overdensity at collapse for this node. The critical overdensity at collapse is scaled by a factor
    ! σ(M,t₀)/σ(M,t), as the "timeOfCollapse" function expects a critical overdensity divided by the linear growth factor. (This
    ! is because the definition of critical overdensity in Galacticus does not include the 1/D(t) factor that is included in the
    ! definition used by Schneider et al. (2015).)
    timeNow                    =     self%cosmologyFunctions_        %cosmicTime  (1.0d0                                )
    timeNowReference           =     self%referenceCosmologyFunctions%cosmicTime  (1.0d0                                )
    variance                   =max(                                                                                          &
         &                          +0.0d0                                                                                  , &
         &                          +self%cosmologicalMassVariance_  %rootVariance(mass*self%massFractionFormation,time_)**2  &
         &                          -self%cosmologicalMassVariance_  %rootVariance(mass                           ,time_)**2  &
         &                         )
    collapseCriticalOverdensity=+(                                                                                   &
         &                        +sqrt(                                                                             &
         &                              +Pi                                                                          &
         &                              /2.0d0                                                                       &
         &                              *variance                                                                    &
         &                             )                                                                             &
         &                        +  self%criticalOverdensity_       %value       (time=time_  ,mass=mass,node=node) &
         &                       )                                                                                   &
         &                      *    self%cosmologicalMassVariance_  %rootVariance(time=timeNow,mass=mass          ) &
         &                      /    self%cosmologicalMassVariance_  %rootVariance(time=time_  ,mass=mass          )

    ! Compute the corresponding epoch of collapse.
    timeCollapse         =self%criticalOverdensity_%timeOfCollapse(collapseCriticalOverdensity,mass,node)
    ! Compute time of collapse in the reference model, assuming same redshift of collapse in both models.
    timeCollapseReference=self%referenceCosmologyFunctions%cosmicTime(self%cosmologyFunctions_%expansionFactor(timeCollapse))
    ! Find the time in the reference model corresponding to the same redshift as that at which the halo is observed. The
    ! reference model must be evaluated at this time, not at the time in the target cosmology.
    timeReference_       =self%referenceCosmologyFunctions%cosmicTime(self%cosmologyFunctions_%expansionFactor(time_       ))
    ! Check for a collapse time very close to the present time.
    if (timeCollapseReference > timeReference_*(1.0d0-toleranceTimeRelative)) then
       ! Collapse is happening at the current time - which will correspond to arbitrarily massive halos in the reference model.
       massReference=massReferenceMaximum
    else
       ! Find the mass of a halo collapsing at the same time in the reference model.
       self_                 => self
       node_                 => node
       massReferencePrevious =  -1.0d0
       if (schneider2015ReferenceCollapseMassRoot(massReferenceMaximum) > -timeReference_*toleranceTimeRelative) then
          ! No solution can be found even at the maximum allowed mass. Simply set the reference mass to the maximum allowed mass -
          ! the choice should not matter too much as the abundances of such halos should be hugely suppressed.
          massReference        =massReferenceMaximum
       else if (schneider2015ReferenceCollapseMassRoot(massReferenceMinimum) < 0.0d0) then
          ! No solution can be found even at the minimum allowed mass - this halo collapsed earlier than any halo in the reference
          ! model. This should not happen for a power spectrum suppressed relative to that of the reference model, so report an
          ! error describing the problem.
          call schneider2015ReportNoReferenceMass(self,mass,timeNow,timeCollapse)
       else
          massReference        =self%finder%find(rootGuess=mass,status=status)
          if (status /= errorStatusSuccess) call Error_Report('failed to determine reference mass'//{introspection:location})
       end if
    end if
    ! Compute the concentration of a node of this mass in the reference model, observed at the same redshift (so both the time
    ! and the time at which the node was last isolated are mapped into the reference cosmology). The node's own properties are
    ! changed temporarily for this. Calculations memoized for the node (many are keyed only on its unique ID, not on its mass or
    ! time) are reset after each change, so that the reference model sees none computed for the node's own mass and time, and
    ! none computed for the reference mass and time remain once they are restored.
    timeLastIsolated=basic%timeLastIsolated()
    call basic%massSet            (                                                                                     massReference     )
    call basic%timeSet            (                                                                                     timeReference_    )
    call basic%timeLastIsolatedSet(self%referenceCosmologyFunctions%cosmicTime(self%cosmologyFunctions_%expansionFactor(timeLastIsolated)))
    call Calculations_Reset(node)
    if (mean) then
       concentration=self%referenceConcentration%concentrationMean(node)
    else
       concentration=self%referenceConcentration%concentration    (node)
    end if
    call basic%massSet            (mass            )
    call basic%timeSet            (time_           )
    call basic%timeLastIsolatedSet(timeLastIsolated)
    call Calculations_Reset(node)
    return
  end function schneider2015ConcentrationCompute

  double precision function schneider2015ReferenceCollapseMassRoot(massReference)
    !!{RST
    Root function used to find the mass collapsing at given time in dark matter halo concentration algorithm of :cite:t:`schneider_structure_2015`.
    !!}
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    double precision, intent(in   ) :: massReference
    double precision                :: variance     , collapseCriticalOverdensity
    
    if (massReference /= massReferencePrevious) then
       massReferencePrevious            =+massReference
       variance                         =max(                                                                                                                    &
            &                                +0.0d0                                                                                                            , &
            &                                +self_%referenceCosmologicalMassVariance%rootVariance(massReference*self_%massFractionFormation,timeReference_)**2  &
            &                                -self_%referenceCosmologicalMassVariance%rootVariance(massReference                            ,timeReference_)**2  &
            &                               )
       ! Find critical overdensity at collapse for this node. The critical overdensity at collapse is scaled by a factor
       ! σ(M,t₀)/σ(M,t), as the "timeOfCollapse" function expects a critical overdensity divided by the linear growth factor. (This
       ! is because the definition of critical overdensity in Galacticus does not include the 1/D(t) factor that is included in the
       ! definition used by Schneider et al. (2015).)
       collapseCriticalOverdensity=+(                                                                                                           &
            &                        +sqrt(                                                                                                     &
            &                              +Pi                                                                                                  &
            &                              /2.0d0                                                                                               &
            &                              *variance                                                                                            &
            &                             )                                                                                                     &
            &                        +self_%referenceCriticalOverdensity     %value       (time=timeReference_  ,mass=massReference,node=node_) &
            &                       )                                                                                                           &
            &                      *  self_%referenceCosmologicalMassVariance%rootVariance(time=timeNowReference,mass=massReference           ) &
            &                      /  self_%referenceCosmologicalMassVariance%rootVariance(time=timeReference_  ,mass=massReference           )
       ! Construct the root to get collapse at the required collapse time in the reference model.
       referenceCollapseMassRootPrevious=-self_%referenceCriticalOverdensity%timeOfCollapse       (collapseCriticalOverdensity,massReference,node_) &
            &                            +                                   timeCollapseReference
    end if
    schneider2015ReferenceCollapseMassRoot=referenceCollapseMassRootPrevious    
    return
  end function schneider2015ReferenceCollapseMassRoot

  subroutine schneider2015ReportNoReferenceMass(self,mass,timeNow,timeCollapse)
    !!{RST
    Report that no halo in the reference model collapses as early as a halo in the target model, in the dark matter halo
    concentration algorithm of :cite:t:`schneider_structure_2015`.
    !!}
    use :: Error             , only : Error_Report
    use :: ISO_Varying_String, only : var_str     , varying_string, operator(//)
    implicit none
    class           (darkMatterProfileConcentrationSchneider2015), intent(inout) :: self
    double precision                                             , intent(in   ) :: mass                 , timeNow                     , &
         &                                                                          timeCollapse
    double precision                                                             :: timeCollapseEarliest
    character       (len=12                                     )                :: labelMass            , labelRedshift               , &
         &                                                                          labelRedshiftCollapse, labelRedshiftEarliest       , &
         &                                                                          labelMassMinimum     , labelMassFormation          , &
         &                                                                          labelSigma           , labelSigmaReference         , &
         &                                                                          labelSigmaFormation  , labelSigmaFormationReference
    type            (varying_string                             )                :: message

    ! Find the earliest collapse time in the reference model - that of a halo of the minimum allowed mass. The root function is
    ! the difference between the required collapse time and the collapse time of the given reference mass.
    timeCollapseEarliest=timeCollapseReference-schneider2015ReferenceCollapseMassRoot(massReferenceMinimum)
    write (labelMass                   ,'(e12.4)') mass
    write (labelMassMinimum            ,'(e12.4)') massReferenceMinimum
    write (labelRedshift               ,'(f12.3)')                      self%cosmologyFunctions_              %redshiftFromExpansionFactor(self%cosmologyFunctions_        %expansionFactor(time_               ))
    write (labelRedshiftCollapse       ,'(f12.3)')                      self%cosmologyFunctions_              %redshiftFromExpansionFactor(self%cosmologyFunctions_        %expansionFactor(timeCollapse        ))
    write (labelRedshiftEarliest       ,'(f12.3)')                      self%referenceCosmologyFunctions      %redshiftFromExpansionFactor(self%referenceCosmologyFunctions%expansionFactor(timeCollapseEarliest))
    write (labelMassFormation          ,'(e12.4)') mass                *self%massFractionFormation
    write (labelSigma                  ,'(e12.4)')                      self%cosmologicalMassVariance_        %rootVariance(mass=mass                           ,time=timeNow         )
    write (labelSigmaReference         ,'(e12.4)')                      self%referenceCosmologicalMassVariance%rootVariance(mass=mass                           ,time=timeNowReference)
    write (labelSigmaFormation         ,'(e12.4)')                      self%cosmologicalMassVariance_        %rootVariance(mass=mass*self%massFractionFormation,time=timeNow         )
    write (labelSigmaFormationReference,'(e12.4)')                      self%referenceCosmologicalMassVariance%rootVariance(mass=mass*self%massFractionFormation,time=timeNowReference)
    message=var_str('failed to determine reference mass: no halo in the reference model collapses as early as this halo')                                                                                            //char(10)// &
         &  '   a halo of mass '//trim(adjustl(labelMass))//' M☉ at z = '//trim(adjustl(labelRedshift))//' collapses at z = '//trim(adjustl(labelRedshiftCollapse))//' in the target model,'                         //char(10)// &
         &  '   but even a halo of mass '//trim(adjustl(labelMassMinimum))//' M☉ collapses only at z = '//trim(adjustl(labelRedshiftEarliest))//' in the reference model'                                            //char(10)// &
         &  '   σ(M,z=0) at M = '//trim(adjustl(labelMass))//' M☉ is '//trim(adjustl(labelSigma))//' (target) and '//trim(adjustl(labelSigmaReference))//' (reference)'                                              //char(10)// &
         &  '   σ(M,z=0) at the formation mass M = '//trim(adjustl(labelMassFormation))//' M☉ is '//trim(adjustl(labelSigmaFormation))//' (target) and '//trim(adjustl(labelSigmaFormationReference))//' (reference)'//char(10)// &
         &  'This usually means that σ(M) in the target model grows toward small masses faster than in the reference model, for example because the power'                                                           //char(10)// &
         &  'spectrum is extrapolated beyond the tabulated range of a transfer function whose high-wavenumber tail is numerical noise. Check σ(M) at small masses,'                                                  //char(10)// &
         &  'and look for a warning about the extrapolation of the transfer function earlier in the run.'
    call Error_Report(message//{introspection:location})
    return
  end subroutine schneider2015ReportNoReferenceMass

  function schneider2015DensityContrastDefinition(self)
    !!{RST
    Return a virial density contrast object defining that used in the definition of concentration in the :cite:t:`schneider_structure_2015` algorithm.
    !!}
    implicit none
    class(virialDensityContrastClass                 ), pointer       :: schneider2015DensityContrastDefinition
    class(darkMatterProfileConcentrationSchneider2015), intent(inout) :: self

    call schneider2015DefinitionValidate(self)
    schneider2015DensityContrastDefinition => self%referenceConcentration%densityContrastDefinition()
    return
  end function schneider2015DensityContrastDefinition

  function schneider2015DarkMatterProfileDefinition(self)
    !!{RST
    Return a dark matter density profile object defining that used in the definition of concentration in the :cite:t:`schneider_structure_2015` algorithm.
    !!}
    implicit none
    class(darkMatterProfileDMOClass                  ), pointer       :: schneider2015DarkMatterProfileDefinition
    class(darkMatterProfileConcentrationSchneider2015), intent(inout) :: self

    call schneider2015DefinitionValidate(self)
    schneider2015DarkMatterProfileDefinition => self%referenceConcentration%darkMatterProfileDMODefinition()
    return
  end function schneider2015DarkMatterProfileDefinition

  subroutine schneider2015DefinitionValidate(self)
    !!{RST
    Report an error if the virial density contrast and dark matter profile definitions of the reference model are requested when
    the reference and target models do not share the same background cosmology.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class(darkMatterProfileConcentrationSchneider2015), intent(in   ) :: self

    if (.not.self%backgroundCosmologyMatches)                                                                                       &
         & call Error_Report(                                                                                                       &
         &                   'the definition of concentration (virial density contrast and dark matter profile) of the reference'// &
         &                   ' model is required, but the reference and target models have different background cosmologies'     // &
         &                   ' - the definition would be evaluated in the reference cosmology at the cosmic time of the target'  // &
         &                   ' model, which corresponds to a different redshift'//char(10)                                       // &
         &                   'HELP: use the same background cosmology (Hubble constant, matter and dark energy density'          // &
         &                   ' parameters) in the reference and target models, or do not correct for the concentration'          // &
         &                   ' definition (e.g. set [correctForConcentrationDefinition]=false)'                                  // &
         &                   {introspection:location}                                                                               &
         &                  )
    return
  end subroutine schneider2015DefinitionValidate
