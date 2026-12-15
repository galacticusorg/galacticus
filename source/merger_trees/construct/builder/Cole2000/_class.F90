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
  An implementation of a merger tree builder using the algorithm of :cite:t:`cole_hierarchical_2000`.
  !!}

  use            :: Cosmological_Density_Field        , only : cosmologicalMassVarianceClass            , criticalOverdensityClass
  use            :: Cosmology_Functions               , only : cosmologyFunctionsClass
  use            :: Merger_Tree_Branching             , only : mergerTreeBranchingProbabilityClass
  use            :: Merger_Trees_Build_Mass_Resolution, only : mergerTreeMassResolutionClass
  use            :: Statistics_Distributions          , only : distributionFunction1DNegativeExponential
  use            :: Merger_Tree_Build_Controllers     , only : mergerTreeBuildControllerClass
  use            :: Merger_Tree_Walkers               , only : mergerTreeWalkerTreeConstruction
  use            :: Numerical_Random_Numbers          , only : randomNumberGeneratorClass
  use            :: Kind_Numbers                      , only : kind_int8
  use, intrinsic :: ISO_C_Binding                     , only : c_long

  ! Structure used to hold worker copies of objects.
  type :: mergerTreeBuilderCole2000Worker
     class(cosmologyFunctionsClass                 ), pointer :: cosmologyFunctions_           => null()
     class(criticalOverdensityClass                ), pointer :: criticalOverdensity_          => null()
     class(cosmologicalMassVarianceClass           ), pointer :: cosmologicalMassVariance_     => null()
     class(mergerTreeBuildControllerClass          ), pointer :: mergerTreeBuildController_    => null()
     class(randomNumberGeneratorClass              ), pointer :: randomNumberGenerator_        => null()
     type(distributionFunction1DNegativeExponential), pointer :: branchingIntervalDistribution => null()
  end type mergerTreeBuilderCole2000Worker
  
  !![
  <mergerTreeBuilder name="mergerTreeBuilderCole2000" docformat="rst">
   <description>
   A merger tree builder class which uses the algorithm described by :cite:t:`cole_hierarchical_2000` (with minor modifications described below). This action of this algorithm is controlled by the following parameters:

   ``[mergeProbability]``
      The maximum probability for a binary merger allowed in a single timestep. This allows the probability to be kept small, such the the probability for multiple mergers within a single timestep is small.

   ``[accretionLimit]``
      The maximum fractional change in mass due to sub-resolution accretion allowed in any given timestep when building the tree.

   ``[redshiftMaximum]``
      The highest redshift to which the tree should be built. Any branch reaching this redshift will be terminated. Typically this should be set to a high value such that branches terminate when the resolution limit it reached, but specifying a maximum redshift can be useful in some situations.

   ``[branchIntervalStep]``
      If ``true``, instead of limiting each time step such that the probability of branching is less than ``mergerTreeBuildCole2000MergeProbability``, the interval to the next branching event will be drawn from a negative exponential with the appropriate rate. If this exceeds the maximum allowed timestep based on other considerations (e.g. the accretion limit), no branching occurs, and the timestep proceeds\ [#]_. If the interval is less than the maximum allowed timestep, branching occurs at that point. In the regime of high branching rates (which occur when the branch being grown is far above the mass resolution), this approach allows for larger timesteps to be taken.

   The minimum halo mass that the algorithm will follow is determined by the selection merger tree building mass resolution method (see :galacticus-class:`mergerTreeMassResolution`). Mass accretion below this scale is treated as smooth accretion and branches are truncated once they fall below this mass.

   In the original :cite:t:`cole_hierarchical_2000`, when a branch split occurred masses, :math:`M_2` and :math:`M_3`, of the two new halos were selected by first drawing the mass :math:`M_2` from the branching distribution function in the range :math:`M_\mathrm{res}` to :math:`M_1/2` (where :math:`M_1` is the mass of the parent halo, and :math:`M_\mathrm{res}` is the mass resolution being used for the tree), and then setting

   .. math::

      M_3 = M_1 (1-F) - M_2

   where :math:`F` is the fraction of the parent halo mass gained through sub-resolution accretion in this timestep. As the sub-resolution accretion is removed entirely from the mass :math:`M_3` and not from :math:`M_2` this can lead to an asymmetry in progenitor mass functions close to :math:`M_1/2`.

   In this implementation, several timesteps may be taken along a branch before a new node is created, so :math:`F` is the cumulative fraction of the parent halo mass, :math:`M_1`, accreted at sub-resolution scales since that node, including the current timestep. The branching distribution function at each step is evaluated for the current branch mass, :math:`M_\mathrm{b} = M_1 (1-F_\mathrm{prev})`, where :math:`F_\mathrm{prev}` is the cumulative accreted fraction before this timestep. We set the progenitor masses by first drawing a mass :math:`M_2^\prime` from the mass branching distribution function for a halo of mass :math:`M_\mathrm{b}`, and then setting

   .. math::

      M_2 &amp; = \frac{M_2^\prime}{M_\mathrm{b}} M_1 (1-F), \nonumber \\
      M_3 &amp; = M_1 (1-F) - M_2,

   so that the mass fraction :math:`M_2^\prime/M_\mathrm{b}` drawn from the branching distribution function is preserved in the split of the total progenitor mass, :math:`M_1 (1-F)`. This ensures a symmetric treatment of subresolution accretion close to :math:`M_1/2`, and that accretion in earlier timesteps is not removed a second time from the progenitors.

   The random numbers used to build a tree come from a copy of the tree's own random number generator, seeded with a value drawn from
   that generator. Drawing this seed advances the tree's random number sequence, so draws made from it after the tree is built (e.g.
   during evolution) are independent of those used to build the tree, and the tree structure follows the per-tree seed set by the
   :galacticus-class:`mergerTreeSeeds` class.

   .. [#] Note that we do not have to concern ourselves in the subsequent timestep with the fact that no branching occurred in the previous timestep because of the memorylessness nature of the negative exponential distribution. That is, the distribution of branching intervals conditioned on the fact that no branching occurred in the previous timestep, is just the same negative exponential distribution.
   </description>
   <deepCopy>
     <ignore variables="workers"                           />
     <setTo  variables="workersInitialized" value=".false."/>
   </deepCopy>
   <stateStorable>
    <!-- Not stored: workers - stored and restored by cole2000StateStore and cole2000StateRestore. -->
    <exclude variables="workers"/>
   </stateStorable>
  </mergerTreeBuilder>
  !!]
  type, extends(mergerTreeBuilderClass) :: mergerTreeBuilderCole2000
     !!{RST
     A merger tree builder class using the algorithm of :cite:t:`cole_hierarchical_2000`.
     !!}
     private
     class           (cosmologyFunctionsClass                  ), pointer                   :: cosmologyFunctions_                      => null()
     class           (mergerTreeMassResolutionClass            ), pointer                   :: mergerTreeMassResolution_                => null()
     class           (criticalOverdensityClass                 ), pointer                   :: criticalOverdensity_                     => null()
     class           (mergerTreeBranchingProbabilityClass      ), pointer                   :: mergerTreeBranchingProbability_          => null()
     class           (cosmologicalMassVarianceClass            ), pointer                   :: cosmologicalMassVariance_                => null()
     class           (mergerTreeBuildControllerClass           ), pointer                   :: mergerTreeBuildController_               => null()
     type            (mergerTreeBuilderCole2000Worker          ), allocatable, dimension(:) :: workers
     logical                                                                                :: timeParameterIsMassDependent
     ! Node index counter.
     integer         (kind=kind_int8                           )                            :: nodeIndex
     ! Variables controlling merger tree accuracy.
     double precision                                                                       :: accretionLimit                                    , timeEarliest                    , &
          &                                                                                    mergeProbability                                  , timeNow                         , &
          &                                                                                    redshiftMaximum                                   , toleranceTimeEarliest
     logical                                                                                :: ignoreNoProgress                                  , ignoreWellOrdering
     ! Random number sequence variables
     logical                                                                                :: branchIntervalStep
     ! Interval distribution.
     logical                                                                                :: branchingIntervalDistributionInitialized          , workersInitialized       =.false.
     type            (distributionFunction1DNegativeExponential)                            :: branchingIntervalDistribution
     ! Tolerances for behavior close to the resolution limit.
     double precision                                                                       :: toleranceResolutionSelf                           , toleranceResolutionParent
   contains
     !![
     <methods docformat="rst">
       <method description="Build a branch of the merger tree."                    method="buildBranch"                   />
       <method description="Set the critical overdensity object."                  method="criticalOverdensityUpdate"     />
       <method description="Convert from critical overdensity to time for a node." method="convertTimeNode"               />
       <method description="Convert from time to critical overdensity for a node." method="convertCriticalOverdensityNode"/>
       <method description="Check well-ordering in time for a node."               method="checkOrderNode"                />
       <method description="Perform any required actions on branching."            method="onBranch"                      />
       <method description="Return the next free node index."                      method="nodeIndexNext"                 />
       <method description="Respond to a timestep limited by the controller."      method="controlTimeMaximum"            />
     </methods>
     !!]
     final     ::                                   cole2000Destructor
     procedure :: build                          => cole2000Build
     procedure :: timeEarliestSet                => cole2000TimeEarliestSet
     procedure :: buildBranch                    => cole2000BuildBranch
     procedure :: onBranch                       => cole2000OnBranch
     procedure :: nodeIndexNext                  => cole2000NodeIndexNext
     procedure :: controlTimeMaximum             => cole2000ControlTimeMaximum
     procedure :: criticalOverdensityUpdate      => cole2000CriticalOverdensityUpdate
     procedure :: convertTimeNode                => cole2000ConvertTimeNode
     procedure :: convertCriticalOverdensityNode => cole2000ConvertCriticalOverdensityNode
     procedure :: checkOrderNode                 => cole2000CheckOrderNode
     procedure :: seedBuild                      => cole2000SeedBuild
     procedure :: stateStore                     => cole2000StateStore
     procedure :: stateRestore                   => cole2000StateRestore
  end type mergerTreeBuilderCole2000

  interface mergerTreeBuilderCole2000
     !!{RST
     Constructors for the :galacticus-class:`mergerTreeBuilderCole2000` merger tree builder class.
     !!}
     module procedure cole2000ConstructorParameters
     module procedure cole2000ConstructorInternal
  end interface mergerTreeBuilderCole2000

  ! Sub-module scope variables used in tree building: the index of the worker (a set of per-thread objects) used by this thread.
  integer :: numberWorker
  !$omp threadprivate(numberWorker)

  ! The upper limit (exclusive) of the seeds drawn from a tree's random number generator for the build. This matches the range of
  ! seeds used by the "random" merger tree seeds class, and is within the range of all supported generators.
  integer(c_long), parameter :: cole2000SeedMaximum=2_c_long**31

contains

  function cole2000ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :cite:t:`cole_hierarchical_2000` merger tree building class which reads parameters from a provided parameter list.
    !!}
    implicit none
    type            (mergerTreeBuilderCole2000          )                :: self
    type            (inputParameters                    ), intent(inout) :: parameters
    class           (cosmologyFunctionsClass            ), pointer       :: cosmologyFunctions_
    class           (mergerTreeMassResolutionClass      ), pointer       :: mergerTreeMassResolution_
    class           (criticalOverdensityClass           ), pointer       :: criticalOverdensity_
    class           (mergerTreeBranchingProbabilityClass), pointer       :: mergerTreeBranchingProbability_
    class           (cosmologicalMassVarianceClass      ), pointer       :: cosmologicalMassVariance_
    class           (mergerTreeBuildControllerClass     ), pointer       :: mergerTreeBuildController_
    double precision                                                     :: mergeProbability               , accretionLimit         , &
         &                                                                  redshiftMaximum                , toleranceResolutionSelf, &
         &                                                                  toleranceResolutionParent      , toleranceTimeEarliest
    logical                                                              :: branchIntervalStep             , ignoreNoProgress       , &
         &                                                                  ignoreWellOrdering

    ! Check and read parameters.
    !![
    <inputParameter docformat="rst">
      <name>mergeProbability</name>
      <source>parameters</source>
      <defaultValue>0.1d0</defaultValue>
      <description>
      The largest probability of branching allowed in a timestep in merger trees built by the :cite:t:`cole_hierarchical_2000` method.
      </description>
      <minimum inclusive="false">0.0</minimum>
      <maximum>1.0</maximum>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>accretionLimit</name>
      <source>parameters</source>
      <defaultValue>0.1d0</defaultValue>
      <description>
      The largest fractional mass change due to subresolution accretion allowed in a timestep in merger trees built by the :cite:t:`cole_hierarchical_2000` method.
      Smaller values give finer trees, at a cost: memory use and run time grow roughly as 1/``[accretionLimit]``. For example,
      for a single tree of mass :math:`1.5\times 10^{12}\mathrm{M}_\odot`, built with a mass resolution of
      :math:`8\times 10^7\mathrm{M}_\odot` and evolved on one thread, peak memory is about 0.2 GB at the default of 0.1, and
      about 6 GB at 0.001.
      </description>
      <minimum inclusive="false">0.0</minimum>
      <maximum inclusive="false">1.0</maximum>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>redshiftMaximum</name>
      <source>parameters</source>
      <defaultValue>1.0d5</defaultValue>
      <description>
      The highest redshift to which merger trees will be built in the :cite:t:`cole_hierarchical_2000` method.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceTimeEarliest</name>
      <source>parameters</source>
      <defaultValue>2.0d-6</defaultValue>
      <description>
      The fractional tolerance used to judge if a branch is at the earliest allowed time in the tree.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>branchIntervalStep</name>
      <source>parameters</source>
      <defaultValue>.true.</defaultValue>
      <description>
      If ``false`` use the original :cite:t:`cole_hierarchical_2000` method to determine whether branching occurs in a timestep. If ``true`` draw branching intervals from a negative exponential distribution.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceResolutionSelf</name>
      <source>parameters</source>
      <defaultValue>1.0d-6</defaultValue>
      <description>
      The fractional tolerance in node mass at the resolution limit below which branch mis-orderings will be ignored.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceResolutionParent</name>
      <source>parameters</source>
      <defaultValue>1.0d-3</defaultValue>
      <description>
      The fractional tolerance in parent node mass at the resolution limit below which branch mis-orderings will be ignored.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>ignoreNoProgress</name>
      <source>parameters</source>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, failure to make progress on a branch will be ignored (and the branch terminated).
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>ignoreWellOrdering</name>
      <source>parameters</source>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, non-well-ordered tree branches are pruned away instead of causing errors..
      </description>
    </inputParameter>
    <objectBuilder class="mergerTreeBranchingProbability" name="mergerTreeBranchingProbability_" source="parameters"/>
    <objectBuilder class="mergerTreeMassResolution"       name="mergerTreeMassResolution_"       source="parameters"/>
    <objectBuilder class="cosmologyFunctions"             name="cosmologyFunctions_"             source="parameters"/>
    <objectBuilder class="criticalOverdensity"            name="criticalOverdensity_"            source="parameters"/>
    <objectBuilder class="cosmologicalMassVariance"       name="cosmologicalMassVariance_"       source="parameters"/>
    <objectBuilder class="mergerTreeBuildController"      name="mergerTreeBuildController_"      source="parameters"/>
    !!]
    self   =mergerTreeBuilderCole2000(                                                                                                                  &
         &                                                                                                           mergeProbability                 , &
         &                                                                                                           accretionLimit                   , &
         &                            cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshiftMaximum                )), &
         &                                                                                                           toleranceTimeEarliest            , &
         &                                                                                                           branchIntervalStep               , &
         &                                                                                                           toleranceResolutionSelf          , &
         &                                                                                                           toleranceResolutionParent        , &
         &                                                                                                           ignoreNoProgress                 , &
         &                                                                                                           ignoreWellOrdering               , &
         &                                                                                                           mergerTreeBranchingProbability_  , &
         &                                                                                                           mergerTreeMassResolution_        , &
         &                                                                                                           cosmologyFunctions_              , &
         &                                                                                                           criticalOverdensity_             , &
         &                                                                                                           cosmologicalMassVariance_        , &
         &                                                                                                           mergerTreeBuildController_         &
         &                           )
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="mergerTreeBranchingProbability_"/>
    <objectDestructor name="mergerTreeMassResolution_"      />
    <objectDestructor name="cosmologyFunctions_"            />
    <objectDestructor name="criticalOverdensity_"           />
    <objectDestructor name="cosmologicalMassVariance_"      />
    <objectDestructor name="mergerTreeBuildController_"     />
    !!]
    return
  end function cole2000ConstructorParameters

  function cole2000ConstructorInternal(mergeProbability,accretionLimit,timeEarliest,toleranceTimeEarliest,branchIntervalStep,toleranceResolutionSelf,toleranceResolutionParent,ignoreNoProgress,ignoreWellOrdering,mergerTreeBranchingProbability_,mergerTreeMassResolution_,cosmologyFunctions_,criticalOverdensity_,cosmologicalMassVariance_,mergerTreeBuildController_) result(self)
    !!{RST
    Internal constructor for the :cite:t:`cole_hierarchical_2000` merger tree building class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (mergerTreeBuilderCole2000          )                        :: self
    double precision                                     , intent(in   )         :: mergeProbability               , accretionLimit         , &
         &                                                                          timeEarliest                   , toleranceResolutionSelf, &
         &                                                                          toleranceResolutionParent      , toleranceTimeEarliest
    logical                                              , intent(in   )         :: branchIntervalStep             , ignoreNoProgress       , &
         &                                                                          ignoreWellOrdering
    class           (mergerTreeBranchingProbabilityClass), intent(in   ), target :: mergerTreeBranchingProbability_
    class           (mergerTreeMassResolutionClass      ), intent(in   ), target :: mergerTreeMassResolution_
    class           (cosmologyFunctionsClass            ), intent(in   ), target :: cosmologyFunctions_
    class           (criticalOverdensityClass           ), intent(in   ), target :: criticalOverdensity_
    class           (cosmologicalMassVarianceClass      ), intent(in   ), target :: cosmologicalMassVariance_
    class           (mergerTreeBuildControllerClass     ), intent(in   ), target :: mergerTreeBuildController_
    !![
    <constructorAssign variables="mergeProbability, accretionLimit, timeEarliest, toleranceTimeEarliest, branchIntervalStep, toleranceResolutionSelf, toleranceResolutionParent, ignoreNoProgress, ignoreWellOrdering, *mergerTreeBranchingProbability_, *mergerTreeMassResolution_, *cosmologyFunctions_, *criticalOverdensity_, *cosmologicalMassVariance_, *mergerTreeBuildController_"/>
    !!]

    ! Store maximum redshift.
    self%redshiftMaximum=self%cosmologyFunctions_%redshiftFromExpansionFactor(self%cosmologyFunctions_%expansionFactor(timeEarliest))
    ! Initialize state.
    self%branchingIntervalDistributionInitialized=.false.
    self%timeParameterIsMassDependent            = self%criticalOverdensity_     %isMassDependent      (     ) &
         &                                        .or.                                                         &
         &                                         self%cosmologicalMassVariance_%growthIsMassDependent(     )
    self%timeNow                                 = self%cosmologyFunctions_      %cosmicTime           (1.0d0)
    ! Validate parameters.
    if (self%accretionLimit >= 1.0d0) call Error_Report('accretionLimit < 1 required'//{introspection:location})
    return
  end function cole2000ConstructorInternal

  subroutine cole2000Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`mergerTreeBuilderCole2000` merger tree builder class.
    !!}
    implicit none
    type(mergerTreeBuilderCole2000), intent(inout) :: self
    
    !![
    <objectDestructor name="self%mergerTreeBranchingProbability_"/>
    <objectDestructor name="self%mergerTreeMassResolution_"      />
    <objectDestructor name="self%cosmologyFunctions_"            />
    <objectDestructor name="self%criticalOverdensity_"           />
    <objectDestructor name="self%cosmologicalMassVariance_"      />
    <objectDestructor name="self%mergerTreeBuildController_"     />
    !!]
    call cole2000WorkersDestroy(self)
    return
  end subroutine cole2000Destructor

  subroutine cole2000WorkersDestroy(self)
    !!{RST
    Destroy the per-worker copies of objects used in building trees, if any exist, so that they will be created afresh when
    next needed.
    !!}
    implicit none
    class  (mergerTreeBuilderCole2000), intent(inout) :: self
    integer                                           :: i

    if (allocated(self%workers)) then
       do i=lbound(self%workers,dim=1),ubound(self%workers,dim=1)
          !![
	  <objectDestructor name="self%workers(i)%cosmologyFunctions_"          />
	  <objectDestructor name="self%workers(i)%criticalOverdensity_"         />
	  <objectDestructor name="self%workers(i)%cosmologicalMassVariance_"    />
	  <objectDestructor name="self%workers(i)%mergerTreeBuildController_"   />
	  <objectDestructor name="self%workers(i)%branchingIntervalDistribution"/>
          !!]
       end do
       deallocate(self%workers)
    end if
    self%workersInitialized=.false.
    return
  end subroutine cole2000WorkersDestroy

  subroutine cole2000Build(self,tree)
    !!{RST
    Build a merger tree.
    !!}
    use :: Display                       , only : displayReset                   , displayMagenta
    use :: Error                         , only : Warn
    use :: Events_Hooks                  , only : eventsHooksFutureThread
    use :: Galacticus_Nodes              , only : mergerTree                     , nodeComponentBasic, treeNode
    use :: ISO_Varying_String            , only : varying_string
    use :: Merger_Tree_Walkers           , only : mergerTreeWalkerIsolatedNodes
    use :: Merger_Trees_Pruning_Utilities, only : Merger_Tree_Prune_Uniqueify_IDs
    implicit none
    class           (mergerTreeBuilderCole2000    ), intent(inout), target :: self
    type            (mergerTree                   ), intent(inout), target :: tree
    type            (treeNode                     ), pointer               :: node              , nodeChild     , &
         &                                                                    nodeWork          , nodeParent    , &
         &                                                                    nodeSibling       , nodePrevious
    logical                                                                :: pruned
    class           (nodeComponentBasic           ), pointer               :: basic             , basicChild
    type            (mergerTreeWalkerIsolatedNodes)                        :: treeWalkerIsolated
    type            (mergerTreeWalkerTreeConstruction)                     :: treeWalker
    double precision                                                       :: timeNodeBase      , massResolution
      
    ! Begin construction.
    self%nodeIndex =  1               ! Initialize the node index counter to unity.
    node           => tree%nodeBase   ! Point to the base node.
    basic          => node%basic   () ! Get the basic component of the node.
    if (.not.self%branchingIntervalDistributionInitialized.and.self%branchIntervalStep) then
       ! Note that we use a unit rate - we will scale the results to the actual rate required.
       self%branchingIntervalDistribution           =distributionFunction1DNegativeExponential(1.0d0)
       self%branchingIntervalDistributionInitialized=.true.
    end if
    ! Get the mass resolution for this tree.
    massResolution=self%mergerTreeMassResolution_%resolution(tree)
    ! Convert time for all existing nodes in the tree to critical overdensity (which we use as a time coordinate in this class).
    timeNodeBase      =basic%time()
    treeWalkerIsolated=mergerTreeWalkerIsolatedNodes(tree)
    do while (treeWalkerIsolated%next(nodeWork))
       call self%convertCriticalOverdensityNode(nodeWork)
       ! Ensure that the node index is set to the largest value present in the tree so far. This ensures that node indices are not
       ! repeated.
       self%nodeIndex=max(self%nodeIndex,nodeWork%index())
    end do
    ! Determine our worker number.
    numberWorker=0
    ! Create copies of objects needed for evolution.
    if (.not.self%workersInitialized) then
       allocate(self%workers(0:numberWorker))
       self%workersInitialized=.true.
       call eventsHooksFutureThread(numberWorker)
       allocate(self%workers(numberWorker)%cosmologyFunctions_       ,mold=self%cosmologyFunctions_       )
       allocate(self%workers(numberWorker)%criticalOverdensity_      ,mold=self%criticalOverdensity_      )
       allocate(self%workers(numberWorker)%cosmologicalMassVariance_ ,mold=self%cosmologicalMassVariance_ )
       allocate(self%workers(numberWorker)%mergerTreeBuildController_,mold=self%mergerTreeBuildController_)
       if (self%branchIntervalStep) then
          allocate(self%workers(numberWorker)%branchingIntervalDistribution)
          !![
	  <referenceConstruct object="self%workers(numberWorker)%branchingIntervalDistribution" constructor="distributionFunction1DNegativeExponential(1.0d0)"/>
          !!]
       end if
       !$omp critical(mergerTreeBuilderCole2000ParallelDeepCopy)
       !![
       <deepCopyReset variables="self%cosmologyFunctions_ self%criticalOverdensity_ self%cosmologicalMassVariance_ self%mergerTreeBuildController_"/>
       <deepCopy source="self%cosmologyFunctions_"        destination="self%workers(numberWorker)%cosmologyFunctions_"       />
       <deepCopy source="self%criticalOverdensity_"       destination="self%workers(numberWorker)%criticalOverdensity_"      />
       <deepCopy source="self%cosmologicalMassVariance_"  destination="self%workers(numberWorker)%cosmologicalMassVariance_" />
       <deepCopy source="self%mergerTreeBuildController_" destination="self%workers(numberWorker)%mergerTreeBuildController_"/>
       <deepCopyFinalize variables="self%workers(numberWorker)%cosmologyFunctions_ self%workers(numberWorker)%criticalOverdensity_ self%workers(numberWorker)%cosmologicalMassVariance_ self%workers(numberWorker)%mergerTreeBuildController_"/>
       !!]
       !$omp end critical(mergerTreeBuilderCole2000ParallelDeepCopy)
       call eventsHooksFutureThread()
    end if
    ! Copy the random number generator from the tree.
    allocate(self%workers(numberWorker)%randomNumberGenerator_,mold=tree%randomNumberGenerator_)
    !$omp critical(mergerTreeBuilderCole2000ParallelDeepCopy)
    !![
    <deepCopyReset variables="tree%randomNumberGenerator_"/>
    <deepCopy source="tree%randomNumberGenerator_" destination="self%workers(numberWorker)%randomNumberGenerator_"/>
    <deepCopyFinalize variables="self%workers(numberWorker)%randomNumberGenerator_"/>
    !!]
    !$omp end critical(mergerTreeBuilderCole2000ParallelDeepCopy)
    call self%workers(numberWorker)%randomNumberGenerator_%seedSet(seed=self%seedBuild(tree)+numberWorker,offset=.false.)
    ! Begin tree build loop.
    treeWalker=mergerTreeWalkerTreeConstruction(tree)
    do while (treeWalker%next(node))
       call self%buildBranch(tree,massResolution,node,treeWalker)
    end do
    ! Walk the tree and convert w to time.
    treeWalkerIsolated=mergerTreeWalkerIsolatedNodes(tree)
    do while (treeWalkerIsolated%next(node))
       call self%convertTimeNode(node)
    end do
    basic => tree%nodeBase%basic()
    call basic%timeSet(timeNodeBase)
    ! Check for mis-ordering of the base node and its child node(s). This can happen because we force the time of the base node to
    ! be precisely the base time, but for other nodes the time is computed by inverting the w(t)=δ_crit(t)/D(t)
    ! relation. Numerical inaccuracies in the inversion can lead to small mis-ordering in the tree times.
    if (associated(tree%nodeBase%firstChild)) then
       basicChild => tree%nodeBase%firstChild%basic()
       if (basic%time() <= basicChild%time()) then
          ! Base node is mis-ordered. Simply shift and child nodes to be slightly earlier. If this leads to mis-ordering of those
          ! child nodes it will be detected below.
          call Warn(displayMagenta()//'WARNING:'//displayReset()//' tree is not well-ordered at base node - fixing')
          nodeChild => tree%nodeBase%firstChild
          do while (associated(nodeChild))
             basicChild => nodeChild%basic()
             call basicChild%timeSet(basic%time())
             nodeChild => nodeChild%sibling
          end do
       end if
    end if
    ! Check for well-ordering in time.
    pruned            =.false.
    treeWalkerIsolated=mergerTreeWalkerIsolatedNodes(tree)
    do while (treeWalkerIsolated%next(node))
       nodeParent  => node%parent
       nodeSibling => node%sibling
       call self%checkOrderNode(tree,massResolution,node)
       if (.not.associated(node)) then
          ! The node was pruned (and destroyed), but the walker still points to it. The walk is depth-first, visiting children
          ! before their parent, so it can resume from the node that now precedes the pruned node in its parent's list of
          ! children: either the clone of the parent inserted to replace a pruned primary progenitor, or the previous
          ! sibling. Its next step is then to the pruned node's sibling (if any) or to the parent.
          nodePrevious => nodeParent%firstChild
          do while (associated(nodePrevious%sibling))
             if (associated(nodeSibling)) then
                if (associated(nodePrevious%sibling,nodeSibling)) exit
             end if
             nodePrevious => nodePrevious%sibling
          end do
          call treeWalkerIsolated%setNode(nodePrevious)
          pruned=.true.
       end if
    end do
    ! Pruning a primary progenitor inserts a clone of its parent, which carries the parent's unique ID. Give such clones unique
    ! IDs of their own.
    if (pruned) call Merger_Tree_Prune_Uniqueify_IDs(tree)
    ! Clean up.
    !![
    <objectDestructor name="self%workers(numberWorker)%randomNumberGenerator_"/>
    !!]
    return
  end subroutine cole2000Build

  function cole2000SeedBuild(self,tree) result(seed)
    !!{RST
    Draw, from the tree's own random number generator, the seed for the random number generators used to build ``tree``. Worker
    :math:`k` uses the seed plus :math:`k`.
    !!}
    use :: Error           , only : Error_Report
    use :: Galacticus_Nodes, only : mergerTree
    implicit none
    integer(c_long                   )                :: seed
    class  (mergerTreeBuilderCole2000), intent(inout) :: self
    type   (mergerTree               ), intent(inout) :: tree
    !$GLC attributes unused :: self

    if (tree%randomNumberGenerator_%rangeMaximum()-tree%randomNumberGenerator_%rangeMinimum() < cole2000SeedMaximum) &
         & call Error_Report('random number generator has insufficient range to produce seeds'//{introspection:location})
    ! Seeds are strictly positive, as a zero seed has special meaning for some generators.
    seed=tree%randomNumberGenerator_%sample(cole2000SeedMaximum)+1_c_long
    return
  end function cole2000SeedBuild
  
  recursive subroutine cole2000BuildBranch(self,tree,massResolution,nodeTip,treeWalker)
    !!{RST
    Build a single branch of the merger tree. If a ``treeWalker`` is given, it determines the order in which nodes are
    visited, and only ``nodeTip`` is built here. Otherwise, the branch is followed through the first child of each node.
    !!}
    use :: Display              , only : displayReset                 , displayMagenta               , displayGreen, displayYellow, &
         &                               displayBlue
    use :: Galacticus_Nodes     , only : mergerTree                   , nodeComponentBasic
    use :: Merger_Tree_Branching, only : mergerTreeBranchingBoundLower, mergerTreeBranchingBoundUpper
    use :: Merger_Tree_Walkers  , only : mergerTreeWalkerClass
    use :: Numerical_Comparison , only : Values_Agree
    use :: String_Handling      , only : stringXMLFormat
    implicit none
    class           (mergerTreeBuilderCole2000          ), intent(inout), target   :: self
    type            (mergerTree                         ), intent(in   ), target   :: tree
    double precision                                     , intent(in   )           :: massResolution
    type            (treeNode                           ), intent(inout), pointer  :: nodeTip
    type            (mergerTreeWalkerTreeConstruction   ), intent(inout), optional :: treeWalker
    type            (treeNode                           )               , pointer  :: nodeNew1                              , nodeNew2                   , &
         &                                                                            nodeCurrent
    class           (nodeComponentBasic                 )               , pointer  :: basicNew1                             , basicNew2                  , &
         &                                                                            basic_
    class           (mergerTreeBranchingProbabilityClass)               , pointer  :: mergerTreeBranchingProbability_
    double precision                                     , parameter               :: toleranceDeltaCritical         =1.0d-6
    double precision                                     , parameter               :: toleranceTime                  =1.0d-6
    integer                                              , parameter               :: limitNoProgress                =10000
    integer                                                                        :: countNoProgress
    double precision                                                               :: accretionFraction                     , branchingProbability       , &
         &                                                                            deltaCritical1                        , deltaCritical2             , &
         &                                                                            deltaW                                , nodeMass1                  , &
         &                                                                            nodeMass2                             , uniformRandom              , &
         &                                                                            accretionFractionCumulative           , branchMassCurrent          , &
         &                                                                            branchDeltaCriticalCurrent            , branchingInterval          , &
         &                                                                            branchingProbabilityRate              , branchingIntervalScaleFree , &
         &                                                                            deltaWAccretionLimit                  , deltaWEarliestTime         , &
         &                                                                            collapseTimeTruncate                  , time                       , &
         &                                                                            deltaWController                      , branchDeltaCriticalPrevious, &
         &                                                                            branchMassPrevious                    , collapseTime_              , &
         &                                                                            rootVarianceGrowthFactor_             , deltaCritical_
    logical                                                                        :: doBranch                              , branchIsDone               , &
         &                                                                            snapAccretionFraction                 , snapEarliestTime           , &
         &                                                                            controlLimited                        , controlInsertNode

    nodeCurrent => nodeTip
    do while (associated(nodeCurrent))
       ! Apply control.
       if (present(treeWalker)) then
          if (.not.self%workers(numberWorker)%mergerTreeBuildController_%control(nodeCurrent,treeWalker )) return
       else
          if (.not.self%workers(numberWorker)%mergerTreeBuildController_%control(nodeCurrent            )) return
       end if
       ! Get the basic component of the node.
       basic_                       => nodeCurrent%basic()
       ! Initialize the state for this branch.
       accretionFractionCumulative =  0.0d0
       branchMassCurrent           =  basic_      %mass ()
       branchDeltaCriticalCurrent  =  basic_      %time ()
       ! Evolve the branch until mass falls below the resolution limit, the earliest time is reached, or the branch ends.
       branchIsDone                =  .false.
       countNoProgress             =  0
       branchDeltaCriticalPrevious =  -huge(0.0d0)
       branchMassPrevious          =  -huge(0.0d0)
       do while (.not.branchIsDone)
          ! Get the branching probability object to use for this step.
          mergerTreeBranchingProbability_ => self%workers(numberWorker)%mergerTreeBuildController_%branchingProbabilityObject(nodeCurrent)
          ! Get the growth factor in the root variance at the mass of the current branch.
          time                     =+self%workers(numberWorker)%criticalOverdensity_      %timeOfCollapse(criticalOverdensity=      branchDeltaCriticalCurrent,mass=branchMassCurrent,node=nodeCurrent)
          rootVarianceGrowthFactor_=+self%workers(numberWorker)%cosmologicalMassVariance_%rootVariance   (time               =      time                      ,mass=branchMassCurrent                 ) &
               &                    /self%workers(numberWorker)%cosmologicalMassVariance_%rootVariance   (time               =self%timeNow                    ,mass=branchMassCurrent                 )
          ! Check for progress.
          if (branchDeltaCriticalCurrent == branchDeltaCriticalPrevious .and. branchMassCurrent == branchMassPrevious) then
             countNoProgress            =countNoProgress+1
          else
             countNoProgress            =0
             branchDeltaCriticalPrevious=branchDeltaCriticalCurrent
             branchMassPrevious         =branchMassCurrent
          end if
          if (countNoProgress > limitNoProgress) then
             block
               type     (varying_string) :: message
               character(len=20        ) :: label
               message='branch is making no progress'
               if (time < self%timeEarliest*1.01d0) then
                  write (label,'(e12.6)') self%toleranceTimeEarliest
                  message=message                                                                                                                   //char(10)// &
                       &  displayGreen()//'   HELP:'//displayReset()//' branch is within 1% of the imposed earliest time'                           //char(10)// &
                       &                  '          - this may be a tolerance issue'                                                               //char(10)// &
                       &                  '          - try increasing the value of the tolerance parameter, currently (see highlighted line below):'//char(10)// &
                       & stringXMLFormat(                                                                                                                        &
                       &                  '<mergerTreeBuilder value="'//char(self%objectType(short=.true.))//'">'                                             // &
                       &                  '**B<toleranceTimeEarliest value="'//trim(adjustl(label))//'"/>**C'                                                 // &
                       &                  '</mergerTreeBuilder>'                                                                                                 &
                       &                 )
               end if
               call Error_Report(message//{introspection:location})
             end block
          end if
          ! Process the branch.
          if     (                                                                             &
               &     branchMassCurrent <= massResolution                                       &
               &  .or.                                                                         &
               &     time              <  self%timeEarliest*(1.0d0+self%toleranceTimeEarliest) &
               &  .or.                                                                         &
               &   (                                                                           &
               &     countNoProgress   == limitNoProgress                                      &
               &    .and.                                                                      &
               &     self%ignoreNoProgress                                                     &
               &   )                                                                           &
               & ) then
             ! Branch should be terminated. If we have any accumulated accretion, terminate the branch with a final node.
             if (accretionFractionCumulative > 0.0d0) then
                nodeNew1        => treeNode(self%nodeIndexNext(),nodeCurrent%hostTree)
                basicNew1       => nodeNew1%basic(autoCreate=.true.)
                ! Compute new mass accounting for sub-resolution accretion.
                nodeMass1       =  basic_%mass()*(1.0d0-accretionFractionCumulative)
                call basicNew1%massSet(nodeMass1     )
                ! Compute the critical overdensity corresponding to this new node.
                deltaCritical1=self%criticalOverdensityUpdate(branchDeltaCriticalCurrent,branchMassCurrent,nodeMass1,nodeNew1)
                call basicNew1%timeSet(deltaCritical1)
                ! Inform the build controller of this new node.
                call self%workers(numberWorker)%mergerTreeBuildController_%nodesInserted(nodeCurrent,nodeNew1)
                ! Create links from old to new node and vice-versa.
                nodeCurrent%firstChild => nodeNew1
                nodeNew1%parent => nodeCurrent
                ! Move to the terminating node (necessary otherwise we would move to this terminating node next and continue to
                ! grow a branch from it).
                nodeCurrent            => nodeNew1
             end if
             ! Flag that the branch is done.
             branchIsDone=.true.
          else
             ! Find branching probability rate per unit δw.
             branchingProbabilityRate=+mergerTreeBranchingProbability_%probabilityBound     (branchMassCurrent,branchDeltaCriticalCurrent,time,massResolution,mergerTreeBranchingBoundUpper,nodeCurrent) &
                  &                   *rootVarianceGrowthFactor_
             ! Find accretion rate.
             accretionFraction       =+mergerTreeBranchingProbability_%fractionSubresolution(branchMassCurrent,branchDeltaCriticalCurrent,time,massResolution                              ,nodeCurrent) &
                  &                   *rootVarianceGrowthFactor_
             ! A negative accretion fraction indicates that the node is so close to the resolution limit that
             ! an accretion rate cannot be determined (given available numerical accuracy). In such cases we
             ! consider the node to have reached the end of its resolved evolution and so walk to the next node.
             if (accretionFraction < 0.0d0) then
                ! Terminate the branch with a final node.
                nodeNew1           => treeNode      (self%nodeIndexNext(),nodeCurrent%hostTree)
                basicNew1          => nodeNew1%basic(autoCreate=.true.)
                ! Create a node at the mass resolution.
                nodeMass1          =  massResolution
                ! Compute critical overdensity for this new node.
                deltaCritical1      =self%criticalOverdensityUpdate(branchDeltaCriticalCurrent,branchMassCurrent,nodeMass1,nodeNew1)
                ! Ensure critical overdensity exceeds that of the current node.
                collapseTime_       =self%workers(numberWorker)%criticalOverdensity_%timeOfCollapse(criticalOverdensity=branchDeltaCriticalCurrent,mass=branchMassCurrent,node=nodeNew1)
                collapseTimeTruncate=self%workers(numberWorker)%criticalOverdensity_%timeOfCollapse(criticalOverdensity=deltaCritical1             ,mass=nodeMass1        ,node=nodeNew1)
                if (collapseTimeTruncate > collapseTime_*(1.0d0+toleranceTime)) then
                   call Error_Report('truncating to resolution, but resolution node exists after parent'//{introspection:location})
                else
                   do while (collapseTimeTruncate > collapseTime_*(1.0d0-toleranceTime))
                      deltaCritical1      =deltaCritical1*(1.0d0+toleranceTime)
                      collapseTimeTruncate=self%workers(numberWorker)%criticalOverdensity_%timeOfCollapse(criticalOverdensity=deltaCritical1,mass=nodeMass1,node=nodeNew1)
                   end do
                end if
                ! Set properties of the new node.
                call basicNew1%massSet(nodeMass1     )
                call basicNew1%timeSet(deltaCritical1)
                ! Inform the build controller of this new node.
                call self%workers(numberWorker)%mergerTreeBuildController_%nodesInserted(nodeCurrent,nodeNew1)
                ! Create links from old to new node and vice-versa.
                nodeCurrent%firstChild => nodeNew1
                nodeNew1   %parent     => nodeCurrent
                ! Move to the terminating node (necessary otherwise we would move to this terminating node next and continue to
                ! grow a branch from it), and flag that the branch is done.
                nodeCurrent            => nodeNew1
                branchIsDone           =  .true.
             else
                ! Finding maximum allowed step in w. Limit based on branching rate only if we are using the original Cole et
                ! al. (2000) algorithm.
                deltaW               =mergerTreeBranchingProbability_%stepMaximum(branchMassCurrent,branchDeltaCriticalCurrent,time,massResolution)/rootVarianceGrowthFactor_
                snapAccretionFraction=.false.
                if (accretionFraction > 0.0d0) then
                   deltaWAccretionLimit=(self%accretionLimit-accretionFractionCumulative)/accretionFraction
                   if (deltaWAccretionLimit <= deltaW) then
                      deltaW               =deltaWAccretionLimit
                      snapAccretionFraction=.true.
                   end if
                end if
                if     (                                  &
                     &   branchingProbabilityRate > 0.0d0 &
                     &  .and.                             &
                     &   .not.self%branchIntervalStep     &
                     & ) then
                   if (self%mergeProbability/branchingProbabilityRate < deltaW) then
                      ! Timestep is limited by branching rate. Reduce the timestep to the allowed
                      ! size and unset the flag to snap the accretion fraction to its maximum
                      ! allowed value (since we won't reach that value with this new, reduced
                      ! timestep).
                      deltaW               =self%mergeProbability/branchingProbabilityRate
                      snapAccretionFraction=.false.
                   end if
                end if
                ! Limit the timestep so that the maximum allowed time is not exceeded.
                deltaWEarliestTime=+self%workers(numberWorker)%criticalOverdensity_      %value       (time=self%timeEarliest,mass=branchMassCurrent          ,node=nodeCurrent) &
                     &             *self%workers(numberWorker)%cosmologicalMassVariance_%rootVariance(time=self%timeNow       ,mass=branchMassCurrent                          ) &
                     &             /self%workers(numberWorker)%cosmologicalMassVariance_%rootVariance(time=self%timeEarliest,mass=branchMassCurrent                            ) &
                     &             -                                                                                                branchDeltaCriticalCurrent
                if (deltaWEarliestTime < deltaW) then
                   deltaW               =deltaWEarliestTime
                   snapEarliestTime     =.true.
                   snapAccretionFraction=.false.
                else
                   snapEarliestTime     =.false.
                end if
                ! Allow the build controller to set a minimum step.
                deltaW=max(                                                                                                                                              &
                     &                                                             deltaW                                                                              , &
                     &     +self%workers(numberWorker)%mergerTreeBuildController_%timeMinimum                (nodeCurrent,branchMassCurrent,branchDeltaCriticalCurrent)  &
                     &     -                                                       branchDeltaCriticalCurrent                                                            &
                     &    )
                ! Limit the timestep according to the build controller.
                deltaWController=+self%workers(numberWorker)%mergerTreeBuildController_%timeMaximum                (nodeCurrent,branchMassCurrent,branchDeltaCriticalCurrent,self%timeNow,controlInsertNode) &
                     &           -                                                       branchDeltaCriticalCurrent
                if (deltaWController < deltaW) then
                   deltaW               =deltaWController
                   controlLimited       =.true.
                   snapAccretionFraction=.false.
                   snapEarliestTime     =.false.
                else
                   controlLimited       =.false.
                end if
                ! Scale values to the determined timestep.
                branchingProbability       =0.0d0
                if (.not.self%branchIntervalStep)                            &
                     & branchingProbability=branchingProbabilityRate*deltaW
                accretionFraction          =accretionFraction       *deltaW
                ! Accretion fraction must be less than unity. Reduce timestep (and branching
                ! probability and accretion fraction) by factors of two until this condition is
                ! satisfied.
                do while (accretionFraction+accretionFractionCumulative >= 1.0d0)
                   if (.not.self%branchIntervalStep)                       &
                        & branchingProbability=branchingProbability*0.5d0
                   accretionFraction          =accretionFraction   *0.5d0
                   deltaW                     =deltaW              *0.5d0
                   snapAccretionFraction      =.false.
                   snapEarliestTime           =.false.
                   controlLimited             =.false.
                end do
                ! Decide if a branching occurs.
                if (self%branchIntervalStep) then
                   ! In this case we draw intervals between branching events from a negative
                   ! exponential distribution.
                   if (branchingProbabilityRate > 1.0d-100) then
                      branchingIntervalScaleFree=0.0d0
                      do while (branchingIntervalScaleFree <= 0.0d0)
                         branchingIntervalScaleFree=self%workers(numberWorker)%branchingIntervalDistribution%sample(randomNumberGenerator_=self%workers(numberWorker)%randomNumberGenerator_)
                      end do
                      branchingInterval=branchingIntervalScaleFree/branchingProbabilityRate
                      ! Based on the upper bound on the rate, check if branching occurs before the maximum allowed timestep.
                      if (branchingInterval < deltaW) then
                         ! It does, so recheck using the actual branching rate.
                         branchingProbabilityRate=+mergerTreeBranchingProbability_%probability(branchMassCurrent,branchDeltaCriticalCurrent,time,massResolution,nodeCurrent) &
                              &                   *rootVarianceGrowthFactor_
                         branchingInterval       =+branchingIntervalScaleFree                                                                                                &
                              &                   /branchingProbabilityRate
                         doBranch                =(branchingInterval <= deltaW)
                         if (doBranch) then
                            ! Branching occurred, adjust the accretion fraction, and timestep to their values at the branching event.
                            accretionFraction    =accretionFraction*branchingInterval/deltaW
                            deltaW               =branchingInterval
                            snapAccretionFraction=.false.
                            snapEarliestTime     =.false.
                            controlLimited       =.false.
                            ! Draw a random deviate and scale by the branching rate - this will be used to choose the branch mass.
                            uniformRandom       =self%workers(numberWorker)%randomNumberGenerator_%uniformSample()        
                            branchingProbability=uniformRandom*branchingProbabilityRate
                         end if
                      else
                         doBranch=.false.
                      end if
                   else
                      doBranch=.false.
                   end if
                else
                   ! In this case we're using the original Cole et al. (2000) algorithm.
                   if (branchingProbability > 0.0d0) then
                      uniformRandom=self%workers(numberWorker)%randomNumberGenerator_%uniformSample()
                      doBranch=(uniformRandom <= branchingProbability)
                      if (doBranch) then
                         branchingProbability   =+mergerTreeBranchingProbability_%probabilityBound(branchMassCurrent,branchDeltaCriticalCurrent,time,massResolution,mergerTreeBranchingBoundLower,nodeCurrent) &
                              &                  *deltaW                                                                                                                                                       &
                              &                  *rootVarianceGrowthFactor_
                         if (uniformRandom <= branchingProbability) then
                            doBranch=.true.
                         else
                            branchingProbability=+mergerTreeBranchingProbability_%probability     (branchMassCurrent,branchDeltaCriticalCurrent,time,massResolution                              ,nodeCurrent) &
                                 &               *deltaW                                                                                                                                                       &
                                 &               *rootVarianceGrowthFactor_
                            doBranch=(uniformRandom <= branchingProbability)
                         end if
                         ! First convert the realized probability back to a rate.
                         if (doBranch) branchingProbability=uniformRandom/deltaW
                      end if
                   else
                      doBranch=.false.
                   end if
                end if
                ! Determine the critical overdensity for collapse for the new halo(s).
                if (snapEarliestTime) then
                   deltaCritical_=+self%workers(numberWorker)%criticalOverdensity_     %value       (time=self%timeEarliest,mass=branchMassCurrent,node=nodeCurrent) &
                        &         *self%workers(numberWorker)%cosmologicalMassVariance_%rootVariance(time=self%timeNow     ,mass=branchMassCurrent                 ) &
                        &         /self%workers(numberWorker)%cosmologicalMassVariance_%rootVariance(time=self%timeEarliest,mass=branchMassCurrent                 )
                else
                   deltaCritical_=+branchDeltaCriticalCurrent                                                                                                        &
                        &         +deltaW
                end if
                if (snapAccretionFraction) then
                   accretionFractionCumulative=self%accretionLimit
                else
                   accretionFractionCumulative=accretionFractionCumulative+accretionFraction
                end if
                ! Create new nodes.
                select case (doBranch)
                case (.true.)
                   ! Branching occurs - create two progenitors.
                   nodeNew1        => treeNode(self%nodeIndexNext(),nodeCurrent%hostTree)
                   basicNew1       => nodeNew1%basic(autoCreate=.true.)
                   ! Compute mass of one of the new nodes. The mass is drawn for a parent of the current branch mass, and the resulting
                   ! mass fraction is then applied to the total progenitor mass, which accounts for all accretion since the node.
                   nodeMass1       =  mergerTreeBranchingProbability_%massBranch(branchMassCurrent,branchDeltaCriticalCurrent,time,massResolution,branchingProbability/rootVarianceGrowthFactor_,self%workers(numberWorker)%randomNumberGenerator_,nodeCurrent)
                   nodeMass1       =  nodeMass1/branchMassCurrent*basic_%mass()*(1.0d0-accretionFractionCumulative)
                   nodeMass2       =                              basic_%mass()*(1.0d0-accretionFractionCumulative)-nodeMass1
                   ! Compute the critical overdensity of the first new node.
                   deltaCritical1 =  self%criticalOverdensityUpdate(deltaCritical_,branchMassCurrent,nodeMass1,nodeNew1)
                   ! If we are to snap halos to the earliest time, and the computed deltaCritical is sufficiently close to that time, snap it.
                   if (snapEarliestTime.and.Values_Agree(deltaCritical1,deltaCritical_,relTol=toleranceDeltaCritical)) deltaCritical1=deltaCritical_
                   call basicNew1%massSet(nodeMass1     )
                   call basicNew1%timeSet(deltaCritical1)
                   ! Create second progenitor if it would be above the mass resolution.
                   if (nodeMass2 > massResolution) then
                      nodeNew2        => treeNode(self%nodeIndexNext(),nodeCurrent%hostTree)
                      basicNew2       => nodeNew2%basic(autoCreate=.true.)
                      ! Compute the critical overdensity of the second new node.
                      deltaCritical2=self%criticalOverdensityUpdate(deltaCritical_,branchMassCurrent,nodeMass2,nodeNew2)
                      ! If we are to snap halos to the earliest time, and the computed deltaCritical is sufficiently close to that time, snap it.
                      if (snapEarliestTime.and.Values_Agree(deltaCritical2,deltaCritical_,relTol=toleranceDeltaCritical)) deltaCritical2=deltaCritical_
                      call basicNew2%massSet(nodeMass2     )
                      call basicNew2%timeSet(deltaCritical2)
                      ! Inform the build controller of these new nodes.
                      call self%workers(numberWorker)%mergerTreeBuildController_%nodesInserted(nodeCurrent,nodeNew1,nodeNew2,didBranch=.true.)
                      ! Create links from old to new nodes and vice-versa. (Ensure that the first child node is the more massive progenitor.)
                      if (nodeMass2 > nodeMass1) then
                         nodeCurrent%firstChild => nodeNew2
                         nodeNew2   %sibling    => nodeNew1
                         call self%onBranch(tree,massResolution,nodeNew1)
                      else
                         nodeCurrent%firstChild => nodeNew1
                         nodeNew1   %sibling    => nodeNew2
                         call self%onBranch(tree,massResolution,nodeNew2)
                      end if
                      nodeNew1      %parent     => nodeCurrent
                      nodeNew2      %parent     => nodeCurrent
                   else
                      ! Second branch would be subresolution - do not create it.
                      ! Inform the build controller of the new node.
                      call self%workers(numberWorker)%mergerTreeBuildController_%nodesInserted(nodeCurrent,nodeNew1          ,didBranch=.true.)
                      ! Create links from old to new nodes and vice-versa.
                      nodeCurrent   %firstChild => nodeNew1
                      nodeNew1      %sibling    => null()
                      nodeNew1      %parent     => nodeCurrent
                   end if
                   branchIsDone                 =  .true.
                case (.false.)
                   ! No branching occurs - create one progenitor.
                   if (accretionFractionCumulative >= self%accretionLimit .or. (controlLimited .and. controlInsertNode)) then
                      nodeNew1        => treeNode(self%nodeIndexNext(),nodeCurrent%hostTree)
                      basicNew1       => nodeNew1%basic(autoCreate=.true.)
                      ! Compute new mass accounting for sub-resolution accretion.
                      nodeMass1       =  basic_%mass()*(1.0d0-accretionFractionCumulative)
                      ! Compute the critical overdensity corresponding to this new node.
                      deltaCritical1  =  self%criticalOverdensityUpdate(deltaCritical_,branchMassCurrent,nodeMass1,nodeNew1)
                      call basicNew1%massSet(nodeMass1     )
                      call basicNew1%timeSet(deltaCritical1)
                      ! Inform the build controller of this new node.
                      call self%workers(numberWorker)%mergerTreeBuildController_%nodesInserted(nodeCurrent,nodeNew1)
                      ! Create links from old to new node and vice-versa.
                      nodeCurrent %firstChild => nodeNew1
                      nodeNew1    %parent     => nodeCurrent
                      branchIsDone            =  .true.
                   else
                      ! Insufficient accretion has occurred to warrant making a new node. Simply update the mass and critical
                      ! overdensity and take another step. We update the critical overdensity by mapping to a time at the current
                      ! branch mass, then mapping back to a critical overdensity at the new branch mass. This ensures that if
                      ! critical overdensity is a function of mass we preserve correct time-ordering along the branch.
                      nodeMass1                 =basic_%mass()*(1.0d0-accretionFractionCumulative)
                      branchDeltaCriticalCurrent=self%criticalOverdensityUpdate(deltaCritical_,branchMassCurrent,nodeMass1,nodeCurrent)
                      branchMassCurrent         =nodeMass1
                   end if
                end select
                ! If the timestep was limited by the build controller, allow the build controller to respond.
                if (controlLimited) branchIsDone=branchIsDone .or. .not.self%controlTimeMaximum(nodeCurrent,branchMassCurrent,branchDeltaCriticalCurrent)
             end if
          end if
       end do
       if (present(treeWalker)) then
          nodeCurrent => null()
       else
          nodeCurrent => nodeCurrent%firstChild
       end if
    end do
    return
  end subroutine cole2000BuildBranch

  function cole2000NodeIndexNext(self) result(nodeIndex)
    !!{RST
    Increment the node index counter and return the new value, which is the index for a new node.
    !!}
    implicit none
    integer(kind_int8                )                :: nodeIndex
    class  (mergerTreeBuilderCole2000), intent(inout) :: self

    self%nodeIndex=self%nodeIndex+1
    nodeIndex     =self%nodeIndex
    return
  end function cole2000NodeIndexNext

  logical function cole2000ControlTimeMaximum(self,node,massBranch,criticalOverdensityBranch) result(continueBuild)
    !!{RST
    Allow the build controller to respond to a timestep limited by it. The controller may create nodes, and so update the
    node index counter.
    !!}
    implicit none
    class           (mergerTreeBuilderCole2000), intent(inout)          :: self
    type            (treeNode                 ), intent(inout), pointer :: node
    double precision                           , intent(in   )          :: massBranch, criticalOverdensityBranch

    continueBuild=self%workers(numberWorker)%mergerTreeBuildController_%controlTimeMaximum(node,massBranch,criticalOverdensityBranch,self%nodeIndex)
    return
  end function cole2000ControlTimeMaximum

  recursive subroutine cole2000OnBranch(self,tree,massResolution,node)
    !!{RST
    Act on branching.
    !!}
    implicit none
    class           (mergerTreeBuilderCole2000), intent(inout), target  :: self
    type            (mergerTree               ), intent(in   ), target  :: tree
    double precision                           , intent(in   )          :: massResolution
    type            (treeNode                 ), intent(inout), pointer :: node
    !$GLC attributes unused :: self, tree, massResolution, node
    
    return
  end subroutine cole2000OnBranch

  subroutine cole2000TimeEarliestSet(self,timeEarliest)
    !!{RST
    Set the earliest time for the tree builder.
    !!}
    implicit none
    class           (mergerTreeBuilderCole2000), intent(inout) :: self
    double precision                           , intent(in   ) :: timeEarliest

    self%timeEarliest=timeEarliest
    return
  end subroutine cole2000TimeEarliestSet

  double precision function cole2000CriticalOverdensityUpdate(self,deltaCritical,massCurrent,massNew,nodeNew) result(criticalOverdensity)
    !!{RST
    Update the critical overdensity for a new node, given that of the parent,
    !!}
    use :: Galacticus_Nodes, only : treeNode
    implicit none
    class           (mergerTreeBuilderCole2000), intent(inout) :: self
    double precision                           , intent(in   ) :: massCurrent  , massNew, &
         &                                                        deltaCritical
    type            (treeNode                 ), intent(inout) :: nodeNew
    double precision                          :: time
    
    if (self%timeParameterIsMassDependent) then
       ! Critical overdensity is mass-dependent, so convert current critical overdensity to a time at the mass of the parent, and
       ! then convert that time back to a critical overdensity at the mass of the new node.
       time               =+self%workers(numberWorker)%criticalOverdensity_      %timeOfCollapse(criticalOverdensity=     deltaCritical,mass=massCurrent,node=nodeNew)
       criticalOverdensity=+self%workers(numberWorker)%criticalOverdensity_      %value         (time               =     time         ,mass=massNew    ,node=nodeNew) &
            &              *self%workers(numberWorker)%cosmologicalMassVariance_%rootVariance   (time               =self%timeNow      ,mass=massNew                 ) &
            &              /self%workers(numberWorker)%cosmologicalMassVariance_%rootVariance   (time               =     time         ,mass=massNew                 )
    else
       ! Critical overdensity is mass independent, so the critical overdensity for parent and child node is the same.
       criticalOverdensity=                                                                                               deltaCritical
    end if
    return
  end function cole2000CriticalOverdensityUpdate

  recursive subroutine cole2000ConvertTimeNode(self,nodeTip)
    !!{RST
    Convert from critical overdensity to time in a single node.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic
    implicit none
    class           (mergerTreeBuilderCole2000), intent(inout) :: self
    type            (treeNode                 ), intent(inout) :: nodeTip
    class           (nodeComponentBasic       ), pointer       :: basic_
    double precision                                           :: timeOfCollapse_
    
    ! Get the basic component of the node.
    basic_          => nodeTip                                           %basic         (                                                                 )
    ! Compute the collapse time.
    timeOfCollapse_ =  self   %workers(numberWorker)%criticalOverdensity_%timeOfCollapse(criticalOverdensity=basic_%time(),mass=basic_%mass(),node=nodeTip)
    call basic_%timeSet(timeOfCollapse_)
    return
  end subroutine cole2000ConvertTimeNode
      
  subroutine cole2000ConvertCriticalOverdensityNode(self,nodeTip)
    !!{RST
    Convert from time to critical overdensity in a single node.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic
    implicit none
    class           (mergerTreeBuilderCole2000), intent(inout) :: self
    type            (treeNode                 ), intent(inout) :: nodeTip
    class           (nodeComponentBasic       ), pointer       :: basic_
    double precision                                           :: time_   , criticalOverdensity_    , &
         &                                                        timeNow_, rootVarianceGrowthFactor
    
    ! Get the basic component of the node.
    basic_                   =>  nodeTip                          %basic                   (                                             )
    ! Compute the critical overdensity.
    time_                    =   basic_                           %time                    (                                             )
    timeNow_                 =  +self                             %timeNow
    rootVarianceGrowthFactor =  +self   %cosmologicalMassVariance_%rootVariance            (time=time_   ,mass=basic_%mass()             ) &
         &                      /self   %cosmologicalMassVariance_%rootVariance            (time=timeNow_,mass=basic_%mass()             )
    criticalOverdensity_     =  +self   %criticalOverdensity_     %value                   (time=time_   ,mass=basic_%mass(),node=nodeTip) &
         &                      /                                  rootVarianceGrowthFactor
    call basic_%timeSet(criticalOverdensity_)
    return
  end subroutine cole2000ConvertCriticalOverdensityNode

  recursive subroutine cole2000CheckOrderNode(self,tree,massResolution,node)
    !!{RST
    Check well-ordering of time for the given node.
    !!}
    use :: Galacticus_Nodes              , only : nodeComponentBasic
    use :: Error                         , only : Warn
    use :: Display                       , only : displayReset                   , displayMagenta
    use :: Merger_Trees_Pruning_Utilities, only : Merger_Tree_Prune_Unlink_Parent
    implicit none
    class           (mergerTreeBuilderCole2000), intent(inout)          :: self
    type            (treeNode                 ), intent(inout), pointer :: node
    double precision                           , intent(in   )          :: massResolution
    type            (mergerTree               ), intent(in   )          :: tree
    class           (nodeComponentBasic       )               , pointer :: basic_                   , basicParent_
    logical                                                             :: closeToResolution
    logical                                    , save                   :: warned           =.false.
    
    if (associated(node%parent)) then
       basic_       => node       %basic()
       basicParent_ => node%parent%basic()
       if (basicParent_%time() < basic_%time()) then
          closeToResolution= basicParent_%mass() < massResolution*(1.0d0+self%toleranceResolutionParent)  &
               &            .and.                                                                         &
               &             basic_      %mass() < massResolution*(1.0d0+self%toleranceResolutionSelf  )
          if (self%ignoreWellOrdering .or. closeToResolution) then
             ! Parent halo is very close to the resolution limit, or we are ignoring well-ordering errors. Simply prune away the remainder of this branch.
             if (.not.closeToResolution.and..not.warned) then
                !$omp critical(mergerTreeBuilderCole2000WellOrderingWarn)
                if (.not.warned) then
                   call Warn(displayMagenta()//'WARNING:'//displayReset()//' tree is not well-ordered - pruning branch and ignoring')
                   warned=.true.
                end if
                !$omp end critical(mergerTreeBuilderCole2000WellOrderingWarn)
             end if
             ! In the "cole2000Parallel" builder sibling branches are checked in concurrent tasks, which may edit the same parent's
             ! list of children, so the unlinking is done in a critical section.
             !$omp critical(mergerTreeBuilderCole2000PruneUnlink)
             call Merger_Tree_Prune_Unlink_Parent(node,node%parent,parentWillBePruned=.false.,preservePrimaryProgenitor=.true.)
             !$omp end critical(mergerTreeBuilderCole2000PruneUnlink)
             call node%destroyBranch()
             deallocate(node)
             node => null()
          else
             ! Parent halo is not close to the resolution limit - this is an error.
             block
               character(len=20        ) :: label
               type     (varying_string) :: message

               message="branch is not well-ordered in time:"           //char(10)
               write (label,'(i20)'   ) tree       %index
               message=message//" ->      tree index = "//label        //char(10)
               write (label,'(i20)'   ) node       %index()
               message=message//" ->      node index = "//label        //char(10)
               write (label,'(i20)'   ) node%parent%index()
               message=message//" ->    parent index = "//label        //char(10)
               write (label,'(e20.14)')                                                             basic_      %time()
               message=message//" ->       node time = "//label//" Gyr"//char(10)
               write (label,'(e20.14)')                                                             basicParent_%time()
               message=message//" ->     parent time = "//label//" Gyr"//char(10)
               write (label,'(e20.14)')                                                             basic_      %mass()
               message=message//" ->       node mass = "//label//" M☉" //char(10)
               write (label,'(e20.14)')                                                             basicParent_%mass()
               message=message//" ->     parent mass = "//label//" M☉" //char(10)
               write (label,'(e20.14)') self%workers(numberWorker)%criticalOverdensity_%value(time=basic_      %time(),mass=basic_      %mass(),node=node       )
               message=message//" ->         node δc = "//label        //char(10)
               write (label,'(e20.14)') self%workers(numberWorker)%criticalOverdensity_%value(time=basicParent_%time(),mass=basicParent_%mass(),node=node%parent)
               message=message//" ->       parent δc = "//label        //char(10)
               basic_ => tree%nodeBase%basic()
               write (label,'(e20.14)')                                   basic_%time()
               message=message//" ->       tree time = "//label//" Gyr"//char(10)
               write (label,'(e20.14)')                                                              basic_     %mass()
               message=message//" ->       tree mass = "//label//" M☉" //char(10)
               write (label,'(e20.14)') massResolution
               message=message//" -> mass resolution = "//label//" M☉"
               call Error_Report(message//{introspection:location})
             end block
          end if
       end if
    end if
    return
  end subroutine cole2000CheckOrderNode

  subroutine cole2000StateStore(self,stateFile,gslStateFile,stateOperationID)
    !!{RST
    Custom state store function.
    !!}
    implicit none
    class  (mergerTreeBuilderCole2000), intent(inout) :: self
    integer                           , intent(in   ) :: stateFile
    type   (c_ptr                    ), intent(in   ) :: gslStateFile
    integer(c_size_t                 ), intent(in   ) :: stateOperationID
    integer                                           :: i
    
    call self%stateStore_(stateFile,gslStateFile,stateOperationID)
    if (self%workersInitialized) then
       write (stateFile) lbound(self%workers,dim=1),ubound(self%workers,dim=1)
       do i=lbound(self%workers,dim=1),ubound(self%workers,dim=1)
          call        self%workers(i)%cosmologyFunctions_          %stateStore(stateFile,gslStateFile,stateOperationID)
          call        self%workers(i)%criticalOverdensity_         %stateStore(stateFile,gslStateFile,stateOperationID)
          call        self%workers(i)%cosmologicalMassVariance_    %stateStore(stateFile,gslStateFile,stateOperationID)
          call        self%workers(i)%mergerTreeBuildController_   %stateStore(stateFile,gslStateFile,stateOperationID)
          if (self%branchIntervalStep) &
               & call self%workers(i)%branchingIntervalDistribution%stateStore(stateFile,gslStateFile,stateOperationID)
       end do
    end if
    return
  end subroutine cole2000StateStore

  subroutine cole2000StateRestore(self,stateFile,gslStateFile,stateOperationID)
    !!{RST
    Custom state restore function.
    !!}
    use :: Events_Hooks, only : eventsHooksFutureThread
    implicit none
    class  (mergerTreeBuilderCole2000), intent(inout) :: self
    integer                           , intent(in   ) :: stateFile
    type   (c_ptr                    ), intent(in   ) :: gslStateFile
    integer(c_size_t                 ), intent(in   ) :: stateOperationID
    integer                                           :: boundLower      , boundUpper, &
         &                                               i

    ! Destroy any existing workers - those to be restored (if any) are created afresh below.
    call cole2000WorkersDestroy(self)
    call self%stateRestore_(stateFile,gslStateFile,stateOperationID)
    if (self%workersInitialized) then
       read (stateFile) boundLower,boundUpper
       allocate(self%workers(boundLower:boundUpper))
       do i=boundLower,boundUpper
          call eventsHooksFutureThread(i)
          allocate(self%workers(i)%cosmologyFunctions_       ,mold=self%cosmologyFunctions_       )
          allocate(self%workers(i)%criticalOverdensity_      ,mold=self%criticalOverdensity_      )
          allocate(self%workers(i)%cosmologicalMassVariance_ ,mold=self%cosmologicalMassVariance_ )
          allocate(self%workers(i)%mergerTreeBuildController_,mold=self%mergerTreeBuildController_)
          if (self%branchIntervalStep) then
             allocate(self%workers(i)%branchingIntervalDistribution)
             !![
	     <referenceConstruct object="self%workers(i)%branchingIntervalDistribution" constructor="distributionFunction1DNegativeExponential(1.0d0)"/>
             !!]
          end if
          !$omp critical(mergerTreeBuilderCole2000ParallelDeepCopy)
          !![
	  <deepCopyReset variables="self%cosmologyFunctions_ self%criticalOverdensity_ self%cosmologicalMassVariance_ self%mergerTreeBuildController_"/>
	  <deepCopy source="self%cosmologyFunctions_"        destination="self%workers(i)%cosmologyFunctions_"       />
	  <deepCopy source="self%criticalOverdensity_"       destination="self%workers(i)%criticalOverdensity_"      />
	  <deepCopy source="self%cosmologicalMassVariance_"  destination="self%workers(i)%cosmologicalMassVariance_" />
	  <deepCopy source="self%mergerTreeBuildController_" destination="self%workers(i)%mergerTreeBuildController_"/>
	  <deepCopyFinalize variables="self%workers(i)%cosmologyFunctions_ self%workers(i)%criticalOverdensity_ self%workers(i)%cosmologicalMassVariance_ self%workers(i)%mergerTreeBuildController_"/>
          !!]
          !$omp end critical(mergerTreeBuilderCole2000ParallelDeepCopy)
          call eventsHooksFutureThread()
          call        self%workers(i)%cosmologyFunctions_          %stateRestore(stateFile,gslStateFile,stateOperationID)
          call        self%workers(i)%criticalOverdensity_         %stateRestore(stateFile,gslStateFile,stateOperationID)
          call        self%workers(i)%cosmologicalMassVariance_    %stateRestore(stateFile,gslStateFile,stateOperationID)
          call        self%workers(i)%mergerTreeBuildController_   %stateRestore(stateFile,gslStateFile,stateOperationID)
          if (self%branchIntervalStep) &
               & call self%workers(i)%branchingIntervalDistribution%stateRestore(stateFile,gslStateFile,stateOperationID)
       end do
    end if
    return
  end subroutine cole2000StateRestore
  
