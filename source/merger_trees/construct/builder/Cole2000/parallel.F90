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
  An implementation of a merger tree builder using the algorithm of :cite:t:`cole_hierarchical_2000` utilizing a recursive construction approach.
  !!}
  
  !![
  <mergerTreeBuilder name="mergerTreeBuilderCole2000Parallel" docformat="rst">
   <description>
   A merger tree builder class derived from the :galacticus-class:`mergerTreeBuilderCole2000` merger tree builder class which
   implements a recursive tree construction algorithm utilizing OpenMP task parallelism.

   Each OpenMP thread builds branches using its own copy of the tree's random number generator, seeded (as described for the
   :galacticus-class:`mergerTreeBuilderCole2000` class) with a value drawn from the tree's generator plus the thread number. Which
   thread builds which branch depends on how OpenMP schedules the tasks, so when more than one thread is used a tree built by this
   class is not reproducible from run to run, even for a fixed seed and number of threads. A warning is issued in that case.
   Since several tasks build branches of the same tree concurrently, the merger tree build controller must support this:
   build controllers which do not (such as :galacticus-class:`mergerTreeBuildControllerSubsample`) can be used with this class
   only with a single thread.
   </description>
  </mergerTreeBuilder>
  !!]
  type, extends(mergerTreeBuilderCole2000) :: mergerTreeBuilderCole2000Parallel
     !!{RST
     A merger tree builder class using the algorithm of :cite:t:`cole_hierarchical_2000`.
     !!}
     private
   contains
     procedure :: build              => cole2000ParallelBuild
     procedure :: onBranch           => cole2000ParallelOnBranch
     procedure :: nodeIndexNext      => cole2000ParallelNodeIndexNext
     procedure :: controlTimeMaximum => cole2000ParallelControlTimeMaximum
  end type mergerTreeBuilderCole2000Parallel

  interface mergerTreeBuilderCole2000Parallel
     !!{RST
     Constructors for the :galacticus-class:`mergerTreeBuilderCole2000Parallel` merger tree builder class.
     !!}
     module procedure cole2000ParallelConstructorParameters
     module procedure cole2000ParallelConstructorInternal
  end interface mergerTreeBuilderCole2000Parallel
  
contains

  function cole2000ParallelConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :cite:t:`cole_hierarchical_2000` merger tree building class which reads parameters from a provided parameter list.
    !!}
    implicit none
    type            (mergerTreeBuilderCole2000Parallel  )                :: self
    type            (inputParameters                    ), intent(inout) :: parameters
    class           (cosmologyFunctionsClass            ), pointer       :: cosmologyFunctions_
    class           (mergerTreeMassResolutionClass      ), pointer       :: mergerTreeMassResolution_
    class           (criticalOverdensityClass           ), pointer       :: criticalOverdensity_
    class           (cosmologicalMassVarianceClass      ), pointer       :: cosmologicalMassVariance_
    class           (mergerTreeBuildControllerClass     ), pointer       :: mergerTreeBuildController_
    double precision                                                     :: mergeProbability          , accretionLimit         , &
         &                                                                  redshiftMaximum           , toleranceResolutionSelf, &
         &                                                                  toleranceResolutionParent , toleranceTimeEarliest
    logical                                                              :: branchIntervalStep        , ignoreNoProgress       , &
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
      If true, non-well-ordered tree branches are pruned away instead of causing errors.
      </description>
    </inputParameter>
    <objectBuilder class="mergerTreeMassResolution"       name="mergerTreeMassResolution_"  source="parameters"/>
    <objectBuilder class="cosmologyFunctions"             name="cosmologyFunctions_"        source="parameters"/>
    <objectBuilder class="criticalOverdensity"            name="criticalOverdensity_"       source="parameters"/>
    <objectBuilder class="cosmologicalMassVariance"       name="cosmologicalMassVariance_"  source="parameters"/>
    <objectBuilder class="mergerTreeBuildController"      name="mergerTreeBuildController_" source="parameters"/>
    !!]
    self   =mergerTreeBuilderCole2000Parallel(                                                                                                             &
         &                                                                                                                   mergeProbability            , &
         &                                                                                                                   accretionLimit              , &
         &                                    cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshiftMaximum           )), &
         &                                                                                                                   toleranceTimeEarliest       , &
         &                                                                                                                   branchIntervalStep          , &
         &                                                                                                                   toleranceResolutionSelf     , &
         &                                                                                                                   toleranceResolutionParent   , &
         &                                                                                                                   ignoreNoProgress            , &
         &                                                                                                                   ignoreWellOrdering          , &
         &                                                                                                                   mergerTreeMassResolution_   , &
         &                                                                                                                   cosmologyFunctions_         , &
         &                                                                                                                   criticalOverdensity_        , &
         &                                                                                                                   cosmologicalMassVariance_   , &
         &                                                                                                                   mergerTreeBuildController_    &
         &                                   )
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="mergerTreeMassResolution_"      />
    <objectDestructor name="cosmologyFunctions_"            />
    <objectDestructor name="criticalOverdensity_"           />
    <objectDestructor name="cosmologicalMassVariance_"      />
    <objectDestructor name="mergerTreeBuildController_"     />
    !!]
    return
  end function cole2000ParallelConstructorParameters

  function cole2000ParallelConstructorInternal(mergeProbability,accretionLimit,timeEarliest,toleranceTimeEarliest,branchIntervalStep,toleranceResolutionSelf,toleranceResolutionParent,ignoreNoProgress,ignoreWellOrdering,mergerTreeMassResolution_,cosmologyFunctions_,criticalOverdensity_,cosmologicalMassVariance_,mergerTreeBuildController_) result(self)
    !!{RST
    Internal constructor for the :cite:t:`cole_hierarchical_2000` merger tree building class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (mergerTreeBuilderCole2000Parallel  )                        :: self
    double precision                                     , intent(in   )         :: mergeProbability          , accretionLimit         , &
         &                                                                          timeEarliest              , toleranceResolutionSelf, &
         &                                                                          toleranceResolutionParent , toleranceTimeEarliest
    logical                                              , intent(in   )         :: branchIntervalStep        , ignoreNoProgress       , &
         &                                                                          ignoreWellOrdering
    class           (mergerTreeMassResolutionClass      ), intent(in   ), target :: mergerTreeMassResolution_
    class           (cosmologyFunctionsClass            ), intent(in   ), target :: cosmologyFunctions_
    class           (criticalOverdensityClass           ), intent(in   ), target :: criticalOverdensity_
    class           (cosmologicalMassVarianceClass      ), intent(in   ), target :: cosmologicalMassVariance_
    class           (mergerTreeBuildControllerClass     ), intent(in   ), target :: mergerTreeBuildController_
    !![
    <constructorAssign variables="mergeProbability, accretionLimit, timeEarliest, toleranceTimeEarliest, branchIntervalStep, toleranceResolutionSelf, toleranceResolutionParent, ignoreNoProgress, ignoreWellOrdering, *mergerTreeMassResolution_, *cosmologyFunctions_, *criticalOverdensity_, *cosmologicalMassVariance_, *mergerTreeBuildController_"/>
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
    ! Mark workers as not yet initialized.
    self%workersInitialized=.false.
    return
  end function cole2000ParallelConstructorInternal

  subroutine cole2000ParallelBuild(self,tree)
    !!{RST
    Build a merger tree.
    !!}
    !$ use            OMP_Lib                       , only : OMP_Get_Max_Threads            , OMP_Get_Thread_Num
    use            :: Display                       , only : displayReset                   , displayMagenta    , displayMessage, &
         &                                                   displayGreen
    use            :: Error                         , only : Error_Report                   , Warn
    use            :: Events_Hooks                  , only : eventsHooksFutureThread
    use            :: Galacticus_Nodes              , only : mergerTree                     , nodeComponentBasic, treeNode
    use, intrinsic :: ISO_C_Binding                 , only : c_long
    use            :: ISO_Varying_String            , only : varying_string
    use            :: Kind_Numbers                  , only : kind_int8
    use            :: Numerical_Random_Numbers      , only : randomNumberGeneratorClass
    use            :: Merger_Tree_Walkers           , only : mergerTreeWalkerClass
    use            :: Merger_Trees_Pruning_Utilities, only : Merger_Tree_Prune_Uniqueify_IDs
    implicit none
    class           (mergerTreeBuilderCole2000Parallel), intent(inout), target  :: self
    type            (mergerTree                       ), intent(inout), target  :: tree
    type            (treeNode                         )               , pointer :: node                            , nodeChild
    class           (nodeComponentBasic               )               , pointer :: basic                           , basicChild
    double precision                                                            :: deltaCritical                   , massResolution, &
         &                                                                         rootVarianceGrowthFactor        , timeNodeBase  , &
         &                                                                         timeOfCollapse
    integer                                                                     :: countWorkers
    integer         (c_long                           )                         :: seedBuild
    logical                                            , save                   :: nonReproducibleWarned   =.false.
    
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
    ! Convert time for base node to critical overdensity (which we use as a time coordinate in this class).
    timeNodeBase            =                                                                   basic%time        ()
    rootVarianceGrowthFactor=+self%cosmologicalMassVariance_%rootVariance   (time              =      timeNodeBase     ,mass=basic%mass()          ) &
         &                   /self%cosmologicalMassVariance_%rootVariance   (time              =self %timeNow          ,mass=basic%mass()          )
    deltaCritical           =+self%criticalOverdensity_     %value          (time              =basic%time        ()   ,mass=basic%mass(),node=node) &
         &                   /rootVarianceGrowthFactor
    call basic%timeSet(deltaCritical)
    ! Ensure that the time of collapse is pre-tabulated.
    timeOfCollapse          =+self%criticalOverdensity_     %timeOfCollapse(criticalOverdensity=deltaCritical          ,mass=basic%mass(),node=node)
    ! Create copies of objects needed for evolution.
    countWorkers   =1
    !$ countWorkers=OMP_Get_Max_Threads()
    ! Branches are built concurrently by several tasks when more than one thread is in use, which the build controller must
    ! support.
    if (countWorkers > 1 .and. .not.self%mergerTreeBuildController_%concurrentBuildSupported())                                   &
         & call Error_Report(                                                                                                     &
         &                   'the merger tree build controller does not support concurrent building of branches, as is done by'// &
         &                   ' the "cole2000Parallel" merger tree builder when more than one thread is used'//char(10)         // &
         &                   displayGreen()//'HELP:'//displayReset()//                                                            &
         &                   ' use the "cole2000" merger tree builder, or a single thread'//{introspection:location}              &
         &                  )
    ! Workers restored from a stored state were created for the number of threads in use when that state was stored. If that
    ! differs from the number of threads now in use, create the workers afresh.
    if (self%workersInitialized) then
       if (size(self%workers) /= countWorkers) call cole2000WorkersDestroy(self)
    end if
    if (.not.self%workersInitialized) then
       allocate(self%workers(0:countWorkers-1))
       self%workersInitialized=.true.
       do numberWorker=0,countWorkers-1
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
       end do
    end if
    ! Draw the seed for the workers' random number generators from the tree's generator.
    seedBuild=self%seedBuild(tree)
    ! Warn that the tree is not reproducible if more than one worker may build it.
    if (countWorkers > 1 .and. .not.nonReproducibleWarned) then
       !$omp critical(mergerTreeBuilderCole2000ParallelWarn)
       if (.not.nonReproducibleWarned) then
          call displayMessage(displayMagenta()//'WARNING:'//displayReset()//' trees built by the "cole2000Parallel" merger tree builder using more than one thread are not reproducible from run to run')
          nonReproducibleWarned=.true.
       end if
       !$omp end critical(mergerTreeBuilderCole2000ParallelWarn)
    end if
    ! Begin parallel tree build.
    !$omp parallel
    ! Determine our worker number.
    numberWorker =  OMP_Get_Thread_Num()
    ! Copy the random number generator from the tree.
    allocate(self%workers(numberWorker)%randomNumberGenerator_,mold=tree%randomNumberGenerator_)
    !$omp critical(mergerTreeConstructBuilderCole2000DeepCopyReset)
    !![
    <deepCopyReset variables="tree%randomNumberGenerator_"/>
    <deepCopy source="tree%randomNumberGenerator_" destination="self%workers(numberWorker)%randomNumberGenerator_"/>
    <deepCopyFinalize variables="self%workers(numberWorker)%randomNumberGenerator_"/>
    !!]
    !$omp end critical(mergerTreeConstructBuilderCole2000DeepCopyReset)
    call self%workers(numberWorker)%randomNumberGenerator_%seedSet(seed=seedBuild+numberWorker,offset=.false.)
    !$omp barrier
    !$omp single
    ! Begin build of the main branch - other branches will be built recursively.
    !$omp taskgroup
    !$omp task untied
    call self%buildBranch(tree,massResolution,node)
    !$omp end task
    !$omp end taskgroup
    ! Convert w to time (and test for well-ordering) along the main branch. Other branches will be converted recursively.
    !$omp taskgroup
    !$omp task untied
    call convertTimeBranch(tree%nodeBase)
    !$omp end task
    !$omp end taskgroup
    ! Pruning a primary progenitor during the well-ordering checks inserts a clone of its parent, which carries the parent's unique
    ! ID. Give such clones unique IDs of their own.
    call Merger_Tree_Prune_Uniqueify_IDs(tree)
    ! Fix the time of the base node to that required by the tree.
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
    !$omp end single
    !![
    <objectDestructor name="self%workers(numberWorker)%randomNumberGenerator_"/>
    !!]
    !$omp end parallel
    return
  
  contains

    recursive subroutine convertTimeBranch(nodeTip)
      !!{RST
      Convert from critical overdensity to time along a branch.
      !!}
      implicit none
      type(treeNode), intent(inout), target  :: nodeTip
      type(treeNode)               , pointer :: nodeCurrent, nodeSibling
      
      nodeCurrent => nodeTip
      do while (associated(nodeCurrent))
         if (associated(nodeCurrent%sibling)) then
            ! Recursively convert the sibling branch. The sibling is found here, when the task is created, and passed to the task:
            ! the task may run only after the well-ordering check below has pruned (and so deallocated) the current node.
            nodeSibling => nodeCurrent%sibling
            !$omp task untied firstprivate(nodeSibling)
            call convertTimeBranch(nodeSibling)
            !$omp end task
         end if
         ! Perform conversion and checks for this node.
         call self%convertTimeNode(                    nodeCurrent)
         call self%checkOrderNode (tree,massResolution,nodeCurrent)
         ! Move to the next child node (if available).
         if (associated(nodeCurrent)) nodeCurrent => nodeCurrent%firstChild
      end do
      return
    end subroutine convertTimeBranch

  end subroutine cole2000ParallelBuild

  recursive subroutine cole2000ParallelOnBranch(self,tree,massResolution,node)
    !!{RST
    Act on branching, by building the new branch in an OpenMP task.

    This task is orphaned, so the dummy arguments would default to being ``firstprivate``. That would make a copy of
    ``self`` and of ``tree`` for the task, and finalize those copies when it completes. Nor can they be ``shared``: the task
    can outlive this procedure, and so the dummy arguments through which it would reference them. Instead, the task is given
    pointers to them, which are ``firstprivate``: the pointers are copied, but the objects are not.
    !!}
    implicit none
    class           (mergerTreeBuilderCole2000Parallel), intent(inout), target  :: self
    type            (mergerTree                       ), intent(in   ), target  :: tree
    double precision                                   , intent(in   )          :: massResolution
    type            (treeNode                         ), intent(inout), pointer :: node
    class           (mergerTreeBuilderCole2000Parallel)               , pointer :: self_
    type            (mergerTree                       )               , pointer :: tree_

    self_ => self
    tree_ => tree
    !$omp task untied default(none) firstprivate(self_,tree_,massResolution,node)
    call self_%buildBranch(tree_,massResolution,node)
    !$omp end task
    return
  end subroutine cole2000ParallelOnBranch

  function cole2000ParallelNodeIndexNext(self) result(nodeIndex)
    !!{RST
    Increment the node index counter and return the new value, which is the index for a new node. Several tasks may build
    branches of the same tree concurrently, so the counter is updated and read within a single critical section. (An atomic
    update followed by a separate read would allow two tasks to read the same value.)
    !!}
    implicit none
    integer(kind_int8                        )                :: nodeIndex
    class  (mergerTreeBuilderCole2000Parallel), intent(inout) :: self

    !$omp critical (mergerTreeBuilderCole2000ParallelNodeIndex)
    nodeIndex=self%mergerTreeBuilderCole2000%nodeIndexNext()
    !$omp end critical (mergerTreeBuilderCole2000ParallelNodeIndex)
    return
  end function cole2000ParallelNodeIndexNext

  logical function cole2000ParallelControlTimeMaximum(self,node,massBranch,criticalOverdensityBranch) result(continueBuild)
    !!{RST
    Allow the build controller to respond to a timestep limited by it. The controller may create nodes, and so update the
    node index counter. Several tasks may build branches of the same tree concurrently, so this is done within the critical
    section that guards the counter.
    !!}
    implicit none
    class           (mergerTreeBuilderCole2000Parallel), intent(inout)          :: self
    type            (treeNode                         ), intent(inout), pointer :: node
    double precision                                   , intent(in   )          :: massBranch, criticalOverdensityBranch

    !$omp critical (mergerTreeBuilderCole2000ParallelNodeIndex)
    continueBuild=self%mergerTreeBuilderCole2000%controlTimeMaximum(node,massBranch,criticalOverdensityBranch)
    !$omp end critical (mergerTreeBuilderCole2000ParallelNodeIndex)
    return
  end function cole2000ParallelControlTimeMaximum
