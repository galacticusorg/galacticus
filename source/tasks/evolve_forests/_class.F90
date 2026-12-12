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

  use, intrinsic :: ISO_C_Binding                  , only : c_size_t
  use            :: Galacticus_Nodes               , only : mergerTree                 , treeNode                , universe, nodeHierarchyWrapper
  use            :: Input_Parameters               , only : inputParameters
  use            :: Kind_Numbers                   , only : kind_int8
  use            :: Merger_Tree_Construction       , only : mergerTreeConstructorClass
  use            :: Meta_Tree_Compute_Times        , only : metaTreeProcessingTimeClass
  use            :: Merger_Tree_Operators          , only : mergerTreeOperatorClass
  use            :: Merger_Tree_Outputters         , only : mergerTreeOutputter        , mergerTreeOutputterClass
  use            :: Merger_Trees_Evolve            , only : mergerTreeEvolver          , mergerTreeEvolverClass
  use            :: Merger_Tree_Seeds              , only : mergerTreeSeedsClass
  use            :: Node_Components                , only : nodeComponentsWrapper
  use            :: Nodes_Operators                , only : nodeOperatorClass
  use            :: Numerical_Random_Numbers       , only : randomNumberGeneratorClass
  use            :: Output_Times                   , only : outputTimesClass
  use            :: Resource_Manager               , only : resourceManager
  use            :: Task_Evolve_Forests_Work_Shares, only : evolveForestsWorkShareClass
  use            :: Timers                         , only : timer
  use            :: Universe_Operators             , only : universeOperator           , universeOperatorClass

  !![
  <task name="taskEvolveForests" docformat="rst">
   <description>
   A task which evolves galaxies within a set of merger tree forests.
   </description>
   <stateStorable>
    <!-- Not stored: universeProcessed, universeWaiting - tasks are not themselves state-stored: evolveForests stores and restores
         its components directly. -->
    <exclude variables="universeProcessed, universeWaiting"/>
   </stateStorable>
  </task>
  !!]
  type, extends(taskClass) :: taskEvolveForests
     !!{RST
     Implementation of a task which evolves galaxies within a set of merger tree forests.
     !!}
     private
     ! Parameter controlling maximum number of forests to evolve.
     integer         (c_size_t )                            :: countForestsMaximum
     ! Parameter controlling maximum wall time for which forest evolution can run.
     integer         (kind_int8)                            :: walltimeMaximum
     ! Parameter controlling error handling.
     logical                                                :: tolerateFailures
     ! Parameters controlling tree suspension.
     logical                                                :: suspendToRAM
     type            (varying_string             )          :: suspendPath
     ! Parameter controlling how threads process forests.
     logical                                                :: evolveForestsInParallel
     ! Tree universes used while processing all trees.
     type            (universe                   )          :: universeWaiting                         , universeProcessed
     ! Objects used in tree processing.
     class           (mergerTreeConstructorClass ), pointer :: mergerTreeConstructor_        => null()
     class           (mergerTreeOperatorClass    ), pointer :: mergerTreeOperator_           => null()
     ! Cost model used for whole-run progress and run-time estimation.
     class           (metaTreeProcessingTimeClass), pointer :: metaTreeProcessingTime_       => null()
     ! Minimum wall-clock interval (in seconds) between progress reports; non-positive disables progress reporting.
     double precision                                       :: timeIntervalReportProgress
     ! If true, report the start-of-run run-time estimate and then exit without evolving any trees (for job sizing).
     logical                                                :: estimateRunTimeOnly
     class           (mergerTreeEvolverClass     ), pointer :: mergerTreeEvolver_            => null()
     class           (mergerTreeOutputterClass   ), pointer :: mergerTreeOutputter_          => null()
     class           (nodeOperatorClass          ), pointer :: nodeOperator_                 => null()
     class           (evolveForestsWorkShareClass), pointer :: evolveForestsWorkShare_       => null()
     class           (outputTimesClass           ), pointer :: outputTimes_                  => null()
     class           (universeOperatorClass      ), pointer :: universeOperator_             => null()
     class           (randomNumberGeneratorClass ), pointer :: randomNumberGenerator_        => null()
     class           (mergerTreeSeedsClass       ), pointer :: mergerTreeSeeds_              => null()
     ! Pointer to the parameters for this task.
     type            (inputParameters            ), pointer :: parameters                    => null()
     logical                                                :: initialized                   =  .false.
     ! Checkpointing.
     integer         (kind_int8                  )          :: timeIntervalCheckpoint
     type            (varying_string             )          :: fileNameCheckpoint
     type            (timer                      )          :: timer_
     ! Output time display format.
     integer                                                :: outputTimePrecision
     character       (len=9                      )          :: outputTimeFormat
     ! Manager for node class hierarchy and component initialization.
     type            (nodeComponentsWrapper      ), pointer :: nodeComponents_               => null()
     type            (nodeHierarchyWrapper       ), pointer :: nodeHierarchy_                => null()
     type            (resourceManager            )          :: nodeComponentsManager                   , nodeHierarchyManager
   contains
     !![
     <methods docformat="rst">
       <method description="Suspend a tree (to memory or to file)." method="suspendTree"/>
       <method description="Restore a suspended tree."              method="resumeTree" />
     </methods>
     !!]
     final     ::                evolveForestsDestructor
     procedure :: perform     => evolveForestsPerform
     procedure :: suspendTree => evolveForestsSuspendTree
     procedure :: resumeTree  => evolveForestsResumeTree
     procedure :: autoHook    => evolveForestsAutoHook
  end type taskEvolveForests

  interface taskEvolveForests
     !!{RST
     Constructors for the :galacticus-class:`taskEvolveForests` task.
     !!}
     module procedure evolveForestsConstructorParameters
     module procedure evolveForestsConstructorInternal
  end interface taskEvolveForests

  ! Copies of objects used by each thread.
  class(mergerTreeOutputterClass  ), pointer :: mergerTreeOutputter_   => null()
  class(mergerTreeEvolverClass    ), pointer :: mergerTreeEvolver_     => null()
  class(mergerTreeConstructorClass), pointer :: mergerTreeConstructor_ => null()
  class(mergerTreeOperatorClass   ), pointer :: mergerTreeOperator_    => null()
  class(nodeOperatorClass         ), pointer :: nodeOperator_          => null()
  !$omp threadprivate(mergerTreeOutputter_,mergerTreeEvolver_,mergerTreeConstructor_,mergerTreeOperator_,nodeOperator_)

contains

  function evolveForestsConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`taskEvolveForests` task class which takes a parameter set as input.
    !!}
    use :: Galacticus_Nodes, only : nodeClassHierarchyInitialize
    use :: Node_Components , only : Node_Components_Initialize
    implicit none
    type            (taskEvolveForests          )                        :: self
    type            (inputParameters            ), intent(inout), target :: parameters
    class           (mergerTreeOperatorClass    ), pointer               :: mergerTreeOperator_
    class           (nodeOperatorClass          ), pointer               :: nodeOperator_
    class           (evolveForestsWorkShareClass), pointer               :: evolveForestsWorkShare_
    class           (mergerTreeConstructorClass ), pointer               :: mergerTreeConstructor_
    class           (metaTreeProcessingTimeClass), pointer               :: metaTreeProcessingTime_
    class           (outputTimesClass           ), pointer               :: outputTimes_
    class           (universeOperatorClass      ), pointer               :: universeOperator_
    class           (mergerTreeEvolverClass     ), pointer               :: mergerTreeEvolver_
    class           (mergerTreeOutputterClass   ), pointer               :: mergerTreeOutputter_
    class           (randomNumberGeneratorClass ), pointer               :: randomNumberGenerator_
    class           (mergerTreeSeedsClass       ), pointer               :: mergerTreeSeeds_
    class           (*                          ), pointer               :: dummyPointer_
    type            (inputParameters            ), pointer               :: parametersRoot
    logical                                                              :: evolveForestsInParallel   , suspendToRAM          , &
         &                                                                  tolerateFailures          , estimateRunTimeOnly
    integer         (kind_int8                  )                        :: walltimeMaximum           , timeIntervalCheckpoint
    integer         (c_size_t                   )                        :: countForestsMaximum
    double precision                                                     :: timeIntervalReportProgress
    type            (varying_string             )                        :: suspendPath               , fileNameCheckpoint

    ! Ensure the nodes objects are initialized.
    if (associated(parameters%parent)) then
       parametersRoot => parameters%parent
       do while (associated(parametersRoot%parent))
          parametersRoot => parametersRoot%parent
       end do
       call nodeClassHierarchyInitialize(parametersRoot)
       call Node_Components_Initialize  (parametersRoot)
    else
       parametersRoot => null()
       call nodeClassHierarchyInitialize(parameters    )
       call Node_Components_Initialize  (parameters    )
    end if
    !![
    <inputParameter docformat="rst">
      <name>countForestsMaximum</name>
      <defaultValue>-1_c_size_t</defaultValue>
      <description>
      If set to a positive number, this is the maximum number of forests that will be evolved.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>walltimeMaximum</name>
      <defaultValue>-1_kind_int8</defaultValue>
      <description>
      If set to a positive number, this is the maximum wall time for which forest evolution is allowed to proceed before the task gives up.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>timeIntervalReportProgress</name>
      <defaultValue>60.0d0</defaultValue>
      <description>
      The minimum wall-clock interval (in seconds) between whole-run progress and estimated-time-remaining reports during forest evolution. If zero or negative, no progress reports are made.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>estimateRunTimeOnly</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, the start-of-run run-time estimate is reported and the task then exits without evolving any trees. This is intended for sizing cluster job requests, and requires a cost model (see :galacticus-class:`metaTreeProcessingTime`) and a tree census to produce a useful estimate.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>tolerateFailures</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true then failures to evolve a forest are tolerated. The forest is evolved no further, but evolution of other forests continues.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>evolveForestsInParallel</name>
      <defaultValue>.true.</defaultValue>
      <description>
      If true then each forest is evolved by a separate OpenMP thread. Otherwise, a single thread evolves all forests.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>suspendToRAM</name>
      <defaultValue>.true.</defaultValue>
      <description>
      Specifies whether trees should be suspended to RAM (otherwise they are suspend to file).
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    if (.not.suspendToRAM) then
       !![
       <inputParameter docformat="rst">
         <name>suspendPath</name>
         <description>
         The path to which tree suspension files will be stored.
         </description>
         <source>parameters</source>
       </inputParameter>
       !!]
    end if
    !![
    <inputParameter docformat="rst">
      <name>timeIntervalCheckpoint</name>
      <defaultValue>-1_kind_int8</defaultValue>
      <description>
      If positive, gives the time in seconds between storing of checkpoint files. If zero or negative, no checkpointing is performed..
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    if (timeIntervalCheckpoint> 0_kind_int8) then
       !![
       <inputParameter docformat="rst">
         <name>fileNameCheckpoint</name>
         <description>
         The path to which checkpoint data will be stored.
         </description>
         <source>parameters</source>
       </inputParameter>
       !!]
    end if
    !![
    <objectBuilder class="mergerTreeConstructor"  name="mergerTreeConstructor_"  source="parameters"/>
    <objectBuilder class="metaTreeProcessingTime" name="metaTreeProcessingTime_" source="parameters"/>
    <objectBuilder class="mergerTreeOperator"     name="mergerTreeOperator_"     source="parameters"/>
    <objectBuilder class="nodeOperator"           name="nodeOperator_"           source="parameters"/>
    <objectBuilder class="evolveForestsWorkShare" name="evolveForestsWorkShare_" source="parameters"/>
    <objectBuilder class="outputTimes"            name="outputTimes_"            source="parameters"/>
    <objectBuilder class="universeOperator"       name="universeOperator_"       source="parameters"/>
    <objectBuilder class="mergerTreeEvolver"      name="mergerTreeEvolver_"      source="parameters"/>
    <objectBuilder class="mergerTreeOutputter"    name="mergerTreeOutputter_"    source="parameters"/>
    <objectBuilder class="randomNumberGenerator"  name="randomNumberGenerator_"  source="parameters"/>
    <objectBuilder class="mergerTreeSeeds"        name="mergerTreeSeeds_"        source="parameters"/>
    !!]
    ! Check that every fact required by the objects built so far is established. Objects owned by node components are built
    ! later (in node component initialization) and are checked in the "perform" method.
    call parameters%modelFactsValidate()
    if (associated(parametersRoot)) then
       self=taskEvolveForests(tolerateFailures,evolveForestsInParallel,countForestsMaximum,walltimeMaximum,timeIntervalReportProgress,estimateRunTimeOnly,suspendToRAM,suspendPath,timeIntervalCheckpoint,fileNameCheckpoint,mergerTreeConstructor_,metaTreeProcessingTime_,mergerTreeOperator_,nodeOperator_,evolveForestsWorkShare_,outputTimes_,universeOperator_,mergerTreeEvolver_,mergerTreeOutputter_,randomNumberGenerator_,mergerTreeSeeds_,parametersRoot)
    else
       self=taskEvolveForests(tolerateFailures,evolveForestsInParallel,countForestsMaximum,walltimeMaximum,timeIntervalReportProgress,estimateRunTimeOnly,suspendToRAM,suspendPath,timeIntervalCheckpoint,fileNameCheckpoint,mergerTreeConstructor_,metaTreeProcessingTime_,mergerTreeOperator_,nodeOperator_,evolveForestsWorkShare_,outputTimes_,universeOperator_,mergerTreeEvolver_,mergerTreeOutputter_,randomNumberGenerator_,mergerTreeSeeds_,parameters    )
    end if
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    allocate(self%nodeComponents_)
    allocate(self%nodeHierarchy_ )
    !![
    <workaround type="gfortran" PR="105807" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=105807" docformat="rst">
      <description>
      ICE when passing a derived type component to a class(*) function argument.
      </description>
    !!]
    dummyPointer_              => self%nodeComponents_
    self%nodeComponentsManager =  resourceManager(dummyPointer_)
    dummyPointer_              => self%nodeHierarchy_
    self%nodeHierarchyManager  =  resourceManager(dummyPointer_)
    !![
    </workaround>
    !!]
    !![
    <objectDestructor name="mergerTreeConstructor_" />
    <objectDestructor name="metaTreeProcessingTime_"/>
    <objectDestructor name="mergerTreeOperator_"    />
    <objectDestructor name="nodeOperator_"          />
    <objectDestructor name="evolveForestsWorkShare_"/>
    <objectDestructor name="outputTimes_"           />
    <objectDestructor name="universeOperator_"      />
    <objectDestructor name="mergerTreeEvolver_"     />
    <objectDestructor name="mergerTreeOutputter_"   />
    <objectDestructor name="randomNumberGenerator_" />
    <objectDestructor name="mergerTreeSeeds_"       />
    !!]
    return
  end function evolveForestsConstructorParameters

  function evolveForestsConstructorInternal(tolerateFailures,evolveForestsInParallel,countForestsMaximum,walltimeMaximum,timeIntervalReportProgress,estimateRunTimeOnly,suspendToRAM,suspendPath,timeIntervalCheckpoint,fileNameCheckpoint,mergerTreeConstructor_,metaTreeProcessingTime_,mergerTreeOperator_,nodeOperator_,evolveForestsWorkShare_,outputTimes_,universeOperator_,mergerTreeEvolver_,mergerTreeOutputter_,randomNumberGenerator_,mergerTreeSeeds_,parameters) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`taskEvolveForests` task class.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    use            :: Error        , only : Error_Report
    implicit none
    type            (taskEvolveForests          )                        :: self
    logical                                      , intent(in   )         :: evolveForestsInParallel   , suspendToRAM          , &
         &                                                                  tolerateFailures          , estimateRunTimeOnly
    integer         (kind_int8                  ), intent(in   )         :: walltimeMaximum           , timeIntervalCheckpoint
    integer         (c_size_t                   ), intent(in   )         :: countForestsMaximum
    double precision                             , intent(in   )         :: timeIntervalReportProgress
    type            (varying_string             ), intent(in   )         :: suspendPath               , fileNameCheckpoint
    class           (mergerTreeConstructorClass ), intent(in   ), target :: mergerTreeConstructor_
    class           (metaTreeProcessingTimeClass), intent(in   ), target :: metaTreeProcessingTime_
    class           (mergerTreeOperatorClass    ), intent(in   ), target :: mergerTreeOperator_
    class           (nodeOperatorClass          ), intent(in   ), target :: nodeOperator_
    class           (evolveForestsWorkShareClass), intent(in   ), target :: evolveForestsWorkShare_
    class           (outputTimesClass           ), intent(in   ), target :: outputTimes_
    class           (universeOperatorClass      ), intent(in   ), target :: universeOperator_
    class           (mergerTreeEvolverClass     ), intent(in   ), target :: mergerTreeEvolver_
    class           (mergerTreeOutputterClass   ), intent(in   ), target :: mergerTreeOutputter_
    class           (randomNumberGeneratorClass ), intent(in   ), target :: randomNumberGenerator_
    class           (mergerTreeSeedsClass       ), intent(in   ), target :: mergerTreeSeeds_
    type            (inputParameters            ), intent(in   ), target :: parameters
    integer         (c_size_t                   )                        :: i
    double precision                                                     :: timeStepMinimum
    !![
    <constructorAssign variables="tolerateFailures, evolveForestsInParallel, countForestsMaximum, walltimeMaximum, timeIntervalReportProgress, estimateRunTimeOnly, suspendToRAM, suspendPath, timeIntervalCheckpoint, fileNameCheckpoint, *mergerTreeConstructor_, *metaTreeProcessingTime_, *mergerTreeOperator_, *nodeOperator_, *evolveForestsWorkShare_, *outputTimes_, *universeOperator_, *mergerTreeEvolver_, *mergerTreeOutputter_, *randomNumberGenerator_, *mergerTreeSeeds_"/>
    !!]

    self%parameters  => parameters
    self%initialized =  .true.
    self%timer_      = timer()
    ! Validate.
    if (evolveForestsInParallel .and. timeIntervalCheckpoint > 0_kind_int8) call Error_Report('Checkpointing is not possible when evolving forests in parallel'//{introspection:location})
    ! Find the minimum step in output times and compute the precision for outputting times such that all are distinct.
    if (self%outputTimes_%count() > 0) then
       timeStepMinimum=self%outputTimes_%time(1_c_size_t)
       if (self%outputTimes_%count() > 1) then
          do i=2,self%outputTimes_%count()
             timeStepMinimum=min(self%outputTimes_%time(i)-self%outputTimes_%time(i-1),timeStepMinimum)
          end do
       end if
       if (timeStepMinimum <= 0.0d0) call Error_Report('output times must be distinct, positive, and in increasing order'//{introspection:location})
       self%outputTimePrecision=max(2,-floor(log10(timeStepMinimum)))
       write (self%outputTimeFormat,'(a2,i2.2,a1,i2.2,a1)') "(f",self%outputTimePrecision+2+max(0,floor(log10(self%outputTimes_%time(self%outputTimes_%count())))),".",self%outputTimePrecision,")"
    else
       self%outputTimeFormat="(f)"
    end if
    return 
  end function evolveForestsConstructorInternal

  subroutine evolveForestsAutoHook(self)
    !!{RST
    Attach to state store/restore event hooks.
    !!}
    use :: Events_Hooks, only : openMPThreadBindingNone, stateRestoreEventGlobal, stateStoreEventGlobal
    implicit none
    class(taskEvolveForests), intent(inout) :: self

    call stateStoreEventGlobal  %attach(self,evolveForestsStateStore  ,openMPThreadBindingNone,label='evolveForests')
    call stateRestoreEventGlobal%attach(self,evolveForestsStateRestore,openMPThreadBindingNone,label='evolveForests')
    return
  end subroutine evolveForestsAutoHook

  subroutine evolveForestsStateStore(self,stateFile,gslStateFile,stateOperationID)
    !!{RST
    Store the internal state of this object.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_ptr, c_size_t
    implicit none
    class  (taskEvolveForests), intent(inout) :: self
    integer                   , intent(in   ) :: stateFile
    type   (c_ptr            ), intent(in   ) :: gslStateFile
    integer(c_size_t         ), intent(in   ) :: stateOperationID
    !$GLC attributes unused :: self

    call mergerTreeEvolver_    %stateStore(stateFile,gslStateFile,stateOperationID)
    call mergerTreeOutputter_  %stateStore(stateFile,gslStateFile,stateOperationID)
    call mergerTreeConstructor_%stateStore(stateFile,gslStateFile,stateOperationID)
    call mergerTreeOperator_   %stateStore(stateFile,gslStateFile,stateOperationID)
    call nodeOperator_         %stateStore(stateFile,gslStateFile,stateOperationID)
    return
  end subroutine evolveForestsStateStore

  subroutine evolveForestsStateRestore(self,stateFile,gslStateFile,stateOperationID)
    !!{RST
    Store the internal state of this object.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_ptr, c_size_t
    implicit none
    class  (taskEvolveForests), intent(inout) :: self
    integer                   , intent(in   ) :: stateFile
    type   (c_ptr            ), intent(in   ) :: gslStateFile
    integer(c_size_t         ), intent(in   ) :: stateOperationID
    !$GLC attributes unused :: self

    call mergerTreeEvolver_    %stateRestore(stateFile,gslStateFile,stateOperationID)
    call mergerTreeOutputter_  %stateRestore(stateFile,gslStateFile,stateOperationID)
    call mergerTreeConstructor_%stateRestore(stateFile,gslStateFile,stateOperationID)
    call mergerTreeOperator_   %stateRestore(stateFile,gslStateFile,stateOperationID)
    call nodeOperator_         %stateRestore(stateFile,gslStateFile,stateOperationID)
    return
  end subroutine evolveForestsStateRestore

  subroutine evolveForestsCheckpoint(self,node)
    !!{RST
    Checkpoint the current tree.
    !!}
    use :: File_Utilities          , only : File_Rename
    use :: Dates_and_Times         , only : Formatted_Date_and_Time
    use :: Display                 , only : displayMessage         , displayIndent, displayUnindent, verbosityLevelWorking
    use :: Galacticus_Nodes        , only : treeNode
    use :: Merger_Tree_Construction, only : mergerTreeStateStore
    use :: ISO_Varying_String      , only : operator(//)
    implicit none
    class(*       ), intent(inout)         :: self
    type (treeNode), intent(inout), target :: node

    select type (self)
    class is (taskEvolveForests)
       call self%timer_%stop()
       if (int(self%timer_%report(),kind=kind_int8) >= self%timeIntervalCheckpoint) then
          call displayIndent("Checkpointing",verbosityLevelWorking)
          call displayMessage("Begin at "    //Formatted_Date_and_Time(),verbosityLevelWorking)
          call self%timer_%start()
          call mergerTreeStateStore(node%hostTree,char(self%fileNameCheckpoint)//'.tmp',snapshot=.false.,append=.false.)
          call File_Rename(self%fileNameCheckpoint//'.tmp',self%fileNameCheckpoint,overwrite=.true.)
          call displayMessage("Completed at "//Formatted_Date_and_Time(),verbosityLevelWorking)
          call displayUnindent("done",verbosityLevelWorking)
       end if
    end select
    return
  end subroutine evolveForestsCheckpoint

  subroutine evolveForestsDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`taskEvolveForests` task class.
    !!}
    use :: Events_Hooks, only : stateRestoreEventGlobal, stateStoreEventGlobal
    implicit none
    type(taskEvolveForests), intent(inout) :: self

    if (.not.self%initialized) return
    !![
    <objectDestructor name="self%mergerTreeConstructor_" />
    <objectDestructor name="self%metaTreeProcessingTime_"/>
    <objectDestructor name="self%mergerTreeOperator_"    />
    <objectDestructor name="self%nodeOperator_"          />
    <objectDestructor name="self%evolveForestsWorkShare_"/>
    <objectDestructor name="self%outputTimes_"           />
    <objectDestructor name="self%universeOperator_"      />
    <objectDestructor name="self%mergerTreeEvolver_"     />
    <objectDestructor name="self%mergerTreeOutputter_"   />
    <objectDestructor name="self%randomNumberGenerator_" />
    <objectDestructor name="self%mergerTreeSeeds_"       />
    !!]
    if (stateStoreEventGlobal  %isAttached(self,evolveForestsStateStore  )) call stateStoreEventGlobal  %detach(self,evolveForestsStateStore  )
    if (stateRestoreEventGlobal%isAttached(self,evolveForestsStateRestore)) call stateRestoreEventGlobal%detach(self,evolveForestsStateRestore)
    return
  end subroutine evolveForestsDestructor

  subroutine evolveForestsPerform(self,status)
    !!{RST
    Evolves the complete set of merger trees as specified.
    !!}
    use               :: Display                 , only : displayIndent                    , displayMessage                     , displayUnindent, verbosityLevelInfo
    use               :: Error                   , only : Error_Report                     , errorStatusSuccess
    use               :: Events_Hooks            , only : openMPThreadBindingAllLevels     , postEvolveEvent
    use               :: File_Utilities          , only : File_Exists
    use               :: Galacticus_Nodes        , only : mergerTree                       , nodeComponentBasic                 , treeNode       , universe          , &
          &                                               universeEvent
    use   , intrinsic :: ISO_C_Binding           , only : c_size_t
    use               :: Memory_Reporting        , only : reportMemoryUsage
    use               :: Merger_Tree_Construction, only : mergerTreeStateFromFile
    use               :: Merger_Tree_Walkers     , only : mergerTreeWalkerAllNodes
    use               :: Merger_Tree_Outputters  , only : outputGroupTypeSnapshot
    use               :: MPI_Utilities           , only : mpiSelf
    use               :: Node_Components         , only : Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize
    !$ use            :: OMP_Lib                 , only : OMP_Destroy_Lock                 , OMP_Get_Thread_Num                 , OMP_Init_Lock  , omp_lock_kind    , &
    !$      &                                             OMP_Get_Max_Threads
    use               :: Sorting                 , only : sortIndex
    use               :: String_Handling         , only : operator(//)
    implicit none
    class           (taskEvolveForests       ), intent(inout), target           :: self
    integer                                   , intent(  out), optional         :: status
    type            (mergerTree              ), pointer                  , save :: tree
    logical                                                              , save :: finished             , treeIsNew
    integer         (c_size_t                )                           , save :: iOutput
    double precision                                                     , save :: evolveToTime         , treeTimeEarliest       , &
         &                                                                         universalEvolveToTime, treeTimeLatest         , &
         &                                                                         outputTimeNext
    type            (varying_string          )                           , save :: message
    character       (len=20                  )                           , save :: label
    !$omp threadprivate(tree,finished,iOutput,evolveToTime,message,label,treeIsNew,treeTimeEarliest,treeTimeLatest,outputTimeNext)
    logical                                                              , save :: treeIsFinished       , evolutionIsEventLimited, &
         &                                                                         success              , removeTree             , &
         &                                                                         suspendTree          , treesDidEvolve         , &
         &                                                                         treeDidEvolve        , treesCouldEvolve       , &
         &                                                                         deadlockReport
    type            (mergerTree              ), pointer                  , save :: currentTree          , previousTree           , &
         &                                                                         nextTree
    type            (mergerTreeWalkerAllNodes)                           , save :: treeWalkerAll
    !$omp threadprivate(currentTree,previousTree,nextTree,treeWalkerAll)
    type            (treeNode                ), pointer                  , save :: satelliteNode
    class           (nodeComponentBasic      ), pointer                  , save :: basicNodeBase
    !$omp threadprivate(satelliteNode,basicNodeBase,treeIsFinished,evolutionIsEventLimited,success,removeTree,suspendTree,treeDidEvolve)
    type            (universeEvent           ), pointer                  , save :: event_
    !$omp threadprivate(event_)
    type            (treeNode                ), pointer                  , save :: node
    class           (nodeComponentBasic      ), pointer                  , save :: basic
    logical                                                              , save :: treesFinished        , recordParameters
    integer         (c_size_t                )                           , save :: treeNumber
    type            (inputParameters         ), allocatable              , save :: parameters
    integer         (c_size_t                )                                  :: treeCount
    integer         (omp_lock_kind           )                                  :: initializationLock
    integer         (kind_int8               )                                  :: systemClockRate      , systemClockMaximum
    integer                                                              , save :: statusForest
    !$omp threadprivate(node,basic,treeNumber,treesFinished,parameters,statusForest,recordParameters)
    logical                                                                     :: checkpointRestored   , checkpointing         , &
         &                                                                         universeUpdated      , failed
    ! Whole-run progress and run-time estimation accumulators. The counts, work sums, and clock references below are shared across
    ! all OpenMP threads of this process (they are neither "save"d nor "threadprivate") and are updated atomically or within a
    ! critical section. The per-tree scratch variables (start clock, predicted and actual times, etc.) are threadprivate.
    integer         (c_size_t                )                                  :: countTreesTotal      , countTreesCompleted
    double precision                                                            :: workPredictedTotal   , workPredictedCompleted, &
         &                                                                         timeActualCompleted  , timeTreeActualMaximum , &
         &                                                                         timeTreePredicted_
    integer                                                                     :: workerCount
    integer         (kind_int8               )                                  :: clockStart           , clockRate             , &
         &                                                                         clockLastReport
    logical                                                                     :: haveCostModel        , reportProgress        , &
         &                                                                         costModelByNodeCount
    integer         (kind_int8               )                           , save :: clockTreeStart       , clockNow
    double precision                                                     , save :: timeTreePredicted    , massTree              , &
         &                                                                         timeTreeActual       , elapsed
    integer         (c_size_t                )                           , save :: countNodesTree
    logical                                                              , save :: treeWasProcessed
    !$omp threadprivate(clockTreeStart,clockNow,timeTreePredicted,massTree,timeTreeActual,elapsed,treeWasProcessed,countNodesTree)
    double precision                          , allocatable, dimension(:)       :: massesCensus
    integer         (c_size_t                ), allocatable, dimension(:)       :: countsNodesCensus
    integer         (c_size_t                )                                  :: iCensus

    ! The following processes merger trees, one at a time, to each successive output time, then dumps their contents to file. It
    ! allows for the possibility of "universal events" - events which require all merger trees to reach the same cosmic time. If
    ! such an event exists, each tree is processed up to that time and then pushed onto a stack where it waits to be
    ! processed. Once all trees reach the event time the stack of trees is passed to the event task. Tree processing then
    ! continues by popping trees off of the stack and processing them further (possibly to the next universal event).

    call displayIndent('Begin task: merger tree evolution')

    ! Set status to success by default.
    if (present(status)) status=errorStatusSuccess

    ! Initialize a lock used for controlling tree initialization.
    !$ call OMP_Init_Lock(initializationLock)
    ! Initialize checkpoint restoration state.
    checkpointing               =.true.
    checkpointRestored          =.false.
    ! Initialize tree counter and record that we are not finished processing trees.
    deadlockReport              =.false.
    finished                    =.false.
    failed                      =.false.
    treeCount                   =0_c_size_t
    ! Initialize universes which will act as tree stacks. We use two stacks: one for trees waiting to be processed, one for trees
    ! that have already been processed.
    self%universeWaiting  =universe()
    self%universeProcessed=universe()

    ! Set record of whether any trees were evolved to false initially.
    treesDidEvolve  =.false.
    treesCouldEvolve=.false.

    ! Set the maximum allowed wall time.
    if (self%wallTimeMaximum > 0_kind_int8) then
       call System_Clock(systemClockMaximum,systemClockRate)
       systemClockMaximum=systemClockMaximum+self%wallTimeMaximum*systemClockRate
    else
       systemClockMaximum=0_kind_int8
    end if

    ! Initialize whole-run progress and run-time-estimation accumulators. These are shared across the OpenMP threads of this process
    ! and are updated atomically as trees complete. Determine the total number of trees to be processed (the census), the total
    ! number of workers (across MPI processes and OpenMP threads), and---if a cost model and census are available---the total
    ! predicted work (in CPU-seconds), which is used to give a start-of-run run-time estimate and to weight the progress estimate.
    countTreesCompleted   =0_c_size_t
    workPredictedCompleted=0.0d0
    timeActualCompleted   =0.0d0
    timeTreeActualMaximum =0.0d0
    reportProgress        =self%timeIntervalReportProgress > 0.0d0
    call System_Clock(clockStart,clockRate)
    clockLastReport       =clockStart
    ! The tree census (total tree count), predicted total work, and start-of-run estimate are computed later, inside the parallel
    ! region (after the per-thread node component initialization), because for some merger tree mass distributions constructing the
    ! set of tree masses requires building nodes---which is not possible until that initialization has been performed. Safe defaults
    ! are set here.
    countTreesTotal       =-1_c_size_t
    workPredictedTotal    =-1.0d0
    haveCostModel         =.false.
    costModelByNodeCount  =.false.
    ! Compute the total number of workers (across MPI processes and OpenMP threads) directly, rather than via the work-share object,
    ! so as not to populate its worker-ID cache before it is deep-copied to each thread. Heterogeneous per-process thread counts are
    ! not accounted for here (the estimate assumes a uniform thread count per process).
    workerCount           =1
    !$ if (self%evolveForestsInParallel) workerCount=OMP_Get_Max_Threads()
#ifdef USEMPI
    workerCount           =workerCount*mpiSelf%count()
#endif

    ! Begin parallel processing of trees until all work is done.
    !$omp parallel copyin(finished) if (self%evolveForestsInParallel)
    ! Perform initialization which must occur for all threads if run in parallel. This is done first---before the per-thread deep
    ! copies below---so that the tree census (which, for some mass distributions, requires building nodes) can be computed on the
    ! master constructor and then inherited by each thread's copy.
    ! Thread initialization is run against a per-thread copy of the parameter set. Output is enabled on the master thread's copy
    ! only, so that the parameters read during thread initialization (some of which---e.g. the mass distributions of the disk and
    ! spheroid components---are read nowhere else) are recorded in the output file. Every thread reads the same parameters, so a
    ! single writer suffices.
    !
    ! The master must initialize *first*, and alone. Building an object from its default class inserts that default into the
    ! parameter tree---which every thread's copy shares---so only the thread which initializes first sees such a parameter as
    ! absent, and only that thread marks it as defaulted. Were the master not that thread, those markers would never be written,
    ! and which parameters carried one would depend on the number of threads.
    recordParameters=.true.
    !$ recordParameters=OMP_Get_Thread_Num() == 0
    if (recordParameters) then
       allocate(parameters)
       parameters=inputParameters(self%parameters,noOutput=.false.)
       call Node_Components_Thread_Initialize(parameters)
    end if
    !$omp barrier
    ! The remaining threads now initialize against copies with output suppressed.
    if (.not.recordParameters) then
       !$omp critical(evolveForestsInitialize)
       allocate(parameters)
       parameters=inputParameters(self%parameters)
       call Node_Components_Thread_Initialize(parameters)
       !$omp end critical(evolveForestsInitialize)
    end if
    !$omp barrier
    ! Every object in the model now exists (including those owned by node components, built just above), so check that every
    ! fact required in the model is established. The registry is shared by all threads, so this need be done only once.
    !$omp masked
    call parameters%modelFactsValidate()
    !$omp end masked
    ! Compute the tree census and (if a cost model is available) the total predicted work, then report the start-of-run estimate.
    ! This is performed on the master constructor, before the per-thread deep copies below, so that each thread's copy inherits the
    ! already-constructed set of tree masses---rather than re-constructing it, which for some mass distributions both duplicates work
    ! and is unsafe to do concurrently. It is done after the per-thread node component initialization above (constructing the tree
    ! masses can require building nodes), and only when the result will be used (progress reporting or estimate-only mode), as for
    ! some constructors (e.g. the read path) it is moderately expensive.
    !$omp masked
    if (reportProgress .or. self%estimateRunTimeOnly) then
       countTreesTotal=self%mergerTreeConstructor_%countTrees()
       if (countTreesTotal > 0_c_size_t) then
          call self%mergerTreeConstructor_%treeMasses(massesCensus)
          if (allocated(massesCensus)) then
             ! Root masses are known up-front (e.g. the build path): use the mass-based cost model.
             workPredictedTotal=0.0d0
             haveCostModel     =.true.
             do iCensus=1_c_size_t,size(massesCensus,kind=c_size_t)
                timeTreePredicted_=self%metaTreeProcessingTime_%time(massesCensus(iCensus))
                if (timeTreePredicted_ <= 0.0d0) then
                   ! No usable cost model (e.g. the null estimator) - fall back to tree-count-based progress only.
                   haveCostModel     =.false.
                   workPredictedTotal=-1.0d0
                   exit
                end if
                workPredictedTotal=workPredictedTotal+timeTreePredicted_
             end do
          else
             ! Root masses are not known up-front (e.g. the read path), but node counts may be: try a node-count-based cost model.
             call self%mergerTreeConstructor_%treeCountsNodes(countsNodesCensus)
             if (allocated(countsNodesCensus)) then
                workPredictedTotal  =0.0d0
                haveCostModel       =.true.
                costModelByNodeCount=.true.
                do iCensus=1_c_size_t,size(countsNodesCensus,kind=c_size_t)
                   timeTreePredicted_=self%metaTreeProcessingTime_%timeByCountNodes(countsNodesCensus(iCensus))
                   if (timeTreePredicted_ <= 0.0d0) then
                      haveCostModel       =.false.
                      costModelByNodeCount=.false.
                      workPredictedTotal  =-1.0d0
                      exit
                   end if
                   workPredictedTotal=workPredictedTotal+timeTreePredicted_
                end do
             end if
          end if
          ! Report the start-of-run estimate of the total run time, warning if it exceeds any wall-time budget.
          call evolveForestsProgressStart(self,countTreesTotal,workPredictedTotal,workerCount,haveCostModel)
       end if
    end if
    !$omp end masked
    !$omp barrier
    ! Create per-thread copies of the objects used in tree processing. The merger tree constructor's copy inherits the set of tree
    ! masses constructed by the census above, and so does not re-construct them.
    allocate(mergerTreeOutputter_  ,mold=self%mergerTreeOutputter_  )
    allocate(mergerTreeEvolver_    ,mold=self%mergerTreeEvolver_    )
    allocate(mergerTreeConstructor_,mold=self%mergerTreeConstructor_)
    allocate(mergerTreeOperator_   ,mold=self%mergerTreeOperator_   )
    allocate(nodeOperator_         ,mold=self%nodeOperator_         )
    !$omp critical(evolveForestsDeepCopy)
    !![
    <deepCopyReset variables="self%mergerTreeEvolver_ self%mergerTreeOutputter_ self%mergerTreeConstructor_ self%mergerTreeOperator_ self%nodeOperator_"/>
    <deepCopy source="self%mergerTreeEvolver_"     destination="mergerTreeEvolver_"    />
    <deepCopy source="self%mergerTreeOutputter_"   destination="mergerTreeOutputter_"  />
    <deepCopy source="self%mergerTreeConstructor_" destination="mergerTreeConstructor_"/>
    <deepCopy source="self%mergerTreeOperator_"    destination="mergerTreeOperator_"   />
    <deepCopy source="self%nodeOperator_"          destination="nodeOperator_"         />
    <deepCopyFinalize variables="mergerTreeEvolver_ mergerTreeOutputter_ mergerTreeConstructor_ mergerTreeOperator_ nodeOperator_"/>
    !!]
    !$omp end critical(evolveForestsDeepCopy)
    !$omp barrier
    ! Allow events to be attached to the universe.
    !$omp masked
    self%universeWaiting%event => null()
    !![
    <eventHook name="universePreEvolve">
     <callWith>self%universeWaiting</callWith>
    </eventHook>
    !!]
    call self%universeOperator_%operate(self%universeWaiting)
    if (self%timeIntervalCheckpoint > 0_kind_int8) then
       call postEvolveEvent%attach(self,evolveForestsCheckpoint,openMPThreadBindingAllLevels,label='evolveForests')
       call self%timer_    %start (                                                                               )
    end if
    !$omp end masked
    !$omp barrier
    ! In estimate-only mode, the start-of-run estimate has now been reported; skip tree evolution entirely (each thread marks itself
    ! finished so that no forests are claimed or processed).
    if (self%estimateRunTimeOnly) finished=.true.
    ! Begin processing trees.
    treeProcess : do while (.not.finished)
       ! Attempt to get a new tree to process. We first try to get a new tree. If no new trees exist, we will look for a tree on
       ! the stack waiting to be processed.
       ! Record the wall-clock time at the start of processing this tree, and reset the predicted processing time (a negative value
       ! indicates "not yet computed") and the per-iteration "tree was processed" flag, for whole-run progress accounting.
       call System_Clock(clockTreeStart)
       timeTreePredicted=-1.0d0
       treeWasProcessed =.false.
       ! Perform any pre-tree construction tasks.
       call mergerTreeOperator_%operatePreConstruction()
       ! Get a tree.
       if (failed) then
          ! Evolution of some forest failed (and failures are not tolerated), so no further forests are to be processed.
          tree => null()
       else if (checkpointing .and. self%timeIntervalCheckpoint > 0 .and. File_Exists(self%fileNameCheckpoint)) then
          ! Resume from a checkpointed tree.
          if (checkpointRestored) then
             tree => null()
          else
             allocate(tree)
             call mergerTreeStateFromFile(tree,char(self%fileNameCheckpoint),self%randomNumberGenerator_,self%mergerTreeSeeds_,deleteAfterRead=.false.)
             checkpointRestored=.true.
          end if
       else
          checkpointing =  .false.
          treesFinished =  .false.
          tree          => null()
          do while (.not.associated(tree).and..not.treesFinished)
             ! Get the number of the next tree to process.
             treeNumber =  self                  %evolveForestsWorkShare_%forestNumber(utilizeOpenMPThreads=self%evolveForestsInParallel)
             tree       => mergerTreeConstructor_                        %construct   (treeNumber,treesFinished)
          end do
       end if
       if (associated(tree)) then
          tree%hostUniverse => self%universeWaiting
          ! Limit to the maximum number of forests allowed to be run.
          if (self%countForestsMaximum >= 0_c_size_t .and. treeNumber > self%countForestsMaximum) then
             call tree%destroy()
             deallocate(tree)
             tree => null()
          end if
       end if
       finished                                =  finished.or..not.associated(tree)
       treeIsNew                               =  .not.finished.and..not.checkpointRestored       
       ! If no new tree was available, attempt to pop one off the universe stack (unless evolution has failed).
       if (finished .and. .not.failed) then
          call self%resumeTree(tree)
          treeIsNew=.false.
          finished =.not.associated(tree)
       end if
       ! Report on memory utilization.
       call reportMemoryUsage()
       ! If we got a tree (i.e. we are not "finished") process it.
       if (.not.finished) then
          treeIsFinished  =.false.
          treeWasProcessed=.true.
          ! Count trees.
          !$omp atomic
          treeCount=treeCount+1_c_size_t
          if (treeCount > 1_c_size_t .and. self%timeIntervalCheckpoint > 0_kind_int8) call Error_Report('more than 1 tree not permitted when checkpointing is enabled'//{introspection:location})
          ! Record the cost-model prediction for the processing time of this tree (in CPU-seconds), for whole-run progress
          ! accounting. A negative value indicates that no prediction is available. The predictor (tree mass, or node count for the
          ! read path) matches the one used for the start-of-run total, so that the actual-to-predicted ratio is consistent.
          if (haveCostModel .and. associated(tree%nodeBase)) then
             if (costModelByNodeCount) then
                ! Count the nodes in this tree and use the node-count-based cost model.
                countNodesTree=0_c_size_t
                treeWalkerAll =mergerTreeWalkerAllNodes(tree,spanForest=.true.)
                do while (treeWalkerAll%next(node))
                   countNodesTree=countNodesTree+1_c_size_t
                end do
                timeTreePredicted=self%metaTreeProcessingTime_%timeByCountNodes(countNodesTree)
             else
                basicNodeBase     => tree%nodeBase%basic()
                massTree          =  basicNodeBase%mass ()
                timeTreePredicted =  self%metaTreeProcessingTime_%time(massTree)
             end if
          end if
          ! If this is a new tree, perform any initialization and pre-evolution tasks on it.
          if (treeIsNew) then
             ! Apply any pre-initialization operators, then walk over all nodes and perform "node tree" initialization. This
             ! typically includes initialization related to the static structure of the tree (e.g. assign scale radii, merging
             ! orbits, etc.). Initialization related to evolution of the tree (e.g. growth rates of scale radii, baryonic component
             ! initialization) are typically handled by the mergerTreeInitializor class, which is invoked by the mergerTreeEvolver
             ! class later. Both are skipped for a tree which is already initialized (e.g. by the filter merger tree constructor, or
             ! restored from a saved state), as pre-initialization operators (e.g. scaleWeight) must be applied only once.
             if (.not.tree%isTreeInitialized) then
                call mergerTreeOperator_%operatePreInitialization(tree)
                treeWalkerAll=mergerTreeWalkerAllNodes(tree,spanForest=.true.)
                do while (treeWalkerAll%next(node))
                   call nodeOperator_      %nodeTreeInitialize (node)
                end do
                tree%isTreeInitialized=.true.
             end if
             call    mergerTreeOperator_%operatePreEvolution(tree)
             message="Evolving tree number "
          else
             message="Resuming tree number "
          end if
          ! Display a message.
          message=message//tree%index//" {"//tree%nodeBase%index()//"}"
          call displayIndent(message)
          ! Get the next time to which the tree should be evolved.
          treeTimeEarliest=tree%earliestTime()
          outputTimeNext  =self%outputTimes_%timeNext(treeTimeEarliest,indexOutput=iOutput)
          ! For new trees, if the earliest time in the tree exactly coincides with an output time, then process the tree to that
          ! output. This ensures that we include all halos from this time in the output, even though they will be devoid of any
          ! galaxies. If the earliest time is at (or after) the final output time there is no next output time, and `timeNext()`
          ! returns a negative index, so that case is checked separately. Note that this adjustment applies only to new trees: a
          ! tree whose evolution was first limited by a universal event is resumed later, and is not adjusted.
          if (treeIsNew) then
             if      (iOutput > 1                                    ) then
                if (treeTimeEarliest == self%outputTimes_%time(iOutput-1)) iOutput=iOutput-1
             else if (iOutput < 0 .and. self%outputTimes_%count() > 0) then
                if (treeTimeEarliest == self%outputTimes_%time(self%outputTimes_%count())) then
                   iOutput       =self%outputTimes_%count()
                   outputTimeNext=treeTimeEarliest
                end if
             end if
          end if
          ! Resumed trees must always be allowed to evolve - since they by definition were not finished (otherwise they would
          ! not have been suspended).
          if (.not.treeIsNew .and. iOutput > self%outputTimes_%count()) iOutput=self%outputTimes_%count()
          ! Catch cases where there is no next output time.
          if (outputTimeNext > 0.0d0) then
             treeIsFinished=.false.
          else
             iOutput       =self%outputTimes_%count()+1
             treeIsFinished=.true.
          end if
          ! Iterate evolving the tree until no more outputs are required.
          treeEvolveLoop : do while (iOutput <= self%outputTimes_%count() .and. associated(tree))
             ! We want to find the maximum time to which we can evolve this tree. This will be the minimum of the next output
             ! time (at which we must stop and output the tree) and the next universal event time (at which we must stop and
             ! perform the event task). Find the next output time.
             evolveToTime=self%outputTimes_%time(iOutput)
             ! Find the earliest universe event.
             call self%universeWaiting%lock%set()
             event_                  => self%universeWaiting%event
             evolutionIsEventLimited =  .false.
             do while (associated(event_))
                if (event_%time < evolveToTime) then
                   evolveToTime           =event_%time
                   evolutionIsEventLimited=.true.
                   universalEvolveToTime  =evolveToTime
                end if
                event_ => event_%next
             end do
             call self%universeWaiting%lock%unset()
             if (tree%earliestTime() <= evolveToTime) treesCouldEvolve=.true.
             ! Evolve the tree to the computed time.
             statusForest=errorStatusSuccess
             !![
             <conditionalCall>
	       <call>
		 call mergerTreeEvolver_%evolve(tree,evolveToTime,treeDidEvolve,suspendTree,deadlockReport,systemClockMaximum{conditions})
	       </call>
	       <argument name="status" value="statusForest" condition="present(status)"/>
	     </conditionalCall>
             !!]
             !$omp critical (universeStatus)
             ! Record that evolution of the universe of trees occurred if this tree evolved and was not suspended. This is done
             ! before any failure is handled, so that progress made by a forest before it failed still counts (otherwise, with
             ! failures tolerated, a pass in which forests progressed and then failed could be mistaken for a deadlock).
             if (treeDidEvolve) treesDidEvolve=.true.
             !$omp end critical (universeStatus)
             if (statusForest /= errorStatusSuccess) then
                ! Tree evolution failed - abort further evolution of this tree.
                treeIsFinished=.true.
                if (.not.self%tolerateFailures) then
                   ! Failures are not being tolerated. We must have a `status` argument to reach this point. Therefore, set the
                   ! return status, mark that we have failed, and mark this thread as finished so that it claims no further
                   ! forests.
                   status  =statusForest
                   failed  =.true.
                   finished=.true.
                end if
                ! Whether or not failures are tolerated, this forest is evolved no further, and is not output (its nodes have not
                ! reached the output time).
                exit
             end if
             ! Check for failure state. This ensures that if any thread marked a failure, all threads will finish, allowing the
             ! task to complete (with the status set to a failure code already). The current tree is marked as finished so that
             ! it is destroyed, rather than suspended (which would leak it, and which is not supported under MPI).
             if (failed) then
                treeIsFinished=.true.
                finished      =.true.
                exit
             end if
             ! If tree was marked to be suspended, record that evolution is limited by this suspension event.
             if (suspendTree) evolutionIsEventLimited=.true.
             ! Locate trees which consist of only a base node with no progenitors. These have reached
             ! the end of their evolution, and can be removed from the forest of trees.
             previousTree => null()
             currentTree  => tree
             do while (associated(currentTree))
                ! Skip empty trees.
                removeTree=.false.
                if (associated(currentTree%nodeBase)) then
                   basicNodeBase => currentTree%nodeBase%basic()
                   removeTree    =   .not.associated(currentTree%nodeBase%firstChild) &
                        &           .and.                                             &
                        &            (basicNodeBase%time() < evolveToTime)
                   if (removeTree) then
                      ! Does the node have attached satellites which are about to merge?
                      satelliteNode => currentTree%nodeBase%firstSatellite
                      do while (associated(satelliteNode))
                         if (associated(satelliteNode%mergeTarget)) then
                            removeTree=.false.
                            exit
                         end if
                         satelliteNode => satelliteNode%sibling
                      end do
                      ! Does the node have attached events?
                      if (associated(currentTree%nodeBase%event)) removeTree=.false.
                   end if
                else
                   ! No need to remove already empty trees.
                   removeTree=.false.
                end if
                if (removeTree) then
                   message="Removing remnant tree "
                   message=message//currentTree%index//" {"//currentTree%nodeBase%index()//"}"
                   call displayMessage(message,verbosityLevelInfo)
                   if (.not.associated(previousTree)) then
                      ! No previous tree is set, so the current tree is the first tree in the forest. Destroy it, but reset the
                      ! `tree` pointer to the next tree in the forest (otherwise `tree` will become a dangling pointer).
                      nextTree    => currentTree%nextTree
                      call currentTree%destroy()
                      deallocate(currentTree)
                      currentTree => nextTree
                      tree        => currentTree
                      ! The remaining trees in the forest must now point to the new first tree.
                      do while (associated(nextTree))
                         nextTree%firstTree => tree
                         nextTree           => nextTree%nextTree
                      end do
                   else
                      ! A previous tree exists - simply connect its `next` pointer to the `next` pointer of the current tree, and
                      ! then destroy the current tree.
                      previousTree%nextTree => currentTree%nextTree
                      call currentTree%destroy()
                      deallocate(currentTree)
                      currentTree => previousTree%nextTree
                   end if
                else
                   previousTree => currentTree
                   currentTree  => currentTree%nextTree
                end if
             end do
             ! Check that tree reached required time. If it did not, we can evolve it no further.
             if (associated(tree)) then
                treeTimeEarliest=tree%earliestTimeEvolving()
                treeTimeLatest  =tree%  latestTime        ()
                if     (                                 &
                     &   treeTimeLatest   > evolveToTime &
                     &  .and.                            &
                     &   treeTimeEarliest < evolveToTime &
                     &  .and.                            &
                     &   .not.evolutionIsEventLimited    &
                     & ) then
                   if (deadlockReport) exit
                   message='failed to evolve tree to required time'//char(10)
                   write (label,'(f7.2)') evolveToTime
                   message=message//"            target time = "//trim(label)//" Gyr"//char(10)
                   write (label,'(f7.2)') treeTimeEarliest
                   message=message//"  earliest time in tree = "//trim(label)//" Gyr"//char(10)
                   write (label,'(f7.2)') treeTimeLatest
                   message=message//"    latest time in tree = "//trim(label)//" Gyr"
                   call Error_Report(message//{introspection:location})
                end if
             end if
             ! Determine what limited evolution.
             if (evolutionIsEventLimited) then
                ! Tree evolution was limited by a universal event. Therefore it can evolve no further
                ! until that event's task is performed.
                exit
             else
                ! Report on memory utilization.
                call reportMemoryUsage()
                ! Tree reached an output time, so output it. We can then continue evolving. The "output i of N" marker gives a
                ! coarse, honest progress indicator within a single tree (useful for the few-large-trees case), though the work per
                ! output interval is highly non-uniform.
                write (label,self%outputTimeFormat) evolveToTime
                message="Output tree data at t="//trim(label)//" Gyr (output "
                message=message//iOutput//" of "//self%outputTimes_%count()//")"
                call displayMessage(message)
                if (associated(tree)) then
                   call mergerTreeOutputter_%outputTree(tree,iOutput,evolveToTime,outputGroupTypeSnapshot)
                   ! Perform post-output processing on nodes. The `mergerTreeOutputStateAdvance` event is triggered here, rather
                   ! than from within the outputter, because its subscribers *modify* the state of the node - specifically, they
                   ! move star formation histories onto the bin structure used for the next output. That advance must happen
                   ! exactly once per output, irrespective of which `mergerTreeOutputterClass` is in use. Triggering it from
                   ! `mergerTreeOutputterStandard` alone would skip it entirely for outputters which write no node data - such as
                   ! `analyzer` (used by constrained models) and `null` - leaving every star formation history stuck on the bin
                   ! structure that it was created with.
                   treeWalkerAll=mergerTreeWalkerAllNodes(tree,spanForest=.true.)
                   do while (treeWalkerAll%next(node))
                      basic => node%basic()
                      if (basic%time() == evolveToTime) then
                         call node%postOutput(evolveToTime)
                         !![
                         <eventHook name="mergerTreeOutputStateAdvance">
                          <callWith>node,iOutput</callWith>
                         </eventHook>
                         !!]
                      end if
                   end do
                end if
                iOutput=iOutput+1
                ! If all output times have been reached, or all trees have been destroyed, we're finished.
                if (iOutput > self%outputTimes_%count() .or. .not.associated(tree)) then
                   treeIsFinished=.true.
                   exit
                end if
             end if
          end do treeEvolveLoop
          ! If tree could not evolve further, but is not finished, push it to the universe stack.
          if (.not.treeIsFinished) then
             ! Suspend the tree.
             call self%suspendTree(tree)
             ! Unindent messages.
             call displayUnindent('Suspending tree')
          else
             ! Unindent messages.
             call displayUnindent('Finished tree'  )
          end if
       end if
       ! Destroy the tree.
       if (associated(tree)) then
          currentTree => tree
          do while (associated(currentTree))
             previousTree => currentTree
             currentTree  => currentTree%nextTree
             call previousTree%destroy()
             ! Deallocate the tree.
             deallocate(previousTree)
          end do
          nullify(tree)
       end if
       ! Perform any post-evolution operations on the tree.
       if (treeIsFinished) call mergerTreeOperator_%operatePostEvolution()
       ! Accumulate whole-run progress statistics for a finished tree, and emit a throttled progress and estimated-time-remaining
       ! report. The "treeWasProcessed" guard avoids a spurious count on the final loop iteration, where no tree is obtained but
       ! "treeIsFinished" retains its (threadprivate) value from the previously-processed tree.
       if (treeIsFinished .and. treeWasProcessed) then
          call System_Clock(clockNow)
          timeTreeActual=dble(clockNow-clockTreeStart)/dble(clockRate)
          !$omp atomic
          countTreesCompleted=countTreesCompleted+1_c_size_t
          !$omp atomic
          timeActualCompleted=timeActualCompleted+timeTreeActual
          if (timeTreePredicted > 0.0d0) then
             !$omp atomic
             workPredictedCompleted=workPredictedCompleted+timeTreePredicted
          end if
          !$omp critical(evolveForestsProgress)
          if (timeTreeActual > timeTreeActualMaximum) timeTreeActualMaximum=timeTreeActual
          if     (                                                                                   &
               &   reportProgress                                                                    &
               &  .and.                                                                              &
               &   dble(clockNow-clockLastReport)/dble(clockRate) >= self%timeIntervalReportProgress &
               & ) then
             clockLastReport=clockNow
             elapsed        =dble(clockNow-clockStart)/dble(clockRate)
             call evolveForestsProgressReport(self,countTreesCompleted,countTreesTotal,workPredictedCompleted,workPredictedTotal,timeActualCompleted,elapsed,haveCostModel,workerCount)
          end if
          !$omp end critical(evolveForestsProgress)
       end if
       ! If any trees were pushed onto the processed stack, then there must be an event to process.
       if (finished) then
          !$omp barrier
          ! The following section - which transfers processed trees back to the active universe - is done within an OpenMP
          ! master section. We choose not to use an OpenMP single section here (which would be marginally more efficient) since
          ! single sections have an implicit barrier at the end, which would desynchronize threads when multiple threads are
          ! used to process a single tree. Using a master section avoids that implicit barrier - we instead handle the barrier
          ! (and sharing of the "finished" status back to other threads) explicitly if needed.
          !$omp masked
          ! Check whether any tree evolution occurred. If it did not, we have a universe-level deadlock.
          if ((.not.treesDidEvolve.and.treesCouldEvolve).or.deadlockReport) then
             ! If we already did the deadlock reporting pass it's now time to finish that report and exit. Otherwise, set deadlock
             ! reporting status to true and continue for one more pass through the universe.
             if (deadlockReport) then
                message="Universe appears to be deadlocked"//char(10)
                call self%universeProcessed%lock%set()
                treeCount=0_c_size_t
                if (associated(self%universeProcessed%trees)) then
                   do while (associated(self%universeProcessed%trees))
                      tree => self%universeProcessed%popTree()
                      treeCount=treeCount+1_c_size_t
                   end do
                   message=message//" --> There are "//treeCount//" trees pending further processing"
                else
                   message=message//" --> There are no trees pending further processing"
                end if
                call self%universeProcessed%lock%unset()
                call displayMessage(message)
                call Error_Report('exiting'//{introspection:location})
             else
                deadlockReport=.true.
             end if
          end if
          treesDidEvolve=.false.
          call self%universeWaiting  %lock%set()
          call self%universeProcessed%lock%set()
          universeUpdated=.false.
          if (associated(self%universeProcessed%trees)) then
             ! Transfer processed trees back to the waiting universe.
             self%universeWaiting  %trees => self%universeProcessed%trees
             self%universeProcessed%trees => null()
             ! Find the event to process.
             event_ => self%universeWaiting%event
             do while (associated(event_))
                if (event_%time < universalEvolveToTime) then
                   call Error_Report('a universal event exists in the past - this should not happen'//{introspection:location})
                else if (event_%time == universalEvolveToTime) then
                   universeUpdated=.true.
                   success        =event_%task(self%universeWaiting)
                   if (success) call self%universeWaiting%removeEvent(event_)
                   exit
                end if
                event_ => event_%next
             end do
             call displayMessage('Finished universe evolution pass')
          end if
          call self%universeWaiting  %lock%unset()
          call self%universeProcessed%lock%unset()
          !$omp end masked
          !$omp barrier
          ! Begin another pass through the universe if it was updated - unless evolution has failed, in which case we stop.
          if (universeUpdated .and. .not.failed) finished=.false.
          !$omp barrier
       end if
    end do treeProcess
    ! Finalize any merger tree operator.
    call mergerTreeOperator_ %finalize(                         )
    ! Reduce outputs back into the original outputter object.
    call mergerTreeOutputter_%reduce  (self%mergerTreeOutputter_)
    ! Explicitly deallocate objects.
    !![
    <objectDestructor name="mergerTreeOutputter_"  />
    <objectDestructor name="mergerTreeEvolver_"    />
    <objectDestructor name="mergerTreeConstructor_"/>
    <objectDestructor name="mergerTreeOperator_"   />
    <objectDestructor name="nodeOperator_"         />
    !!]
    call Node_Components_Thread_Uninitialize()
    !$omp barrier
    !$omp critical(evolveForestReset)
    call parameters%reset()
    !$omp end critical(evolveForestReset)
    !$omp barrier
    deallocate(parameters)
    !$omp masked
    if (postEvolveEvent%isAttached(self,evolveForestsCheckpoint)) call postEvolveEvent%detach(self,evolveForestsCheckpoint)
    !$omp end masked
    !$omp end parallel

    ! Report an end-of-run timing summary, phrased to be useful for sizing subsequent job submissions.
    if (reportProgress) then
       call System_Clock(clockNow)
       elapsed=dble(clockNow-clockStart)/dble(clockRate)
       call evolveForestsProgressEnd(countTreesCompleted,elapsed,timeActualCompleted,timeTreeActualMaximum,workerCount)
    end if

    ! Finalize outputs.
    call self%mergerTreeOutputter_%finalize()

    ! Destroy tree initialization lock.
    !$ call OMP_Destroy_Lock(initializationLock)
    ! Perform any post universe evolve tasks
    !![
    <eventHookStatic name="universePostEvolveTask"/>
    !!]

    if (self%estimateRunTimeOnly) then
       call displayUnindent('Done task: merger tree evolution (run-time estimate only; no trees evolved)')
    else
       call displayUnindent('Done task: merger tree evolution')
    end if

    return
  end subroutine evolveForestsPerform

  function evolveForestsFormatDuration(seconds) result(formatted)
    !!{RST
    Format a duration (in seconds) as a human-readable string, choosing seconds, minutes, hours, or days as appropriate.
    !!}
    use :: ISO_Varying_String, only : varying_string, assignment(=)
    implicit none
    type            (varying_string)                :: formatted
    double precision                , intent(in   ) :: seconds
    character       (len=32        )                :: label

    if      (seconds <     1.0d0) then
       write (label,'(f6.3,a2)') seconds          ,' s'
    else if (seconds <    60.0d0) then
       write (label,'(f6.1,a2)') seconds          ,' s'
    else if (seconds <  3600.0d0) then
       write (label,'(f6.1,a2)') seconds/   60.0d0,' m'
    else if (seconds < 86400.0d0) then
       write (label,'(f6.2,a2)') seconds/ 3600.0d0,' h'
    else
       write (label,'(f6.2,a2)') seconds/86400.0d0,' d'
    end if
    formatted=trim(adjustl(label))
    return
  end function evolveForestsFormatDuration

  subroutine evolveForestsProgressStart(self,countTreesTotal,workPredictedTotal,workerCount,haveCostModel)
    !!{RST
    Report a start-of-run estimate of the total run time, when a cost model and tree census are both available. This is intended to
    help size cluster job requests. The estimate is conditional on the calibration model used for the cost model.
    !!}
    use            :: Display           , only : displayMessage, displayMagenta, displayReset
    use            :: ISO_Varying_String, only : varying_string, operator(//)  , var_str
    use            :: MPI_Utilities     , only : mpiSelf
    use            :: String_Handling   , only : operator(//)
    use, intrinsic :: ISO_C_Binding     , only : c_size_t
    implicit none
    class           (taskEvolveForests), intent(in   ) :: self
    integer         (c_size_t         ), intent(in   ) :: countTreesTotal
    double precision                   , intent(in   ) :: workPredictedTotal
    integer                            , intent(in   ) :: workerCount
    logical                            , intent(in   ) :: haveCostModel
    type            (varying_string   )                :: message
    double precision                                   :: estimateWallTime

    ! Report only from the master MPI process (all processes share the same census and cost model).
#ifdef USEMPI
    if (mpiSelf%rank() /= 0) return
#endif
    if (haveCostModel .and. workerCount > 0) then
       estimateWallTime=workPredictedTotal/dble(workerCount)
       message=var_str('Run-time estimate: ')//countTreesTotal//' trees, ~'//evolveForestsFormatDuration(workPredictedTotal)//' of predicted core-time; estimated wall time ~'//evolveForestsFormatDuration(estimateWallTime)//' with '//workerCount//' worker(s) [conditional on the calibration cost model].'
       call displayMessage(message)
       ! Warn if the estimated wall time exceeds any wall-time budget.
       if (self%walltimeMaximum > 0_kind_int8 .and. estimateWallTime > dble(self%walltimeMaximum)) &
            & call displayMessage(displayMagenta()//'WARNING:'//displayReset()//' estimated wall time ~'//evolveForestsFormatDuration(estimateWallTime)//' exceeds the wall-time budget of '//evolveForestsFormatDuration(dble(self%walltimeMaximum))//'.')
    else if (countTreesTotal > 0_c_size_t) then
       message=var_str('Processing ')//countTreesTotal//' trees (no cost model available for a start-of-run run-time estimate).'
       call displayMessage(message)
    end if
    return
  end subroutine evolveForestsProgressStart

  subroutine evolveForestsProgressReport(self,countTreesCompleted,countTreesTotal,workPredictedCompleted,workPredictedTotal,timeActualCompleted,elapsed,haveCostModel,workerCount)
    !!{RST
    Report a throttled whole-run progress and estimated-time-remaining message. When a cost model is available the remaining time is
    estimated by rescaling the predicted total work by the ratio of actual to predicted time measured over the trees completed so
    far (self-calibration); otherwise a simpler tree-count-based estimate is used. Under MPI the per-tree accumulators are
    per-process, so the report is made only by the master process, and the tree count shown is the globally-consistent count of
    forests *claimed* so far (from the work-share counter) rather than this process's local completed count.
    !!}
    use            :: Display           , only : displayMessage
    use            :: ISO_Varying_String, only : varying_string, operator(//)  , var_str
    use            :: MPI_Utilities     , only : mpiSelf
    use            :: String_Handling   , only : operator(//)
    use, intrinsic :: ISO_C_Binding     , only : c_size_t
    implicit none
    class           (taskEvolveForests), intent(in   ) :: self
    integer         (c_size_t         ), intent(in   ) :: countTreesCompleted   , countTreesTotal
    double precision                   , intent(in   ) :: workPredictedCompleted, workPredictedTotal, &
         &                                                timeActualCompleted   , elapsed
    logical                            , intent(in   ) :: haveCostModel
    integer                            , intent(in   ) :: workerCount
    type            (varying_string   )                :: message
    double precision                                   :: estimateTotalWallTime , estimateRemaining , &
         &                                                correction            , fractionComplete
    character       (len=32           )                :: label
    integer         (c_size_t         )                :: countDisplay
    character       (len=9            )                :: countVerb
#ifdef USEMPI
    integer         (c_size_t         )                :: forestsClaimed
#else
    !$GLC attributes unused :: self
#endif

    ! By default (single process) report this process's own count of completed trees.
    countDisplay=countTreesCompleted
    countVerb   ='processed'
#ifdef USEMPI
    ! Under MPI, report from the master process only, using the globally-consistent count of forests claimed so far (read from the
    ! work-share counter via a cheap non-collective one-sided operation) rather than this process's local completed count.
    if (mpiSelf%rank() /= 0) return
    forestsClaimed=self%evolveForestsWorkShare_%forestsClaimed()
    if (forestsClaimed >= 0_c_size_t) then
       countDisplay=forestsClaimed
       if (countTreesTotal > 0_c_size_t .and. countDisplay > countTreesTotal) countDisplay=countTreesTotal
       countVerb   ='claimed'
    end if
#endif
    message=var_str('Progress: ')//countDisplay
    if (countTreesTotal > 0_c_size_t) message=message//' of '//countTreesTotal
    message=message//' trees '//trim(countVerb)
    if     (haveCostModel .and. workPredictedCompleted > 0.0d0 .and. workPredictedTotal > 0.0d0 .and. workerCount > 0) then
       ! Self-calibrate: rescale the predicted total work by the measured ratio of actual to predicted processing time.
       correction           =timeActualCompleted/workPredictedCompleted
       estimateTotalWallTime=correction*workPredictedTotal/dble(workerCount)
       estimateRemaining    =max(0.0d0,estimateTotalWallTime-elapsed)
       fractionComplete     =min(1.0d0,elapsed/estimateTotalWallTime)
       write (label,'(f5.1)') 100.0d0*fractionComplete
       message=message//'; ~'//trim(adjustl(label))//'% complete; elapsed '//evolveForestsFormatDuration(elapsed)//', est. remaining '//evolveForestsFormatDuration(estimateRemaining)
    else if (countTreesTotal > 0_c_size_t .and. countDisplay > 0_c_size_t) then
       ! No cost model: estimate from the mean time per tree so far.
       fractionComplete =dble(countDisplay)/dble(countTreesTotal)
       estimateRemaining=elapsed*(1.0d0-fractionComplete)/fractionComplete
       write (label,'(f5.1)') 100.0d0*fractionComplete
       message=message//'; ~'//trim(adjustl(label))//'% complete; elapsed '//evolveForestsFormatDuration(elapsed)//', est. remaining '//evolveForestsFormatDuration(estimateRemaining)
    else
       message=message//'; elapsed '//evolveForestsFormatDuration(elapsed)
    end if
    call displayMessage(message)
    return
  end subroutine evolveForestsProgressReport

  subroutine evolveForestsProgressEnd(countTreesCompleted,elapsed,timeActualCompleted,timeTreeActualMaximum,workerCount)
    !!{RST
    Report an end-of-run timing summary, phrased to be useful for sizing subsequent job submissions. Under MPI the summary is
    per-process.
    !!}
    use            :: Display           , only : displayMessage
    use            :: ISO_Varying_String, only : varying_string, operator(//)  , var_str
    use            :: MPI_Utilities     , only : mpiSelf
    use            :: String_Handling   , only : operator(//)
    use, intrinsic :: ISO_C_Binding     , only : c_size_t
    implicit none
    integer         (c_size_t      ), intent(in   ) :: countTreesCompleted
    double precision                , intent(in   ) :: elapsed              , timeActualCompleted, &
         &                                             timeTreeActualMaximum
    integer                         , intent(in   ) :: workerCount
    type            (varying_string)                :: message
    !$GLC attributes unused :: workerCount

    if (countTreesCompleted <= 0_c_size_t) return
    message=var_str('Run-time summary: ')
#ifdef USEMPI
    if (mpiSelf%count() > 1) message=message//'[process '//mpiSelf%rank()//'] '
#endif
    message=message//countTreesCompleted//' trees in '//evolveForestsFormatDuration(elapsed)//' wall time ('//evolveForestsFormatDuration(timeActualCompleted)//' core-time); mean '//evolveForestsFormatDuration(timeActualCompleted/dble(countTreesCompleted))//'/tree, max '//evolveForestsFormatDuration(timeTreeActualMaximum)//'/tree.'
    call displayMessage(message)
    return
  end subroutine evolveForestsProgressEnd

  subroutine evolveForestsSuspendTree(self,tree)
    !!{RST
    Suspend processing of a tree.
    !!}
#ifdef USEMPI
    use :: Display                 , only : displayGreen        , displayReset
    use :: Error                   , only : Error_Report
#endif
    use :: ISO_Varying_String      , only : operator(//)        , varying_string
    use :: Kind_Numbers            , only : kind_int8
    use :: Merger_Tree_Construction, only : mergerTreeStateStore
    use :: String_Handling         , only : operator(//)
    implicit none
    class  (taskEvolveForests)         , intent(inout) :: self
    type   (mergerTree       ), pointer, intent(inout) :: tree
    type   (mergerTree       ), pointer                :: treeCurrent     , branchNext
    integer(kind_int8        )                         :: uniqueIDNodeBase
    type   (varying_string   )                         :: fileName

#ifdef USEMPI
    ! A tree is suspended when its evolution is limited by a *universal* event - one which requires every tree to reach a common
    ! cosmic time before it can be performed. Trees reaching that time first are suspended while the others catch up. The user
    ! never asks for a tree to be suspended directly, so the message names the classes which create such events instead: those are
    ! the parameters that can be changed. Each of those classes also guards against MPI itself, so reaching here means one has been
    ! added without such a guard.
    call Error_Report(                                                                                                  &
         &            'evolution requires suspending a tree, which is not supported under MPI'//char(10)             // &
         &            displayGreen()//'HELP:'//displayReset()                                                        // &
         &            ' a tree must be suspended when its evolution is limited by an event which requires all trees' // &
         &            ' to reach a common cosmic time. Such events are created by the self-consistent intergalactic' // &
         &            ' medium state evolver (`universeOperator`) and by the internal intergalactic background'      // &
         &            ' radiation field (`radiationField`). Either select alternatives for those, or run as a single'// &
         &            ' process using OpenMP threads, which is unaffected'                                           // &
         &            {introspection:location}                                                                          &
         &           )
#endif
    ! If the tree is to be suspended to file do so now.
    if (.not.self%suspendToRAM) then
       ! Make a copy of the unique ID of the base node.
       uniqueIDNodeBase=tree%nodeBase%uniqueID()
       ! Generate a suitable file name.
       fileName=self%suspendPath//'/suspendedTree_'//uniqueIDNodeBase
       ! Store the tree to file.
       call mergerTreeStateStore(tree,char(fileName),snapshot=.false.,append=.false.)
       ! Destroy the tree(s).
       treeCurrent => tree
       do while (associated(treeCurrent))
          branchNext => treeCurrent%nextTree
          call treeCurrent%destroy()
          treeCurrent => branchNext
       end do
       ! Set the tree index to the base node unique ID so that we can resume from the correct file.
       tree%index=uniqueIDNodeBase
    end if
    call self%universeProcessed%lock%set  (    )
    call self%universeProcessed%pushTree  (tree)
    call self%universeProcessed%lock%unset(    )
    tree => null()
    return
  end subroutine evolveForestsSuspendTree

  subroutine evolveForestsResumeTree(self,tree)
    !!{RST
    Resume processing of a tree.
    !!}
    use :: ISO_Varying_String      , only : operator(//)           , varying_string
    use :: Merger_Tree_Construction, only : mergerTreeStateFromFile
    use :: String_Handling         , only : operator(//)
    implicit none
    class(taskEvolveForests)         , intent(inout) :: self
    type (mergerTree       ), pointer, intent(  out) :: tree
    type (varying_string   )                         :: fileName

    call self%universeWaiting%lock%set  ()
    tree => self%universeWaiting%popTree()
    call self%universeWaiting%lock%unset()
    ! If the tree was suspended to file, restore it now.
    if (.not.self%suspendToRAM.and.associated(tree)) then
       ! Generate the file name.
       fileName=self%suspendPath//'/suspendedTree_'//tree%index
       ! Read the tree from file.
       call mergerTreeStateFromFile(tree,char(fileName),self%randomNumberGenerator_,self%mergerTreeSeeds_,deleteAfterRead=.true.)
    end if
    return
  end subroutine evolveForestsResumeTree
