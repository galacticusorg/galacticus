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
  Implements a star formation histories class which records star formation in adaptively sized time bins and split by metallicity.
  !!}

  use :: Output_Times              , only : outputTimes                  , outputTimesClass
  use :: Stellar_Population_Spectra, only : stellarPopulationSpectraClass

  type :: timeIntervals
     !!{RST
     A type used to store the end times of intervals used for star formation history storage, along with a map of indices which describes how to merge intervals from the previous output time.
     !!}
     double precision          , allocatable, dimension(:) :: time
     integer         (c_size_t), allocatable, dimension(:) :: indexMap
  end type timeIntervals  
  
  !![
  <starFormationHistory name="starFormationHistoryAdaptive" docformat="rst">
   <description>
   A star formation histories class which records star formation split by metallicity. The star formation history is tabulated on a grid of time and metallicity. A minimum size for the time bins is specified via :math:`\Delta t=`\ ``[timeStepMinimum]``, and a maximum number of time bins allowed is specified via ``[countTimeStepsMaximum]``. For the first output time, a set of timesteps starting from :math:`t=0` to the output time is generated with size :math:`\Delta t`. If the number of steps exceeds ``[countTimeStepsMaximum]`` then one pair of consecutive steps are merged. The pair merged is chosen to minimize the global increase in the metric :math:`(t_{i+1}-t_i)/(t\mathrm{out}-t_i)` where :math:`t_i` are the current timesteps and :math:`t_\mathrm{out}` is the output time. This process is repeated until the number of timesteps is reduced to ``[countTimeStepsMaximum]``. This results in timesteps distributed approximately uniformly in the logarithm of the age of the timestep.

   For subsequent output times, the prior set of times is first extended, in steps of :math:`\Delta t`, to reach the new output time, and then, if necessary, the same timestep consolidation algorithm is applied to reduce the number of steps to ``[countTimeStepsMaximum]``. Any accumulated star formation in the time bins used for the previous output time are accumulated over each consolidated pair of bins.

   This approach ensures that the number of timesteps never exceeds ``[countTimeStepsMaximum]``, results in timesteps that are small close to the output time, but increase (approximately logarithmically) for times earlier than the output time, and allows simple (interpolation-free) consolidation of accumulated star formation from the previous output time's timesteps to those of the current output time.

   The time associated with each bin is the maximum time for which star formation will be accumulated to the bin, with the minimum time corresponding to the value associated with the previous bin (or :math:`t=0` for the first bin).

   The metallicity bins are arranged logarithmically in metallicity with ``[countMetallicities]`` bins between ``[metallicityMinimum]`` and ``[metallicityMaximum]`` (specified in Solar units). Note that the metallicity associated with each bin is the maximum metallicity for that bin, with the minimum metallicity corresponding to the value associated with the previous bin (or zero metallicity for the first bin). Note that a final bin, extending to infinite metallicity, is always added automatically. If ``[countMetallicities]``\ :math:`=0` is set, then the star formation history is not split by metallicity (i.e. a single metallicity bin encompassing all metallicities from zero to infinity is used). Alternatively, specific metallicity bin boundaries can be set via the ``[metallicityBoundaries]`` parameter---a final boundary corresponding to infinity is always added automatically.

   If ``[trackAlphaToIron]``\ :math:`=`\ ``true``, the :math:`[\alpha/\mathrm{Fe}]` of the fuel from which stars form is also
   tracked, as described for :galacticus-class:`starFormationHistoryMetallicitySplit`.
   </description>
   <stateStorable>
    <!-- Not stored: intervals - set by the constructor and never changed afterwards. -->
    <exclude variables="intervals"/>
   </stateStorable>
  </starFormationHistory>
  !!]
  type, extends(starFormationHistoryClass) :: starFormationHistoryAdaptive
     !!{RST
     A star formation histories class which records star formation split by metallicity.
     !!}
     private
     class           (outputTimesClass             ), pointer                   :: outputTimes_              => null()
     class           (stellarPopulationSpectraClass), pointer                   :: stellarPopulationSpectra_ => null()
     logical                                                                    :: trackAlphaToIron
     double precision                                                           :: timeStepMinimum                    , metallicityMaximum, &
          &                                                                        metallicityMinimum                 , massScaleAbsolute
     integer         (c_size_t                     )                            :: countTimeStepsMaximum              , countMetallicities
     double precision                               , allocatable, dimension(:) :: metallicityTable
     type            (timeIntervals                ), allocatable, dimension(:) :: intervals
   contains
     !![
     <methods docformat="rst">
       <method description="Return the number of columns in each history." method="countColumns" />
     </methods>
     !!]
     final     ::                          adaptiveDestructor
     procedure :: countColumns          => adaptiveCountColumns
     procedure :: create                => adaptiveCreate
     procedure :: update                => adaptiveUpdate
     procedure :: rate                  => adaptiveRate
     procedure :: scales                => adaptiveScales
     procedure :: times                 => adaptiveTimes
     procedure :: metallicityBoundaries => adaptiveMetallicityBoundaries
     procedure :: ageDistribution       => adaptiveAgeDistribution
     procedure :: rangeIsSufficient     => adaptiveRangeIsSufficient
     procedure :: extend                => adaptiveExtend
     procedure :: descriptor            => adaptiveDescriptor
     procedure :: masses                => adaptiveMasses
     procedure :: massesAlphaToIron     => adaptiveMassesAlphaToIron
     procedure :: tracksAlphaToIron     => adaptiveTracksAlphaToIron
  end type starFormationHistoryAdaptive

  interface starFormationHistoryAdaptive
     !!{RST
     Constructors for the :galacticus-class:`starFormationHistoryAdaptive` star formation history class.
     !!}
     module procedure adaptiveConstructorParameters
     module procedure adaptiveConstructorInternal
  end interface starFormationHistoryAdaptive

  ! Effective infinite metallicity.
  double precision, parameter :: metallicityInfinite=huge(1.0d0)

contains

  function adaptiveConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`starFormationHistoryAdaptive` star formation history class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (starFormationHistoryAdaptive )                              :: self
    type            (inputParameters              ), intent(inout)               :: parameters
    class           (outputTimesClass             ), pointer                     :: outputTimes_
    class           (stellarPopulationSpectraClass), pointer                     :: stellarPopulationSpectra_
    double precision                               , allocatable  , dimension(:) :: metallicityBoundaries
    logical                                                                      :: trackAlphaToIron
    double precision                                                             :: timeStepMinimum          , metallicityMinimum   , &
         &                                                                          metallicityMaximum       , massScaleAbsolute
    integer         (c_size_t)                                                   :: countMetallicities       , countTimeStepsMaximum

    !![
    <inputParameter docformat="rst">
      <name>timeStepMinimum</name>
      <defaultValue>0.01d0</defaultValue>
      <description>
      The minimum time step to use in tabulations of star formation histories [Gyr].
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>countTimeStepsMaximum</name>
      <defaultValue>10_c_size_t</defaultValue>
      <description>
      The maximum number of timesteps to track in any star formation history.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massScaleAbsolute</name>
      <defaultValue>1.0d0</defaultValue>
      <description>
      The absolute tolerance scale (for the mass in each bin of star formation history) to use during ODE solution.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>trackAlphaToIron</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, track the mass-weighted mean :math:`[\alpha/\mathrm{Fe}]` of the fuel from which stars formed in each bin of the
      star formation history. Tracking does not change the steps taken by the ODE solver, and so does not change the evolution of
      any other property. It is not compatible with ``[enforceNonNegativity]=true`` in
      :galacticus-class:`mergerTreeNodeEvolverStandard`: the sums of mass times :math:`[\alpha/\mathrm{Fe}]` are stored in the star
      formation history, all of which is then treated as non-negative, so negative sums would be clamped to zero.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    nullify(stellarPopulationSpectra_)
    if (trackAlphaToIron) then
       !![
       <objectBuilder class="stellarPopulationSpectra" name="stellarPopulationSpectra_" source="parameters"/>
       !!]
    end if
    if (parameters%isPresent('metallicityBoundaries')) then
       countMetallicities=parameters%count('metallicityBoundaries')
       allocate(metallicityBoundaries(countMetallicities+1))
       !![
       <inputParameter docformat="rst">
         <name>metallicityBoundaries</name>
         <description>
         The metallicities corresponding to boundaries between metallicity bins to use when tabulating star formation histories.
         </description>
         <source>parameters</source>
         <variable>metallicityBoundaries(1:size(metallicityBoundaries)-1)</variable>
         <type>real</type>
         <cardinality>0..*</cardinality>
       </inputParameter>
       !!]
       metallicityBoundaries(size(metallicityBoundaries))=metallicityInfinite
    else
       !![
       <inputParameter docformat="rst">
         <name>countMetallicities</name>
         <defaultValue>10_c_size_t</defaultValue>
         <description>
         The number of bins in metallicity to use when tabulating star formation histories.
         </description>
         <source>parameters</source>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>metallicityMinimum</name>
         <defaultValue>1.0d-4</defaultValue>
         <description>
         The upper limit to the metallicity in the lowest metallicity bin when tabulating star formation histories [Solar units].
         </description>
         <source>parameters</source>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>metallicityMaximum</name>
         <defaultValue>1.0d+1</defaultValue>
         <description>
         The upper limit to the metallicity in the highest metallicity bin when tabulating star formation histories [Solar units].
         </description>
         <source>parameters</source>
       </inputParameter>
       !!]
    end if
    !![
    <objectBuilder class="outputTimes" name="outputTimes_" source="parameters"/>
    <conditionalCall>
     <call>self=starFormationHistoryAdaptive(outputTimes_,timeStepMinimum,countTimeStepsMaximum,massScaleAbsolute{conditions})</call>
     <argument name="metallicityBoundaries"     value="metallicityBoundaries"     condition="     parameters%isPresent('metallicityBoundaries')"/>
     <argument name="countMetallicities"        value="countMetallicities"        condition=".not.parameters%isPresent('metallicityBoundaries')"/>
     <argument name="metallicityMinimum"        value="metallicityMinimum"        condition=".not.parameters%isPresent('metallicityBoundaries')"/>
     <argument name="metallicityMaximum"        value="metallicityMaximum"        condition=".not.parameters%isPresent('metallicityBoundaries')"/>
     <argument name="stellarPopulationSpectra_" value="stellarPopulationSpectra_" condition="trackAlphaToIron"                                  />
    </conditionalCall>
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="outputTimes_"/>
    !!]
    if (associated(stellarPopulationSpectra_)) then
       !![
       <objectDestructor name="stellarPopulationSpectra_"/>
       !!]
    end if
    return
  end function adaptiveConstructorParameters

  function adaptiveConstructorInternal(outputTimes_,timeStepMinimum,countTimeStepsMaximum,massScaleAbsolute,metallicityBoundaries,countMetallicities,metallicityMinimum,metallicityMaximum,stellarPopulationSpectra_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`starFormationHistoryAdaptive` star formation history class. If
    ``stellarPopulationSpectra_`` is given, :math:`[\alpha/\mathrm{Fe}]` is tracked, as found by that object.
    !!}
    use :: Error                     , only : Error_Report
    use :: Galactic_Structure_Options, only : componentTypeMax, componentTypeMin
    use :: Numerical_Ranges          , only : Make_Range      , rangeTypeLogarithmic
    use :: HDF5_Access               , only : hdf5Access
    use :: IO_HDF5                   , only : hdf5File
    use :: Input_Paths               , only : inputPath       , pathTypeDataDynamic
    use :: File_Utilities            , only : File_Exists     , File_Lock           , File_Unlock, lockDescriptor, &
         &                                    Directory_Make
    implicit none
    type            (starFormationHistoryAdaptive )                                        :: self
    double precision                               , intent(in   ), dimension(:), optional :: metallicityBoundaries
    double precision                               , intent(in   )              , optional :: metallicityMinimum       , metallicityMaximum
    double precision                               , intent(in   )                         :: timeStepMinimum          , massScaleAbsolute
    integer         (c_size_t                     ), intent(in   )                         :: countTimeStepsMaximum
    integer         (c_size_t                     ), intent(in   )              , optional :: countMetallicities
    class           (outputTimesClass             ), intent(in   ), target                 :: outputTimes_
    class           (stellarPopulationSpectraClass), intent(in   ), target      , optional :: stellarPopulationSpectra_
    double precision                               , allocatable  , dimension(:)           :: timesNew                 , timesNewTmp
    integer         (c_size_t                     ), allocatable  , dimension(:)           :: indexMap                 , indexMapTmp
    integer         (c_size_t                     )                                        :: iStart                   , countTimesNew      , &
         &                                                                                    iNew                     , iOutput            , &
         &                                                                                    iInterval                , iCombine
    double precision                                                                       :: timeStart                , timeEnd            , &
         &                                                                                    metric                   , metricChangeMinimum, &
         &                                                                                    metricChange             , metricMinimumGlobal
    type            (varying_string               )                                        :: fileName
    type            (lockDescriptor               )                                        :: fileLock
    character       (len=16                       )                                        :: name
    integer                                                                                :: iLock
    !![
    <constructorAssign variables="timeStepMinimum, countTimeStepsMaximum, metallicityMinimum, metallicityMaximum, countMetallicities, massScaleAbsolute, *outputTimes_, *stellarPopulationSpectra_"/>
    !!]

    self%trackAlphaToIron=present(stellarPopulationSpectra_)

    ! Validate metallicity argument and construct the table of metallicities.
    if (present(metallicityBoundaries)) then
       if     (                                &
            &   present(countMetallicities   ) &
            &  .or.                            &
            &   present(metallicityMinimum   ) &
            &  .or.                            &
            &   present(metallicityMaximum   ) &
            & ) call Error_Report('specify either a list of metallicity boundaries, or a range, not both'//{introspection:location})
       allocate(self%metallicityTable(size(metallicityBoundaries)))
       self%metallicityTable  =     metallicityBoundaries
       self%countMetallicities=size(metallicityBoundaries)-1
    else
       if     (                                &
            &   present(metallicityBoundaries) &
            & ) call Error_Report('specify either a list of metallicity boundaries, or a range, not both'//{introspection:location})
       if     (                                     &
            &   .not.present(countMetallicities   ) &
            &  .or.                                 &
            &   .not.present(metallicityMinimum   ) &
            &  .or.                                 &
            &   .not.present(metallicityMaximum   ) &
            & ) call Error_Report('metallicity range is incompletely specified'//{introspection:location})
       ! Construct a table of metallicities at which to tabulate. Add an extra bin since we want to catch all metallicities,
       ! including those below and above the maximum. A single bin is not allowed, but zero bins implies that no metallicity
       ! resolution is required.
       select case (countMetallicities)
       case (:-1,1)
          call Error_Report('number of bins must be 0, or greater than 1'//{introspection:location})
       case default
          allocate(self%metallicityTable(countMetallicities+1))
          if (countMetallicities > 1) self%metallicityTable(1:countMetallicities)=Make_Range(metallicityMinimum,metallicityMaximum,int(countMetallicities),rangeType=rangeTypeLogarithmic)
          self%metallicityTable(countMetallicities+1)=metallicityInfinite
       end select
    end if
    ! Construct the time bins and rebinning strategy to be used for each output.
    fileName=inputPath(pathTypeDataDynamic)//"starFormation/"//self%objectType()//"_"//self%hashedDescriptor(includeSourceDigest=.true.)//".hdf5"
    allocate(self%intervals(self%outputTimes_%count()))
    ! Ensure the directory exists before locking, since the lock file is created alongside the data file.
    call Directory_Make(inputPath(pathTypeDataDynamic)//"/starFormation")
    ! Always obtain the file lock before the hdf5Access lock to avoid deadlocks between OpenMP threads.
    do iLock=1,2
       call File_Lock(fileName,fileLock,lockIsShared=iLock == 1)
       if (File_Exists(fileName)) then
          !$ call hdf5Access%set()
          hdf5ReadScope: block
            type(hdf5File) :: file
            file=hdf5File(fileName,readOnly=.true.)
            do iOutput=1,self%outputTimes_%count()
               write (name,'(a,i4.4)') 'times'   ,iOutput
               call file%readDataset(name,self%intervals(iOutput)%time    )
               write (name,'(a,i4.4)') 'indexMap',iOutput
               call file%readDataset(name,self%intervals(iOutput)%indexMap)       
            end do
          end block hdf5ReadScope
          !$ call hdf5Access%unset()
          call File_Unlock(fileLock)
          exit
       else if (iLock == 1) then
          ! The file does not yet exist. Release the shared lock and retry under an exclusive lock so that
          ! the file can be built and written safely.
          call File_Unlock(fileLock,sync=.false.)
          cycle
       else
          do iOutput=1,self%outputTimes_%count()
             ! Our start time is either the minimum timestep size (for the first output), or the end time of the timesteps of the
             ! previous output, plus the minimum timestep.
             if (iOutput == 1) then
                timeStart=self%timeStepMinimum
             else
                timeStart=self%timeStepMinimum+self%intervals(iOutput-1)%time(size(self%intervals(iOutput-1)%time))
             end if
             timeEnd      =self%outputTimes_%time(iOutput)
             countTimesNew=int((timeEnd-timeStart)/self%timeStepMinimum)+2
             ! Construct new timesteps to span the the current output time.
             !! Allocate sufficient space for timesteps and copy in the previous timesteps.
             if (iOutput == 1) then
                allocate(timesNew(countTimesNew))
                allocate(indexMap(countTimesNew))
                iStart                                          =                                     1
             else
                allocate(timesNew(countTimesNew+size(self%intervals(iOutput-1)%time)))
                allocate(indexMap(countTimesNew+size(self%intervals(iOutput-1)%time)))
                timesNew(1:size(self%intervals(iOutput-1)%time))=     self%intervals(iOutput-1)%time
                iStart                                          =size(self%intervals(iOutput-1)%time)+1
             end if
             !! Construct a mapping of indices between the current and previous interval.
             indexMap=0_c_size_t
             do iInterval=1,iStart-1
                indexMap(iInterval)=iInterval
             end do
             !! Set times for the new timesteps.
             do iNew=0,countTimesNew-1
                timesNew(iNew+iStart)=timeStart+dble(iNew)*self%timeStepMinimum
             end do
             !! Iteratively remove timesteps until we have no more than the permitted maximum.
             do while (size(timesNew) > self%countTimeStepsMaximum)
                ! Evaluate our heuristic metric for which steps to combine. Our metric is that the logarithmic interval size, Δt/age
                ! should be minimized. We therefore find the global minimum of this metric across all current intervals, and then find the
                ! consecutive pair of intervals which, when combined, result in the smallest increase in the global minimum.
                !! First, find the global minimum value of our metric.
                metricMinimumGlobal=huge(0.0d0)
                do iInterval=1,size(timesNew)
                   timeEnd=timesNew(iInterval)
                   if (iInterval == 1) then
                      timeStart=0.0d0
                   else
                      timeStart=timesNew(iInterval-1)
                   end if
                   metric             =+(                  timeEnd         -timeStart) &
                        &              /(self%outputTimes_%time   (iOutput)-timeStart)
                   metricMinimumGlobal=min(metric,metricMinimumGlobal)
                end do
                !! Determine which consecutive pair of intervals which, when combined, will result in the minimum increase in the global
                !! minimum metric
                iCombine           =-1
                metricChangeMinimum=huge(0.0d0)
                do iInterval=2,size(timesNew)
                   ! Metric if combined.
                   timeEnd=timesNew(iInterval)
                   if (iInterval == 2) then
                      timeStart=0.0d0
                   else
                      timeStart=timesNew(iInterval-2)
                   end if
                   metric=+(                  timeEnd         -timeStart) &
                        & /(self%outputTimes_%time   (iOutput)-timeStart)
                   ! Change in the global metric minimum
                   metricChange=+metric              &
                        &       -metricMinimumGlobal
                   if (metricChange < metricChangeMinimum) then
                      metricChangeMinimum=metricChange
                      iCombine=iInterval
                   end if
                end do
                if (iCombine == -1) call Error_Report('no interval found - this should not happen'//{introspection:location})
                ! Combine the intervals.
                allocate(timesNewTmp(size(timesNew)-1))
                allocate(indexMapTmp(size(timesNew)-1))
                if (iCombine > 2) then
                   timesNewTmp(1:iCombine-2)=timesNew(1:iCombine-2)
                   indexMapTmp(1:iCombine-2)=indexMap(1:iCombine-2)
                end if
                timesNewTmp(iCombine-1:size(timesNewTmp))=timesNew(iCombine:size(timesNew))
                indexMapTmp(iCombine-1:size(indexMapTmp))=indexMap(iCombine:size(indexMap))
                ! Capture the final index if necessary.
                if (iCombine > 1 .and. indexMap(iCombine) == 0) indexMapTmp(iCombine-1)=indexMap(iCombine-1)
                deallocate(timesNew)
                deallocate(indexMap)
                call move_alloc(timesNewTmp,timesNew)
                call move_alloc(indexMapTmp,indexMap)
             end do
             ! Number of intervals is now equal to or less than the maximum permitted. Store these intervals, and the map from the
             ! previous output's intervals.
             call move_alloc(timesNew,self%intervals(iOutput)%time    )
             call move_alloc(indexMap,self%intervals(iOutput)%indexMap)
          end do
          !$ call hdf5Access%set()
          hdfWriteScope: block
            type(hdf5File) :: file
            file=hdf5File(fileName,overWrite=.false.,readOnly=.false.)
            do iOutput=1,self%outputTimes_%count()
               write (name,'(a,i4.4)') 'times'   ,iOutput
               call file%writeDataset(self%intervals(iOutput)%time    ,name)
               write (name,'(a,i4.4)') 'indexMap',iOutput
               call file%writeDataset(self%intervals(iOutput)%indexMap,name)       
            end do
          end block hdfWriteScope
          !$ call hdf5Access%unset()
          call File_Unlock(fileLock)
       end if
     end do
     return
  end function adaptiveConstructorInternal

  subroutine adaptiveDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`starFormationHistoryAdaptive` star formation history class.
    !!}
    implicit none
    type(starFormationHistoryAdaptive), intent(inout) :: self

    !![
    <objectDestructor name="self%outputTimes_"             />
    <objectDestructor name="self%stellarPopulationSpectra_"/>
    !!]
    return
  end subroutine adaptiveDestructor

  subroutine adaptiveCreate(self,node,historyStarFormation,timeBegin,timeEnd)
    !!{RST
    Create the history required for storing star formation history.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic
    use :: Error           , only : Error_Report
    implicit none
    class           (starFormationHistoryAdaptive), intent(inout)           :: self
    type            (treeNode                    ), intent(inout), target   :: node
    type            (history                     ), intent(inout)           :: historyStarFormation
    double precision                              , intent(in   )           :: timeBegin
    double precision                              , intent(in   ), optional :: timeEnd
    class           (nodeComponentBasic          ), pointer                 :: basic
    integer         (c_size_t                    )                          :: indexOutput
    double precision                                                        :: timeNext
    !$GLC attributes unused :: timeBegin

    ! Get the time and index of the next output
    if (present(timeEnd)) then
       indexOutput=self%outputTimes_%index(timeEnd)
    else
       basic    => node             %basic   (                                                )
       timeNext =  self%outputTimes_%timeNext(timeCurrent=basic%time(),indexOutput=indexOutput)
    end if
    ! Histories are tabulated on the intervals of the next output, so there must be one. (`timeNext()` gives an index of -1 if
    ! the time is at or after the final output.)
    if (indexOutput < 1_c_size_t .or. indexOutput > size(self%intervals,kind=c_size_t))                                                   &
         & call Error_Report('no output follows the current time - star formation histories can not be created after the final output'//  &
         &                   {introspection:location}                                                                                   )
    ! Create the appropriate history. If [α/Fe] is tracked, a second set of metallicity columns holds the sums of mass times [α/Fe].
    call historyStarFormation%create(self%countColumns(),size(self%intervals(indexOutput)%time))
    historyStarFormation%time=self%intervals(indexOutput)%time
    return
  end subroutine adaptiveCreate

  subroutine adaptiveRate(self,node,historyStarFormation,abundancesFuel,rateStarFormation)
    !!{RST
    Set the rate the star formation history for ``node``.
    !!}
    use :: Abundances_Structure, only : abundances        , metallicityTypeLinearByMassSolar
    use :: Arrays_Search       , only : searchArray
    use :: Galacticus_Nodes    , only : nodeComponentBasic, treeNode
    use :: Error               , only : Error_Report
    implicit none
    class           (starFormationHistoryAdaptive), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (history                     ), intent(inout) :: historyStarFormation
    type            (abundances                  ), intent(in   ) :: abundancesFuel
    double precision                              , intent(in   ) :: rateStarFormation
    class           (nodeComponentBasic          ), pointer       :: basic
    integer         (c_size_t                    )                :: iHistory            , iMetallicity
    double precision                                              :: fuelMetallicity     , time

    ! Check if history exists.
    if (historyStarFormation%exists()) then
       basic => node %basic()
       time  =  basic%time ()
       ! Find the point in the table at which to accumulate the star formation rate.
       if (time <= historyStarFormation%time(1)) then
          iHistory=1
       else
          iHistory=searchArray(historyStarFormation%time,time)+1
       end if
       ! Find the metallicity bin to accumulate to.
       if    (self%countMetallicities    == 0              ) then
          iMetallicity   =                                                  +1
       else
          fuelMetallicity=abundancesFuel%metallicity(metallicityType=metallicityTypeLinearByMassSolar)
          if (self%metallicityTable  (1) >  fuelMetallicity) then
             iMetallicity=                                                  +1
          else
             iMetallicity=searchArray(self%metallicityTable,fuelMetallicity)+1
          end if
       end if
       ! Accumulate to the appropriate time.
       historyStarFormation%data(iHistory,iMetallicity)=rateStarFormation
       ! Accumulate the rate times [α/Fe] to the corresponding column of the second set.
       if (self%trackAlphaToIron)                                                                                                                          &
            & historyStarFormation%data(iHistory,iMetallicity+self%countMetallicities+1)=+                               rateStarFormation                 &
            &                                                                            *self%stellarPopulationSpectra_%alphaToIron      (abundancesFuel)
    else
       ! No history exists - this is acceptable only if the star formation rate is zero.
       if (rateStarFormation > 0.0d0) call Error_Report('non-zero star formation rate, but star formation history is uninitialized'//{introspection:location})
    end if
    return
  end subroutine adaptiveRate

  subroutine adaptiveUpdate(self,node,indexOutput,historyStarFormation)
    !!{RST
    Update the star formation history after outputting.
    !!}
    implicit none
    class  (starFormationHistoryAdaptive), intent(inout)         :: self
    type   (treeNode                    ), intent(inout), target :: node
    integer(c_size_t                    ), intent(in   )         :: indexOutput
    type   (history                     ), intent(inout)         :: historyStarFormation
    integer(c_size_t                    )                        :: iStart              , iEnd, &
         &                                                          i
    type    (history                    )                        :: newHistory
    !$GLC attributes unused :: node

    ! If another output exists map the existing star formation history to the time bins of the next output.
    if (historyStarFormation%exists() .and. indexOutput < size(self%intervals)) then
       call newHistory%create(self%countColumns(),size(self%intervals(indexOutput+1)%time))
       newHistory%time=self%intervals(indexOutput+1)%time
       do i=1,size(self%intervals(indexOutput+1)%indexMap)
          if (self%intervals(indexOutput+1)%indexMap(i) == 0) then
             newHistory%data(i,:)=0.0d0
          else
             if (i == 1) then
                iStart           =                                           +1
             else
                iStart           =self%intervals(indexOutput+1)%indexMap(i-1)+1
             end if
             iEnd                =self%intervals(indexOutput+1)%indexMap(i  )
             newHistory%data(i,:)=sum(historyStarFormation%data(iStart:iEnd,:),dim=1)
          end if
       end do
       call historyStarFormation%destroy()
       historyStarFormation=newHistory
       call newHistory%destroy()
    end if
    return
  end subroutine adaptiveUpdate

  subroutine adaptiveScales(self,historyStarFormation,node,massStellar,massGas,abundancesStellar)
    !!{RST
    Set the scalings for error control on the absolute values of star formation histories.
    !!}
    implicit none
    class           (starFormationHistoryAdaptive), intent(inout)               :: self
    double precision                              , intent(in   )               :: massStellar                 , massGas
    type            (abundances                  ), intent(in   )               :: abundancesStellar
    type            (history                     ), intent(inout)               :: historyStarFormation
    type            (treeNode                    ), intent(inout)               :: node
    double precision                              , allocatable  , dimension(:) :: timeSteps
    integer         (c_size_t                    )                              :: iMetallicity
    double precision                              , parameter                   :: scaleAlphaToIronFactor=1.0d10
    !$GLC attributes unused :: abundancesStellar, node

    if (.not.historyStarFormation%exists()) return
    call historyStarFormation%timeSteps(timeSteps)
    forall(iMetallicity=1:size(historyStarFormation%data,dim=2,kind=c_size_t))
       historyStarFormation%data(:,iMetallicity)=+max(massStellar+massGas,self%massScaleAbsolute)                 &
            &                                    *                     timeSteps                                  &
            &                                    /historyStarFormation%time     (size(historyStarFormation%time))
    end forall
    ! The sums of mass times [α/Fe], if tracked, are given scales larger by a factor so large that they never limit the size of
    ! ODE steps. Tracking [α/Fe] therefore does not change the steps taken, and so does not change the evolution of any other
    ! property. The sums are integrated over the same steps as the masses, which they closely follow (as [α/Fe] changes only slowly).
    if (self%trackAlphaToIron)                                                                                              &
         & historyStarFormation%data(:,self%countMetallicities+2:)=+scaleAlphaToIronFactor                                  &
         &                                                         *historyStarFormation%data(:,self%countMetallicities+2:)
    deallocate(timeSteps)
    return
  end subroutine adaptiveScales
  
  function adaptiveMetallicityBoundaries(self)
    !!{RST
    Return the boundaries of the metallicities used in this tabulation.
    !!}
    implicit none
    double precision                              , allocatable  , dimension(:) :: adaptiveMetallicityBoundaries
    class           (starFormationHistoryAdaptive), intent(inout)               :: self

    allocate(adaptiveMetallicityBoundaries(0:size(self%metallicityTable)-1))
    adaptiveMetallicityBoundaries(0:size(self%metallicityTable)-1)=self%metallicityTable(1:size(self%metallicityTable))
    return
  end function adaptiveMetallicityBoundaries

  function adaptiveTimes(self,node,indexOutput,starFormationHistory,allowTruncation,timeStart) result(times)
    !!{RST
    Return the times used in this tabulation.
    !!}
    use :: Error, only : Error_Report
    implicit none
    double precision                              , allocatable  , dimension(:) :: times
    class           (starFormationHistoryAdaptive), intent(inout)               :: self
    type            (treeNode                    ), intent(inout), optional     :: node
    integer         (c_size_t                    ), intent(in   ), optional     :: indexOutput
    type            (history                     ), intent(in   ), optional     :: starFormationHistory
    logical                                       , intent(in   ), optional     :: allowTruncation
    double precision                              , intent(  out), optional     :: timeStart
    !$GLC attributes unused :: allowTruncation
    
    if (.not.present(indexOutput)                                 ) call Error_Report('`indexOutput` is required'//{introspection:location})
    if (indexOutput < 1_c_size_t .or. indexOutput > size(self%intervals,kind=c_size_t))                                   &
         & call Error_Report('`indexOutput` is out of range - times for this star formation history are available only at output times'//{introspection:location})
    ! Set the times. These are just our tabulated intervals, except for the final time which is pinned to the output time. This is
    ! because our final interval may extend past the output time due to the finite size of our minimum interval. Pinning to the
    ! output time gives a better estimate of the effective size of the bin (since, by definition, no star formation can have
    ! occurred after the current time).
    allocate(times(size(self%intervals(indexOutput)%time)))
    times             =self%intervals   (indexOutput)%time
    times(size(times))=self%outputTimes_             %time(indexOutput)
    ! Set the start time.
    if (present(timeStart)) timeStart=0.0d0
    return
  end function adaptiveTimes

  function adaptiveAgeDistribution(self) result(ageDistribution)
    !!{RST
    Indicate the star formation history ages are fixed per output.
    !!}
    implicit none
    type (enumerationStarFormationHistoryAgesType)                :: ageDistribution
    class(starFormationHistoryAdaptive           ), intent(inout) :: self

    ageDistribution=starFormationHistoryAgesFixedPerOutput
    return
  end function adaptiveAgeDistribution

  logical function adaptiveRangeIsSufficient(self,starFormationHistory,rangeHistory) result(rangeIsSufficient)
    !!{RST
    Return true if the range of this history is sufficient.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class(starFormationHistoryAdaptive), intent(inout) :: self
    type (history                     ), intent(in   ) :: starFormationHistory, rangeHistory
    !$GLC attributes unused :: self

    if (.not.starFormationHistory%exists())                                 &
         & call Error_Report(                                               &
         &                   'no star formation history has been created'// &
         &                   {introspection:location}                       &
         &                  )
    ! All histories are tabulated on the interval grid belonging to the current output, so any history being accumulated into
    ! another should already lie within its range. Checking here allows a comprehensible error to be reported (see
    ! `adaptiveExtend()`) if that is ever not the case, instead of aborting inside `history`.
    rangeIsSufficient=  rangeHistory%time(                      1) >= starFormationHistory%time(                              1) &
         &            .and.                                                                                                      &
         &              rangeHistory%time(size(rangeHistory%time)) <= starFormationHistory%time(size(starFormationHistory%time))
    return
  end function adaptiveRangeIsSufficient

  subroutine adaptiveExtend(self,starFormationHistory,times)
    !!{RST
    Report that histories tabulated by this class can not be extended.
    !!}
    use :: Error             , only : Error_Report
    use :: Display           , only : displayGreen  , displayReset
    use :: ISO_Varying_String, only : varying_string, assignment(=), operator(//)
    implicit none
    class           (starFormationHistoryAdaptive), intent(inout)               :: self
    type            (history                     ), intent(inout)               :: starFormationHistory
    double precision                              , intent(in   ), dimension(:) :: times
    type            (varying_string              )                              :: message
    !$GLC attributes unused :: self, starFormationHistory, times

    message=                                             "star formation histories tabulated by the `adaptive` class can not be extended"//char(10)// &
         &  displayGreen()//"    HELP:"//displayReset()//" this class tabulates every history on the grid of time intervals belonging to"//char(10)// &
         &                                               "          the current output, so histories being combined always share a grid."//char(10)// &
         &                                               "          Reaching this point means that some history was not advanced to the" //char(10)// &
         &                                               "          grid of the current output."
    call Error_Report(message//{introspection:location})
    return
  end subroutine adaptiveExtend

  subroutine adaptiveDescriptor(self,descriptor,includeClass,includeFileModificationTimes,parameterName)
    !!{RST
    Return an input parameter list descriptor which could be used to recreate this object.
    !!}
    use :: Input_Parameters  , only : inputParameters, descriptorParameterName
    use :: ISO_Varying_String, only : assignment(=)  , char                   , operator(//)
    implicit none
    class    (starFormationHistoryAdaptive), intent(inout)           :: self
    type     (inputParameters             ), intent(inout)           :: descriptor
    logical                                , intent(in   ), optional :: includeClass              , includeFileModificationTimes
    character(len=*                       ), intent(in   ), optional :: parameterName
    character(len=18                      )                          :: parameterLabel
    type     (inputParameters             )                          :: parameters
    integer                                                          :: i
    type     (varying_string              )                          :: metallicityBoundariesLabel

    if (.not.present(includeClass).or.includeClass) call descriptor%addParameter(descriptorParameterName('starFormationHistory',parameterName),'adaptive')
    parameters=descriptor%subparameters(descriptorParameterName('starFormationHistory',parameterName))
    write (parameterLabel,'(e17.10)') self%timeStepMinimum
    call parameters%addParameter('timeStepMinimum'      ,trim(adjustl(parameterLabel)))
    write (parameterLabel,'(i17)   ') self%countTimeStepsMaximum
    call parameters%addParameter('countTimeStepsMaximum',trim(adjustl(parameterLabel)))
    write (parameterLabel,'(e17.10)') self%massScaleAbsolute
    call parameters%addParameter('massScaleAbsolute'    ,trim(adjustl(parameterLabel)))
    ! The final (infinite) metallicity boundary is omitted, as the constructor appends it. With no other boundaries there is no
    ! metallicity resolution, which is specified by zero metallicity bins.
    if (size(self%metallicityTable) == 1) then
       call parameters%addParameter('countMetallicities','0')
    else
       metallicityBoundariesLabel=""
       do i=1,size(self%metallicityTable)-1
          write (parameterLabel,'(e17.10)') self%metallicityTable(i)
          metallicityBoundariesLabel=metallicityBoundariesLabel//trim(adjustl(parameterLabel))//" "
       end do
       call parameters%addParameter('metallicityBoundaries',char(metallicityBoundariesLabel))
    end if
    ! [α/Fe] tracking is added only if active, so that the descriptor is unchanged otherwise.
    if (self%trackAlphaToIron) then
       call parameters%addParameter('trackAlphaToIron','true')
       call self%stellarPopulationSpectra_%descriptor(parameters,includeClass,includeFileModificationTimes)
    end if
    call self%outputTimes_%descriptor(parameters,includeClass,includeFileModificationTimes)
    return
  end subroutine adaptiveDescriptor

  integer function adaptiveCountColumns(self) result(countColumns)
    !!{RST
    Return the number of columns in each history: one per metallicity bin, and, if :math:`[\alpha/\mathrm{Fe}]` is tracked, a
    second set of the same number.
    !!}
    implicit none
    class(starFormationHistoryAdaptive), intent(inout) :: self

    countColumns=int(self%countMetallicities+1)
    if (self%trackAlphaToIron) countColumns=2*countColumns
    return
  end function adaptiveCountColumns

  function adaptiveMasses(self,node,starFormationHistory,allowTruncation) result(masses)
    !!{RST
    Return the masses of stars formed in each bin of the history---excluding the sums of mass times :math:`[\alpha/\mathrm{Fe}]`
    if those are tracked.
    !!}
    implicit none
    double precision                              , allocatable  , dimension(:,:) :: masses
    class           (starFormationHistoryAdaptive), intent(inout)                 :: self
    type            (treeNode                    ), intent(inout)                 :: node
    type            (history                     ), intent(in   )                 :: starFormationHistory
    logical                                       , intent(in   ), optional       :: allowTruncation
    !$GLC attributes unused :: node, allowTruncation

    if (allocated(starFormationHistory%data)) then
       masses=starFormationHistory%data(:,1:self%countMetallicities+1)
    else
       allocate(masses(0,0))
    end if
    return
  end function adaptiveMasses

  function adaptiveMassesAlphaToIron(self,node,starFormationHistory,allowTruncation) result(massesAlphaToIron)
    !!{RST
    Return the sums of mass times :math:`[\alpha/\mathrm{Fe}]` of stars formed in each bin of the history.
    !!}
    use :: Error, only : Error_Report
    implicit none
    double precision                              , allocatable  , dimension(:,:) :: massesAlphaToIron
    class           (starFormationHistoryAdaptive), intent(inout)                 :: self
    type            (treeNode                    ), intent(inout)                 :: node
    type            (history                     ), intent(in   )                 :: starFormationHistory
    logical                                       , intent(in   ), optional       :: allowTruncation
    !$GLC attributes unused :: node, allowTruncation

    if (.not.self%trackAlphaToIron) call Error_Report('[α/Fe] is not tracked - set [trackAlphaToIron]=true'//{introspection:location})
    if (allocated(starFormationHistory%data)) then
       massesAlphaToIron=starFormationHistory%data(:,self%countMetallicities+2:2*(self%countMetallicities+1))
    else
       allocate(massesAlphaToIron(0,0))
    end if
    return
  end function adaptiveMassesAlphaToIron

  logical function adaptiveTracksAlphaToIron(self) result(tracksAlphaToIron)
    !!{RST
    Return true if :math:`[\alpha/\mathrm{Fe}]` is tracked.
    !!}
    implicit none
    class(starFormationHistoryAdaptive), intent(inout) :: self

    tracksAlphaToIron=self%trackAlphaToIron
    return
  end function adaptiveTracksAlphaToIron
