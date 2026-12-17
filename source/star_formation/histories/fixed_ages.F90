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
  Implements a star formation histories class which records star formation in logarithmically-sized time bins of fixed age and split by metallicity.
  !!}

  use :: Geometry_Lightcones       , only : geometryLightcone
  use :: Cosmology_Functions       , only : cosmologyFunctions
  use :: Stellar_Population_Spectra, only : stellarPopulationSpectraClass
  
  !![
  <starFormationHistory name="starFormationHistoryFixedAges" recursive="yes" docformat="rst">
   <description>
   A star formation histories class which records star formation in logarithmically-sized time bins of fixed age and split by metallicity. The minimum age is specified via the ``[ageMinimum]`` parameter (the maximum age is always the age of the universe), with the number of ages specified via ``[countAges]``. (One additional bin, at age zero, is always added.) This class is intended for use with lightcone output where the lightcone crossing times for each node can be computed in advance. One star formation history is computed for each lightcone crossing.

   The time associated with each bin is the maximum time for which star formation will be accumulated to the bin, with the minimum time corresponding to the value associated with the previous bin (or :math:`t=0` for the first bin).

   The metallicity bins are arranged logarithmically in metallicity with ``[countMetallicities]`` bins between ``[metallicityMinimum]`` and ``[metallicityMaximum]`` (specified in Solar units). Note that the metallicity associated with each bin is the maximum metallicity for that bin, with the minimum metallicity corresponding to the value associated with the previous bin (or zero metallicity for the first bin). Note that a final bin, extending to infinite metallicity, is always added automatically. If ``[countMetallicities]``\ :math:`=0` is set, then the star formation history is not split by metallicity (i.e. a single metallicity bin encompassing all metallicities from zero to infinity is used). Alternatively, specific metallicity bin boundaries can be set via the ``[metallicityBoundaries]`` parameter---a final boundary corresponding to infinity is always added automatically.

   If ``[trackAlphaToIron]``\ :math:`=`\ ``true``, the :math:`[\alpha/\mathrm{Fe}]` of the fuel from which stars form is also
   tracked, as described for :galacticus-class:`starFormationHistoryMetallicitySplit`. For each lightcone crossing the
   columns of the sums of mass times :math:`[\alpha/\mathrm{Fe}]` follow those of the masses.
   </description>
  </starFormationHistory>
  !!]
  type, extends(starFormationHistoryClass) :: starFormationHistoryFixedAges
     !!{RST
     A star formation histories class which records star formation split by metallicity.
     !!}
     private
     class           (geometryLightconeClass       ), pointer                   :: geometryLightcone_        => null()
     class           (cosmologyFunctionsClass      ), pointer                   :: cosmologyFunctions_       => null()
     class           (stellarPopulationSpectraClass), pointer                   :: stellarPopulationSpectra_ => null()
     logical                                                                    :: trackAlphaToIron
     double precision                                                           :: ageMinimum                         , ageMaximum        , &
          &                                                                        metallicityMaximum                 , metallicityMinimum, &
          &                                                                        massScaleAbsolute
     integer         (c_size_t                     )                            :: countAges                          , countMetallicities
     integer                                                                    :: timesCrossingID                    , countRetain       , &
          &                                                                        createdInID
     integer         (kind_int8                    )                            :: uniqueIDPrevious
     double precision                                                           :: timePrevious
     double precision                               , allocatable, dimension(:) :: metallicityTable
   contains
     !![
     <methods docformat="rst">
       <method description="Return the number of columns in the history of each lightcone crossing." method="countColumns" />
     </methods>
     !!]
     final     ::                          fixedAgesDestructor
     procedure :: create                => fixedAgesCreate
     procedure :: update                => fixedAgesUpdate
     procedure :: move                  => fixedAgesMove
     procedure :: rate                  => fixedAgesRate
     procedure :: scales                => fixedAgesScales
     procedure :: times                 => fixedAgesTimes
     procedure :: timeNext              => fixedAgesTimeNext
     procedure :: masses                => fixedAgesMasses
     procedure :: reconstruct           => fixedAgesReconstruct
     procedure :: metallicityBoundaries => fixedAgesMetallicityBoundaries
     procedure :: ageDistribution       => fixedAgesAgeDistribution
     procedure :: descriptor            => fixedAgesDescriptor
     procedure :: massesAlphaToIron     => fixedAgesMassesAlphaToIron
     procedure :: tracksAlphaToIron     => fixedAgesTracksAlphaToIron
     procedure :: countColumns          => fixedAgesCountColumns
  end type starFormationHistoryFixedAges

  interface starFormationHistoryFixedAges
     !!{RST
     Constructors for the :galacticus-class:`starFormationHistoryFixedAges` star formation history class.
     !!}
     module procedure fixedAgesConstructorParameters
     module procedure fixedAgesConstructorInternal
  end interface starFormationHistoryFixedAges

  ! Effective infinite metallicity.
  double precision, parameter :: metallicityInfinite=huge(1.0d0)

contains

  recursive function fixedAgesConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`starFormationHistoryFixedAges` star formation history class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (starFormationHistoryFixedAges), target                     :: self
    type            (inputParameters              ), intent(inout), target      :: parameters
    class           (geometryLightconeClass       )               , pointer     :: geometryLightcone_
    class           (cosmologyFunctionsClass      )               , pointer     :: cosmologyFunctions_
    class           (stellarPopulationSpectraClass)               , pointer     :: stellarPopulationSpectra_
    double precision                               , dimension(:) , allocatable :: metallicityBoundaries
    logical                                                                     :: trackAlphaToIron
    double precision                                                            :: metallicityMinimum       , metallicityMaximum, &
         &                                                                         ageMinimum               , massScaleAbsolute
    integer         (c_size_t)                                                  :: countMetallicities       , countAges

    !![
    <objectBuilder class="geometryLightcone"  name="geometryLightcone_"  source="parameters"/>
    <objectBuilder class="cosmologyFunctions" name="cosmologyFunctions_" source="parameters"/>
    <inputParameter docformat="rst">
      <name>ageMinimum</name>
      <defaultValue>0.01d0</defaultValue>
      <description>
      The minimum age to use in tabulations of star formation histories [Gyr].
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>countAges</name>
      <defaultValue>10_c_size_t</defaultValue>
      <description>
      The maximum number of ages to track in any star formation history.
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
    <conditionalCall>
     <call>self=starFormationHistoryFixedAges(cosmologyFunctions_,geometryLightcone_,ageMinimum,countAges,massScaleAbsolute{conditions})</call>
     <argument name="metallicityBoundaries"     value="metallicityBoundaries"     condition="     parameters%isPresent('metallicityBoundaries')"/>
     <argument name="countMetallicities"        value="countMetallicities"        condition=".not.parameters%isPresent('metallicityBoundaries')"/>
     <argument name="metallicityMinimum"        value="metallicityMinimum"        condition=".not.parameters%isPresent('metallicityBoundaries')"/>
     <argument name="metallicityMaximum"        value="metallicityMaximum"        condition=".not.parameters%isPresent('metallicityBoundaries')"/>
     <argument name="stellarPopulationSpectra_" value="stellarPopulationSpectra_" condition="trackAlphaToIron"                                  />
    </conditionalCall>
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"/>
    <objectDestructor name="geometryLightcone_" />
    !!]
    if (associated(stellarPopulationSpectra_)) then
       !![
       <objectDestructor name="stellarPopulationSpectra_"/>
       !!]
    end if
    return
  end function fixedAgesConstructorParameters

  recursive function fixedAgesConstructorInternal(cosmologyFunctions_,geometryLightcone_,ageMinimum,countAges,massScaleAbsolute,metallicityBoundaries,countMetallicities,metallicityMinimum,metallicityMaximum,stellarPopulationSpectra_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`starFormationHistoryFixedAges` star formation history class. If
    ``stellarPopulationSpectra_`` is given, :math:`[\alpha/\mathrm{Fe}]` is tracked, as found by that object.
    !!}
    use :: Error                     , only : Error_Report
    use :: Display                   , only : displayGreen         , displayReset
    use :: Galactic_Structure_Options, only : componentTypeMax     , componentTypeMin
    use :: Geometry_Lightcones       , only : geometryLightconeNull
    use :: ISO_Varying_String        , only : varying_string       , assignment(=)       , operator(//)
    use :: Numerical_Ranges          , only : Make_Range           , rangeTypeLogarithmic
    implicit none
    type            (starFormationHistoryFixedAges)                                        :: self
    double precision                               , intent(in   ), dimension(:), optional :: metallicityBoundaries
    double precision                               , intent(in   )              , optional :: metallicityMinimum       , metallicityMaximum
    double precision                               , intent(in   )                         :: ageMinimum               , massScaleAbsolute
    integer         (c_size_t                     ), intent(in   )                         :: countAges
    integer         (c_size_t                     ), intent(in   )              , optional :: countMetallicities
    class           (cosmologyFunctionsClass      ), intent(in   ), target                 :: cosmologyFunctions_
    class           (geometryLightconeClass       ), intent(in   ), target                 :: geometryLightcone_
    class           (stellarPopulationSpectraClass), intent(in   ), target      , optional :: stellarPopulationSpectra_
    type            (varying_string               )                                        :: message
    
    !![
    <constructorAssign variables="ageMinimum, countAges, metallicityMinimum, metallicityMaximum, countMetallicities, massScaleAbsolute, *cosmologyFunctions_, *geometryLightcone_, *stellarPopulationSpectra_"/>
    !!]

    self%trackAlphaToIron=present(stellarPopulationSpectra_)

    ! Validate the lightcone geometry. This class tabulates star formation histories on a grid of ages measured back from each
    ! lightcone crossing of the node, so it can not be used without a lightcone.
    select type (geometryLightcone_)
    class is (geometryLightconeNull)
       message=                                             "the `starFormationHistoryFixedAges` class requires a lightcone geometry"        //char(10)// &
            &  displayGreen()//"    HELP:"//displayReset()//" this class is intended for use with lightcone output, but you have no"         //char(10)// &
            &                                               "          lightcone geometry configured. Either set a non-null"                 //char(10)// &
            &                                               "          `geometryLightcone`, or - for snapshot output - use a different star" //char(10)// &
            &                                               "          formation history class, such as `adaptive`."
       call Error_Report(message//{introspection:location})
    end select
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
    ! Create a meta-property to store lightcone crossing times.
    !![
    <addMetaProperty component="basic" name="starFormationHistoriesFixedAgeTimesCrossing" id="self%timesCrossingID"                    rank="1" isEvolvable="no" isCreator="yes"/>
    <addMetaProperty component="basic" name="starFormationHistoriesFixedAgeCreatedIn"     id="self%createdInID"     type="longInteger" rank="0"                  isCreator="yes"/>
    !!]
    ! Initialize state.
    self%uniqueIDPrevious =-huge(0_kind_int8)
    self%timePrevious     =-huge(0.0d0      )
    ! Set the maximum age.
    self%ageMaximum=self%cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0)
    ! Set recursive properties.
    return
  end function fixedAgesConstructorInternal

  subroutine fixedAgesDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`starFormationHistoryFixedAges` star formation history class.
    !!}
    implicit none
    type(starFormationHistoryFixedAges), intent(inout) :: self

    !![
    <objectDestructor name="self%geometryLightcone_"       />
    <objectDestructor name="self%cosmologyFunctions_"      />
    <objectDestructor name="self%stellarPopulationSpectra_"/>
    !!]
    return
  end subroutine fixedAgesDestructor

  subroutine fixedAgesCreate(self,node,historyStarFormation,timeBegin,timeEnd)
    !!{RST
    Create the history required for storing star formation history.
    !!}
    use :: Display             , only : displayMessage    , displayIndent      , displayUnindent
    use :: Galacticus_Nodes    , only : nodeComponentBasic
    use :: Histories           , only : history
    use :: Error               , only : Error_Report
    use :: ISO_Varying_String  , only : varying_string    , var_str
    use :: String_Handling     , only : operator(//)
    use :: Numerical_Ranges    , only : Make_Range        , rangeTypeLogarithmic
    use :: Numerical_Comparison, only : Values_Agree
    implicit none
    class           (starFormationHistoryFixedAges), intent(inout)              :: self
    type            (treeNode                     ), intent(inout), target      :: node
    type            (history                      ), intent(inout)              :: historyStarFormation
    double precision                               , intent(in   )              :: timeBegin
    double precision                               , intent(in   ), optional    :: timeEnd
    double precision                               , dimension(:) , allocatable :: timesNodeCrossing           , timesNodeCrossingPrevious        , &
         &                                                                         timesNodeCrossingTmp
    double precision                               , dimension(0)               :: timesNodeCrossingNull
    class           (nodeComponentBasic           ), pointer                    :: basic
    double precision                               , parameter                  :: toleranceRelative    =1.0d-6, toleranceAbsolute        =1.0d-9
    double precision                                                            :: timeNodeStart               , timeNodeEnd                      , &
         &                                                                         timeNodeCrossing
    type            (varying_string               )                             :: message
    character       (len=16                       )                             :: label
    integer                                                                     :: i
    !$GLC attributes unused :: timeBegin, timeEnd

    ! Find lightcone crossing times.
    basic                     =>     node %basic()
    timeNodeStart             =  max(basic%time (),self%geometryLightcone_%timeMinimum())
    timeNodeEnd               =                    self%geometryLightcone_%timeMaximum()
    timeNodeCrossing          =  self %geometryLightcone_%timeLightconeCrossing    (node                ,timeNodeStart,timeNodeEnd,timesNodeCrossing)
    timesNodeCrossingPrevious =  basic                   %floatRank1MetaPropertyGet(self%timesCrossingID                                            )
    ! Check for cases where the first crossing time is equal to (or very close to) the current time. These crossing have
    ! already been processed and so can be ignored.
    if (size(timesNodeCrossing) == size(timesNodeCrossingPrevious)+1) then
       if (Values_Agree(timesNodeCrossing(1),basic%time(),absTol=toleranceAbsolute)) then
          ! The first crossing time is equal to the current time.
          call move_alloc(timesNodeCrossing,timesNodeCrossingTmp)
          allocate(timesNodeCrossing(size(timesNodeCrossingTmp)-1))
          if (size(timesNodeCrossing) > 0) timesNodeCrossing=timesNodeCrossingTmp(2:size(timesNodeCrossingTmp))
          deallocate(timesNodeCrossingTmp)
       end if
    end if
    if (size(timesNodeCrossingPrevious) > 0) then
       ! Rounding errors can lead to tiny shifts in crossing times which can (very occasionally) lead to a previously-found
       ! crossing time being missed if the node is now very close to that crossing time. Check for such occurrences here and add
       ! the crossing time back into the list.
       if (size(timesNodeCrossing) == size(timesNodeCrossingPrevious)-1) then
          if (Values_Agree(basic%time(),timesNodeCrossingPrevious(1),absTol=toleranceAbsolute) .and. basic%time() <= timesNodeCrossingPrevious(1)) then
             call move_alloc(timesNodeCrossing,timesNodeCrossingTmp)
             allocate(timesNodeCrossing(size(timesNodeCrossingTmp)+1))
             timesNodeCrossing(1)=timesNodeCrossingPrevious(1)
             if (size(timesNodeCrossingTmp) > 0) timesNodeCrossing(2:size(timesNodeCrossing))=timesNodeCrossingTmp
             deallocate(timesNodeCrossingTmp)
          end if
       end if
       ! Validate consistency in the lightcone crossing times.
       if (size(timesNodeCrossing) /= size(timesNodeCrossingPrevious)) then
          write (label,'(e16.10)') basic%time()
          call displayIndent(var_str("number of crossing times has changed for node ")//node%index()//' at time '//trim(adjustl(label))//' Gyr')
          call displayMessage(var_str('star formation histories created in progenitor ')//basic%longIntegerRank0MetaPropertyGet(self%createdInID))
          call displayMessage("times (new | old) are:")
          do i=1,max(size(timesNodeCrossing),size(timesNodeCrossingPrevious))
             if (i <= size(timesNodeCrossing)) then
                write (label,'(e16.10)') timesNodeCrossing        (i)
                message=         label
             else
                message=         "              "
             end if
             message=message//" | "
             if (i <= size(timesNodeCrossingPrevious)) then
                write (label,'(e16.10)') timesNodeCrossingPrevious(i)
                message=message//label
             else
                message=message//"              "
             end if
             call displayMessage(message)
          end do
          call displayUnindent("")
          call Error_Report("invalid crossing times"//{introspection:location})
       end if
       if (.not.all(Values_Agree(timesNodeCrossing,basic%floatRank1MetaPropertyGet(self%timesCrossingID),relTol=toleranceRelative))) then
          call displayIndent(var_str("crossing times have changed for node ")//node%index())
          call displayMessage(var_str('star formation histories created in progenitor ')//basic%longIntegerRank0MetaPropertyGet(self%createdInID))
          call displayMessage("times (new | old | difference) are:")
          do i=1,size(timesNodeCrossing)
             write (label,'(e16.10)') timesNodeCrossing(i)
             message=         label//" | "
             write (label,'(e16.10)')                          timesNodeCrossingPrevious(i)
             message=message//label//" | "
             write (label,'(e16.10)') abs(timesNodeCrossing(i)-timesNodeCrossingPrevious(i))
             message=message//label
             call displayMessage(message)
          end do
          call displayUnindent("")
          call Error_Report("invalid crossing times"//{introspection:location})
       end if
    end if
    ! Create the star formation histories as needed.
    call basic%longIntegerRank0MetaPropertySet(self%createdInID,node%index())
    if (allocated(timesNodeCrossing)) then
       call basic               %floatRank1MetaPropertySet(self%timesCrossingID,timesNodeCrossing)
       call historyStarFormation%create                   (size(timesNodeCrossing)*int(self%countColumns()),int(self%countAges+1))
       ! Here we set the times relative to t=0. This ensures that times are increasing which is expected by history objects.
       historyStarFormation%time(1:self%countAges  )=-Make_Range(self%ageMaximum,self%ageMinimum,int(self%countAges),rangeTypeLogarithmic)
       historyStarFormation%time(  self%countAges+1)=+0.0d0       
       deallocate(timesNodeCrossing)
    else
       ! No lightcone crossings for this node - store a null set of crossing times.
       call basic               %floatRank1MetaPropertySet(self%timesCrossingID,timesNodeCrossingNull)
       call historyStarFormation%create                   (                   0,                    0)
    end if
    return
  end subroutine fixedAgesCreate

  subroutine fixedAgesRate(self,node,historyStarFormation,abundancesFuel,rateStarFormation)
    !!{RST
    Set the rate the star formation history for ``node``.
    !!}
    use :: Abundances_Structure, only : abundances        , metallicityTypeLinearByMassSolar
    use :: Arrays_Search       , only : searchArray
    use :: Galacticus_Nodes    , only : nodeComponentBasic, treeNode
    use :: Error               , only : Error_Report
    use :: String_Handling     , only : operator(//)
    use :: ISO_Varying_String  , only : operator(//)      , var_str
    implicit none
    class           (starFormationHistoryFixedAges), intent(inout)               :: self
    type            (treeNode                     ), intent(inout)               :: node
    type            (history                      ), intent(inout)               :: historyStarFormation
    type            (abundances                   ), intent(in   )               :: abundancesFuel
    double precision                               , intent(in   )               :: rateStarFormation
    class           (nodeComponentBasic           ), pointer                     :: basic
    double precision                               , allocatable  , dimension(:) :: timesCrossing       , times
    integer         (c_size_t                     )                              :: iHistory            , iMetallicity, &
         &                                                                          countHistories      , i
    double precision                                                             :: fuelMetallicity     , time        , &
         &                                                                          alphaToIron

    ! Check if history exists.
    if (historyStarFormation%exists()) then
       basic => node %basic()
       time  =  basic%time ()
       ! Iterate over all star formation histories being computed.
       countHistories=size(historyStarFormation%data,dim=2)/self%countColumns()
       timesCrossing =basic%floatRank1MetaPropertyGet(self%timesCrossingID)
       if (countHistories /= size(timesCrossing)) then
          block
            type     (varying_string) :: message
            character(len=16        ) :: label
            write (label,'(e16.10)') time
            message=var_str("inconsistent number of star formation histories (")//countHistories//") and lightcone crossing times ("//size(timesCrossing)//") in node "//node%index()//" at time "//trim(adjustl(label))//" Gyr (star formation history was created in progenitor "//basic%longIntegerRank0MetaPropertyGet(self%createdInID)//")"
            call Error_Report(message//{introspection:location})
          end block
       end if
       if (countHistories > 0) then
          allocate(times(self%countAges+1))
          if (self%trackAlphaToIron) then
             alphaToIron=self%stellarPopulationSpectra_%alphaToIron(abundancesFuel)
          else
             alphaToIron=0.0d0
          end if
          do i=1,countHistories
             ! Find the times corresponding to this star formation history. Note that the times stored in the history object are
             ! relative to t=0, so we increment them by the actual crossing time.
             times=timesCrossing(i)+historyStarFormation%time
             ! Find the point in the table at which to accumulate the star formation rate.
             if (time <= times(1)) then
                iHistory=1
             else
                iHistory=searchArray(times,time)+1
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
             historyStarFormation%data(iHistory,(i-1)*self%countColumns()+iMetallicity)=rateStarFormation
             ! Accumulate the rate times [α/Fe] to the corresponding column of the second set.
             if (self%trackAlphaToIron)                                                                                                     &
                  & historyStarFormation%data(iHistory,(i-1)*self%countColumns()+self%countMetallicities+1+iMetallicity)=+rateStarFormation &
                  &                                                                                                      *alphaToIron
          end do
       end if
    end if
    return
  end subroutine fixedAgesRate

  subroutine fixedAgesUpdate(self,node,indexOutput,historyStarFormation)
    !!{RST
    Update the star formation history after outputting.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic
    implicit none
    class           (starFormationHistoryFixedAges), intent(inout)              :: self
    type            (treeNode                     ), intent(inout), target      :: node
    integer         (c_size_t                     ), intent(in   )              :: indexOutput
    type            (history                      ), intent(inout)              :: historyStarFormation
    double precision                               , dimension(:) , allocatable :: timesNodeCrossing          , timesNodeCrossingFuture
    class           (nodeComponentBasic           )               , pointer     :: basic
    double precision                               , parameter                  :: toleranceRelative   =1.0d-6
    type            (history                      )                             :: newHistory
    !$GLC attributes unused :: node

    ! Determine if this is a new update.
    basic => node%basic()
    if     (                                           &
         &   node %uniqueID() /= self%uniqueIDPrevious &
         &  .or.                                       &
         &   basic%time    () /= self%timePrevious     &
         & ) then
       self%uniqueIDPrevious=node %uniqueID()
       self%timePrevious    =basic%time    ()
       ! Trim crossing times that are no longer needed. Add some tolerance here as crossing times can differ by tiny amounts due
       ! to numerical precision differences between when these are created for the SFH and when differential evolution finds
       ! lightcone crossings.
       timesNodeCrossing      =basic%floatRank1MetaPropertyGet(self%timesCrossingID)
       timesNodeCrossingFuture=pack(timesNodeCrossing,timesNodeCrossing > basic%time()*(1.0d0+toleranceRelative))
       self%countRetain       =size(timesNodeCrossingFuture)
       call basic%floatRank1MetaPropertySet(self%timesCrossingID,timesNodeCrossingFuture)
    end if
    if (historyStarFormation%exists()) then
       if (self%countRetain > 0) then
          ! Retain the required number of histories, discarding the rest,
          call newHistory%create(self%countRetain*int(self%countColumns()),int(self%countAges+1))
          newHistory%rangeType=historyStarFormation%rangeType
          newHistory%time     =historyStarFormation%time
          newHistory%data     =historyStarFormation%data(:,size(historyStarFormation%data,dim=2)-self%countRetain*self%countColumns()+1:size(historyStarFormation%data,dim=2))
          call historyStarFormation%destroy()
          historyStarFormation=newHistory
          call newHistory          %destroy()
       else
          ! No histories to be retained - simply destroy the history.
          call historyStarFormation%destroy()
       end if
    end if
    return
  end subroutine fixedAgesUpdate

  subroutine fixedAgesMove(self,node1,node2,starFormationHistory1,starFormationHistory2)
    !!{RST
    Move one history into another.
    !!}
    use :: Galacticus_Nodes    , only : nodeComponentBasic
    use :: ISO_Varying_String  , only : varying_string    , var_str      , operator(//)
    use :: String_Handling     , only : operator(//)
    use :: Numerical_Comparison, only : Values_Agree
    use :: Error               , only : Error_Report
    use :: Display             , only : displayMessage    , displayIndent, displayUnindent
    implicit none
    class           (starFormationHistoryFixedAges), intent(inout)              :: self
    type            (treeNode                     ), intent(inout)              :: node1                       , node2
    type            (history                      ), intent(inout)              :: starFormationHistory1       , starFormationHistory2
    class           (nodeComponentBasic           )               , pointer     :: basic1                      , basic2
    double precision                               , dimension(:) , allocatable :: timesNodeCrossing1          , timesNodeCrossing2
    double precision                               , parameter                  :: toleranceRelative    =1.0d-6
    type            (varying_string               )                             :: message
    character       (len=12                       )                             :: label
    integer                                                                     :: i

    ! Extract and validate crossing times.
    basic1             => node1 %basic                    (                    )
    basic2             => node2 %basic                    (                    )
    timesNodeCrossing1 =  basic1%floatRank1MetaPropertyGet(self%timesCrossingID)
    timesNodeCrossing2 =  basic2%floatRank1MetaPropertyGet(self%timesCrossingID)
    ! If there are no histories to move, we can simply return.
    if (size(timesNodeCrossing2) == 0) return
    ! Validate histories.
    if (size(timesNodeCrossing1) == 0) then
       ! If crossing times exist in the moved star formation history, but not in the history to which it is moved, we must
       ! establish them now.
       if (size(timesNodeCrossing2) > 0) call basic1%floatRank1MetaPropertySet(self%timesCrossingID,timesNodeCrossing2)
    else
       ! Check that crossing times agree.
       if (size(timesNodeCrossing1) /= size(timesNodeCrossing2)) then
          message=var_str('number of crossing times differs in merging nodes ')//node1%index()//" ("//size(timesNodeCrossing1)//") and "//node2%index()//" ("//size(timesNodeCrossing2)//")"
          call displayIndent(message)
          write (label,'(e12.6)') basic1%time()
          message='nodes exist at times '//trim(adjustl(label))//' Gyr and '
          write (label,'(e12.6)') basic2%time()
          message=message//trim(adjustl(label))//' Gyr'
          call displayMessage(message)
          call displayMessage(var_str('star formation histories created in progenitors ')//basic1%longIntegerRank0MetaPropertyGet(self%createdInID)//' and '//basic2%longIntegerRank0MetaPropertyGet(self%createdInID))
          call displayMessage("times (target | mergee) are:")
          do i=1,max(size(timesNodeCrossing1),size(timesNodeCrossing2))
             if (i <= size(timesNodeCrossing1)) then
                write (label,'(e12.6)') timesNodeCrossing1(i)
             else
                label=repeat(" ",12)
             end if
             message=         label//" | "
             if (i <= size(timesNodeCrossing2)) then
                write (label,'(e12.6)') timesNodeCrossing2(i)
             else
                label=repeat(" ",12)
             end if
             message=message//label
             call displayMessage(message)
          end do
          call displayUnindent("")
          call Error_Report("invalid crossing times"//{introspection:location})
       else if (.not.all(Values_Agree(timesNodeCrossing1,timesNodeCrossing2,relTol=toleranceRelative))) then
          call displayIndent(var_str('crossing times differ in merging nodes ')//node1%index()//" and "//node2%index())
          write (label,'(e12.6)') basic1%time()
          message='nodes exist at times '//trim(adjustl(label))//' Gyr and '
          write (label,'(e12.6)') basic2%time()
          message=message//trim(adjustl(label))//' Gyr'
          call displayMessage(message)
          call displayMessage(var_str('star formation histories created in progenitors ')//basic1%longIntegerRank0MetaPropertyGet(self%createdInID)//' and '//basic2%longIntegerRank0MetaPropertyGet(self%createdInID))
          call displayMessage("times (target | mergee | difference) are:")
          do i=1,size(timesNodeCrossing1)
             write (label,'(e12.6)') timesNodeCrossing1(i)
             message=         label//" | "
             write (label,'(e12.6)')                           timesNodeCrossing2(i)
             message=message//label//" | "
             write (label,'(e12.6)') abs(timesNodeCrossing1(i)-timesNodeCrossing2(i))
             message=message//label
             call displayMessage(message)
          end do
          call displayUnindent("")
          call Error_Report("invalid crossing times"//{introspection:location})
       end if
    end if
    call starFormationHistory1%increment(starFormationHistory2,autoExtend=.true.)
    call starFormationHistory2%reset    (                                       )
    return
  end subroutine fixedAgesMove
  
  subroutine fixedAgesScales(self,historyStarFormation,node,massStellar,massGas,abundancesStellar)
    !!{RST
    Set the scalings for error control on the absolute values of star formation histories.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic
    implicit none
    class           (starFormationHistoryFixedAges), intent(inout)               :: self
    double precision                               , intent(in   )               :: massStellar                  , massGas
    type            (abundances                   ), intent(in   )               :: abundancesStellar
    type            (history                      ), intent(inout)               :: historyStarFormation
    type            (treeNode                     ), intent(inout)               :: node
    class           (nodeComponentBasic           ), pointer                     :: basic
    double precision                               , allocatable  , dimension(:) :: timeSteps                    , timesCrossing
    integer         (c_size_t                     )                              :: i                            , j
    double precision                               , parameter                   :: scaleAlphaToIronFactor=1.0d10
    !$GLC attributes unused :: abundancesStellar

    ! Call the recursive copy if needed.
    if (.not.historyStarFormation%exists()) return
    ! Get the set of crossing times for this node.
    basic         => node %basic                    (                    )
    timesCrossing =  basic%floatRank1MetaPropertyGet(self%timesCrossingID)
    ! Compute suitable scales for all star formation history bins.
    call historyStarFormation%timeSteps(timeSteps)
    ! The first bin spans all times up to the earliest time of the grid (which is relative to the crossing time). The "time step"
    ! for this bin is therefore just that earliest time, which is negative. As that bin covers only times before the Big Bang it
    ! always holds zero mass, but we use the magnitude of its time step so that its scale is positive.
    timeSteps(1)=abs(timeSteps(1))
    if (size(timesCrossing) > 0) then
       do i=1,size(timesCrossing)
          do j=1,self%countColumns()
             ! The scale is set to a representative stellar mass scale multiplied by the fraction of the total history time in
             ! each time bin.
             historyStarFormation%data(:,(i-1)*self%countColumns()+j)=+max(massStellar+massGas,self%massScaleAbsolute) &
                  &                                                   *timeSteps                                       &
                  &                                                   /timesCrossing(i)
             ! The sums of mass times [α/Fe], if tracked, are given scales larger by a factor so large that they never limit
             ! the size of ODE steps. Tracking [α/Fe] therefore does not change the steps taken, and so does not change the
             ! evolution of any other property. The sums are integrated over the same steps as the masses, which they closely
             ! follow (as [α/Fe] changes only slowly).
             if (j > self%countMetallicities+1)                                                                                        &
                  & historyStarFormation%data(:,(i-1)*self%countColumns()+j)=+scaleAlphaToIronFactor                                   &
                  &                                                          *historyStarFormation%data(:,(i-1)*self%countColumns()+j)
          end do
       end do
    end if
    deallocate(timeSteps)
    return
  end subroutine fixedAgesScales
  
  function fixedAgesMetallicityBoundaries(self)
    !!{RST
    Return the boundaries of the metallicities used in this tabulation.
    !!}
    implicit none
    double precision                               , allocatable  , dimension(:) :: fixedAgesMetallicityBoundaries
    class           (starFormationHistoryFixedAges), intent(inout)               :: self

    ! Return our table of metallicities.
    allocate(fixedAgesMetallicityBoundaries(0:size(self%metallicityTable)-1))
    fixedAgesMetallicityBoundaries(0:size(self%metallicityTable)-1)=self%metallicityTable(1:size(self%metallicityTable))
    return
  end function fixedAgesMetallicityBoundaries

  function fixedAgesTimes(self,node,indexOutput,starFormationHistory,allowTruncation,timeStart) result(times)
    !!{RST
    Return the times used in this tabulation.
    !!}
    use :: Galacticus_Nodes    , only : nodeComponentBasic
    use :: Geometry_Lightcones , only : geometryLightconeNull
    use :: Error               , only : Error_Report
    use :: Display             , only : displayGreen      , displayReset
    use :: Numerical_Comparison, only : Values_Agree
    use :: ISO_Varying_String  , only : varying_string    , assignment(=), operator(//)
    use :: String_Handling     , only : operator(//)
    implicit none
    double precision                               , allocatable  , dimension(:) :: times
    class           (starFormationHistoryFixedAges), intent(inout)               :: self
    type            (treeNode                     ), intent(inout), optional     :: node
    integer         (c_size_t                     ), intent(in   ), optional     :: indexOutput
    type            (history                      ), intent(in   ), optional     :: starFormationHistory
    logical                                        , intent(in   ), optional     :: allowTruncation
    double precision                               , intent(  out), optional     :: timeStart
    double precision                               , allocatable  , dimension(:) :: timesCrossing       , times_
    class           (nodeComponentBasic           ), pointer                     :: basic
    type            (varying_string               )                              :: message
    character       (len=16                       )                              :: label
    !![
    <optionalArgument name="allowTruncation" defaultsTo=".false."/>
    !!]
    
    ! Check that the current time matches the next tabulated time.
    basic         => node %basic                    (                    )
    timesCrossing =  basic%floatRank1MetaPropertyGet(self%timesCrossingID)
    if (size(timesCrossing) == 0) then
       message=                                            "no lightcone crossing times found"                                                   //char(10)// &
            & displayGreen()//"    HELP:"//displayReset()//" the `starFormationHistoryFixedAges` class is intended for use with lightcone output"
       select type (geometryLightcone_ => self%geometryLightcone_)
       class is (geometryLightconeNull)
          message=message//","//char(10)//"          but you have no lightcone geometry configured."
       class default
          message=message//"."
       end select
       message=message//char(10)//"          Consider using a different star formation history class."
       call Error_Report(message//{introspection:location})
    end if
    if (.not.Values_Agree(basic%time(),timesCrossing(1),relTol=1.0d-6)) then
       write (label,'(e16.10)') basic%time         ( )
       message="time ("//label//") "
       write (label,'(e16.10)')       timesCrossing(1)
       message=message//"does not match expected time ("//label//") for node "//node%index()//" (star formation history created in progenitor "//basic%longIntegerRank0MetaPropertyGet(self%createdInID)//")"
       call Error_Report(message//{introspection:location})
    end if
    ! Set the times for this output. Note that the times stored in the history object are relative to t=0, so we increment them by
    ! the actual crossing time.
    if (allowTruncation_) then
       ! Truncation is allowed - return only the masses for times that are greater than zero. (Since we use a fixed grid of ages
       ! it is possible to have negative times.)
       allocate(times_(self%countAges+1))
       times_=timesCrossing(1)+starFormationHistory%time
       times=pack(times_,times_ > 0.0d0)
    else
       ! Truncation is not allowed - return all times.
       allocate(times(self%countAges+1))
       times=timesCrossing(1)+starFormationHistory%time
    end if
    ! Set the start time.
    if (present(timeStart))                 &
         & timeStart=+     timesCrossing(1) &
         &           -self%ageMaximum
    return
  end function fixedAgesTimes

  double precision function fixedAgesTimeNext(self,node,starFormationHistory) result(timeNext)
    !!{RST
    Return the next tabulation time boundary across all histories.
    !!}
    use, intrinsic :: ISO_C_Binding   , only : c_size_t
    use            :: Galacticus_Nodes, only : nodeComponentBasic
    use            :: Arrays_Search   , only : searchArray
    implicit none
    class           (starFormationHistoryFixedAges), intent(inout)               :: self
    type            (treeNode                     ), intent(inout)               :: node
    type            (history                      ), intent(in   )               :: starFormationHistory
    double precision                               , allocatable  , dimension(:) :: timesCrossing
    class           (nodeComponentBasic           ), pointer                     :: basic
    integer         (c_size_t                     )                              :: i                   , j

    ! Find the next boundary time across all histories.
    basic         => node %basic                    (                    )
    timesCrossing =  basic%floatRank1MetaPropertyGet(self%timesCrossingID)
    timeNext      =  huge(0.0d0)
    do i=1,size(timesCrossing)
       j=searchArray(starFormationHistory%time,basic%time()-timesCrossing(i))
       if     (                                                                 &
            &   basic%time() >= starFormationHistory%time(j+1)+timesCrossing(i) &
            &  .and.                                                            &
            &   j+1          <  size(starFormationHistory%time)                 &
            & ) j=j+1
       timeNext=min(timeNext,starFormationHistory%time(j+1)+timesCrossing(i))
    end do
    return
  end function fixedAgesTimeNext

  function fixedAgesMasses(self,node,starFormationHistory,allowTruncation) result(masses)
    !!{RST
    Return the times used in this tabulation.
    !!}
    use :: Galacticus_Nodes    , only : nodeComponentBasic
    use :: Geometry_Lightcones , only : geometryLightconeNull
    use :: Error               , only : Error_Report
    use :: Display             , only : displayGreen      , displayReset
    use :: Numerical_Comparison, only : Values_Agree
    use :: ISO_Varying_String  , only : varying_string    , assignment(=), operator(//)
    use :: String_Handling     , only : operator(//)
    implicit none
    double precision                               , allocatable  , dimension(:,:) :: masses
    class           (starFormationHistoryFixedAges), intent(inout)                 :: self
    type            (treeNode                     ), intent(inout)                 :: node
    type            (history                      ), intent(in   )                 :: starFormationHistory
    logical                                        , intent(in   ), optional       :: allowTruncation
    double precision                               , allocatable  , dimension(:  ) :: timesCrossing       , times_
    class           (nodeComponentBasic           ), pointer                       :: basic
    type            (varying_string               )                                :: message
    character       (len=16                       )                                :: label
    !![
    <optionalArgument name="allowTruncation" defaultsTo=".false."/>
    !!]
    
    ! Check that the current time matches the next tabulated time.
    basic         => node %basic                    (                    )
    timesCrossing =  basic%floatRank1MetaPropertyGet(self%timesCrossingID)
    if (size(timesCrossing) == 0) then
       message=                                            "no lightcone crossing times found"                                                   //char(10)// &
            & displayGreen()//"    HELP:"//displayReset()//" the `starFormationHistoryFixedAges` class is intended for use with lightcone output"
       select type (geometryLightcone_ => self%geometryLightcone_)
       class is (geometryLightconeNull)
          message=message//","//char(10)//"          but you have no lightcone geometry configured."
       class default
          message=message//"."
       end select
       message=message//char(10)//"          Consider using a different star formation history class."
       call Error_Report(message//{introspection:location})
    end if
    if (.not.Values_Agree(basic%time(),timesCrossing(1),relTol=1.0d-6)) then
       write (label,'(e16.10)') basic%time         ( )
       message="time ("//label//") "
       write (label,'(e16.10)')       timesCrossing(1)
       message=message//"does not match expected time ("//label//") for node "//node%index()//" (star formation history created in progenitor "//basic%longIntegerRank0MetaPropertyGet(self%createdInID)//")"
       call Error_Report(message//{introspection:location})
    end if
    ! Set the times for this output. Note that the times stored in the history object are relative to t=0, so we increment them by
    ! the actual crossing time.
    if (allowTruncation_) then
       ! Truncation is allowed - return only the times that are greater than zero. (Since we use a fixed grid of ages it is
       ! possible to have negative times.)
       allocate(times_(self%countAges+1))
       times_=timesCrossing(1)+starFormationHistory%time
       masses=reshape(pack(starFormationHistory%data(:,1:self%countMetallicities+1),spread(times_ > 0.0d0,dim=2,nCopies=self%countMetallicities+1)),[count(times_ > 0.0d0,kind=c_size_t),self%countMetallicities+1_c_size_t])
    else
       ! Truncation is not allowed - return all masses.
       allocate(masses(self%countAges+1,self%countMetallicities+1))
       masses=starFormationHistory%data(:,1:self%countMetallicities+1)
    end if
    return
  end function fixedAgesMasses

  subroutine fixedAgesReconstruct(self,node,historyStarFormation,times,masses,massesAlphaToIron)
    !!{RST
    Reconstruct the star formation history of a component of ``node`` from the ``times`` and ``masses`` previously output for
    it. The node is taken to be at the lightcone crossing for which those were output, so the (single) crossing time is the time
    of the node, and the times stored in the history are the output times relative to it. If :math:`[\alpha/\mathrm{Fe}]` is
    tracked, ``massesAlphaToIron`` must be given.
    !!}
    use :: Error               , only : Error_Report
    use :: Galacticus_Nodes    , only : nodeComponentBasic
    use :: Numerical_Comparison, only : Values_Agree
    use :: Numerical_Ranges    , only : Make_Range        , rangeTypeLogarithmic
    implicit none
    class           (starFormationHistoryFixedAges), intent(inout)                           :: self
    type            (treeNode                     ), intent(inout), target                   :: node
    type            (history                      ), intent(inout)                           :: historyStarFormation
    double precision                               , intent(in   ), dimension(:  )           :: times
    double precision                               , intent(in   ), dimension(:,:)           :: masses
    double precision                               , intent(in   ), dimension(:,:), optional :: massesAlphaToIron
    class           (nodeComponentBasic           ), pointer                                 :: basic
    integer         (c_size_t                     )                                          :: countTimes          , indexOffset
    character       (len=*                        ), parameter                               :: messageMismatch='the star formation history which was output does not match the ages and metallicities of this class — the same `starFormationHistory` parameters and cosmology as were used to generate the output must be used'

    basic => node%basic()
    ! The node is at its (sole) lightcone crossing.
    call basic%longIntegerRank0MetaPropertySet(self%createdInID    , node %index())
    call basic%floatRank1MetaPropertySet      (self%timesCrossingID,[basic%time ()])
    ! With no star formation history output for this component there is nothing to reconstruct.
    countTimes=size(times,kind=c_size_t)
    if (countTimes == 0_c_size_t) return
    if     (                                                 &
         &   countTimes         >  self%countAges         +1 &
         &  .or.                                             &
         &   size(masses,dim=1) /=      countTimes           &
         &  .or.                                             &
         &   size(masses,dim=2) /= self%countMetallicities+1 &
         & ) call Error_Report(messageMismatch//{introspection:location})
    if (self%trackAlphaToIron) then
       if (.not.present(massesAlphaToIron)) &
            & call Error_Report('[α/Fe] is tracked, but no sums of mass times [α/Fe] were output with the star formation history — the output must be made with the same `starFormationHistory` parameters'//{introspection:location})
       if (any(shape(massesAlphaToIron) /= shape(masses))) call Error_Report(messageMismatch//{introspection:location})
    end if
    call historyStarFormation%create(int(self%countColumns()),int(self%countAges+1))
    ! Times in the history are stored relative to the crossing time, on the fixed grid of ages of this class.
    historyStarFormation%time(1:self%countAges  )=-Make_Range(self%ageMaximum,self%ageMinimum,int(self%countAges),rangeTypeLogarithmic)
    historyStarFormation%time(  self%countAges+1)=+0.0d0
    ! Only times after the beginning of the universe are output, so those output correspond to the latest times of the grid.
    ! Stars can not have formed at the earlier times, so the mass at those times is zero.
    indexOffset=self%countAges+1-countTimes
    if (.not.all(Values_Agree(times,basic%time()+historyStarFormation%time(indexOffset+1:self%countAges+1),absTol=1.0d-6*basic%time()))) &
         & call Error_Report(messageMismatch//{introspection:location})
    historyStarFormation       %data                                                                                        =0.0d0
    historyStarFormation       %data(indexOffset+1:self%countAges+1,                        1:   self%countMetallicities+1 )=masses
    if (self%trackAlphaToIron)                                                                                                                 &
         & historyStarFormation%data(indexOffset+1:self%countAges+1,self%countMetallicities+2:2*(self%countMetallicities+1))=massesAlphaToIron
    return
  end subroutine fixedAgesReconstruct

  function fixedAgesAgeDistribution(self) result(ageDistribution)
    !!{RST
    Indicate that star formation history ages are fixed globally.
    !!}
    implicit none
    type (enumerationStarFormationHistoryAgesType)                :: ageDistribution
    class(starFormationHistoryFixedAges          ), intent(inout) :: self

    ageDistribution=starFormationHistoryAgesFixed
    return
  end function fixedAgesAgeDistribution

  subroutine fixedAgesDescriptor(self,descriptor,includeClass,includeFileModificationTimes,parameterName)
    !!{RST
    Return an input parameter list descriptor which could be used to recreate this object.
    !!}
    use :: Input_Parameters  , only : inputParameters, descriptorParameterName
    use :: ISO_Varying_String, only : assignment(=)  , char                   , operator(//)
    implicit    none
    class    (starFormationHistoryFixedAges), intent(inout)           :: self
    type     (inputParameters              ), intent(inout)           :: descriptor
    logical                                 , intent(in   ), optional :: includeClass              , includeFileModificationTimes
    character(len=*                        ), intent(in   ), optional :: parameterName
    character(len=18                       )                          :: parameterLabel
    type     (inputParameters              )                          :: parameters
    integer                                                           :: i
    type     (varying_string               )                          :: metallicityBoundariesLabel

    if (.not.present(includeClass).or.includeClass) call descriptor%addParameter(descriptorParameterName('starFormationHistory',parameterName),'fixedAges')
    parameters=descriptor%subparameters(descriptorParameterName('starFormationHistory',parameterName))
    write (parameterLabel,'(e17.10)') self%ageMinimum
    call parameters%addParameter('ageMinimum'       ,trim(adjustl(parameterLabel)))
    write (parameterLabel,'(i17)   ') self%countAges
    call parameters%addParameter('countAges'        ,trim(adjustl(parameterLabel)))
    write (parameterLabel,'(e17.10)') self%massScaleAbsolute
    call parameters%addParameter('massScaleAbsolute',trim(adjustl(parameterLabel)))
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
    call self%geometryLightcone_ %descriptor(parameters,includeClass,includeFileModificationTimes)
    call self%cosmologyFunctions_%descriptor(parameters,includeClass,includeFileModificationTimes)
    return
  end subroutine fixedAgesDescriptor

  integer(c_size_t) function fixedAgesCountColumns(self) result(countColumns)
    !!{RST
    Return the number of columns in the history of each lightcone crossing: one per metallicity bin, and, if
    :math:`[\alpha/\mathrm{Fe}]` is tracked, a second set of the same number.
    !!}
    implicit none
    class(starFormationHistoryFixedAges), intent(inout) :: self

    countColumns=self%countMetallicities+1_c_size_t
    if (self%trackAlphaToIron) countColumns=2_c_size_t*countColumns
    return
  end function fixedAgesCountColumns

  function fixedAgesMassesAlphaToIron(self,node,starFormationHistory,allowTruncation) result(massesAlphaToIron)
    !!{RST
    Return the sums of mass times :math:`[\alpha/\mathrm{Fe}]` of stars formed in each bin of the history of the current
    lightcone crossing, with the same (optional) truncation as ``masses``.
    !!}
    use :: Error, only : Error_Report
    implicit none
    double precision                               , allocatable  , dimension(:,:) :: massesAlphaToIron
    class           (starFormationHistoryFixedAges), intent(inout)                 :: self
    type            (treeNode                     ), intent(inout)                 :: node
    type            (history                      ), intent(in   )                 :: starFormationHistory
    logical                                        , intent(in   ), optional       :: allowTruncation
    type            (history                      )                                :: historyAlphaToIron

    if (.not.self%trackAlphaToIron) call Error_Report('[α/Fe] is not tracked - set [trackAlphaToIron]=true'//{introspection:location})
    ! Build a history whose mass columns are the sums of mass times [α/Fe], and apply the `masses` method to it, so that the
    ! same validation and truncation are applied.
    historyAlphaToIron     =starFormationHistory
    historyAlphaToIron%data=starFormationHistory%data(:,self%countMetallicities+2:2*(self%countMetallicities+1))
    massesAlphaToIron      =self%masses(node,historyAlphaToIron,allowTruncation)
    call historyAlphaToIron%destroy()
    return
  end function fixedAgesMassesAlphaToIron

  logical function fixedAgesTracksAlphaToIron(self) result(tracksAlphaToIron)
    !!{RST
    Return true if :math:`[\alpha/\mathrm{Fe}]` is tracked.
    !!}
    implicit none
    class(starFormationHistoryFixedAges), intent(inout) :: self

    tracksAlphaToIron=self%trackAlphaToIron
    return
  end function fixedAgesTracksAlphaToIron
