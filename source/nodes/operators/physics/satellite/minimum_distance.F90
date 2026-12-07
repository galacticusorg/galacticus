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
  Implements a node operator class that tracks the minimum distance from the center that a satellite has ever reached in its current host halo.
  !!}

  !![
  <enumeration docformat="rst">
   <name>relativeTo</name>
   <description>
   Options for which host halo to compute the minimum distance to.
   </description>
   <encodeFunction>yes</encodeFunction>
   <validator>yes</validator>
   <visibility>public</visibility>
   <entry label="immediateHost"/>
   <entry label="isolatedHost" />
  </enumeration>
  !!]

  !![
  <nodeOperator name="nodeOperatorSatelliteMinimumDistance" docformat="rst">
    <description>
    A node operator class that tracks the minimum distance from the center that a satellite has ever reached in its current host halo.

    With ``[relativeTo]=immediateHost`` the minimum is reset whenever the satellite moves to a new immediate host. With
    ``[relativeTo]=isolatedHost`` it is reset only when the isolated halo in which the satellite orbits changes: when the
    satellite (or any halo in its hierarchy of hosts) moves to a host in a different isolated halo, when its isolated host
    itself merges into another halo (under a multi-level substructure hierarchy, the satellites of a merging halo remain its
    satellites, but now orbit in a new isolated halo), or when a host in its hierarchy is promoted to be an isolated halo. On
    reset the minimum is set to the current distance from the new isolated host. It is not reset when the satellite moves between
    hosts within the same isolated halo (e.g. by sub-subhalo promotion), but the current distance is then included in the
    minimum.

    The minimum is updated at the end of each step in the evolution of the satellite, so is a lower limit only to the distances at
    those times. For a satellite of a satellite, the distance depends on the positions of its hosts, which may have been evolved
    to different times at that point.
    </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorSatelliteMinimumDistance
     !!{RST
     A node operator class that tracks the minimum distance from the center that a satellite has ever reached in its current host halo.
     !!}
     private
     ! The isolatedHostID meta-property is non-zero once the minimum distance of a satellite is being tracked; zero indicates that
     ! it must be (re)initialized to the current distance when the satellite is next evolved.
     integer                            :: satelliteDistanceMinimumID, isolatedHostID
     type   (enumerationRelativeToType) :: relativeTo
   contains
     !![
     <methods docformat="rst">
       <method method="distanceRelative" description="Compute the distance to the center of the relevant host halo."                                                                                           />
       <method method="satellitesReset"  description="Reset the minimum distances of all satellites (at all levels of the hierarchy) of a node, given the position of that node relative to its isolated host."/>
     </methods>
     !!]
     final     ::                              satelliteMinimumDistanceDestructor
     procedure :: differentialEvolutionPost => satelliteMinimumDistanceDifferentialEvolutionPost
     procedure :: nodesMerge                => satelliteMinimumDistanceNodesMerge
     procedure :: autoHook                  => satelliteMinimumDistanceAutoHook
     procedure :: distanceRelative          => satelliteMinimumDistanceDistanceRelative
     procedure :: satellitesReset           => satelliteMinimumDistanceSatellitesReset
  end type nodeOperatorSatelliteMinimumDistance
  
  interface nodeOperatorSatelliteMinimumDistance
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorSatelliteMinimumDistance` node operator class.
     !!}
     module procedure satelliteMinimumDistanceConstructorParameters
     module procedure satelliteMinimumDistanceConstructorInternal
  end interface nodeOperatorSatelliteMinimumDistance
  
contains

  function satelliteMinimumDistanceConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorSatelliteMinimumDistance` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type(nodeOperatorSatelliteMinimumDistance)                :: self
    type(inputParameters                     ), intent(inout) :: parameters
    type(varying_string                      )                :: relativeTo

    !![
    <inputParameter docformat="rst">
      <name>relativeTo</name>
      <defaultValue>var_str('immediateHost')</defaultValue>
      <description>
      Specifies to which host halo the minimum distance should be referenced. "``immediateHost``" computes the minimum distance to the first host (so, for a sub-subhalo, this would be the subhalo in which it is orbiting). "``isolatedHost``" computes the minimum distance to the final (isolated halo) host.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    self=nodeOperatorSatelliteMinimumDistance(enumerationRelativeToEncode(char(relativeTo),includesPrefix=.false.))
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function satelliteMinimumDistanceConstructorParameters

  function satelliteMinimumDistanceConstructorInternal(relativeTo) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorSatelliteMinimumDistance` node operator class.
    !!}
    implicit none
    type(nodeOperatorSatelliteMinimumDistance)                :: self
    type(enumerationRelativeToType           ), intent(in   ) :: relativeTo
    !![
    <constructorAssign variables="relativeTo"/>
    !!]
    
    !![
    <addMetaProperty component="satellite" name="satelliteDistanceMinimum" id="self%satelliteDistanceMinimumID" isEvolvable="yes"  isCreator="yes"/>
    <addMetaProperty component="satellite" name="isolatedHostID"           id="self%isolatedHostID"             type="longInteger" isCreator="yes"/>
    !!]
    ! Ensure that required methods are supported.
    !![
    <componentPropertyAssert class="satellite" properties="position" require="gettable"/>
    !!]
    return
  end function satelliteMinimumDistanceConstructorInternal

  subroutine satelliteMinimumDistanceAutoHook(self)
    !!{RST
    Attach to various event hooks.
    !!}
    use :: Events_Hooks, only : satelliteHostChangeEvent, satellitePreHostChangeEvent, subhaloPromotionEvent, openMPThreadBindingAtLevel
    implicit none
    class(nodeOperatorSatelliteMinimumDistance), intent(inout) :: self

    call satellitePreHostChangeEvent%attach(self,satellitePreHostChange,openMPThreadBindingAtLevel,label='hierarchy')
    call    satelliteHostChangeEvent%attach(self,satelliteHostChange   ,openMPThreadBindingAtLevel,label='hierarchy')
    call       subhaloPromotionEvent%attach(self,nodeSubhaloPromotion  ,openMPThreadBindingAtLevel,label='hierarchy')
    return
  end subroutine satelliteMinimumDistanceAutoHook

  subroutine satelliteMinimumDistanceDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorSatelliteMinimumDistance` node operator class.
    !!}
    use :: Events_Hooks, only : satelliteHostChangeEvent, satellitePreHostChangeEvent, subhaloPromotionEvent
    implicit none
    type(nodeOperatorSatelliteMinimumDistance), intent(inout) :: self

    if (satellitePreHostChangeEvent%isAttached(self,satellitePreHostChange)) call satellitePreHostChangeEvent%detach(self,satellitePreHostChange)
    if (   satelliteHostChangeEvent%isAttached(self,satelliteHostChange   )) call    satelliteHostChangeEvent%detach(self,satelliteHostChange   )
    if (      subhaloPromotionEvent%isAttached(self,nodeSubhaloPromotion  )) call       subhaloPromotionEvent%detach(self,nodeSubhaloPromotion  )
    return
  end subroutine satelliteMinimumDistanceDestructor

  subroutine satelliteMinimumDistanceNodesMerge(self,node)
    !!{RST
    Update the minimum distance of approach when two nodes merge.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentSatellite
    implicit none
    class(nodeOperatorSatelliteMinimumDistance), intent(inout) :: self
    type (treeNode                            ), intent(inout) :: node
    type (treeNode                            ), pointer       :: nodeIsolated
    class(nodeComponentSatellite              ), pointer       :: satellite

    satellite    => node%satellite     ()
    nodeIsolated => node%isolatedParent()
    call satellite%      floatRank0MetaPropertySet(self%satelliteDistanceMinimumID,self        %distanceRelative(node))
    call satellite%longIntegerRank0MetaPropertySet(self%            isolatedHostID,nodeIsolated%uniqueID        (    ))
    ! The satellites of this node will now orbit in a different isolated halo (whether they remain satellites of this node, under
    ! a multi-level hierarchy, or are moved to its new host). This is called before the merger is processed (so that this node is
    ! not yet a satellite), but the position of this node relative to its new host is already set, so their distances from the new
    ! isolated host are found by adding it.
    if (self%relativeTo == relativeToIsolatedHost) call self%satellitesReset(node,satellite%position(),nodeIsolated%uniqueID())
    return
  end subroutine satelliteMinimumDistanceNodesMerge

  subroutine satelliteMinimumDistanceDifferentialEvolutionPost(self,node)
    !!{RST
    Update the minimum distance of approach after differential evolution of the node.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentSatellite
    implicit none
    class(nodeOperatorSatelliteMinimumDistance), intent(inout) :: self
    type (treeNode                            ), intent(inout) :: node
    type (treeNode                            ), pointer       :: nodeIsolated
    class(nodeComponentSatellite              ), pointer       :: satellite

    if (.not.node%isSatellite()) return
    satellite    => node%satellite     ()
    nodeIsolated => node%isolatedParent()
    if (satellite%longIntegerRank0MetaPropertyGet(self%isolatedHostID) == 0_kind_int8) then
       ! This node has not been seen before - so simply set the minimum distance to the current distance.
       call satellite%      floatRank0MetaPropertySet(self%satelliteDistanceMinimumID,self        %distanceRelative(node))
       call satellite%longIntegerRank0MetaPropertySet(self%            isolatedHostID,nodeIsolated%uniqueID        (    ))
    else
       ! The node has been seen before, so set the minimum distance to the smaller of the current and prior minimum.
       call satellite%floatRank0MetaPropertySet(                                                                          &
            &                                                                           self%satelliteDistanceMinimumID , &
            &                                   min(                                                                      &
            &                                       satellite%floatRank0MetaPropertyGet(self%satelliteDistanceMinimumID), &
            &                                       self     %distanceRelative         (node                           )  &
            &                                   )                                                                         &
            &                                  )
    end if
    return
  end subroutine satelliteMinimumDistanceDifferentialEvolutionPost

  subroutine satelliteHostChange(self,node)
    !!{RST
    Update the minimum distance of approach when a satellite changes host node.
    !!}
    use :: Error             , only : Error_Report
    use :: Galacticus_Nodes  , only : nodeComponentSatellite
    use :: ISO_Varying_String, only : char
    use :: Function_Classes  , only : functionClass
    implicit none
    class(*                     ), intent(inout)          :: self
    type (treeNode              ), intent(inout), target  :: node
    type (treeNode              )               , pointer :: nodeIsolated
    class(nodeComponentSatellite)               , pointer :: satellite

    select type (self)
    class is (nodeOperatorSatelliteMinimumDistance)
       satellite    => node%satellite     ()
       nodeIsolated => node%isolatedParent()
       ! Only apply if this node has already been operated on. This avoids opererating in cases where the node should be filtered
       ! out. For distances relative to the isolated host, a change of isolated halo is handled before the host change (in
       ! satellitePreHostChange()), and a move within the same isolated halo does not reset the minimum.
       if (satellite%longIntegerRank0MetaPropertyGet(self%isolatedHostID) /= 0_c_size_t) then
          if (self%relativeTo == relativeToImmediateHost) then
             call satellite%      floatRank0MetaPropertySet(self%satelliteDistanceMinimumID,self        %distanceRelative(node))
             call satellite%longIntegerRank0MetaPropertySet(self%            isolatedHostID,nodeIsolated%uniqueID        (    ))
          else
             ! The satellite remains in the same isolated halo, so its minimum distance is retained, but must include the current
             ! distance (which may not have been seen since the hierarchy of hosts has changed since the satellite was last
             ! evolved).
             call satellite%floatRank0MetaPropertySet(                                                                          &
                  &                                                                           self%satelliteDistanceMinimumID , &
                  &                                   min(                                                                      &
                  &                                       satellite%floatRank0MetaPropertyGet(self%satelliteDistanceMinimumID), &
                  &                                       self     %distanceRelative         (node                           )  &
                  &                                      )                                                                      &
                  &                                  )
          end if
       end if
    class is (functionClass)
       call Error_Report('object is not of [nodeOperatorSatelliteMinimumDistance] class, but of ['//char(self%objectType())//'] class'//{introspection:location})
    class default
       call Error_Report('object is not of [nodeOperatorSatelliteMinimumDistance] class'                                              //{introspection:location})
    end select
    return
  end subroutine satelliteHostChange
  
  subroutine satellitePreHostChange(self,node,nodeHostNew)
    !!{RST
    Mark the minimum distance of approach for reinitialization when a satellite is about to move to a host in a different isolated
    halo (for distances relative to the isolated host). The isolated halos are compared before the move, as the satellites of
    ``node`` (which move with it) are affected too.
    !!}
    use :: Error             , only : Error_Report
    use :: Galacticus_Nodes  , only : nodeComponentSatellite
    use :: ISO_Varying_String, only : char
    use :: Function_Classes  , only : functionClass
    implicit none
    class(*                     ), intent(inout)         :: self
    type (treeNode              ), intent(inout), target :: node     , nodeHostNew
    class(nodeComponentSatellite), pointer               :: satellite

    select type (self)
    class is (nodeOperatorSatelliteMinimumDistance)
       if (self%relativeTo == relativeToIsolatedHost .and. .not.associated(node%isolatedParent(),nodeHostNew%isolatedParent())) then
          satellite => node%satellite()
          ! The distances from the new isolated host can not be computed until after the move, so instead mark the satellite (and
          ! its own satellites) as untracked, so that its minimum distance is set to the current distance when it is next evolved.
          call satelliteMinimumDistanceUntrack(self,node)
       end if
    class is (functionClass)
       call Error_Report('object is not of [nodeOperatorSatelliteMinimumDistance] class, but of ['//char(self%objectType())//'] class'//{introspection:location})
    class default
       call Error_Report('object is not of [nodeOperatorSatelliteMinimumDistance] class'                                              //{introspection:location})
    end select
    return
  end subroutine satellitePreHostChange

  recursive subroutine satelliteMinimumDistanceSatellitesReset(self,node,position,isolatedHostID)
    !!{RST
    Reset the minimum distances of all satellites (at all levels of the hierarchy) of ``node`` to their current distances from
    the isolated host, given the ``position`` of ``node`` relative to that isolated host.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentSatellite
    use :: Vectors         , only : Vector_Magnitude
    implicit none
    class           (nodeOperatorSatelliteMinimumDistance), intent(inout)               :: self
    type            (treeNode                            ), intent(inout), target       :: node
    double precision                                      , intent(in   ), dimension(3) :: position
    integer         (kind_int8                           ), intent(in   )               :: isolatedHostID
    type            (treeNode                            ), pointer                     :: nodeSatellite
    class           (nodeComponentSatellite              ), pointer                     :: satellite
    double precision                                      , dimension(3)                :: positionSatellite

    nodeSatellite => node%firstSatellite
    do while (associated(nodeSatellite))
       satellite         =>  nodeSatellite%satellite()
       positionSatellite =  +position              &
            &               +satellite    %position()
       if (satellite%longIntegerRank0MetaPropertyGet(self%isolatedHostID) /= 0_c_size_t) then
          call satellite%      floatRank0MetaPropertySet(self%satelliteDistanceMinimumID,Vector_Magnitude(positionSatellite))
          call satellite%longIntegerRank0MetaPropertySet(self%            isolatedHostID,                 isolatedHostID    )
       end if
       call self%satellitesReset(nodeSatellite,positionSatellite,isolatedHostID)
       nodeSatellite => nodeSatellite%sibling
    end do
    return
  end subroutine satelliteMinimumDistanceSatellitesReset

  recursive subroutine satelliteMinimumDistanceUntrack(self,node)
    !!{RST
    Mark the minimum distances of ``node`` and of all of its satellites (at all levels of the hierarchy) for reinitialization, by
    setting them to :math:`-1` (undefined) and marking them as untracked, so that they are set to the current distance when the
    satellite is next evolved.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentSatellite
    implicit none
    class(nodeOperatorSatelliteMinimumDistance), intent(inout)         :: self
    type (treeNode                            ), intent(inout), target :: node
    type (treeNode                            ), pointer               :: nodeSatellite
    class(nodeComponentSatellite              ), pointer               :: satellite

    satellite => node%satellite()
    if (satellite%longIntegerRank0MetaPropertyGet(self%isolatedHostID) /= 0_c_size_t) then
       call satellite%      floatRank0MetaPropertySet(self%satelliteDistanceMinimumID,-1.0d0     )
       call satellite%longIntegerRank0MetaPropertySet(self%            isolatedHostID, 0_c_size_t)
    end if
    nodeSatellite => node%firstSatellite
    do while (associated(nodeSatellite))
       call satelliteMinimumDistanceUntrack(self,nodeSatellite)
       nodeSatellite => nodeSatellite%sibling
    end do
    return
  end subroutine satelliteMinimumDistanceUntrack

  subroutine nodeSubhaloPromotion(self,node,nodePromotion)
    !!{RST
    Reset the minimum distance of approach when a satellite is promoted to be an isolated halo.
    !!}
    use :: Error             , only : Error_Report
    use :: Galacticus_Nodes  , only : nodeComponentSatellite
    use :: ISO_Varying_String, only : char
    use :: Function_Classes  , only : functionClass
    implicit none
    class(*                     ), intent(inout)          :: self
    type (treeNode              ), intent(inout), pointer :: node        , nodePromotion
    type (treeNode              )               , pointer :: nodeIsolated
    class(nodeComponentSatellite)               , pointer :: satellite
    !$GLC attributes unused :: nodePromotion

    select type (self)
    class is (nodeOperatorSatelliteMinimumDistance)
       satellite    => node%satellite     ()
       nodeIsolated => node%isolatedParent()
       ! Only apply if this node has already been operated on. This avoids opererating in cases where the node should be filtered
       ! out.
       if (satellite%longIntegerRank0MetaPropertyGet(self%isolatedHostID) /= 0_c_size_t) then
          call satellite%      floatRank0MetaPropertySet(self%satelliteDistanceMinimumID,-1.0d0                 )
          call satellite%longIntegerRank0MetaPropertySet(self%            isolatedHostID,nodeIsolated%uniqueID())
       end if
       ! The satellites of the promoted node now orbit in a new isolated halo (the promoted node itself, at the origin).
       if (self%relativeTo == relativeToIsolatedHost) call self%satellitesReset(node,[0.0d0,0.0d0,0.0d0],node%uniqueID())
    class is (functionClass)
       call Error_Report('object is not of [nodeOperatorSatelliteMinimumDistance] class, but of ['//char(self%objectType())//'] class'//{introspection:location})
    class default
       call Error_Report('object is not of [nodeOperatorSatelliteMinimumDistance] class'//{introspection:location})
    end select    
    return
  end subroutine nodeSubhaloPromotion

  double precision function satelliteMinimumDistanceDistanceRelative(self,node) result(distance)
    !!{RST
    Compute the current distance to the relevant host halo.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentSatellite
    use :: Vectors         , only : Vector_Magnitude
    implicit none
    class           (nodeOperatorSatelliteMinimumDistance), intent(inout)          :: self
    type            (treeNode                            ), intent(inout), target  :: node
    type            (treeNode                            )               , pointer :: nodeWork
    class           (nodeComponentSatellite              )               , pointer :: satellite
    double precision                                      , dimension(3)           :: position

    position = 0.0d0
    nodeWork => node
    do while (associated(nodeWork))
       satellite =>  nodeWork %satellite()
       position  =  +          position    &
            &       +satellite%position ()
       if (self%relativeTo == relativeToImmediateHost .or. .not.nodeWork%isSatellite()) then
          nodeWork => null()
       else
          ! Move to the host, but stop (before adding its position) if the host is the isolated host - an isolated host may
          ! carry a position relative to its own future host (e.g. if pre-infall orbits are tracked), which must not be included.
          nodeWork => nodeWork%parent
          if (.not.nodeWork%isSatellite()) nodeWork => null()
       end if
    end do
    distance=Vector_Magnitude(position)
    return
  end function satelliteMinimumDistanceDistanceRelative
