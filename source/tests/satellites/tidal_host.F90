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
Contains a program which tests the identification of the host halo whose tidal field acts on a satellite.
!!}

program Tests_Satellites_Tidal_Host
  !!{RST
  Tests that the host halo whose tidal field acts on a node is correctly identified. For nodes which are not yet satellites this
  must be the progenitor, at the time of the node, of the halo into which the node's branch will fall, and not the node's own
  descendant.
  !!}
  use :: Display              , only : displayVerbositySet       , verbosityLevelStandard
  use :: Events_Hooks         , only : eventsHooksInitialize
  use :: Galacticus_Nodes     , only : mergerTree                , nodeClassHierarchyFinalize       , nodeClassHierarchyInitialize       , nodeComponentBasic          , &
       &                               treeNode                  , treeNodeList
  use :: Input_Parameters     , only : inputParameters
  use :: Kind_Numbers         , only : kind_int8
  use :: Node_Components      , only : Node_Components_Initialize, Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Satellite_Tidal_Hosts, only : Satellite_Tidal_Host
  use :: Unit_Tests           , only : Assert                    , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  type            (mergerTree        ), pointer       :: tree
  type            (treeNodeList      ), dimension(10) :: nodes
  type            (treeNode          ), pointer       :: nodeHost
  class           (nodeComponentBasic), pointer       :: basic
  type            (inputParameters   )                :: parameters
  ! Times (in Gyr) of the nodes. Nodes 1-4 are the main branch (from latest to earliest), nodes 5-7 are a branch which falls into
  ! the main branch, node 8 is a branch which falls into the branch consisting of nodes 5-7, and nodes 9 and 10 are satellites.
  double precision                    , dimension(10) :: times     =[5.0d0,3.0d0,2.0d0,1.0d0,4.0d0,2.5d0,0.5d0,0.4d0,3.0d0,3.0d0]
  integer         (kind_int8         )                :: i

  ! Initialize.
  call displayVerbositySet              (verbosityLevelStandard)
  call eventsHooksInitialize            (                      )
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  parameters=inputParameters()
  call nodeClassHierarchyInitialize     (parameters            )
  call Node_Components_Initialize       (parameters            )
  call Node_Components_Thread_Initialize(parameters            )
  call Unit_Tests_Begin_Group("Host halos for satellite tidal effects")
  ! Build the tree:
  !
  !   1 (t=5.0) -> children  : 2 (t=3.0, primary), 5 (t=4.0)
  !   2 (t=3.0) -> child     : 3 (t=2.0)          ; satellites: 9, 10
  !   3 (t=2.0) -> child     : 4 (t=1.0)
  !   5 (t=4.0) -> children  : 6 (t=2.5, primary), 8 (t=0.4)
  !   6 (t=2.5) -> child     : 7 (t=0.5)
  allocate(tree)
  do i=1,size(nodes)
     nodes(i)%node => treeNode()
     call nodes(i)%node%indexSet(i)
     basic => nodes(i)%node%basic(autoCreate=.true.)
     call basic%timeSet(times(i)         )
     call basic%massSet(1.0d12/10.0d0**i )
  end do
  tree%nodeBase                  => nodes( 1)%node
  tree%event                     => null()
  nodes( 1)%node%firstChild      => nodes( 2)%node
  nodes( 2)%node%parent          => nodes( 1)%node
  nodes( 2)%node%sibling         => nodes( 5)%node
  nodes( 5)%node%parent          => nodes( 1)%node
  nodes( 2)%node%firstChild      => nodes( 3)%node
  nodes( 3)%node%parent          => nodes( 2)%node
  nodes( 3)%node%firstChild      => nodes( 4)%node
  nodes( 4)%node%parent          => nodes( 3)%node
  nodes( 5)%node%firstChild      => nodes( 6)%node
  nodes( 6)%node%parent          => nodes( 5)%node
  nodes( 6)%node%sibling         => nodes( 8)%node
  nodes( 8)%node%parent          => nodes( 5)%node
  nodes( 6)%node%firstChild      => nodes( 7)%node
  nodes( 7)%node%parent          => nodes( 6)%node
  nodes( 2)%node%firstSatellite  => nodes( 9)%node
  nodes( 9)%node%parent          => nodes( 2)%node
  nodes( 9)%node%sibling         => nodes(10)%node
  nodes(10)%node%parent          => nodes( 2)%node
  ! Test nodes which are not yet satellites, evolving them through the lifetimes of successive nodes on the host branch.
  call Assert('primary progenitor, before the earliest host'            ,indexHost( 7,0.5d0), 4_kind_int8)
  call Assert('primary progenitor, at the time of the earliest host'    ,indexHost( 7,1.0d0), 4_kind_int8)
  call Assert('primary progenitor, between two hosts'                   ,indexHost( 7,1.9d0), 4_kind_int8)
  call Assert('primary progenitor, at the time of a later host'         ,indexHost( 7,2.0d0), 3_kind_int8)
  call Assert('primary progenitor, after the time of a later host'      ,indexHost( 7,2.4d0), 3_kind_int8)
  call Assert('descendant, before the time of the latest host'          ,indexHost( 6,2.9d0), 3_kind_int8)
  call Assert('descendant, after the time of the latest host'           ,indexHost( 6,3.5d0), 2_kind_int8)
  call Assert('final node prior to infall'                              ,indexHost( 5,4.5d0), 2_kind_int8)
  call Assert('branch falling into a non-main branch, at an early time' ,indexHost( 8,1.0d0), 7_kind_int8)
  call Assert('branch falling into a non-main branch, at a late time'   ,indexHost( 8,3.0d0), 6_kind_int8)
  ! Test satellites, with and without a specific merge target.
  call Assert('satellite'                                               ,indexHost( 9,3.0d0), 2_kind_int8)
  nodes(9)%node%mergeTarget => nodes(10)%node
  call Assert('satellite with a merge target'                           ,indexHost( 9,3.0d0),10_kind_int8)
  nodes(9)%node%mergeTarget => null()
  ! Clean up.
  call tree%destroy()
  deallocate(tree)
  call Unit_Tests_End_Group               ()
  call Unit_Tests_Finish                  ()
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()

contains

  integer(kind_int8) function indexHost(indexNode,time)
    !!{RST
    Return the index of the host of the node with the given index when that node has evolved to the given time. The original time
    of the node is then restored, since it may itself be the host of another node.
    !!}
    implicit none
    integer         , intent(in   ) :: indexNode
    double precision, intent(in   ) :: time

    basic     => nodes(indexNode)%node%basic()
    call basic%timeSet(time)
    nodeHost  => Satellite_Tidal_Host(nodes(indexNode)%node)
    indexHost =  nodeHost%index()
    call basic%timeSet(times(indexNode))
    return
  end function indexHost

end program Tests_Satellites_Tidal_Host
