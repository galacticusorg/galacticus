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
Contains a program which tests the random satellite merging timescale.
!!}

!+    Contributions to this file made by: Andrew Benson, Claude.

program Test_Satellite_Merging_Timescale_Random
  !!{RST
  Tests the :galacticus-class:`satelliteMergingTimescalesRandom` satellite merging timescale. The time until merging must be
  uniformly distributed between zero and the interval between the time of the satellite (or the time of infall, for a node which
  is not yet a satellite) and the next snapshot - the first ancestor of the host which exists at a later time. The nodes form a
  branch of three snapshots, with the host in the first, plus a node which is placed as a satellite in, or as a non-primary
  progenitor of, one of the nodes of that branch.
  !!}
  use, intrinsic :: ISO_C_Binding               , only : c_long
  use            :: Display                     , only : displayVerbositySet             , verbosityLevelStandard
  use            :: Error                       , only : Error_Handler_Register
  use            :: Events_Hooks                , only : eventsHooksInitialize
  use            :: Functions_Global_Utilities  , only : Functions_Global_Set
  use            :: Galacticus_Nodes            , only : mergerTree                      , nodeClassHierarchyFinalize       , nodeClassHierarchyInitialize      , nodeComponentBasic          , &
       &                                                 treeNode
  use            :: Input_Parameters            , only : inputParameters
  use            :: ISO_Varying_String          , only : var_str
  use            :: Kepler_Orbits               , only : keplerOrbit
  use            :: Node_Components             , only : Node_Components_Initialize      , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use            :: Numerical_Random_Numbers    , only : randomNumberGeneratorGSL
  use            :: Satellite_Merging_Timescales, only : satelliteMergingTimescalesRandom, satelliteMergeTimeInfinite
  use            :: Unit_Tests                  , only : Assert                          , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  ! The times [Gyr] of the three snapshots, and the number of merging times to draw in each case.
  double precision                                  , parameter :: timeFirst                  =4.0d0, timeSecond=6.0d0, &
       &                                                           timeFinal                  =1.0d1
  integer                                           , parameter :: countSamples               =10000
  type            (satelliteMergingTimescalesRandom)            :: satelliteMergingTimescales_
  type            (mergerTree                      ), target    :: tree
  type            (treeNode                        ), pointer   :: nodeFirst                        , nodeSecond      , &
       &                                                           nodeFinal                        , node
  type            (inputParameters                 )            :: parameters

  call displayVerbositySet              (verbosityLevelStandard)
  call Error_Handler_Register           (                      )
  parameters=inputParameters(var_str('testSuite/parameters/satelliteOrbitRates.xml'))
  call eventsHooksInitialize            (          )
  call Functions_Global_Set             (          )
  call nodeClassHierarchyInitialize     (parameters)
  call Node_Components_Initialize       (parameters)
  call Node_Components_Thread_Initialize(parameters)
  satelliteMergingTimescales_=satelliteMergingTimescalesRandom()
  ! Build the branch, and a random number generator for the tree.
  allocate(randomNumberGeneratorGSL :: tree%randomNumberGenerator_)
  select type (randomNumberGenerator_ => tree%randomNumberGenerator_)
  type is (randomNumberGeneratorGSL)
     randomNumberGenerator_=randomNumberGeneratorGSL(seed_=1379_c_long)
  end select
  call tree%properties%initialize()
  call buildNode(nodeFirst ,timeFirst )
  call buildNode(nodeSecond,timeSecond)
  call buildNode(nodeFinal ,timeFinal )
  call buildNode(node      ,timeFirst )
  tree      %nodeBase   => nodeFinal
  nodeFinal %firstChild => nodeSecond
  nodeSecond%parent     => nodeFinal
  nodeSecond%firstChild => nodeFirst
  nodeFirst %parent     => nodeSecond
  call Unit_Tests_Begin_Group("Random satellite merging timescale")
  ! A satellite in a host at the same snapshot.
  call testSatellite ("satellite"                                 ,nodeFirst ,timeFirst                ,timeFirst                  ,timeSecond-timeFirst )
  ! A satellite whose host has evolved ahead of it, by rounding error only.
  call testSatellite ("satellite, host ahead by rounding error"   ,nodeFirst ,timeFirst                ,timeFirst*(1.0d0+1.0d-14)  ,timeSecond-timeFirst )
  ! A satellite which has evolved ahead of its host, but not beyond the next snapshot.
  call testSatellite ("satellite, ahead of host"                  ,nodeFirst ,timeFirst+0.5d0          ,timeFirst                  ,timeSecond-timeFirst-0.5d0)
  ! A satellite which has evolved beyond the next snapshot of its host.
  call testSatellite ("satellite, ahead of next snapshot"         ,nodeFirst ,timeSecond+0.5d0         ,timeFirst                  ,timeFinal-timeSecond-0.5d0)
  ! A satellite in a clone of the second snapshot, which (as in merger trees read from file) is slightly earlier than its parent.
  call testSatellite ("satellite, host is a clone"                ,nodeFirst ,timeSecond               ,timeSecond*(1.0d0-1.0d-6)  ,timeFinal -timeSecond)
  ! A satellite for which there is no later snapshot.
  call testSatellite ("satellite, no later snapshot"              ,nodeFinal ,timeFinal                ,timeFinal                  ,satelliteMergeTimeInfinite)
  ! A node which is not yet a satellite, for which the interval must be that following infall, whether or not the node has yet
  ! evolved to the time of infall.
  call testProgenitor("not yet a satellite"                       ,nodeSecond,timeFirst                                            ,timeFinal -timeSecond)
  call testProgenitor("not yet a satellite, at infall"            ,nodeSecond,timeSecond                                           ,timeFinal -timeSecond)
  ! A node which is not yet a satellite, for which there is no snapshot after infall.
  call testProgenitor("not yet a satellite, no later snapshot"    ,nodeFinal ,timeFirst                                            ,satelliteMergeTimeInfinite)
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  ! Detach nodes before destroying them.
  nodeFirst %parent     => null()
  nodeSecond%parent     => null()
  nodeSecond%firstChild => null()
  nodeFinal %firstChild => null()
  tree      %nodeBase   => null()
  call destroyNode(node      )
  call destroyNode(nodeFirst )
  call destroyNode(nodeSecond)
  call destroyNode(nodeFinal )
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()

contains

  subroutine buildNode(nodeNew,time)
    !!{RST
    Build a node at the given ``time``.
    !!}
    implicit none
    type            (treeNode          ), intent(  out), pointer :: nodeNew
    double precision                    , intent(in   )          :: time
    class           (nodeComponentBasic)               , pointer :: basic

    nodeNew          => treeNode     (                 )
    nodeNew%hostTree => tree
    basic            => nodeNew%basic(autoCreate=.true.)
    call basic%massSet(1.0d12)
    call basic%timeSet(time  )
    return
  end subroutine buildNode

  subroutine destroyNode(nodeOld)
    !!{RST
    Destroy a node.
    !!}
    implicit none
    type(treeNode), intent(inout), pointer :: nodeOld

    call nodeOld%destroy()
    deallocate(nodeOld)
    return
  end subroutine destroyNode

  subroutine testSatellite(label,nodeHost,time,timeHost,interval)
    !!{RST
    Test merging times for a satellite in the given host.
    !!}
    implicit none
    character       (len=*             ), intent(in   )          :: label
    type            (treeNode          ), intent(inout), pointer :: nodeHost
    double precision                    , intent(in   )          :: time     , timeHost, &
         &                                                          interval
    class           (nodeComponentBasic)               , pointer :: basicHost
    double precision                                             :: timeOriginal

    basicHost               => nodeHost%basic()
    timeOriginal            =  basicHost%time()
    call basicHost%timeSet(timeHost)
    nodeHost%firstSatellite => node
    node    %parent         => nodeHost
    call testInterval(label,time,interval)
    nodeHost%firstSatellite => null()
    node    %parent         => null()
    call basicHost%timeSet(timeOriginal)
    return
  end subroutine testSatellite

  subroutine testProgenitor(label,nodeParent,time,interval)
    !!{RST
    Test merging times for a node which is a non-primary progenitor of the given parent.
    !!}
    implicit none
    character       (len=*   ), intent(in   )          :: label
    type            (treeNode), intent(inout), pointer :: nodeParent
    double precision          , intent(in   )          :: time      , interval

    nodeParent%firstChild%sibling => node
    node      %parent             => nodeParent
    call testInterval(label,time,interval)
    nodeParent%firstChild%sibling => null()
    node      %parent             => null()
    return
  end subroutine testProgenitor

  subroutine testInterval(label,time,interval)
    !!{RST
    Test that the merging times of ``node`` at the given ``time`` are uniformly distributed between zero and ``interval``. The
    mean must lie within five standard errors of the center of the interval, and the extremes must lie within 1% of the ends of
    the interval (with :math:`10^4` samples the probability that they do not is :math:`0.99^{10^4} \sim 10^{-44}`).
    !!}
    implicit none
    character       (len=*             ), intent(in   )           :: label
    double precision                    , intent(in   )           :: time        , interval
    class           (nodeComponentBasic), pointer                 :: basic
    double precision                    , dimension(countSamples) :: timesMerging
    type            (keplerOrbit       )                          :: orbit
    integer                                                       :: i

    basic => node%basic()
    call basic%timeSet(time)
    do i=1,countSamples
       timesMerging(i)=satelliteMergingTimescales_%timeUntilMerging(node,orbit)
    end do
    if (interval >= satelliteMergeTimeInfinite) then
       call Assert(label//": never merges",minval(timesMerging) >= satelliteMergeTimeInfinite,.true.)
    else
       call Assert(label//": mean"        ,sum(timesMerging)/dble(countSamples),0.5d0*interval,absTol=5.0d0*interval/sqrt(12.0d0*dble(countSamples)))
       call Assert(label//": range"       ,                                                                               &
            &      [                                                                                                      &
            &       minval(timesMerging) >= 0.0d0   , minval(timesMerging) < 0.01d0*interval ,                            &
            &       maxval(timesMerging) <= interval, maxval(timesMerging) > 0.99d0*interval                              &
            &      ]                                                                        ,                             &
            &      spread(.true.,1,4)                                                                                     &
            &     )
    end if
    return
  end subroutine testInterval

end program Test_Satellite_Merging_Timescale_Random
