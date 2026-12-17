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
  Contains a program to test that two instances of the :cite:t:`blitz_role_2006` star formation rate surface density law do not
  share their cached mass distributions.
  !!}

program Test_Star_Formation_Blitz2006_Instances
  !!{RST
  Test that two instances of the :galacticus-class:`starFormationRateSurfaceDensityDisksBlitz2006` class, used alternately on
  different nodes, each use the mass distributions of their own node. For a disk which is not exponential (here a Miyamoto-Nagai
  disk) the gas and stellar surface densities are taken from mass distributions cached when the factors for a node are first
  computed. The rate for one node, computed by one instance, must therefore be unchanged after the other instance has computed
  the rate for a different node.
  !!}
  use :: Abundances_Structure                     , only : abundances
  use :: Display                                  , only : displayVerbositySet                          , verbosityLevelStandard
  use :: Events_Hooks                             , only : eventsHooksInitialize
  use :: Galacticus_Nodes                         , only : mergerTree                                   , nodeClassHierarchyFinalize       , nodeClassHierarchyInitialize       , nodeComponentBasic          , &
       &                                                   nodeComponentDisk                            , treeNode
  use :: Input_Parameters                         , only : inputParameters
  use :: Node_Components                          , only : Node_Components_Initialize                   , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Numerical_Constants_Astronomical         , only : metallicitySolar
  use :: Star_Formation_Rate_Surface_Density_Disks, only : starFormationRateSurfaceDensityDisksBlitz2006
  use :: Unit_Tests                               , only : Assert                                       , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  type            (inputParameters                              )                 :: parameters        , parametersDefault
  type            (starFormationRateSurfaceDensityDisksBlitz2006), pointer        :: blitz2006A_       , blitz2006B_
  type            (mergerTree                                   )                 :: tree
  type            (treeNode                                     ), pointer        :: nodeA             , nodeB
  double precision                                               , parameter      :: radiusScale=3.0d-3 ! [Mpc]
  double precision                                                                :: rateAFirst        , rateASecond, &
       &                                                                             rateB

  call displayVerbositySet(verbosityLevelStandard)
  call Unit_Tests_Begin_Group("Blitz & Rosolowsky (2006): independent instances")
  parameters=inputParameters('testSuite/parameters/starFormation/blitz2006Instances.xml')
  call eventsHooksInitialize            (          )
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  call nodeClassHierarchyInitialize     (parameters)
  call Node_Components_Initialize       (parameters)
  call Node_Components_Thread_Initialize(parameters)
  ! Build two instances, both with the default parameters of the class.
  parametersDefault=inputParameters()
  allocate(blitz2006A_)
  allocate(blitz2006B_)
  blitz2006A_=starFormationRateSurfaceDensityDisksBlitz2006(parametersDefault)
  blitz2006B_=starFormationRateSurfaceDensityDisksBlitz2006(parametersDefault)
  ! Build two nodes with different disks.
  call buildNode(nodeA,massGas_=1.0d10,massStellar_=5.0d10,radiusDisk_=radiusScale      )
  call buildNode(nodeB,massGas_=4.0d10,massStellar_=1.0d10,radiusDisk_=radiusScale/3.0d0)
  tree%nodeBase => nodeA
  ! Compute the rate for node A with instance A, then for node B with instance B, then for node A with instance A again.
  rateAFirst =blitz2006A_%rate(nodeA,radiusScale)
  rateB      =blitz2006B_%rate(nodeB,radiusScale)
  rateASecond=blitz2006A_%rate(nodeA,radiusScale)
  call Assert('rate is positive'                              ,          rateAFirst         > 0.0d0,.true.                   )
  call Assert('nodes have different rates'                    ,abs(rateB/rateAFirst -1.0d0) > 0.1d0,.true.                   )
  call Assert('rate unchanged by use of a different instance' ,          rateASecond               ,rateAFirst,relTol=1.0d-12)
  ! Clean up.
  call nodeA%destroy()
  call nodeB%destroy()
  deallocate(blitz2006A_)
  deallocate(blitz2006B_)
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()
  call Unit_Tests_End_Group               ()
  call Unit_Tests_Finish                  ()

contains

  subroutine buildNode(node_,massGas_,massStellar_,radiusDisk_)
    !!{RST
    Build a node containing a disk of gas and stars at Solar metallicity, with the given masses and radius.
    !!}
    implicit none
    type            (treeNode          ), intent(  out), pointer :: node_
    double precision                    , intent(in   )          :: massGas_      , massStellar_, &
         &                                                          radiusDisk_
    class           (nodeComponentBasic), pointer                :: basic_
    class           (nodeComponentDisk ), pointer                :: disk_
    type            (abundances        )                         :: abundancesGas_

    node_  => treeNode(hostTree=tree   )
    basic_ => node_   %basic   (autoCreate=.true.)
    disk_  => node_   %disk    (autoCreate=.true.)
    call abundancesGas_%metallicitySet  (metallicitySolar*massGas_)
    call basic_        %massSet         (massGas_+massStellar_    )
    call basic_        %timeSet         (13.8d0                   )
    call disk_         %massGasSet      (massGas_                 )
    call disk_         %massStellarSet  (massStellar_             )
    call disk_         %radiusSet       (radiusDisk_              )
    call disk_         %abundancesGasSet(abundancesGas_           )
    return
  end subroutine buildNode

end program Test_Star_Formation_Blitz2006_Instances
