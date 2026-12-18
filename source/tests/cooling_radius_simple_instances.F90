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
Contains a program which tests that instances of the simple cooling radius class do not interfere with each other.
!!}

program Test_Cooling_Radius_Simple_Instances
  !!{RST
  Tests that the cooling radius growth rate computed by one instance of :galacticus-class:`coolingRadiusSimple` is unaffected
  by another instance computing a cooling radius for a different node in between. Two nodes are built, identical except for the
  metallicity of their hot atmospheres (solar, and 0.3 solar). Instance A computes the cooling radius of the metal-rich node,
  instance B then computes that of the metal-poor node, and instance A then computes the growth rate of the cooling radius of
  the metal-rich node, using its memoized cooling radius. The result must equal that computed by a third instance which evaluates
  the metal-rich node alone.

  Compton cooling off the cosmic microwave background is included (see ``coolingRadiusSimpleInstances.xml``) so that the
  growth rate depends on the gas composition, and the halo mass and redshift are chosen such that the cooling radius lies within
  the hot atmosphere of both nodes, where the growth rate is non-zero. A further assertion checks that the growth rates of the
  two nodes do in fact differ, so that the test is able to detect the use of the wrong composition.
  !!}
  use            :: Abundances_Structure      , only : abundances                         , metallicityTypeLinearByMassSolar , zeroAbundances
  use            :: Cooling_Radii             , only : coolingRadiusSimple
  use            :: Cooling_Times             , only : coolingTime                        , coolingTimeClass
  use            :: Cooling_Times_Available   , only : coolingTimeAvailable               , coolingTimeAvailableClass
  use            :: Cosmology_Functions       , only : cosmologyFunctions                 , cosmologyFunctionsClass
  use            :: Dark_Matter_Halo_Scales   , only : darkMatterHaloScale                , darkMatterHaloScaleClass
  use            :: Display                   , only : displayVerbositySet                , verbosityLevelStandard
  use            :: Error                     , only : Error_Handler_Register
  use            :: Events_Hooks              , only : eventsHooksInitialize
  use            :: Galacticus_Nodes          , only : nodeClassHierarchyInitialize       , nodeComponentBasic               , nodeComponentCGM            , &
       &                                               treeNode
  use            :: IO_HDF5                   , only : ioHDF5AccessInitialize
  use            :: ISO_Varying_String        , only : assignment(=)                      , varying_string
  use            :: Input_Parameters          , only : inputParameters
  use            :: Node_Components           , only : Node_Components_Initialize         , Node_Components_Thread_Initialize, Node_Components_Uninitialize, &
       &                                               Node_Components_Thread_Uninitialize
  use            :: Unit_Tests                , only : Assert                             , Unit_Tests_Begin_Group           , Unit_Tests_End_Group        , &
       &                                               Unit_Tests_Finish
  implicit none
  class           (cosmologyFunctionsClass  ), pointer   :: cosmologyFunctions_
  class           (darkMatterHaloScaleClass ), pointer   :: darkMatterHaloScale_
  class           (coolingTimeAvailableClass), pointer   :: coolingTimeAvailable_
  class           (coolingTimeClass         ), pointer   :: coolingTime_
  type            (coolingRadiusSimple      )            :: coolingRadiusA               , coolingRadiusB             , &
       &                                                    coolingRadiusReference
  type            (treeNode                 ), pointer   :: nodeMetalRich                , nodeMetalPoor
  type            (varying_string           )            :: parameterFile
  type            (inputParameters          )            :: parameters
  ! Halo mass and redshift, chosen such that the cooling radius lies within the hot atmosphere.
  double precision                           , parameter :: massHalo              =1.0d12, redshift             =1.0d0
  ! The fraction of the halo mass placed in the hot atmosphere.
  double precision                           , parameter :: massHotFraction       =1.0d-1
  double precision                                       :: radiusMetalRich              , radiusMetalPoor            , &
       &                                                    radiusGrowthMetalRich        , radiusGrowthMetalPoor      , &
       &                                                    radiusReference              , radiusGrowthReference      , &
       &                                                    radiusOuter                  , time

  ! Establish error handlers, so that errors reported by the GSL are trapped rather than aborting.
  call Error_Handler_Register()
  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Initialize the lock used to serialize access to the HDF5 library.
  call ioHDF5AccessInitialize()
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Simple cooling radius: independence of instances")
  ! Read in controlling parameters and initialize the node component hierarchy.
  parameterFile='testSuite/parameters/coolingRadiusSimpleInstances.xml'
  parameters=inputParameters(parameterFile)
  call eventsHooksInitialize            (          )
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  call nodeClassHierarchyInitialize     (parameters)
  call Node_Components_Initialize       (parameters)
  call Node_Components_Thread_Initialize(parameters)
  !![
  <objectBuilder class="cosmologyFunctions"   name="cosmologyFunctions_"   source="parameters"/>
  <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
  <objectBuilder class="coolingTimeAvailable" name="coolingTimeAvailable_" source="parameters"/>
  <objectBuilder class="coolingTime"          name="coolingTime_"          source="parameters"/>
  !!]
  ! Build three independent instances of the simple cooling radius class.
  coolingRadiusA        =coolingRadiusSimple(cosmologyFunctions_,coolingTimeAvailable_,coolingTime_)
  coolingRadiusB        =coolingRadiusSimple(cosmologyFunctions_,coolingTimeAvailable_,coolingTime_)
  coolingRadiusReference=coolingRadiusSimple(cosmologyFunctions_,coolingTimeAvailable_,coolingTime_)
  ! Build the two nodes.
  time         =  cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshift))
  nodeMetalRich => nodeBuild(1.0d0)
  nodeMetalPoor => nodeBuild(0.3d0)
  ! Evaluate the reference growth rate for the metal-rich node.
  radiusReference      =coolingRadiusReference%radius          (nodeMetalRich)
  radiusGrowthReference=coolingRadiusReference%radiusGrowthRate(nodeMetalRich)
  ! Evaluate the cooling radius of each node with a separate instance, then the growth rate of each.
  radiusMetalRich      =coolingRadiusA        %radius          (nodeMetalRich)
  radiusMetalPoor      =coolingRadiusB        %radius          (nodeMetalPoor)
  radiusGrowthMetalRich=coolingRadiusA        %radiusGrowthRate(nodeMetalRich)
  radiusGrowthMetalPoor=coolingRadiusB        %radiusGrowthRate(nodeMetalPoor)
  ! Check that the test case is one which can detect the use of the wrong gas composition.
  call Unit_Tests_Begin_Group("Test case is sensitive to gas composition")
  call Assert("metal-rich gas: cooling radius lies within the hot atmosphere" ,radiusReference > 0.0d0 .and. radiusReference < radiusOuter    ,.true.)
  call Assert("metal-poor gas: cooling radius lies within the hot atmosphere" ,radiusMetalPoor > 0.0d0 .and. radiusMetalPoor < radiusOuter    ,.true.)
  call Assert("cooling radius growth rates of metal-rich and -poor gas differ",abs(radiusGrowthReference/radiusGrowthMetalPoor-1.0d0) > 1.0d-2,.true.)
  call Unit_Tests_End_Group()
  call Unit_Tests_Begin_Group("Results are independent of other instances")
  call Assert("cooling radius"            ,radiusMetalRich      ,radiusReference      ,relTol=1.0d-12)
  call Assert("cooling radius growth rate",radiusGrowthMetalRich,radiusGrowthReference,relTol=1.0d-12)
  call Unit_Tests_End_Group()
  ! End unit tests.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  call nodeMetalRich%destroy()
  call nodeMetalPoor%destroy()
  deallocate(nodeMetalRich)
  deallocate(nodeMetalPoor)
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  !![
  <objectDestructor name="cosmologyFunctions_"  />
  <objectDestructor name="darkMatterHaloScale_" />
  <objectDestructor name="coolingTimeAvailable_"/>
  <objectDestructor name="coolingTime_"         />
  !!]

contains

  function nodeBuild(metallicity) result(node)
    !!{RST
    Build a node with a hot atmosphere of the given ``metallicity`` (in units of the solar metallicity).
    !!}
    implicit none
    type            (treeNode            ), pointer       :: node
    double precision                      , intent(in   ) :: metallicity
    class           (nodeComponentBasic  ), pointer       :: basic
    class           (nodeComponentCGM    ), pointer       :: CGM
    type            (abundances          )                :: abundancesGas

    node    => treeNode      (                 )
    basic   => node%basic    (autoCreate=.true.)
    CGM     => node%CGM      (autoCreate=.true.)
    call basic%massSet            (massHalo)
    call basic%timeSet            (time    )
    call basic%timeLastIsolatedSet(time    )
    ! Populate the hot atmosphere, with an outer radius equal to the virial radius. Abundances of the hot atmosphere are stored as
    ! masses.
    radiusOuter=darkMatterHaloScale_%radiusVirial(node)
    abundancesGas=zeroAbundances
    call abundancesGas%metallicitySet(metallicity,metallicityType=metallicityTypeLinearByMassSolar)
    call CGM    %massSet       (              massHotFraction*massHalo  )
    call CGM    %outerRadiusSet(                              radiusOuter)
    call CGM    %abundancesSet (abundancesGas*massHotFraction*massHalo  )
    return
  end function nodeBuild

end program Test_Cooling_Radius_Simple_Instances
