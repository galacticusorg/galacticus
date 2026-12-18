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
Contains a program which tests the chemical densities of the notional CGM used by the cooling model of
:cite:t:`benson_galaxy_2010-1`.
!!}

!+    Contributions to this file made by: Andrew Benson, Claude.

program Test_Cooling_Benson_Bower_2010_Chemicals
  !!{RST
  Tests that the chemical densities of the notional CGM used by the cooling model of :cite:t:`benson_galaxy_2010-1` are
  consistent with its hydrogen density. The notional CGM contains the CGM gas, the gas outflowed from it, and all galactic mass,
  spread uniformly within the outer radius of the CGM, and is assumed to have the composition of the CGM gas.

  For each of a set of halos, two nodes are built with the same notional CGM: in the first the CGM contains 5% of the halo mass and
  a further 5% of the halo mass is in the outflowed reservoir; in the second the CGM contains 10% of the halo mass and nothing has
  outflowed. The CGM gas of both has the same composition (70% atomic hydrogen and 10⁻³ molecular hydrogen by mass). The test
  checks that the properties of the notional CGM, computed by ``coolingBensonBower2010Properties()``, are the same for the two
  nodes. The cooling function is that of :galacticus-class:`coolingFunctionMolecularHydrogenGalliPalla` alone, which depends on
  the densities of atomic and molecular hydrogen. If those densities were computed from the mass of the CGM gas alone (rather than
  from the mass of the notional CGM, as is the hydrogen density) both would be a factor of two too low in the first node. Since,
  at the low densities of these halos, the cooling function is proportional to the product of the two densities, it would then
  be a factor of four too low.
  !!}
  use :: Abundances_Structure         , only : zeroAbundances
  use :: Chemical_Abundances_Structure, only : chemicalAbundances                     , Chemicals_Index
  use :: Chemical_States              , only : chemicalState                          , chemicalStateClass
  use :: Cooling_Benson_Bower_2010    , only : coolingBensonBower2010Properties
  use :: Cooling_Functions            , only : coolingFunction                        , coolingFunctionClass
  use :: Cosmology_Functions          , only : cosmologyFunctions                     , cosmologyFunctionsClass
  use :: Dark_Matter_Halo_Scales      , only : darkMatterHaloScale                    , darkMatterHaloScaleClass
  use :: Display                      , only : displayVerbositySet                    , verbosityLevelStandard
  use :: Error                        , only : Error_Handler_Register
  use :: Events_Hooks                 , only : eventsHooksInitialize
  use :: Galacticus_Nodes             , only : nodeClassHierarchyInitialize           , nodeComponentBasic               , &
       &                                       nodeComponentCGM                       , treeNode
  use :: IO_HDF5                      , only : ioHDF5AccessInitialize
  use :: ISO_Varying_String           , only : assignment(=)                          , varying_string
  use :: Input_Parameters             , only : inputParameters
  use :: Node_Components              , only : Node_Components_Initialize             , Node_Components_Thread_Initialize, &
       &                                       Node_Components_Thread_Uninitialize    , Node_Components_Uninitialize
  use :: Radiation_Fields             , only : radiationFieldCosmicMicrowaveBackground
  use :: Unit_Tests                   , only : Assert                                 , Unit_Tests_Begin_Group           , &
       &                                       Unit_Tests_End_Group                   , Unit_Tests_Finish
  implicit none
  class           (cosmologyFunctionsClass                ), pointer                 :: cosmologyFunctions_
  class           (darkMatterHaloScaleClass               ), pointer                 :: darkMatterHaloScale_
  class           (coolingFunctionClass                   ), pointer                 :: coolingFunction_
  class           (chemicalStateClass                     ), pointer                 :: chemicalState_
  type            (radiationFieldCosmicMicrowaveBackground), pointer                 :: radiation
  type            (treeNode                               ), pointer                 :: node
  class           (nodeComponentBasic                     ), pointer                 :: basic
  class           (nodeComponentCGM                       ), pointer                 :: CGM
  type            (varying_string                         )                          :: parameterFile
  type            (inputParameters                        )                          :: parameters
  type            (chemicalAbundances                     )                          :: massChemicals
  ! Test cases: halo masses (chosen so that the virial temperatures, of order 10⁴-10⁵ K, are below the maximum temperature of the
  ! molecular hydrogen cooling function), and the fractions of the halo mass in the CGM and outflowed reservoirs of the two nodes.
  integer                                                  , parameter               :: countCases             =3
  double precision                                         , dimension(countCases  ) :: massHalo               =[1.0d10,3.0d10,1.0d11]
  double precision                                         , dimension(2           ) :: fractionCGM            =[0.05d0,0.10d0       ], &
       &                                                                                fractionOutflowed      =[0.05d0,0.00d0       ]
  ! Composition of the CGM gas (mass fractions).
  double precision                                         , parameter               :: fractionAtomicHydrogen =0.7d0                , &
       &                                                                                fractionMolecular      =1.0d-3
  double precision                                         , dimension(countCases,2) :: coolingFunctionNotional                      , &
       &                                                                                numberDensityHydrogen                        , &
       &                                                                                countParticles
  logical                                                  , dimension(countCases,2) :: exists
  integer                                                                            :: i                                            , j
  double precision                                                                   :: time

  ! Establish error handlers, so that errors reported by the GSL are trapped rather than aborting.
  call Error_Handler_Register()
  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Initialize the lock used to serialize access to the HDF5 library (needed by the tabulated chemical state).
  call ioHDF5AccessInitialize()
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Benson & Bower (2010) notional CGM chemicals")
  ! Read in controlling parameters and initialize the node component hierarchy.
  parameterFile='testSuite/parameters/coolingBensonBower2010Chemicals.xml'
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
  <objectBuilder class="cosmologyFunctions"  name="cosmologyFunctions_"  source="parameters"/>
  <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
  <objectBuilder class="coolingFunction"     name="coolingFunction_"     source="parameters"/>
  <objectBuilder class="chemicalState"       name="chemicalState_"       source="parameters"/>
  !!]
  allocate(radiation)
  !![
  <referenceConstruct object="radiation" constructor="radiationFieldCosmicMicrowaveBackground(cosmologyFunctions_)"/>
  !!]
  time=cosmologyFunctions_%cosmicTime(1.0d0)
  do i=1,countCases
     do j=1,2
        ! Build a halo with a CGM, and an outflowed reservoir.
        node  => treeNode       (                 )
        basic => node    %basic (autoCreate=.true.)
        CGM   => node    %CGM   (autoCreate=.true.)
        call basic%massSet            (massHalo(i)                                 )
        call basic%timeSet            (time                                        )
        call basic%timeLastIsolatedSet(time                                        )
        call CGM  %massSet            (massHalo(i)*fractionCGM      (j)            )
        call CGM  %outflowedMassSet   (massHalo(i)*fractionOutflowed(j)            )
        call CGM  %outerRadiusSet     (darkMatterHaloScale_%radiusVirial(node)     )
        call CGM  %abundancesSet      (zeroAbundances                              )
        ! Set the masses of chemicals in the CGM.
        massChemicals=CGM%chemicals()
        call massChemicals%abundanceSet(Chemicals_Index("AtomicHydrogen"   ),fractionAtomicHydrogen*CGM%mass())
        call massChemicals%abundanceSet(Chemicals_Index("MolecularHydrogen"),fractionMolecular     *CGM%mass())
        call CGM          %chemicalsSet(massChemicals                                                         )
        ! Compute the properties of the notional CGM.
        exists(i,j)=coolingBensonBower2010Properties(node,coolingFunction_,chemicalState_,radiation,coolingFunctionNotional(i,j),numberDensityHydrogen(i,j),countParticles(i,j))
        call node%destroy()
        deallocate(node)
     end do
  end do
  call Assert("notional CGM exists"                    ,all(exists)                         ,.true.                             )
  call Assert("cooling function is positive"           ,all(coolingFunctionNotional > 0.0d0),.true.                             )
  call Assert("hydrogen density independent of outflow",numberDensityHydrogen  (:,1),numberDensityHydrogen  (:,2),relTol=1.0d-12)
  call Assert("particle count independent of outflow"  ,countParticles         (:,1),countParticles         (:,2),relTol=1.0d-12)
  call Assert("cooling function independent of outflow",coolingFunctionNotional(:,1),coolingFunctionNotional(:,2),relTol=1.0d-12)
  ! End unit tests.
  call Unit_Tests_End_Group               ()
  call Unit_Tests_Finish                  ()
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  !![
  <objectDestructor name="cosmologyFunctions_" />
  <objectDestructor name="darkMatterHaloScale_"/>
  <objectDestructor name="coolingFunction_"    />
  <objectDestructor name="chemicalState_"      />
  <objectDestructor name="radiation"           />
  !!]
end program Test_Cooling_Benson_Bower_2010_Chemicals
