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
Contains a program which tests the chemical state computed by the ``CGMChemistry`` node operator.
!!}

program Tests_Circumgalactic_Medium_Chemistry
  !!{RST
  Tests the chemical densities computed by the :galacticus-class:`nodeOperatorCGMChemistry` class from the chemical masses in the
  :term:`CGM`. The total mass of chemicals is limited to the mass of the :term:`CGM`, so:

  * if the :term:`CGM` mass exceeds the total mass of chemicals, the densities are those of the chemical masses;
  * if the :term:`CGM` mass is smaller than the total mass of chemicals, the densities are scaled down in proportion, such that
    the chemical masses sum to the :term:`CGM` mass;
  * if the :term:`CGM` mass is negative (which can occur in models that allow negative :term:`CGM` masses), the densities are
    zero - they must not be scaled by the (negative) ratio of the :term:`CGM` mass to the chemical mass.
  !!}
  use :: Chemical_Abundances_Structure, only : chemicalAbundances             , Chemicals_Index                  , Chemicals_Property_Count
  use :: Display                      , only : displayVerbositySet            , verbosityLevelStandard
  use :: Events_Hooks                 , only : eventsHooksInitialize
  use :: Galacticus_Nodes             , only : nodeClassHierarchyInitialize   , nodeComponentBasic               , nodeComponentCGM                   , treeNode                    , &
       &                                       nodeClassHierarchyFinalize
  use :: Input_Paths                  , only : inputPath                      , pathTypeExec
  use :: Input_Parameters             , only : inputParameters
  use :: ISO_Varying_String           , only : assignment(=)                  , operator(//)                     , varying_string
  use :: Node_Components              , only : Node_Components_Initialize     , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Nodes_Operators              , only : nodeOperatorClass              , nodeOperatorCGMChemistry
  use :: Numerical_Constants_Atomic   , only : atomicMassUnit                 , atomicMassHydrogen
  use :: Numerical_Constants_Physical , only : electronMass
  use :: Unit_Tests                   , only : Assert                         , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  type            (treeNode          ), pointer                   :: node
  class           (nodeComponentBasic), pointer                   :: basic
  class           (nodeComponentCGM  ), pointer                   :: CGM
  class           (nodeOperatorClass ), pointer                   :: nodeOperator_
  type            (chemicalAbundances)                            :: chemicalMasses          , chemicalDensities
  double precision                    , allocatable, dimension(:) :: densitiesUnscaled       , densitiesScaled         , &
       &                                                             densitiesNegative       , densitiesZero
  ! Halo mass [M☉] and time [Gyr] of the node.
  double precision                    , parameter                 :: massHalo         =1.0d12, time             =13.8d0
  ! Masses [M☉] of atomic hydrogen and ionized hydrogen in the CGM.
  double precision                    , parameter                 :: massAtomicHydrogen=7.0d9, massHydrogenCation=3.0d9
  double precision                                                :: massChemicals           , temperature
  type            (inputParameters   )                            :: parameters
  type            (varying_string    )                            :: parameterFile

  ! Initialize.
  parameterFile=inputPath(pathTypeExec)//'testSuite/parameters/circumgalacticMediumChemistry.xml'
  parameters   =inputParameters(parameterFile)
  call displayVerbositySet              (verbosityLevelStandard)
  call eventsHooksInitialize            (                      )
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  call nodeClassHierarchyInitialize     (parameters            )
  call Node_Components_Initialize       (parameters            )
  call Node_Components_Thread_Initialize(parameters            )
  !![
  <objectBuilder class="nodeOperator" name="nodeOperator_" source="parameters"/>
  !!]
  ! Build an isolated node, with H, H⁺, and e⁻ in its CGM (one electron per H⁺ ion).
  node  => treeNode      (                 )
  basic => node    %basic(autoCreate=.true.)
  CGM   => node    %CGM  (autoCreate=.true.)
  call basic%timeSet            (time    )
  call basic%timeLastIsolatedSet(time    )
  call basic%massSet            (massHalo)
  call chemicalMasses%reset       (                                                                                                         )
  call chemicalMasses%abundanceSet(Chemicals_Index("AtomicHydrogen"      ),massAtomicHydrogen                                               )
  call chemicalMasses%abundanceSet(Chemicals_Index("AtomicHydrogenCation"),massHydrogenCation                                               )
  call chemicalMasses%abundanceSet(Chemicals_Index("Electron"            ),massHydrogenCation/atomicMassHydrogen*electronMass/atomicMassUnit)
  call CGM           %chemicalsSet(                                        chemicalMasses                                                   )
  massChemicals=chemicalMasses%sumOver()
  allocate(densitiesUnscaled(Chemicals_Property_Count()))
  allocate(densitiesScaled  (Chemicals_Property_Count()))
  allocate(densitiesNegative(Chemicals_Property_Count()))
  allocate(densitiesZero    (Chemicals_Property_Count()))
  densitiesZero=0.0d0
  call Unit_Tests_Begin_Group("CGM chemistry: chemical state")
  select type (nodeOperator_)
  type is (nodeOperatorCGMChemistry)
     ! CGM mass exceeds the mass of chemicals - no scaling.
     call CGM              %massSet     (+2.0d0*massChemicals              )
     call nodeOperator_    %computeState(node,temperature,chemicalDensities)
     call chemicalDensities%serialize   (                 densitiesUnscaled)
     ! CGM mass is half of the mass of chemicals - densities are halved.
     call CGM              %massSet     (+0.5d0*massChemicals              )
     call nodeOperator_    %computeState(node,temperature,chemicalDensities)
     call chemicalDensities%serialize   (                 densitiesScaled  )
     ! CGM mass is negative - densities are zero.
     call CGM              %massSet     (-0.5d0*massChemicals              )
     call nodeOperator_    %computeState(node,temperature,chemicalDensities)
     call chemicalDensities%serialize   (                 densitiesNegative)
     call Assert('chemical densities are positive when the CGM mass exceeds the chemical mass'      ,all(densitiesUnscaled > 0.0d0),.true.                                )
     call Assert('chemical densities scale with the CGM mass when it is less than the chemical mass',    densitiesScaled           ,0.5d0*densitiesUnscaled,relTol=1.0d-12)
     call Assert('chemical densities are zero when the CGM mass is negative'                        ,    densitiesNegative         ,      densitiesZero                   )
  class default
     call Assert('node operator is of the CGMChemistry class',.false.,.true.)
  end select
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  ! Clean up.
  call node%destroy()
  deallocate(node)
  !![
  <objectDestructor name="nodeOperator_"/>
  !!]
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()
end program Tests_Circumgalactic_Medium_Chemistry
