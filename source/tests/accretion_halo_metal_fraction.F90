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
Contains a program which tests the limiting of the metal and element fractions of gas removed from the circumgalactic and unaccreted
gas by the ``simple`` halo accretion class.
!!}

program Tests_Accretion_Halo_Metal_Fraction
  !!{RST
  Tests the mass fractions of metals and of each tracked element (here, oxygen) in hot-mode :term:`CGM` gas and in unaccreted gas,
  as computed by the :galacticus-class:`accretionHaloSimple` class. These fractions set the metals carried by gas moved out of
  those reservoirs. Each fraction must be zero if the corresponding mass is non-positive, and no larger than unity. Where element and
  total metal masses are consistent, metals must be carried in the proportions in which they are present, even if the metal mass
  exceeds the gas mass (as can happen transiently in a nearly empty reservoir). Otherwise, an element must still be carried by the
  gas if the total metal mass is non-positive (else it can be left behind to grow without bound, as in issue #1924), must never be
  carried with a negative fraction, and must be limited by its own mass if that exceeds the total metal mass.
  !!}
  use :: Abundances_Structure      , only : abundances                  , Abundances_Property_Count
  use :: Accretion_Halos           , only : accretionHaloClass          , accretionHaloSimple              , accretionModeHot
  use :: Cosmology_Functions       , only : cosmologyFunctionsClass
  use :: Display                   , only : displayVerbositySet         , verbosityLevelStandard
  use :: Events_Hooks              , only : eventsHooksInitialize
  use :: Functions_Global_Utilities, only : Functions_Global_Set
  use :: Galacticus_Nodes          , only : nodeClassHierarchyInitialize, nodeComponentBasic               , nodeComponentHotHalo               , treeNode                    , &
       &                                    nodeClassHierarchyFinalize
  use :: Input_Paths               , only : inputPath                   , pathTypeExec
  use :: Input_Parameters          , only : inputParameters
  use :: ISO_Varying_String        , only : assignment(=)               , operator(//)                     , varying_string
  use :: Node_Components           , only : Node_Components_Initialize  , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Unit_Tests                , only : Assert                      , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  class           (accretionHaloClass     ), pointer   :: accretionHalo_
  class           (cosmologyFunctionsClass), pointer   :: cosmologyFunctions_
  ! Gas mass [M☉] of the reservoirs.
  double precision                         , parameter :: massGas            =1.0d8
  type            (inputParameters        )            :: parameters
  type            (varying_string         )            :: parameterFile

  ! Initialize.
  parameterFile=inputPath(pathTypeExec)//'testSuite/parameters/accretionHaloMetalFraction.xml'
  parameters   =inputParameters(parameterFile)
  call displayVerbositySet              (verbosityLevelStandard)
  call eventsHooksInitialize            (                      )
  call Functions_Global_Set             (                      )
  call nodeClassHierarchyInitialize     (parameters            )
  call Node_Components_Initialize       (parameters            )
  call Node_Components_Thread_Initialize(parameters            )
  !![
  <objectBuilder class="accretionHalo"      name="accretionHalo_"      source="parameters"/>
  <objectBuilder class="cosmologyFunctions" name="cosmologyFunctions_" source="parameters"/>
  !!]
  call Assert('two properties (total metals and oxygen) are tracked',Abundances_Property_Count(),2)
  select type (accretionHalo_)
  class is (accretionHaloSimple)
     call testReservoir(accretionHalo_,'hot gas'       ,isHot=.true. )
     call testReservoir(accretionHalo_,'unaccreted gas',isHot=.false.)
  class default
     call Assert('accretion class is simple',.false.,.true.)
  end select
  call Unit_Tests_Finish()
  ! Clean up.
  !![
  <objectDestructor name="accretionHalo_"     />
  <objectDestructor name="cosmologyFunctions_"/>
  !!]
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()

contains

  subroutine testReservoir(accretionHalo_,label,isHot)
    !!{RST
    Run all tests for one reservoir of gas.
    !!}
    implicit none
    class           (accretionHaloSimple), intent(inout) :: accretionHalo_
    character       (len=*              ), intent(in   ) :: label
    logical                              , intent(in   ) :: isHot

    call Unit_Tests_Begin_Group("Metal fractions: "//label)
    ! Consistent metal and element masses: the fractions are the ratios of each to the gas mass.
    call Assert('consistent masses: fractions are the mass ratios'              ,fractions(accretionHalo_,isHot,[+2.0d6,+8.0d5]),[2.0d-2,8.0d-3],relTol=1.0d-12)
    ! A non-positive total metal mass, but positive oxygen mass: oxygen is still carried by the gas, while the total metals are not.
    call Assert('non-positive total metals: oxygen is still carried'            ,fractions(accretionHalo_,isHot,[-1.0d3,+5.0d5]),[0.0d0 ,5.0d-3],relTol=1.0d-12)
    ! Positive total metal mass, but negative oxygen mass: no (negative) oxygen is carried.
    call Assert('negative oxygen: no oxygen is carried'                         ,fractions(accretionHalo_,isHot,[+1.0d6,-1.0d3]),[1.0d-2,0.0d0 ],relTol=1.0d-12)
    ! Consistent metal and element masses, with the total metal mass exceeding the gas mass: the total metal fraction is limited
    ! to unity, and oxygen is carried in proportion to the total metals.
    call Assert('metals exceeding the gas mass: proportions are preserved'      ,fractions(accretionHalo_,isHot,[+2.0d8,+8.0d7]),[1.0d0 ,4.0d-1],relTol=1.0d-12)
    ! Oxygen mass exceeding both the gas mass and the total metal mass: each fraction is limited to unity by its own mass.
    call Assert('oxygen exceeding the gas and metal masses: limited to unity'   ,fractions(accretionHalo_,isHot,[+2.0d8,+3.0d8]),[1.0d0 ,1.0d0 ],relTol=1.0d-12)
    call Unit_Tests_End_Group()
    return
  end subroutine testReservoir

  function fractions(accretionHalo_,isHot,massesMetals)
    !!{RST
    Return the fractions of total metals and of oxygen in hot (if ``isHot`` is true) or unaccreted gas of mass ``massGas`` in an
    isolated node at :math:`z=0`, with the given masses of total metals and of oxygen. A new node is built for each call, so that no
    memoized results are reused.
    !!}
    implicit none
    double precision                                     , dimension(2) :: fractions
    class           (accretionHaloSimple ), intent(inout)               :: accretionHalo_
    logical                               , intent(in   )               :: isHot
    double precision                      , intent(in   ), dimension(2) :: massesMetals
    type            (treeNode            ), pointer                     :: node
    class           (nodeComponentBasic  ), pointer                     :: basic
    class           (nodeComponentHotHalo), pointer                     :: hotHalo
    type            (abundances          )                              :: abundances_

    node    => treeNode        (                 )
    basic   => node    %basic  (autoCreate=.true.)
    hotHalo => node    %hotHalo(autoCreate=.true.)
    call basic%timeSet            (cosmologyFunctions_%cosmicTime(1.0d0))
    call basic%timeLastIsolatedSet(cosmologyFunctions_%cosmicTime(1.0d0))
    call basic%massSet            (1.0d10                               )
    call abundances_%deserialize(massesMetals)
    if (isHot) then
       call hotHalo%massSet                (massGas    )
       call hotHalo%abundancesSet          (abundances_)
       abundances_=accretionHalo_%fractionMetalsHalo      (node,accretionModeHot)
    else
       call hotHalo%unaccretedMassSet      (massGas    )
       call hotHalo%unaccretedAbundancesSet(abundances_)
       abundances_=accretionHalo_%fractionMetalsUnaccreted(node                 )
    end if
    call abundances_%serialize(fractions)
    call node%destroy()
    deallocate(node)
    return
  end function fractions

end program Tests_Accretion_Halo_Metal_Fraction
