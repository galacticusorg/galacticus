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
Contains a program which tests that star formation history objects can be rebuilt from their descriptors.
!!}

program Test_Star_Formation_History_Descriptors
  !!{RST
  Tests that the descriptors of the ``adaptive`` and ``fixedAges`` star formation history classes describe the objects that
  produced them: they give only input parameters, include the absolute mass scale, and describe the same metallicity bins. Each
  object is also rebuilt from its descriptor, and must have the same metallicity bins and descriptor as the original. The
  descriptors include those of objects with array parameters (the ``list`` output times and, for the ``fixedAges`` class, the
  ``square`` lightcone geometry, which has an empty array parameter), which must be written in a form that can be read back.
  !!}
  use            :: Display                   , only : displayVerbositySet         , verbosityLevelStandard
  use            :: Error                     , only : Error_Handler_Register
  use            :: Events_Hooks              , only : eventsHooksInitialize
  use            :: Galacticus_Nodes          , only : nodeClassHierarchyInitialize
  use, intrinsic :: ISO_C_Binding             , only : c_size_t
  use            :: Input_Parameters          , only : inputParameters
  use            :: ISO_Varying_String        , only : var_str                     , varying_string              , char                , operator(==)
  use            :: Node_Components           , only : Node_Components_Initialize  , Node_Components_Uninitialize
  use            :: Star_Formation_Histories  , only : starFormationHistoryClass
  use            :: Unit_Tests                , only : Assert                      , Unit_Tests_Begin_Group      , Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  type            (inputParameters          )                            :: parameters                    , descriptor                  , &
       &                                                                    descriptorRebuilt             , descriptorHistory
  class           (starFormationHistoryClass), pointer                   :: starFormationHistory_         , starFormationHistoryRebuilt_
  double precision                           , allocatable, dimension(:) :: metallicityBoundaries         , metallicityBoundariesRebuilt, &
       &                                                                    metallicityBoundariesDescribed
  type            (varying_string           )                            :: className                     , descriptorSerialized
  integer         (c_size_t                 )                            :: countMetallicities
  integer                                                                :: i

  call displayVerbositySet(verbosityLevelStandard)
  call Error_Handler_Register()
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State, Nodes_Operators_Utilities"/>
  !!]
  parameters=inputParameters(var_str('testSuite/parameters/starFormationHistoryDescriptors.xml'))
  call eventsHooksInitialize       (          )
  call nodeClassHierarchyInitialize(parameters)
  call Node_Components_Initialize  (parameters)
  call Unit_Tests_Begin_Group("Star formation history descriptors")
  do i=1,parameters%copiesCount('starFormationHistory')
     !![
     <objectBuilder class="starFormationHistory" name="starFormationHistory_" source="parameters" copy="i"/>
     !!]
     descriptor=inputParameters()
     call starFormationHistory_%descriptor(descriptor,includeClass=.true.)
     call descriptor%value('starFormationHistory',className)
     call Unit_Tests_Begin_Group(char(className))
     descriptorHistory=descriptor%subParameters('starFormationHistory')
     call        Assert('absolute mass scale is described'   ,descriptorHistory%isPresent('massScaleAbsolute' ),.true. )
     call        Assert('only input parameters are described',descriptorHistory%isPresent('ageMaximum'        ),.false.)
     if (className == 'fixedAges') &
          & call Assert('cosmology functions are described'  ,descriptorHistory%isPresent('cosmologyFunctions'),.true. )
     ! Reconstruct the metallicity bins from the descriptor as the parameter constructor would - appending an infinite final
     ! boundary to any boundaries given - and check that they match those of the object.
     metallicityBoundaries=starFormationHistory_%metallicityBoundaries()
     if (descriptorHistory%isPresent('metallicityBoundaries')) then
        allocate(metallicityBoundariesDescribed(descriptorHistory%count('metallicityBoundaries')))
        call descriptorHistory%value('metallicityBoundaries',metallicityBoundariesDescribed)
        metallicityBoundariesDescribed=[metallicityBoundariesDescribed,huge(0.0d0)]
     else
        call descriptorHistory%value('countMetallicities',countMetallicities)
        call Assert('no metallicity resolution is described as zero bins',countMetallicities,0_c_size_t)
        metallicityBoundariesDescribed=[huge(0.0d0)]
     end if
     call Assert('described metallicity bins match in number',size(metallicityBoundariesDescribed),size(metallicityBoundaries))
     call Assert('described metallicity bins match'          ,boundariesMatch(metallicityBoundariesDescribed,metallicityBoundaries),.true.)
     deallocate(metallicityBoundariesDescribed)
     ! Rebuild the object from its descriptor, and check that it is unchanged. The descriptor is serialized before the object is
     ! rebuilt, as building an object adds the values of any defaulted parameters to the parameters from which it is built.
     descriptorSerialized=descriptor%serializeToString()
     !![
     <objectBuilder class="starFormationHistory" name="starFormationHistoryRebuilt_" source="descriptor"/>
     !!]
     metallicityBoundariesRebuilt=starFormationHistoryRebuilt_%metallicityBoundaries()
     call Assert('rebuilt object has the same number of metallicity bins',size(metallicityBoundariesRebuilt),size(metallicityBoundaries))
     call Assert('rebuilt object has the same metallicity bins'          ,boundariesMatch(metallicityBoundariesRebuilt,metallicityBoundaries),.true.)
     descriptorRebuilt=inputParameters()
     call starFormationHistoryRebuilt_%descriptor(descriptorRebuilt,includeClass=.true.)
     call Assert('rebuilt object has the same descriptor',char(descriptorRebuilt%serializeToString()),char(descriptorSerialized))
     !![
     <objectDestructor name="starFormationHistoryRebuilt_"/>
     !!]
     !![
     <objectDestructor name="starFormationHistory_"/>
     !!]
     call Unit_Tests_End_Group()
  end do
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish()
  call Node_Components_Uninitialize()

contains

  logical function boundariesMatch(boundaries1,boundaries2)
    !!{RST
    Return true if two sets of metallicity boundaries are the same size, and agree to a relative tolerance of :math:`10^{-9}`.
    !!}
    implicit none
    double precision, intent(in   ), dimension(:) :: boundaries1, boundaries2

    boundariesMatch=size(boundaries1) == size(boundaries2)
    if (boundariesMatch) boundariesMatch=all(abs(boundaries1-boundaries2) <= 1.0d-9*abs(boundaries2))
    return
  end function boundariesMatch

end program Test_Star_Formation_History_Descriptors
