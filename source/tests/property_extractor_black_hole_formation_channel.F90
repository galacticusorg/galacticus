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

!+    Contributions to this file made by: Claude.

!!{RST
Contains a program which tests the :galacticus-class:`nodePropertyExtractorBlackHoleFormationChannel` node property extractor.
!!}

program Tests_Property_Extractor_Black_Hole_Formation_Channel
  !!{RST
  Tests the :galacticus-class:`nodePropertyExtractorBlackHoleFormationChannel` node property extractor. It must report the
  formation channel that the black hole seeding operator records in the ``blackHoleSeedsFormationChannel`` meta-property, and
  report an undetermined channel for a node with no black hole, or in a model in which nothing creates that meta-property.
  !!}
  use :: Black_Hole_Seeds          , only : blackHoleFormationChannelStarClusterCollapse  , blackHoleFormationChannelUndetermined
  use :: Display                   , only : displayVerbositySet                           , verbosityLevelStandard
  use :: Events_Hooks              , only : eventsHooksInitialize
  use :: Functions_Global_Utilities, only : Functions_Global_Set
  use :: Galacticus_Nodes          , only : nodeClassHierarchyInitialize                  , nodeClassHierarchyFinalize          , nodeComponentBlackHole           , treeNode                           , &
       &                                    defaultBlackHoleComponent
  use :: Input_Paths               , only : inputPath                                     , pathTypeExec
  use :: Input_Parameters          , only : inputParameters
  use :: ISO_Varying_String        , only : assignment(=)                                 , operator(//)                        , varying_string                   , var_str
  use :: Kind_Numbers              , only : kind_int8
  use :: Node_Components           , only : Node_Components_Initialize                    , Node_Components_Uninitialize        , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize
  use :: Node_Property_Extractors  , only : nodePropertyExtractorBlackHoleFormationChannel
  use :: Unit_Tests                , only : Assert                                        , Unit_Tests_Begin_Group              , Unit_Tests_End_Group             , Unit_Tests_Finish
  implicit none
  type            (treeNode                                      ), pointer   :: node
  class           (nodeComponentBlackHole                        ), pointer   :: blackHole
  type            (nodePropertyExtractorBlackHoleFormationChannel)            :: extractor
  type            (inputParameters                               )            :: parameters
  type            (varying_string                                )            :: parameterFile
  double precision                                                , parameter :: time              =1.0d0
  integer                                                                     :: formationChannelID

  ! Initialize.
  parameterFile=inputPath(pathTypeExec)//'testSuite/parameters/blackHoleFormationChannel.xml'
  parameters   =inputParameters(parameterFile)
  call displayVerbositySet              (verbosityLevelStandard)
  call eventsHooksInitialize            (                      )
  call Functions_Global_Set             (                      )
  call nodeClassHierarchyInitialize     (parameters            )
  call Node_Components_Initialize       (parameters            )
  call Node_Components_Thread_Initialize(parameters            )
  call Unit_Tests_Begin_Group("Black hole formation channel property extractor")
  ! Build the extractor. It registers the formation channel meta-property, but does not create it.
  extractor=nodePropertyExtractorBlackHoleFormationChannel()
  ! With nothing creating the meta-property (as in a model with no black hole seeding operator) a black hole has no formation
  ! channel recorded, so the channel must be reported as undetermined (and reading the meta-property must not be attempted).
  node      => treeNode          (                 )
  blackHole => node    %blackHole(autoCreate=.true.)
  call blackHole%massSet(1.0d6)
  call Assert('black hole with no formation channel recorded',extractor%extract(node,time),int(blackHoleFormationChannelUndetermined%ID,kind_int8))
  call node%destroy()
  deallocate(node)
  ! Create the meta-property, as the black hole seeding operator does.
  formationChannelID=defaultBlackHoleComponent%addIntegerRank0MetaProperty(var_str('blackHoleSeedsFormationChannel'),'blackHole:blackHoleSeedsFormationChannel',isCreator=.true.)
  ! A node with no black hole has an undetermined formation channel.
  node => treeNode()
  call Assert('node with no black hole'                      ,extractor%extract(node,time),int(blackHoleFormationChannelUndetermined       %ID,kind_int8))
  ! A black hole seeded by star cluster collapse must be reported as such.
  blackHole => node%blackHole(autoCreate=.true.)
  call blackHole%massSet                    (1.0d6                                                             )
  call blackHole%integerRank0MetaPropertySet(formationChannelID,blackHoleFormationChannelStarClusterCollapse%ID)
  call Assert('black hole seeded by star cluster collapse'   ,extractor%extract(node,time),int(blackHoleFormationChannelStarClusterCollapse%ID,kind_int8))
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  ! Clean up.
  call node%destroy()
  deallocate(node)
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()
end program Tests_Property_Extractor_Black_Hole_Formation_Channel
