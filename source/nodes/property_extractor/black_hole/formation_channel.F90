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
  Implements a node property extractor which reports the formation channel for the central black hole of a given node.
  !!}

  !![
  <nodePropertyExtractor name="nodePropertyExtractorBlackHoleFormationChannel" docformat="rst">
   <description>
   Extracts the formation channel identifier of the black hole seed in each node, as an integer value of the
   ``blackHoleFormationChannel`` enumeration (``undetermined`` or ``starClusterCollapse``). The meaning of each integer value is
   listed in the description attribute of the output dataset.
   </description>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorIntegerScalar) :: nodePropertyExtractorBlackHoleFormationChannel
     !!{RST
     A node property extractor class which extracts the formation channel for black hole seeds.
     !!}
     private
     integer :: blackHoleSeedsFormationChannelID
   contains
     procedure :: extract     => blackHoleFormationChannelExtract
     procedure :: name        => blackHoleFormationChannelName
     procedure :: description => blackHoleFormationChannelDescription
  end type nodePropertyExtractorBlackHoleFormationChannel

  interface nodePropertyExtractorBlackHoleFormationChannel
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorBlackHoleFormationChannel` property extractor class.
     !!}
     module procedure blackHoleFormationChannelConstructorParameters
     module procedure blackHoleFormationChannelConstructorInternal
  end interface nodePropertyExtractorBlackHoleFormationChannel

contains

  function blackHoleFormationChannelConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorBlackHoleFormationChannel` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type(nodePropertyExtractorBlackHoleFormationChannel)                :: self
    type(inputParameters                               ), intent(inout) :: parameters

    self=nodePropertyExtractorBlackHoleFormationChannel()
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function blackHoleFormationChannelConstructorParameters

  function blackHoleFormationChannelConstructorInternal() result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorBlackHoleFormationChannel` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorBlackHoleFormationChannel) :: self
    
    !![
    <addMetaProperty component="blackHole" name="blackHoleSeedsFormationChannel" type="integer" id="self%blackHoleSeedsFormationChannelID" isCreator="no"/>
    !!]
    return
  end function blackHoleFormationChannelConstructorInternal

  function blackHoleFormationChannelExtract(self,node,time,instance)
    !!{RST
    Implement a ``blackHoleFormationChannel`` node property extractor.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBlackHole
    use :: Black_Hole_Seeds, only : blackHoleFormationChannelUndetermined
    implicit none
    integer         (kind_int8                                     )                          :: blackHoleFormationChannelExtract
    class           (nodePropertyExtractorBlackHoleFormationChannel), intent(inout)           :: self
    type            (treeNode                                      ), intent(inout), target   :: node
    double precision                                                , intent(in   )           :: time
    type            (multiCounter                                  ), intent(inout), optional :: instance
    class           (nodeComponentBlackHole                        )               , pointer  :: blackHole
    !$GLC attributes unused :: instance, time

    blackHoleFormationChannelExtract =  blackHoleFormationChannelUndetermined%ID
    blackHole                        => node                                 %blackHole()
    select type (blackHole)
    type is (nodeComponentBlackHole)
       ! No black hole exists - the formation channel is undetermined.
    class default
       ! Extract the formation channel. The meta-property is created only by the black hole seeding operator - if no class
       ! creates it the formation channel is undetermined.
       if (blackHole%integerRank0MetaPropertyIsCreated(self%blackHoleSeedsFormationChannelID))                              &
            & blackHoleFormationChannelExtract=blackHole%integerRank0MetaPropertyGet(self%blackHoleSeedsFormationChannelID)
    end select
    return
  end function blackHoleFormationChannelExtract

  function blackHoleFormationChannelName(self)
    !!{RST
    Return the name of the blackHoleFormationChannel property.
    !!}
    implicit none
    type (varying_string                                )                :: blackHoleFormationChannelName
    class(nodePropertyExtractorBlackHoleFormationChannel), intent(inout) :: self
    !$GLC attributes unused :: self
  
    blackHoleFormationChannelName=var_str('blackHoleSeedsFormationChannel')
    return
  end function blackHoleFormationChannelName
  
  function blackHoleFormationChannelDescription(self) result(description)
    !!{RST
    Return a description of the blackHoleFormationChannel property.
    !!}
    use :: Black_Hole_Seeds, only : blackHoleFormationChannelMin, blackHoleFormationChannelMax, enumerationBlackHoleFormationChannelDecode
    implicit none
    type     (varying_string                                )                :: description
    class    (nodePropertyExtractorBlackHoleFormationChannel), intent(inout) :: self
    integer                                                                  :: i
    character(len=2                                         )                :: label      , separator
    !$GLC attributes unused :: self

    description='Indicates the formation channel of the black hole seed:'
    do i=blackHoleFormationChannelMin,blackHoleFormationChannelMax
       write (label,'(i2)') i
       if (i == blackHoleFormationChannelMax) then
          separator="."
       else
          separator=";"
       end if
       description=description//char(10)//"   "//label//" = "//enumerationBlackHoleFormationChannelDecode(i)//trim(separator)
    end do
    return
  end function blackHoleFormationChannelDescription
