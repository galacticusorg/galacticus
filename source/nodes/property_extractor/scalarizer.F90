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
Implements an output analysis property extractor class that scalarizes one element from an array node property extractor.
!!}

  !![
  <nodePropertyExtractor name="nodePropertyExtractorScalarizer" docformat="rst">
   <description>
   A property extractor that wraps an array, tuple, or multi :galacticus-class:`nodePropertyExtractorClass` and returns a single
   scalar value by selecting one entry from it. The ``element`` parameter specifies which element index to extract; for array
   extractors an additional ``item`` parameter selects the item (row) within the array. For multi extractors ``element`` indexes
   the flattened list of the double-precision properties emitted, each of which must be of rank zero. This allows individual
   components of compound property arrays (e.g. a single radial bin from a density profile, or one filter band from a magnitude
   tuple), or a single property of a multi extractor (e.g. the summed, attenuated luminosity emitted by
   :galacticus-class:`nodePropertyExtractorDustAttenuation`), to be extracted as independent scalar output datasets.
   </description>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorScalar) :: nodePropertyExtractorScalarizer
     !!{RST
     A property extractor output analysis class that scalarizes one element from an array node property extractor.
     !!}
     private
     integer                                      :: item                            , element
     class  (nodePropertyExtractorClass), pointer :: nodePropertyExtractor_ => null()
   contains
     final     ::                 scalarizerDestructor
     procedure :: extract      => scalarizerExtract
     procedure :: addInstances => scalarizerAddInstances
     procedure :: name         => scalarizerName
     procedure :: description  => scalarizerDescription
     procedure :: unitsInSI    => scalarizerUnitsInSI
     procedure :: units        => scalarizerUnits
     procedure :: quantity     => scalarizerQuantity
     procedure :: type         => scalarizerType
  end type nodePropertyExtractorScalarizer

  interface nodePropertyExtractorScalarizer
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorScalarizer` property extractor class.
     !!}
     module procedure scalarizerConstructorParameters
     module procedure scalarizerConstructorInternal
  end interface nodePropertyExtractorScalarizer

contains

  function scalarizerConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorScalarizer` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type   (nodePropertyExtractorScalarizer)                :: self
    type   (inputParameters                ), intent(inout) :: parameters
    class  (nodePropertyExtractorClass     ), pointer       :: nodePropertyExtractor_
    integer                                                 :: item                  , element

    !![
    <objectBuilder class="nodePropertyExtractor" name="nodePropertyExtractor_" source="parameters"/>
    <inputParameter docformat="rst">
      <name>element</name>
      <description>
      The element to scalarize from the array.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    select type (nodePropertyExtractor_)
    class is (nodePropertyExtractorArray)
       !![
       <inputParameter docformat="rst">
	 <name>item</name>
	 <description>
	 The item to scalarize from the array.
	 </description>
	 <source>parameters</source>
       </inputParameter>
       !!]
    class default
       ! "item" is not relevant for non-array extractors.
       item=-1
    end select
    self=nodePropertyExtractorScalarizer(item,element,nodePropertyExtractor_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="nodePropertyExtractor_"/>
    !!]
    return
  end function scalarizerConstructorParameters

  function scalarizerConstructorInternal(item,element,nodePropertyExtractor_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorScalarizer` property extractor class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type   (nodePropertyExtractorScalarizer)                        :: self
    integer                                 , intent(in   )         :: item                  , element
    class  (nodePropertyExtractorClass     ), intent(in   ), target :: nodePropertyExtractor_
    !![
    <constructorAssign variables="item, element, *nodePropertyExtractor_"/>
    !!]

    if (element < 1) call Error_Report('element must be at least 1'//{introspection:location})
    select type (nodePropertyExtractor__ => self%nodePropertyExtractor_)
    class is (nodePropertyExtractorArray)
       if (item < 1) call Error_Report('item must be at least 1'//{introspection:location})
    class is (nodePropertyExtractorTuple)
       ! This is as expected.
    class is (nodePropertyExtractorMulti)
       ! This is as expected.
    class default
       call Error_Report('class must be nodePropertyExtractorArray, nodePropertyExtractorTuple, or nodePropertyExtractorMulti'//{introspection:location})
    end select
    return
  end function scalarizerConstructorInternal

  subroutine scalarizerDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorScalarizer` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorScalarizer), intent(inout) :: self

    !![
    <objectDestructor name="self%nodePropertyExtractor_"/>
    !!]
    return
  end subroutine scalarizerDestructor

  double precision function scalarizerExtract(self,node,instance)
    !!{RST
    Implement a scalarizer output analysis.
    !!}
    use :: Error           , only : Error_Report
    use :: Galacticus_Nodes, only : nodeComponentBasic, treeNode
    use :: Poly_Ranks      , only : polyRankDouble
    implicit none
    class           (nodePropertyExtractorScalarizer), intent(inout), target         :: self
    type            (treeNode                       ), intent(inout), target         :: node
    type            (multiCounter                   ), intent(inout), optional       :: instance
    class           (nodeComponentBasic             ), pointer                       :: basic
    double precision                                 , allocatable  , dimension(:,:) :: array
    double precision                                 , allocatable  , dimension(  :) :: tuple
    type            (polyRankDouble                 ), allocatable  , dimension(  :) :: properties

    select type (nodePropertyExtractor__ => self%nodePropertyExtractor_)
    class is (nodePropertyExtractorArray)
       basic => node%basic()
       if (self%item    > nodePropertyExtractor__%size        (basic%time())) call Error_Report('item exceeds size of array'    //{introspection:location})
       if (self%element > nodePropertyExtractor__%elementCount(basic%time())) call Error_Report('element exceeds count of array'//{introspection:location})
       array            =nodePropertyExtractor__%extract(node     ,basic%time   (),instance)
       scalarizerExtract=array                          (self%item,self %element           )
    class is (nodePropertyExtractorTuple)
       basic => node%basic()
       if (self%element > nodePropertyExtractor__%elementCount(basic%time())) call Error_Report('element exceeds count of tuple'//{introspection:location})
       tuple            =nodePropertyExtractor__%extract(node     ,basic%time   (),instance)
       scalarizerExtract=tuple                          (          self %element           )
    class is (nodePropertyExtractorMulti)
       basic => node%basic()
       if (self%element > nodePropertyExtractor__%elementCount(elementTypeDouble,basic%time())) call Error_Report('element exceeds count of multi'//{introspection:location})
       properties       =nodePropertyExtractor__%extractDouble(node,basic%time(),instance)
       if (properties(self%element)%rank() /= 0                                               ) call Error_Report('element of multi is not of rank zero'//{introspection:location})
       scalarizerExtract=properties(self%element)%data(1)
     class default
       scalarizerExtract=0.0d0
       call Error_Report('class must be nodePropertyExtractorArray, nodePropertyExtractorTuple, or nodePropertyExtractorMulti'//{introspection:location})
    end select
    return
  end function scalarizerExtract

  subroutine scalarizerAddInstances(self,node,instance)
    !!{RST
    Implement adding of instances to a scalarizer property extractor by forwarding to the wrapped extractor (which may, for
    example, be a lightcone extractor which adds an instance for each lightcone replicant).
    !!}
    use :: Galacticus_Nodes, only : treeNode
    implicit none
    class(nodePropertyExtractorScalarizer), intent(inout) :: self
    type (treeNode                       ), intent(inout) :: node
    type (multiCounter                   ), intent(inout) :: instance

    call self%nodePropertyExtractor_%addInstances(node,instance)
    return
  end subroutine scalarizerAddInstances

  function scalarizerName(self)
    !!{RST
    Return the name of the scalarizer property.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type (varying_string                 )                              :: scalarizerName
    class(nodePropertyExtractorScalarizer), intent(inout)               :: self
    type (varying_string                 ), allocatable  , dimension(:) :: names
    
    select type (nodePropertyExtractor__ => self%nodePropertyExtractor_)
    class is (nodePropertyExtractorArray)
       call nodePropertyExtractor__%names(                               names)
    class is (nodePropertyExtractorTuple)
       call nodePropertyExtractor__%names(                  -huge(0.0d0),names)
    class is (nodePropertyExtractorMulti)
       call nodePropertyExtractor__%names(elementTypeDouble,-huge(0.0d0),names)
    class default
       call Error_Report('class must be nodePropertyExtractorArray, nodePropertyExtractorTuple, or nodePropertyExtractorMulti'//{introspection:location})
    end select
    call scalarizerElementCheck(self,size(names))
    scalarizerName=names(self%element)
    return
   end function scalarizerName

  function scalarizerDescription(self)
    !!{RST
    Return a description of the scalarizer property.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type (varying_string                 )                              :: scalarizerDescription
    class(nodePropertyExtractorScalarizer), intent(inout)               :: self
    type (varying_string                 ), allocatable  , dimension(:) :: descriptions

    select type (nodePropertyExtractor__ => self%nodePropertyExtractor_)
    class is (nodePropertyExtractorArray)
       call nodePropertyExtractor__%descriptions(                               descriptions)
    class is (nodePropertyExtractorTuple)
       call nodePropertyExtractor__%descriptions(                  -huge(0.0d0),descriptions)
    class is (nodePropertyExtractorMulti)
       call nodePropertyExtractor__%descriptions(elementTypeDouble,-huge(0.0d0),descriptions)
    class default
       call Error_Report('class must be nodePropertyExtractorArray, nodePropertyExtractorTuple, or nodePropertyExtractorMulti'//{introspection:location})
    end select
    call scalarizerElementCheck(self,size(descriptions))
    scalarizerDescription=descriptions(self%element)
    return
  end function scalarizerDescription

  function scalarizerQuantity(self) result(quantity)
    !!{RST
    Return the class of the scalarized property, which is that of the extractor being scalarized. Analyses use this
    to decide how the property relates to the survey they compare against, so a scalarizer which did not forward it
    would leave any wrapped property looking like an unknown quantity.
    !!}
    implicit none
    type (enumerationOutputAnalysisPropertyQuantityType)                :: quantity
    class(nodePropertyExtractorScalarizer              ), intent(inout) :: self

    quantity=self%nodePropertyExtractor_%quantity()
    return
  end function scalarizerQuantity

  function scalarizerType(self) result(type)
    !!{RST
    Return the type of the scalarized property, which is that of the extractor being scalarized.
    !!}
    implicit none
    type (enumerationOutputAnalysisPropertyTypeType)                :: type
    class(nodePropertyExtractorScalarizer          ), intent(inout) :: self

    type=self%nodePropertyExtractor_%type()
    return
  end function scalarizerType

  double precision function scalarizerUnitsInSI(self)
    !!{RST
    Return the units of the scalarizer property in the SI system.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (nodePropertyExtractorScalarizer), intent(inout)               :: self
    double precision                                 , allocatable  , dimension(:) :: unitsInSI

    select type (nodePropertyExtractor__ => self%nodePropertyExtractor_)
    class is (nodePropertyExtractorArray)
       unitsInSI=nodePropertyExtractor__%unitsInSI(                              )
    class is (nodePropertyExtractorTuple)
       unitsInSI=nodePropertyExtractor__%unitsInSI(                  -huge(0.0d0))
    class is (nodePropertyExtractorMulti)
       unitsInSI=nodePropertyExtractor__%unitsInSI(elementTypeDouble,-huge(0.0d0))
    class default
       call Error_Report('class must be nodePropertyExtractorArray, nodePropertyExtractorTuple, or nodePropertyExtractorMulti'//{introspection:location})
    end select
    call scalarizerElementCheck(self,size(unitsInSI))
    scalarizerUnitsInSI=unitsInSI(self%element)
    return
  end function scalarizerUnitsInSI

  function scalarizerUnits(self) result(units)
    !!{RST
    Return the units of the scalarizer property.
    !!}
    use :: Units_MetaData, only : unitType
    implicit none
    type (unitType                       )                              :: units
    class(nodePropertyExtractorScalarizer), intent(inout)               :: self
    type (unitType                       ), allocatable  , dimension(:) :: units_

    select type (nodePropertyExtractor__ => self%nodePropertyExtractor_)
    class is (nodePropertyExtractorArray)
       units_=nodePropertyExtractor__%units(                              )
    class is (nodePropertyExtractorTuple)
       units_=nodePropertyExtractor__%units(                  -huge(0.0d0))
    class is (nodePropertyExtractorMulti)
       units_=nodePropertyExtractor__%units(elementTypeDouble,-huge(0.0d0))
    class default
       call Error_Report('class must be nodePropertyExtractorArray, nodePropertyExtractorTuple, or nodePropertyExtractorMulti'//{introspection:location})
    end select
    call scalarizerElementCheck(self,size(units_))
    units=units_(self%element)
    return
  end function scalarizerUnits

  subroutine scalarizerElementCheck(self,count)
    !!{RST
    Check that the element to be scalarized exists among the ``count`` properties described by the wrapped extractor. The
    metadata methods are called (by the outputter) before any property is extracted, so this check can not be left to
    ``extract``.
    !!}
    use :: Error             , only : Error_Report
    use :: ISO_Varying_String, only : var_str
    use :: String_Handling   , only : operator(//)
    implicit none
    class  (nodePropertyExtractorScalarizer), intent(in   ) :: self
    integer                                 , intent(in   ) :: count

    if (self%element > count) call Error_Report(var_str('element (')//self%element//') exceeds the number of properties ('//count//') of the wrapped extractor'//{introspection:location})
    return
  end subroutine scalarizerElementCheck
