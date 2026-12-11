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

!+    Contributions to this file made by: Andrew Robertson, ChatGPT, Claude.

!!{RST
Implements an ISM metallicity output analysis property extractor class.
!!}

  !![
  <nodePropertyExtractor name="nodePropertyExtractorMetallicityISM" docformat="rst">
   <description>
   A property extractor that returns the gas-phase metallicity of the interstellar medium (ISM), defined as the mass ratio of a specified element to hydrogen, :math:`Z = M_X / M_\mathrm{H}`, summed over disk and spheroid gas components. The ``element`` parameter specifies the atomic symbol (e.g.\ ``Fe``, ``O``, ``Si``) for the element used to define metallicity. Only elements being actively tracked in the abundances structure are valid choices. Returns zero for nodes with no cold gas.
   </description>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorScalar) :: nodePropertyExtractorMetallicityISM
     !!{RST
     An ISM metallicity output analysis property extractor class.
     !!}
     private
     integer          :: indexElement
     character(len=3) :: element
   contains
     procedure :: extract     => metallicityISMExtract
     procedure :: name        => metallicityISMName
     procedure :: description => metallicityISMDescription
     procedure :: unitsInSI   => metallicityISMUnitsInSI
     procedure :: units       => metallicityISMUnits
  end type nodePropertyExtractorMetallicityISM

  interface nodePropertyExtractorMetallicityISM
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorMetallicityISM` property extractor class.
     !!}
     module procedure metallicityISMConstructorParameters
     module procedure metallicityISMConstructorInternal
  end interface nodePropertyExtractorMetallicityISM

contains

  function metallicityISMConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorMetallicityISM` property extractor class which takes a parameter set as input.
    !!}
    use :: Abundances_Structure, only : Abundances_Index_From_Name
    use :: Input_Parameters    , only : inputParameter            , inputParameters
    use :: Error               , only : Error_Report
    implicit none
    type     (nodePropertyExtractorMetallicityISM)                :: self
    type     (inputParameters                    ), intent(inout) :: parameters
    integer                                                       :: indexElement
    character(len=3                              )                :: element

    !![
    <inputParameter docformat="rst">
      <name>element</name>
      <source>parameters</source>
      <description>
      The atomic symbol for the element to use to define metallicity.
      </description>
    </inputParameter>
    !!]
    indexElement=Abundances_Index_From_Name(element)
    if (indexElement < 0) call Error_Report('element "'//trim(element)//'" is not being tracked'//{introspection:location})
    self=nodePropertyExtractorMetallicityISM(indexElement)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function metallicityISMConstructorParameters

  function metallicityISMConstructorInternal(indexElement) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorMetallicityISM` property extractor class.
    !!}
    use :: Abundances_Structure, only : Abundances_Names, Abundances_Property_Count
    use :: Error               , only : Error_Report
    use :: ISO_Varying_String  , only : var_str
    use :: String_Handling     , only : operator(//)
    implicit none
    type(nodePropertyExtractorMetallicityISM)                :: self
    integer                                  , intent(in   ) :: indexElement
    !![
    <constructorAssign variables="indexElement"/>
    !!]

    ! Index 1 is the total metallicity, so tracked elements have indices from 2 to the number of abundance properties.
    if (indexElement < 2 .or. indexElement > Abundances_Property_Count())                                           &
         & call Error_Report(var_str('element index ')//indexElement//' does not correspond to a tracked element'// &
         &                   {introspection:location}                                                               )
    self%element=Abundances_Names(indexElement)
    return
  end function metallicityISMConstructorInternal

  double precision function metallicityISMExtract(self,node,instance)
    !!{RST
    Extracts the metallicity (defined as the mass ratio of a specified element to hydrogen) in the ISM.
    !!}
    use :: Abundances_Structure, only : abundances
    use :: Galacticus_Nodes    , only : nodeComponentDisk, nodeComponentSpheroid, treeNode
    implicit none
    class           (nodePropertyExtractorMetallicityISM), intent(inout), target       :: self
    type            (treeNode                           ), intent(inout), target       :: node
    type            (multiCounter                       ), intent(inout), optional     :: instance
    class           (nodeComponentDisk                  ), pointer                     :: disk
    class           (nodeComponentSpheroid              ), pointer                     :: spheroid
    double precision                                     , allocatable  , dimension(:) :: massElementsDisk, massElementsSpheroid
    type            (abundances                         )                              :: abundancesDisk  , abundancesSpheroid
    integer                                                                            :: countElements
    !$GLC attributes unused :: self, instance

    disk               => node    %disk         ()
    spheroid           => node    %spheroid     ()
    abundancesDisk     =  disk    %abundancesGas()
    abundancesSpheroid =  spheroid%abundancesGas()
    if (disk%massGas() > 0.0d0 .or. spheroid%massGas() > 0.0d0) then
       countElements=abundancesDisk%serializeCount()
       allocate(massElementsDisk    (countElements))
       allocate(massElementsSpheroid(countElements))
       call abundancesDisk    %serialize(massElementsDisk    )
       call abundancesSpheroid%serialize(massElementsSpheroid)
       ! Preserve element masses above, then convert the local abundances to mass fractions for the hydrogen calculation.
       if (disk    %massGas() > 0.0d0) call abundancesDisk    %massToMassFraction(disk    %massGas())
       if (spheroid%massGas() > 0.0d0) call abundancesSpheroid%massToMassFraction(spheroid%massGas())
       metallicityISMExtract=+(                                                              &
            &                  +massElementsDisk    (self%indexElement)                      &
            &                  +massElementsSpheroid(self%indexElement)                      &
            &                 )                                                              &
            &                /(                                                              &
            &                  +disk    %massGas()*abundancesDisk    %hydrogenMassFraction() &
            &                  +spheroid%massGas()*abundancesSpheroid%hydrogenMassFraction() &
            &                 )
    else
       metallicityISMExtract=0.0d0
    end if
    return
  end function metallicityISMExtract


  function metallicityISMName(self)
    !!{RST
    Return the name of the metallicityISM property.
    !!}
    use :: Abundances_Structure, only : Abundances_Names
    implicit none
    type (varying_string                     )                :: metallicityISMName
    class(nodePropertyExtractorMetallicityISM), intent(inout) :: self
    !$GLC attributes unused :: self

    metallicityISMName=var_str('metallicityISM')//Abundances_Names(self%indexElement)
    return
  end function metallicityISMName

  function metallicityISMDescription(self)
    !!{RST
    Return a description of the metallicityISM property.
    !!}
    use :: Abundances_Structure, only : Abundances_Names
    implicit none
    type (varying_string                     )                :: metallicityISMDescription
    class(nodePropertyExtractorMetallicityISM), intent(inout) :: self
    !$GLC attributes unused :: self

    metallicityISMDescription=var_str('The metallicity ')//Abundances_Names(self%indexElement)//'/H (by mass) of the interstellar medium.'
    return
  end function metallicityISMDescription

  double precision function metallicityISMUnitsInSI(self)
    !!{RST
    Return the units of the metallicityISM property in the SI system.
    !!}
    implicit none
    class(nodePropertyExtractorMetallicityISM), intent(inout) :: self
    !$GLC attributes unused :: self

    metallicityISMUnitsInSI=1.0d0
    return
  end function metallicityISMUnitsInSI

  function metallicityISMUnits(self) result(units)
    !!{RST
    Return the units of the metallicityISM property.
    !!}
    use :: Units_MetaData, only : unitType
    implicit none
    type (unitType                           )                :: units
    class(nodePropertyExtractorMetallicityISM), intent(inout) :: self
    !$GLC attributes unused :: self

    units=unitType(self%unitsInSI())
    return
  end function metallicityISMUnits
