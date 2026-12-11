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
Implements a stellar metallicity output analysis property extractor class.
!!}

  !![
  <nodePropertyExtractor name="nodePropertyExtractorMetallicityStellar" docformat="rst">
   <description>
   A property extractor that returns the stellar metallicity of a node, defined as the mass ratio of a specified element to hydrogen in the stellar component, :math:`Z_\star = M_X / M_\mathrm{H}`, summed over disk and spheroid stars. The ``element`` parameter specifies the atomic symbol (e.g.\ ``Fe``, ``O``) for the metal used in the definition. Only elements tracked by the abundances structure are valid choices. Returns zero for nodes with no stellar mass, and tracks the mass-weighted mean metallicity of all stars formed.
   </description>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorScalar) :: nodePropertyExtractorMetallicityStellar
     !!{RST
     A stellar metallicity output analysis property extractor class.
     !!}
     private
     integer          :: indexElement
     character(len=3) :: element
   contains
     procedure :: extract     => metallicityStellarExtract
     procedure :: name        => metallicityStellarName
     procedure :: description => metallicityStellarDescription
     procedure :: unitsInSI   => metallicityStellarUnitsInSI
     procedure :: units       => metallicityStellarUnits
  end type nodePropertyExtractorMetallicityStellar

  interface nodePropertyExtractorMetallicityStellar
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorMetallicityStellar` property extractor class.
     !!}
     module procedure metallicityStellarConstructorParameters
     module procedure metallicityStellarConstructorInternal
  end interface nodePropertyExtractorMetallicityStellar

contains

  function metallicityStellarConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorMetallicityStellar` property extractor class which takes a parameter set as input.
    !!}
    use :: Abundances_Structure, only : Abundances_Index_From_Name
    use :: Input_Parameters    , only : inputParameter            , inputParameters
    use :: Error               , only : Error_Report
    implicit none
    type     (nodePropertyExtractorMetallicityStellar)                :: self
    type     (inputParameters                        ), intent(inout) :: parameters
    integer                                                           :: indexElement
    character(len=3                                  )                :: element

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
    self=nodePropertyExtractorMetallicityStellar(indexElement)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function metallicityStellarConstructorParameters

  function metallicityStellarConstructorInternal(indexElement) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorMetallicityStellar` property extractor class.
    !!}
    use :: Abundances_Structure, only : Abundances_Names, Abundances_Property_Count
    use :: Error               , only : Error_Report
    use :: ISO_Varying_String  , only : var_str
    use :: String_Handling     , only : operator(//)
    implicit none
    type(nodePropertyExtractorMetallicityStellar)                :: self
    integer                                      , intent(in   ) :: indexElement
    !![
    <constructorAssign variables="indexElement"/>
    !!]

    ! Index 1 is the total metallicity, so tracked elements have indices from 2 to the number of abundance properties.
    if (indexElement < 2 .or. indexElement > Abundances_Property_Count())                                           &
         & call Error_Report(var_str('element index ')//indexElement//' does not correspond to a tracked element'// &
         &                   {introspection:location}                                                               )
    self%element=Abundances_Names(indexElement)
    return
  end function metallicityStellarConstructorInternal

  double precision function metallicityStellarExtract(self,node,instance)
    !!{RST
    Extracts the metallicity (defined as the mass ratio of a specified element to hydrogen) in the stellar component.
    !!}
    use :: Abundances_Structure, only : abundances
    use :: Galacticus_Nodes    , only : nodeComponentDisk, nodeComponentSpheroid, treeNode
    implicit none
    class           (nodePropertyExtractorMetallicityStellar), intent(inout), target       :: self
    type            (treeNode                               ), intent(inout), target       :: node
    type            (multiCounter                           ), intent(inout), optional     :: instance
    class           (nodeComponentDisk                      ), pointer                     :: disk
    class           (nodeComponentSpheroid                  ), pointer                     :: spheroid
    double precision                                         , allocatable  , dimension(:) :: massElementsDisk, massElementsSpheroid
    type            (abundances                             )                              :: abundancesDisk  , abundancesSpheroid
    integer                                                                                :: countElements
    !$GLC attributes unused :: self, instance

    disk               => node    %disk             ()
    spheroid           => node    %spheroid         ()
    abundancesDisk     =  disk    %abundancesStellar()
    abundancesSpheroid =  spheroid%abundancesstellar()
    if (disk%massStellar() > 0.0d0 .or. spheroid%massStellar() > 0.0d0) then
       countElements=abundancesDisk%serializeCount()
       allocate(massElementsDisk    (countElements))
       allocate(massElementsSpheroid(countElements))
       call abundancesDisk    %serialize(massElementsDisk    )
       call abundancesSpheroid%serialize(massElementsSpheroid)
       ! Preserve element masses above, then convert the local abundances to mass fractions for the hydrogen calculation.
       if (disk    %massStellar() > 0.0d0) call abundancesDisk    %massToMassFraction(disk    %massStellar())
       if (spheroid%massStellar() > 0.0d0) call abundancesSpheroid%massToMassFraction(spheroid%massStellar())
       metallicityStellarExtract=+(                                                                  &
            &                      +massElementsDisk    (self%indexElement)                          &
            &                      +massElementsSpheroid(self%indexElement)                          &
            &                     )                                                                  &
            &                    /(                                                                  &
            &                      +disk    %massStellar()*abundancesDisk    %hydrogenMassFraction() &
            &                      +spheroid%massStellar()*abundancesSpheroid%hydrogenMassFraction() &
            &                     )
    else
       metallicityStellarExtract=0.0d0
    end if
    return
  end function metallicityStellarExtract

  function metallicityStellarName(self)
    !!{RST
    Return the name of the metallicityStellar property.
    !!}
    use :: Abundances_Structure, only : Abundances_Names
    implicit none
    type (varying_string                         )                :: metallicityStellarName
    class(nodePropertyExtractorMetallicityStellar), intent(inout) :: self
    !$GLC attributes unused :: self

    metallicityStellarName=var_str('metallicityStellar')//Abundances_Names(self%indexElement)
    return
  end function metallicityStellarName

  function metallicityStellarDescription(self)
    !!{RST
    Return a description of the metallicityStellar property.
    !!}
    use :: Abundances_Structure, only : Abundances_Names
    implicit none
    type (varying_string                         )                :: metallicityStellarDescription
    class(nodePropertyExtractorMetallicityStellar), intent(inout) :: self
    !$GLC attributes unused :: self

    metallicityStellarDescription=var_str('The metallicity ')//Abundances_Names(self%indexElement)//'/H (by mass) of the stellar component.'
    return
  end function metallicityStellarDescription

  double precision function metallicityStellarUnitsInSI(self)
    !!{RST
    Return the units of the metallicityStellar property in the SI system.
    !!}
    implicit none
    class(nodePropertyExtractorMetallicityStellar), intent(inout) :: self
    !$GLC attributes unused :: self

    metallicityStellarUnitsInSI=1.0d0
    return
  end function metallicityStellarUnitsInSI

  function metallicityStellarUnits(self) result(units)
    !!{RST
    Return the units of the metallicityStellar property.
    !!}
    use :: Units_MetaData, only : unitType
    implicit none
    type (unitType                               )                :: units
    class(nodePropertyExtractorMetallicityStellar), intent(inout) :: self
    !$GLC attributes unused :: self

    units=unitType(self%unitsInSI())
    return
  end function metallicityStellarUnits
