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

  use :: Black_Hole_Accretion_Rates, only : blackHoleAccretionRateClass

  !![
  <nodePropertyExtractor name="nodePropertyExtractorMassAccretionRateBlackHoles" docformat="rst">
   <description>
   Extracts a list of mass accretion rates for all supermassive black holes in each node, enabling output of per-black-hole accretion activity for analysis of AGN populations and feedback.
   </description>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorList) :: nodePropertyExtractorMassAccretionRateBlackHoles
     !!{RST
     A property extractor which extracts a list of all super-massive black hole mass accretion rates.
     !!}
     private
     class(blackHoleAccretionRateClass), pointer :: blackHoleAccretionRate_ => null()
   contains
     final     ::                 massAccretionRateBlackHolesDestructor
     procedure :: elementCount => massAccretionRateBlackHolesElementCount
     procedure :: extract      => massAccretionRateBlackHolesExtract
     procedure :: names        => massAccretionRateBlackHolesNames
     procedure :: descriptions => massAccretionRateBlackHolesDescriptions
     procedure :: unitsInSI    => massAccretionRateBlackHolesUnitsInSI
     procedure :: units       => massAccretionRateBlackHolesUnits
  end type nodePropertyExtractorMassAccretionRateBlackHoles

  interface nodePropertyExtractorMassAccretionRateBlackHoles
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorMassAccretionRateBlackHoles` property extractor class.
     !!}
     module procedure massAccretionRateBlackHolesConstructorParameters
     module procedure massAccretionRateBlackHolesConstructorInternal
  end interface nodePropertyExtractorMassAccretionRateBlackHoles

contains

  function massAccretionRateBlackHolesConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorMassAccretionRateBlackHoles` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (nodePropertyExtractorMassAccretionRateBlackHoles)                :: self
    type (inputParameters                                 ), intent(inout) :: parameters
    class(blackHoleAccretionRateClass                     ), pointer       :: blackHoleAccretionRate_

    !![
    <objectBuilder class="blackHoleAccretionRate" name="blackHoleAccretionRate_" source="parameters"/>
    !!]
    self=nodePropertyExtractorMassAccretionRateBlackHoles(blackHoleAccretionRate_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="blackHoleAccretionRate_"/>
    !!]
    return
  end function massAccretionRateBlackHolesConstructorParameters

  function massAccretionRateBlackHolesConstructorInternal(blackHoleAccretionRate_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorMassAccretionRateBlackHoles` property extractor class.
    !!}
    implicit none
    type (nodePropertyExtractorMassAccretionRateBlackHoles)                        :: self
    class(blackHoleAccretionRateClass                     ), intent(in   ), target :: blackHoleAccretionRate_
    !![
    <constructorAssign variables="*blackHoleAccretionRate_"/>
    !!]

    return
  end function massAccretionRateBlackHolesConstructorInternal

  subroutine massAccretionRateBlackHolesDestructor(self)
    !!{RST
    Destructor for the massAccretionRateBlackHoles property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorMassAccretionRateBlackHoles), intent(inout) :: self

    !![
    <objectDestructor name="self%blackHoleAccretionRate_"/>
    !!]                                                                                                                                                                                                               
    return
  end subroutine massAccretionRateBlackHolesDestructor

  integer function massAccretionRateBlackHolesElementCount(self)
    !!{RST
    Return a count of the number of properties extracted.
    !!}
    implicit none
    class(nodePropertyExtractorMassAccretionRateBlackHoles), intent(inout) :: self

    massAccretionRateBlackHolesElementCount=1
    return
  end function massAccretionRateBlackHolesElementCount

  function massAccretionRateBlackHolesExtract(self,node,instance) result(massAccretionRate)
    !!{RST
    Implement an output extractor for the mass accretion rates of all supermassive black holes.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBlackHole
    implicit none
    double precision                                                  , dimension(:,:), allocatable :: massAccretionRate
    class           (nodePropertyExtractorMassAccretionRateBlackHoles), intent(inout)               :: self
    type            (treeNode                                        ), intent(inout)               :: node
    type            (multiCounter                                    ), intent(inout) , optional    :: instance
    class           (nodeComponentBlackHole                          )                , pointer     :: blackHole
    integer                                                                                         :: i                                  , countBlackHoles
    double precision                                                                                :: rateMassAccretionSpheroid          , rateMassAccretionCGM, &
        &                                                                                              rateMassAccretionNuclearStarCluster
    !$GLC attributes unused :: instance

    countBlackHoles=node%blackHoleCount()
    allocate(massAccretionRate(countBlackHoles,1))
    do i=1,countBlackHoles
       blackHole                =>  node%blackHole(instance=i)
       call self%blackHoleAccretionRate_%rateAccretion(blackHole,rateMassAccretionSpheroid,rateMassAccretionCGM,rateMassAccretionNuclearStarCluster)
       massAccretionRate  (i,1) =  +rateMassAccretionSpheroid           &
            &                      +rateMassAccretionCGM                &
            &                      +rateMassAccretionNuclearStarCluster  
    end do
    return
  end function massAccretionRateBlackHolesExtract

  subroutine massAccretionRateBlackHolesNames(self,names)
    !!{RST
    Return the names of the ``massAccretionRateBlackHoles`` properties.
    !!}
    implicit none
    class(nodePropertyExtractorMassAccretionRateBlackHoles), intent(inout)                             :: self
    type (varying_string                                  ), intent(inout), dimension(:) , allocatable :: names
    !$GLC attributes unused :: self

    allocate(names(1))
    names(1)=var_str('massAccretionRateBlackHoles')
    return
  end subroutine massAccretionRateBlackHolesNames

  subroutine massAccretionRateBlackHolesDescriptions(self,descriptions)
    !!{RST
    Return the descriptions of the ``massAccretionRateBlackHoles`` properties.
    !!}
    implicit none
    class(nodePropertyExtractorMassAccretionRateBlackHoles), intent(inout)                             :: self
    type (varying_string                                  ), intent(inout), dimension(:) , allocatable :: descriptions
    !$GLC attributes unused :: self

    allocate(descriptions(1))
    descriptions(1)=var_str('Mass accretion rates of super-massive black holes in this galaxy.')
    return
  end subroutine massAccretionRateBlackHolesDescriptions

  function massAccretionRateBlackHolesUnitsInSI(self) result(unitsInSI)
    !!{RST
    Return the units of the ``massAccretionRateBlackHoles`` properties in the SI system.
    !!}
    use :: Numerical_Constants_Astronomical, only : massSolar, gigaYear
    implicit none
    double precision                                                  , dimension(:) , allocatable :: unitsInSI
    class           (nodePropertyExtractorMassAccretionRateBlackHoles), intent(inout)              :: self
    !$GLC attributes unused :: self

    allocate(unitsInSI(1))
    unitsInSI(1)=massSolar/gigaYear
    return
  end function massAccretionRateBlackHolesUnitsInSI

  function massAccretionRateBlackHolesUnits(self) result(units)
    !!{RST
    Return the units of the massAccretionRateBlackHoles properties.
    !!}
    use :: Units_MetaData, only : unitType
    implicit none
    type            (unitType                                        ), dimension(:) , allocatable :: units
    class           (nodePropertyExtractorMassAccretionRateBlackHoles), intent(inout)              :: self
    double precision                                                  , dimension(:) , allocatable :: siValues
    integer                                                                                        :: i

    siValues=self%unitsInSI()
    allocate(units(size(siValues)))
    do i=1,size(siValues)
       units(i)=unitType(siValues(i),description='M☉/Gyr',quantity='solMass/Gyr')
    end do
    return
  end function massAccretionRateBlackHolesUnits
