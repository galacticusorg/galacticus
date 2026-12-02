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
  Implements a property extractor class for the enclosed mass at a set of radii.
  !!}
  use :: Dark_Matter_Halo_Scales             , only : darkMatterHaloScaleClass
  use :: Galactic_Structure_Radii_Definitions, only : radiusDefinitions
  use :: Cosmology_Parameters                , only : cosmologyParametersClass

  !![
  <nodePropertyExtractor name="nodePropertyExtractorMassProfile" docformat="rst">
   <description>
   A property extractor that returns the enclosed mass profile (in :math:`\mathrm{M}_\odot`) at a user-specified set of radii, supporting a variety of radius definitions (virial radius multiples, disk/spheroid scale radii, half-mass radii, galactic mass or light fractions, and satellite bound-mass fractions). The ``radiusSpecifiers`` parameter specifies the list of radii; if ``includeRadii`` is ``true``, the actual radii in Mpc are also written to the output. The dark matter fraction from cosmological parameters is used to translate satellite bound mass into a corresponding dark matter radius.
   </description>
   <stateStorable>
    <!-- Not stored: radii - radius definitions, set by the constructor and never changed afterwards. -->
    <exclude variables="radii"/>
   </stateStorable>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorArray) :: nodePropertyExtractorMassProfile
     !!{RST
     A property extractor class for the enclosed mass at a set of radii.
     !!}
     private
     class  (darkMatterHaloScaleClass), pointer                   :: darkMatterHaloScale_ => null()
     class  (cosmologyParametersClass), pointer                   :: cosmologyParameters_ => null()
     integer                                                      :: radiiCount                             , elementCount_
     logical                                                      :: includeRadii
     type   (varying_string          ), allocatable, dimension(:) :: radiusSpecifiers
     type   (radiusDefinitions       )                            :: radii

     double precision                                             :: fractionDarkMatter
   contains
     final     ::                       massProfileDestructor
     procedure :: columnDescriptions => massProfileColumnDescriptions
     procedure :: size               => massProfileSize
     procedure :: elementCount       => massProfileElementCount
     procedure :: extract            => massProfileExtract
     procedure :: names              => massProfileNames
     procedure :: descriptions       => massProfileDescriptions
     procedure :: unitsInSI          => massProfileUnitsInSI
     procedure :: units       => massProfileUnits
  end type nodePropertyExtractorMassProfile

  interface nodePropertyExtractorMassProfile
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorMassProfile` property extractor class.
     !!}
     module procedure massProfileConstructorParameters
     module procedure massProfileConstructorInternal
  end interface nodePropertyExtractorMassProfile

contains

  function massProfileConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorMassProfile` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type   (nodePropertyExtractorMassProfile)                              :: self
    type   (inputParameters                 ), intent(inout)               :: parameters
    type   (varying_string                  ), allocatable  , dimension(:) :: radiusSpecifiers
    class  (darkMatterHaloScaleClass        ), pointer                     :: darkMatterHaloScale_
    class  (cosmologyParametersClass        ), pointer                     :: cosmologyParameters_
    logical                                                                :: includeRadii

    allocate(radiusSpecifiers(parameters%count('radiusSpecifiers')))
    !![
    <inputParameter docformat="rst">
      <name>radiusSpecifiers</name>
      <description>
      A list of radius specifiers at which to output the enclosed mass profile.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>includeRadii</name>
      <defaultValue>.false.</defaultValue>
      <description>
      Specifies whether or not the radii at which enclosed mass data are output should also be included in the output file.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
    !!]
    self=nodePropertyExtractorMassProfile(radiusSpecifiers,includeRadii,darkMatterHaloScale_,cosmologyParameters_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    <objectDestructor name="cosmologyParameters_"/>
    !!]
    return
  end function massProfileConstructorParameters

  function massProfileConstructorInternal(radiusSpecifiers,includeRadii,darkMatterHaloScale_,cosmologyParameters_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorMassProfile` property extractor class.
    !!}
    implicit none
    type   (nodePropertyExtractorMassProfile)                              :: self
    type   (varying_string                  ), intent(in   ), dimension(:) :: radiusSpecifiers
    class  (darkMatterHaloScaleClass        ), intent(in   ), target       :: darkMatterHaloScale_
    class  (cosmologyParametersClass        ), intent(in   ), target       :: cosmologyParameters_
    logical                                  , intent(in   )               :: includeRadii
    !![
    <constructorAssign variables="radiusSpecifiers, includeRadii, *darkMatterHaloScale_, *cosmologyParameters_"/>
    !!]

    if (includeRadii) then
       self%elementCount_=2
    else
       self%elementCount_=1
    end if
    self%radiiCount      =size(radiusSpecifiers)
    call self%radii%decode(radiusSpecifiers)
    self%fractionDarkMatter=+(                                         &
         &                    +self%cosmologyParameters_%OmegaMatter() &
         &                    -self%cosmologyParameters_%OmegaBaryon() &
         &                   )                                         &
         &                  /  self%cosmologyParameters_%OmegaMatter()
    return
  end function massProfileConstructorInternal

  subroutine massProfileDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorMassProfile` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorMassProfile), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    <objectDestructor name="self%cosmologyParameters_"/>
    !!]
    return
  end subroutine massProfileDestructor

  integer function massProfileElementCount(self,time)
    !!{RST
    Return the number of elements in the ``massProfile`` property extractors.
    !!}
    implicit none
    class           (nodePropertyExtractorMassProfile), intent(inout) :: self
    double precision                                  , intent(in   ) :: time
    !$GLC attributes unused :: time

    massProfileElementCount=self%elementCount_
    return
  end function massProfileElementCount

  function massProfileSize(self,time)
    !!{RST
    Return the number of array elements in the ``massProfile`` property extractors.
    !!}
    implicit none
    integer         (c_size_t                        )                :: massProfileSize
    class           (nodePropertyExtractorMassProfile), intent(inout) :: self
    double precision                                  , intent(in   ) :: time
    !$GLC attributes unused :: time

    massProfileSize=self%radiiCount
    return
  end function massProfileSize

  function massProfileExtract(self,node,time,instance)
    !!{RST
    Implement a ``massProfile`` property extractor.
    !!}
    use :: Galactic_Structure_Radii_Definitions, only : radiusResolver       , radiusUndefined
    use :: Galacticus_Nodes                    , only : treeNode
    use :: Mass_Distributions                  , only : massDistributionClass
    implicit none
    double precision                                  , dimension(:,:), allocatable :: massProfileExtract
    class           (nodePropertyExtractorMassProfile), intent(inout) , target      :: self
    type            (treeNode                        ), intent(inout) , target      :: node
    double precision                                  , intent(in   )               :: time
    type            (multiCounter                    ), intent(inout) , optional    :: instance
    class           (massDistributionClass           ), pointer                     :: massDistribution_
    type            (radiusResolver                  )                              :: resolver
    integer                                                                         :: i
    double precision                                                                :: radius
    !$GLC attributes unused :: time, instance

    allocate(massProfileExtract(self%radiiCount,self%elementCount_))
    resolver=radiusResolver(self%radii,node,self%darkMatterHaloScale_,fractionDarkMatter=self%fractionDarkMatter)
    do i=1,self%radiiCount
       call resolver%evaluate(i,radius)
       if (radius < 0.0d0) then
          ! The radius is undefined in this node - report the sentinel rather than evaluating the enclosed mass there.
          massProfileExtract       (i,1)=radiusUndefined
          if (self%includeRadii)                         &
               & massProfileExtract(i,2)=radiusUndefined
          cycle
       end if
       massDistribution_              => node             %massDistribution    (                                                  &
            &                                                                   componentType=self%radii%specifiers(i)%component, &
            &                                                                   massType     =self%radii%specifiers(i)%mass       &
            &                                                                  )
       massProfileExtract       (i,1) =  massDistribution_%massEnclosedBySphere(                                                  &
            &                                                                   radius       =                         radius     &
            &                                                                  )
       if (self%includeRadii)                                                                                                     &
            & massProfileExtract(i,2) =                                                                                radius
       !![
       <objectDestructor name="massDistribution_"/>
       !!]
    end do
    return
  end function massProfileExtract

  subroutine massProfileNames(self,names,time)
    !!{RST
    Return the names of the ``massProfile`` properties.
    !!}
    implicit none
    class           (nodePropertyExtractorMassProfile), intent(inout)                             :: self
    double precision                                  , intent(in   ), optional                   :: time
    type            (varying_string                  ), intent(inout), dimension(:) , allocatable :: names
    !$GLC attributes unused :: time

    allocate(names(self%elementCount_))
    names(1)="massProfile"
    if (self%includeRadii) names(2)="massProfileRadius"
    return
  end subroutine massProfileNames

  subroutine massProfileDescriptions(self,descriptions,time)
    !!{RST
    Return descriptions of the ``massProfile`` property.
    !!}
    implicit none
    class           (nodePropertyExtractorMassProfile), intent(inout)                             :: self
    double precision                                  , intent(in   ), optional                   :: time
    type            (varying_string                  ), intent(inout), dimension(:) , allocatable :: descriptions
    !$GLC attributes unused :: time

    allocate(descriptions(self%elementCount_))
    descriptions       (1)="Enclosed mass at a given radius [M☉]."
    if (self%includeRadii)                                                  &
         & descriptions(2)="Radius at which enclosed mass is output [Mpc]."
    return
  end subroutine massProfileDescriptions

  subroutine massProfileColumnDescriptions(self,descriptions,values,valuesDescription,valuesUnits,time)
    !!{RST
    Return column descriptions of the ``massProfile`` property.
    !!}
    implicit none
    class           (nodePropertyExtractorMassProfile), intent(inout)                            :: self
    double precision                                  , intent(in   ), optional                  :: time
    type            (varying_string                  ), intent(inout), dimension(:), allocatable :: descriptions
    double precision                                  , intent(inout), dimension(:), allocatable :: values 
    type            (varying_string                  ), intent(  out)                            :: valuesDescription
    type            (unitType                        ), intent(  out)                            :: valuesUnits
    !$GLC attributes unused :: time

    allocate(descriptions(self%radiiCount))
    allocate(values      (              0))
    valuesDescription=var_str('')
    valuesUnits      =unitType(1.0d0)
    descriptions     =self%radii%specifiers%name
    return
  end subroutine massProfileColumnDescriptions

  function massProfileUnitsInSI(self,time)
    !!{RST
    Return the units of the ``massProfile`` properties in the SI system.
    !!}
    use :: Numerical_Constants_Astronomical, only : massSolar, megaParsec
    implicit none
    double precision                                  , allocatable  , dimension(:) :: massProfileUnitsInSI
    class           (nodePropertyExtractorMassProfile), intent(inout)               :: self
    double precision                                  , intent(in   ), optional     :: time
    !$GLC attributes unused :: time

    allocate(massProfileUnitsInSI(self%elementCount_))
    massProfileUnitsInSI       (1)=massSolar
    if (self%includeRadii)                    &
         & massProfileUnitsInSI(2)=megaParsec
    return
  end function massProfileUnitsInSI

  function massProfileUnits(self,time) result(units)
    !!{RST
    Return the units of the mass profile properties.
    !!}
    use :: Numerical_Constants_Astronomical, only : megaParsec
    use :: Units_MetaData                  , only : unitType
    implicit none
    type            (unitType                        ), dimension(:) , allocatable :: units
    class           (nodePropertyExtractorMassProfile), intent(inout)              :: self
    double precision                                  , intent(in   ), optional    :: time
    double precision                                  , dimension(:) , allocatable :: siValues
    integer                                                                        :: i

    siValues=self%unitsInSI(time)
    allocate(units(size(siValues)))
    do i=1,size(siValues)
       units(i)=unitType(siValues(i),description='Solar masses',quantity='solMass')
    end do
    if (self%includeRadii) units(2)=unitType(megaParsec,description='Mpc',quantity='Mpc')
    return
  end function massProfileUnits
