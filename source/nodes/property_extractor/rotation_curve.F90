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
  Implements a property extractor class for the rotation curve at a set of radii.
  !!}
  use :: Dark_Matter_Halo_Scales             , only : darkMatterHaloScale, darkMatterHaloScaleClass
  use :: Cosmology_Parameters                , only : cosmologyParametersClass
  use :: Galactic_Structure_Radii_Definitions, only : radiusDefinitions

  !![
  <nodePropertyExtractor name="nodePropertyExtractorRotationCurve" docformat="rst">
   <description>
   A property extractor class for the rotation curve at a set of radii. The radii and types of rotation curve to output are specified by the ``radiusSpecifiers`` parameter. This parameter's value can contain multiple entries, each of which should be a valid :ref:`radius specifier &lt;manual-sec-radiusspecifiers&gt;`.
   </description>
   <stateStorable>
    <!-- Not stored: radii - radius definitions, set by the constructor and never changed afterwards. -->
    <exclude variables="radii"/>
   </stateStorable>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorArray) :: nodePropertyExtractorRotationCurve
     !!{RST
     A property extractor class for the rotation curve at a set of radii.
     !!}
     private
     class  (darkMatterHaloScaleClass), pointer                   :: darkMatterHaloScale_          => null()
     class  (cosmologyParametersClass), pointer                   :: cosmologyParameters_          => null()
     double precision                                             :: fractionDarkMatter
     integer                                                      :: radiiCount                             , elementCount_
     logical                                                      :: includeRadii
     type   (varying_string          ), allocatable, dimension(:) :: radiusSpecifiers
     type   (radiusDefinitions       )                            :: radii
   contains
     final     ::                       rotationCurveDestructor
     procedure :: columnDescriptions => rotationCurveColumnDescriptions
     procedure :: size               => rotationCurveSize
     procedure :: elementCount       => rotationCurveElementCount
     procedure :: extract            => rotationCurveExtract
     procedure :: names              => rotationCurveNames
     procedure :: descriptions       => rotationCurveDescriptions
     procedure :: unitsInSI          => rotationCurveUnitsInSI
     procedure :: units       => rotationCurveUnits
  end type nodePropertyExtractorRotationCurve

  interface nodePropertyExtractorRotationCurve
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorRotationCurve` property extractor class.
     !!}
     module procedure rotationCurveConstructorParameters
     module procedure rotationCurveConstructorInternal
  end interface nodePropertyExtractorRotationCurve

contains

  function rotationCurveConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorRotationCurve` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type   (nodePropertyExtractorRotationCurve)                              :: self
    type   (inputParameters                   ), intent(inout)               :: parameters
    type   (varying_string                    ), allocatable  , dimension(:) :: radiusSpecifiers
    class  (darkMatterHaloScaleClass          ), pointer                     :: darkMatterHaloScale_
    class  (cosmologyParametersClass          ), pointer                     :: cosmologyParameters_
    logical                                                                  :: includeRadii

    allocate(radiusSpecifiers(parameters%count('radiusSpecifiers')))
    !![
    <inputParameter docformat="rst">
      <name>radiusSpecifiers</name>
      <description>
      A list of radius specifiers at which to output the rotation curve.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>includeRadii</name>
      <defaultValue>.false.</defaultValue>
      <description>
      Specifies whether or not the radii at which rotation curve data are output should also be included in the output file.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
    !!]
    self=nodePropertyExtractorRotationCurve(radiusSpecifiers,includeRadii,darkMatterHaloScale_,cosmologyParameters_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    <objectDestructor name="cosmologyParameters_"/>
    !!]
    return
  end function rotationCurveConstructorParameters

  function rotationCurveConstructorInternal(radiusSpecifiers,includeRadii,darkMatterHaloScale_,cosmologyParameters_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorRotationCurve` property extractor class.
    !!}
    implicit none
    type   (nodePropertyExtractorRotationCurve)                              :: self
    type   (varying_string                    ), intent(in   ), dimension(:) :: radiusSpecifiers
    class  (darkMatterHaloScaleClass          ), intent(in   ), target       :: darkMatterHaloScale_
    class  (cosmologyParametersClass          ), intent(in   ), target       :: cosmologyParameters_
    logical                                    , intent(in   )               :: includeRadii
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
    ! Fraction of the bound mass of a satellite which is in its dark matter, for resolving "satelliteBoundMassFraction" radii.
    self%fractionDarkMatter=+(                                         &
         &                    +self%cosmologyParameters_%OmegaMatter() &
         &                    -self%cosmologyParameters_%OmegaBaryon() &
         &                   )                                         &
         &                  /  self%cosmologyParameters_%OmegaMatter()
    return
  end function rotationCurveConstructorInternal

  subroutine rotationCurveDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorRotationCurve` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorRotationCurve), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    <objectDestructor name="self%cosmologyParameters_"/>
    !!]
    return
  end subroutine rotationCurveDestructor

  integer function rotationCurveElementCount(self,time)
    !!{RST
    Return the number of elements in the ``rotationCurve`` property extractors.
    !!}
    implicit none
    class           (nodePropertyExtractorRotationCurve), intent(inout) :: self
    double precision                                    , intent(in   ) :: time
    !$GLC attributes unused :: time

    rotationCurveElementCount=self%elementCount_
    return
  end function rotationCurveElementCount

  function rotationCurveSize(self,time)
    !!{RST
    Return the number of array elements in the ``rotationCurve`` property extractors.
    !!}
    implicit none
    integer         (c_size_t                          )                :: rotationCurveSize
    class           (nodePropertyExtractorRotationCurve), intent(inout) :: self
    double precision                                    , intent(in   ) :: time
    !$GLC attributes unused :: time

    rotationCurveSize=self%radiiCount
    return
  end function rotationCurveSize

  function rotationCurveExtract(self,node,time,instance)
    !!{RST
    Implement a ``rotationCurve`` property extractor.
    !!}
    use :: Galactic_Structure_Radii_Definitions, only : radiusResolver       , radiusUndefined
    use :: Galacticus_Nodes                    , only : treeNode
    use :: Mass_Distributions                  , only : massDistributionClass
    implicit none
    double precision                                    , dimension(:,:), allocatable :: rotationCurveExtract
    class           (nodePropertyExtractorRotationCurve), intent(inout) , target      :: self
    type            (treeNode                          ), intent(inout) , target      :: node
    double precision                                    , intent(in   )               :: time
    type            (multiCounter                      ), intent(inout) , optional    :: instance
    class           (massDistributionClass             ), pointer                     :: massDistribution_
    type            (radiusResolver                    )                              :: resolver
    integer                                                                           :: i
    double precision                                                                  :: radius
    !$GLC attributes unused :: time, instance

    allocate(rotationCurveExtract(self%radiiCount,self%elementCount_))
    resolver=radiusResolver(self%radii,node,self%darkMatterHaloScale_,fractionDarkMatter=self%fractionDarkMatter)
    do i=1,self%radiiCount
       call resolver%evaluate(i,radius)
       if (radius < 0.0d0) then
          ! The radius is undefined in this node - report the sentinel rather than evaluating the rotation curve there.
          rotationCurveExtract       (i,1)=radiusUndefined
          if (self%includeRadii)                           &
               & rotationCurveExtract(i,2)=radiusUndefined
          cycle
       end if
       massDistribution_                => node             %massDistribution(                                                  &
               &                                                              componentType=self%radii%specifiers(i)%component, &
               &                                                              massType     =self%radii%specifiers(i)%mass       &
               &                                                             )
       rotationCurveExtract       (i,1) =  massDistribution_%rotationCurve   (                                                  &
            &                                                                                                        radius     &
            &                                                                )
       if (self%includeRadii)                                                                                                   &
            & rotationCurveExtract(i,2) =                                                                            radius
       !![
       <objectDestructor name="massDistribution_"/>
       !!]
    end do
    return
  end function rotationCurveExtract

  subroutine rotationCurveNames(self,names,time)
    !!{RST
    Return the names of the ``rotationCurve`` properties.
    !!}
    implicit none
    class           (nodePropertyExtractorRotationCurve), intent(inout)                             :: self
    double precision                                    , intent(in   ), optional                   :: time
    type            (varying_string                    ), intent(inout), dimension(:) , allocatable :: names
    !$GLC attributes unused :: time

    allocate(names(self%elementCount_))
    names       (1)="rotationCurve"
    if (self%includeRadii)                &
         & names(2)="rotationCurveRadius"
    return
  end subroutine rotationCurveNames

  subroutine rotationCurveDescriptions(self,descriptions,time)
    !!{RST
    Return descriptions of the ``rotationCurve`` property.
    !!}
    implicit none
    class           (nodePropertyExtractorRotationCurve), intent(inout)                             :: self
    double precision                                    , intent(in   ), optional                   :: time
    type            (varying_string                    ), intent(inout), dimension(:) , allocatable :: descriptions
    !$GLC attributes unused :: time
    
    allocate(descriptions(self%elementCount_))
    descriptions       (1)="Rotation curve at a given radius [km s⁻¹]."
    if (self%includeRadii)                                                   &
         & descriptions(2)="Radius at which rotation curve is output [Mpc]."
    return
  end subroutine rotationCurveDescriptions

  subroutine rotationCurveColumnDescriptions(self,descriptions,values,valuesDescription,valuesUnits,time)
    !!{RST
    Return column descriptions of the ``rotationCurve`` property.
    !!}
    use            :: Units_MetaData, only : unitType
    use, intrinsic :: ISO_C_Binding , only : c_int
    implicit none
    class           (nodePropertyExtractorRotationCurve), intent(inout)                            :: self
    double precision                                    , intent(in   ), optional                  :: time
    type            (varying_string                    ), intent(inout), dimension(:), allocatable :: descriptions
    double precision                                    , intent(inout), dimension(:), allocatable :: values
    type            (varying_string                    ), intent(  out)                            :: valuesDescription
    type            (unitType                          ), intent(  out)                            :: valuesUnits
    !$GLC attributes unused :: time

    allocate(descriptions(self%radiiCount))
    allocate(values      (              0))
    valuesDescription=var_str('')
    valuesUnits      =unitType(0.0d0)
    descriptions     =self%radii%specifiers%name
    return
  end subroutine rotationCurveColumnDescriptions

  function rotationCurveUnitsInSI(self,time)
    !!{RST
    Return the units of the ``rotationCurve`` properties in the SI system.
    !!}
    use :: Numerical_Constants_Astronomical, only : megaParsec
    use :: Numerical_Constants_Prefixes    , only : kilo
    implicit none
    double precision                                    , allocatable  , dimension(:) :: rotationCurveUnitsInSI
    class           (nodePropertyExtractorRotationCurve), intent(inout)               :: self
    double precision                                    , intent(in   ), optional     :: time
    !$GLC attributes unused :: time
    
    allocate(rotationCurveUnitsInSI(self%elementCount_))
    rotationCurveUnitsInSI       (1)=kilo
    if (self%includeRadii)                      &
         & rotationCurveUnitsInSI(2)=megaParsec
    return
  end function rotationCurveUnitsInSI

  function rotationCurveUnits(self,time) result(units)
    !!{RST
    Return the units of the rotationCurve properties.
    !!}
    use :: Numerical_Constants_Astronomical, only : megaParsec
    use :: Units_MetaData                  , only : unitType
    implicit none
    type            (unitType                          ), dimension(:) , allocatable :: units
    class           (nodePropertyExtractorRotationCurve), intent(inout)              :: self
    double precision                                    , intent(in   ), optional    :: time
    double precision                                    , dimension(:) , allocatable :: siValues
    integer                                                                          :: i

    siValues=self%unitsInSI(time)
    allocate(units(size(siValues)))
    do i=1,size(siValues)
       units(i)=unitType(siValues(i),description='km/s',quantity='km/s')
    end do
    if (self%includeRadii) units(2)=unitType(megaParsec,description='Mpc',quantity='Mpc')
    return
  end function rotationCurveUnits
