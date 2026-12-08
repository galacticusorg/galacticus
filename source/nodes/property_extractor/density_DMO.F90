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
  Implements a property extractor class for the dark matter only density at a set of radii.
  !!}
  use :: Dark_Matter_Halo_Scales             , only : darkMatterHaloScaleClass
  use :: Cosmology_Parameters                , only : cosmologyParametersClass
  use :: Dark_Matter_Profiles_DMO            , only : darkMatterProfileDMOClass
  use :: Galactic_Structure_Radii_Definitions, only : radiusDefinitions

  !![
  <nodePropertyExtractor name="nodePropertyExtractorDensityDMOProfile" docformat="rst">
   <description>
   A property extractor class for the dark matter only density at a set of radii.

   A radius specifier can evaluate to zero---most often because the component on which it is based is absent or empty in the node in question. The density is then finite only if the dark matter profile has a finite central density, which is not the case for the cuspy profiles typically used. By default this is reported as a fatal error naming the offending specifier; setting ``zeroRadiusIsFatal`` to ``false`` instead writes the undefined-value sentinel in place of the density.
   </description>
   <stateStorable>
    <!-- Not stored: radii - radius definitions, set by the constructor and never changed afterwards. -->
    <exclude variables="radii"/>
   </stateStorable>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorArray) :: nodePropertyExtractorDensityDMOProfile
     !!{RST
     A property extractor class for the dark matter only density at a set of radii.
     !!}
     private
     class  (darkMatterHaloScaleClass ), pointer                   :: darkMatterHaloScale_  => null()
     class  (cosmologyParametersClass ), pointer                   :: cosmologyParameters_  => null()
     double precision                                              :: fractionDarkMatter
     class  (darkMatterProfileDMOClass), pointer                   :: darkMatterProfileDMO_ => null()
     integer                                                       :: radiiCount                     , elementCount_
     logical                                                       :: includeRadii                   , zeroRadiusIsFatal
     type   (varying_string           ), allocatable, dimension(:) :: radiusSpecifiers
     type   (radiusDefinitions        )                            :: radii
   contains
     final     ::                       densityDMOProfileDestructor
     procedure :: columnDescriptions => densityDMOProfileColumnDescriptions
     procedure :: size               => densityDMOProfileSize
     procedure :: elementCount       => densityDMOProfileElementCount
     procedure :: extract            => densityDMOProfileExtract
     procedure :: names              => densityDMOProfileNames
     procedure :: descriptions       => densityDMOProfileDescriptions
     procedure :: unitsInSI          => densityDMOProfileUnitsInSI
     procedure :: units              => densityDMOProfileUnits
  end type nodePropertyExtractorDensityDMOProfile

  interface nodePropertyExtractorDensityDMOProfile
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorDensityDMOProfile` output analysis class.
     !!}
     module procedure densityDMOProfileConstructorParameters
     module procedure densityDMOProfileConstructorInternal
  end interface nodePropertyExtractorDensityDMOProfile

contains

  function densityDMOProfileConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorDensityDMOProfile` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type   (nodePropertyExtractorDensityDMOProfile)                              :: self
    type   (inputParameters                       ), intent(inout)               :: parameters
    type   (varying_string                        ), allocatable  , dimension(:) :: radiusSpecifiers
    class  (darkMatterHaloScaleClass              ), pointer                     :: darkMatterHaloScale_
    class  (cosmologyParametersClass              ), pointer                     :: cosmologyParameters_
    class  (darkMatterProfileDMOClass             ), pointer                     :: darkMatterProfileDMO_
    logical                                                                      :: includeRadii         , zeroRadiusIsFatal

    allocate(radiusSpecifiers(parameters%count('radiusSpecifiers')))
    !![
    <inputParameter docformat="rst">
      <name>radiusSpecifiers</name>
      <description>
      A list of radius specifiers at which to output the density profile.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>includeRadii</name>
      <defaultValue>.false.</defaultValue>
      <description>
      Specifies whether or not the radii at which density data are output should also be included in the output file.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>zeroRadiusIsFatal</name>
      <defaultValue>.true.</defaultValue>
      <description>
      Specifies whether a radius specifier which evaluates to zero, in a node in which the density diverges at zero radius,
      should be reported as a fatal error. If ``false``, the undefined-value sentinel is written in place of the density
      instead.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_"  source="parameters"/>
    <objectBuilder class="darkMatterProfileDMO" name="darkMatterProfileDMO_" source="parameters"/>
    !!]
    self=nodePropertyExtractorDensityDMOProfile(radiusSpecifiers,includeRadii,zeroRadiusIsFatal,darkMatterHaloScale_,cosmologyParameters_,darkMatterProfileDMO_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_" />
    <objectDestructor name="cosmologyParameters_" />
    <objectDestructor name="darkMatterProfileDMO_"/>
    !!]
    return
  end function densityDMOProfileConstructorParameters

  function densityDMOProfileConstructorInternal(radiusSpecifiers,includeRadii,zeroRadiusIsFatal,darkMatterHaloScale_,cosmologyParameters_,darkMatterProfileDMO_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorDensityDMOProfile` property extractor class.
    !!}
    use :: Error                               , only : Error_Report
    use :: Galactic_Structure_Options          , only : componentTypeDarkMatterOnly, massTypeDark, massTypeAll    
    implicit none
    type   (nodePropertyExtractorDensityDMOProfile)                              :: self
    type   (varying_string                        ), intent(in   ), dimension(:) :: radiusSpecifiers
    class  (darkMatterHaloScaleClass              ), intent(in   ), target       :: darkMatterHaloScale_
    class  (cosmologyParametersClass              ), intent(in   ), target       :: cosmologyParameters_
    class  (darkMatterProfileDMOClass             ), intent(in   ), target       :: darkMatterProfileDMO_
    logical                                        , intent(in   )               :: includeRadii         , zeroRadiusIsFatal
    !![
    <constructorAssign variables="radiusSpecifiers, includeRadii, zeroRadiusIsFatal, *darkMatterHaloScale_, *cosmologyParameters_, *darkMatterProfileDMO_"/>
    !!]

    if (includeRadii) then
       self%elementCount_=2
    else
       self%elementCount_=1
    end if
    self%radiiCount      =size(radiusSpecifiers)
    call self%radii%decode(radiusSpecifiers)
    if (any(self%radii%specifiers%component /= componentTypeDarkMatterOnly                                               )) call Error_Report('only the dark halo component can be output'//{introspection:location})
    if (any(self%radii%specifiers%mass      /= massTypeDark                .and.self%radii%specifiers%mass /= massTypeAll)) call Error_Report('only the dark matter can be output'        //{introspection:location})
    ! Fraction of the bound mass of a satellite which is in its dark matter, for resolving "satelliteBoundMassFraction" radii.
    self%fractionDarkMatter=+(                                         &
         &                    +self%cosmologyParameters_%OmegaMatter() &
         &                    -self%cosmologyParameters_%OmegaBaryon() &
         &                   )                                         &
         &                  /  self%cosmologyParameters_%OmegaMatter()
    return
  end function densityDMOProfileConstructorInternal

  subroutine densityDMOProfileDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorDensityDMOProfile` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorDensityDMOProfile), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_" />
    <objectDestructor name="self%cosmologyParameters_" />
    <objectDestructor name="self%darkMatterProfileDMO_"/>
    !!]
    return
  end subroutine densityDMOProfileDestructor

  integer function densityDMOProfileElementCount(self,time)
    !!{RST
    Return the number of elements in the ``densityDMOProfile`` property extractors.
    !!}
    implicit none
    class           (nodePropertyExtractorDensityDMOProfile), intent(inout) :: self
    double precision                                        , intent(in   ) :: time
    !$GLC attributes unused :: time

    densityDMOProfileElementCount=self%elementCount_
    return
  end function densityDMOProfileElementCount

  function densityDMOProfileSize(self,time)
    !!{RST
    Return the number of array elements in the ``densityDMOProfile`` property extractors.
    !!}
    implicit none
    integer         (c_size_t                              )                :: densityDMOProfileSize
    class           (nodePropertyExtractorDensityDMOProfile), intent(inout) :: self
    double precision                                        , intent(in   ) :: time
    !$GLC attributes unused :: time

    densityDMOProfileSize=self%radiiCount
    return
  end function densityDMOProfileSize

  function densityDMOProfileExtract(self,node,time,instance)
    !!{RST
    Implement a ``densityDMOProfile`` property extractor.
    !!}
    use :: Galactic_Structure_Radii_Definitions, only : radiusResolver       , radiusUndefined
    use :: Galacticus_Nodes                    , only : treeNode
    use :: Mass_Distributions                  , only : massDistributionClass
    use :: Coordinates                         , only : coordinateSpherical  , assignment(=)
    use :: Numerical_Constants_Math            , only : Pi
    implicit none
    double precision                                        , dimension(:,:), allocatable :: densityDMOProfileExtract
    class           (nodePropertyExtractorDensityDMOProfile), intent(inout) , target      :: self
    type            (treeNode                              ), intent(inout) , target      :: node
    double precision                                        , intent(in   )               :: time
    type            (multiCounter                          ), intent(inout) , optional    :: instance
    class           (massDistributionClass                 ), pointer                     :: massDistribution_
    type            (radiusResolver                        )                              :: resolver
    type            (coordinateSpherical                   )                              :: coordinates
    integer                                                                               :: i
    double precision                                                                      :: radius
    !$GLC attributes unused :: time, instance

    allocate(densityDMOProfileExtract(self%radiiCount,self%elementCount_))
    resolver=radiusResolver(self%radii,node,self%darkMatterHaloScale_,fractionDarkMatter=self%fractionDarkMatter)
    do i=1,self%radiiCount
       call resolver%evaluate(i,radius)
       if (radius < 0.0d0) then
          ! The radius is undefined in this node - report the sentinel rather than evaluating the density there.
          densityDMOProfileExtract       (i,1)=radiusUndefined
          if (self%includeRadii)                               &
               & densityDMOProfileExtract(i,2)=radiusUndefined
          cycle
       end if
       massDistribution_ => self%darkMatterProfileDMO_%get(node)
       if     (                                                             &
            &   radius                                             <= 0.0d0 &
            &  .and.                                                        &
            &   massDistribution_%densitySlopeLogarithmicCentral() <  0.0d0 &
            & ) then
          ! The radius is zero, but the density of this dark matter profile diverges at the center (or its central slope is
          ! unknown), so the density can not be evaluated here.
          if (self%zeroRadiusIsFatal)                                                                                                    &
               & call resolver%reportZeroRadius(i,'densityDMOProfile','the density of this dark matter profile diverges at zero radius')
          densityDMOProfileExtract       (i,1)=radiusUndefined
          if (self%includeRadii)                               &
               & densityDMOProfileExtract(i,2)=radius
          !![
          <objectDestructor name="massDistribution_"/>
          !!]
          cycle
       end if
       coordinates                          =  [radius,Pi/2.0d0,0.0d0]
       densityDMOProfileExtract       (i,1) =  massDistribution_%density(coordinates)
       if (self%includeRadii)                                                         &
            & densityDMOProfileExtract(i,2) =                            radius
       !![
       <objectDestructor name="massDistribution_"/>
       !!]
    end do
    return
  end function densityDMOProfileExtract

  subroutine densityDMOProfileNames(self,names,time)
    !!{RST
    Return the names of the ``densityDMOProfile`` properties.
    !!}
    implicit none
    class           (nodePropertyExtractorDensityDMOProfile), intent(inout)                             :: self
    double precision                                        , intent(in   ), optional                   :: time
    type            (varying_string                        ), intent(inout), dimension(:) , allocatable :: names
    !$GLC attributes unused :: time

    allocate(names(self%elementCount_))
    names(1)="densityDMOProfile"
    if (self%includeRadii) names(2)="densityDMOProfileRadius"
    return
  end subroutine densityDMOProfileNames

  subroutine densityDMOProfileDescriptions(self,descriptions,time)
    !!{RST
    Return descriptions of the ``densityDMOProfile`` property.
    !!}
    implicit none
    class           (nodePropertyExtractorDensityDMOProfile), intent(inout)                             :: self
    double precision                                        , intent(in   ), optional                   :: time
    type            (varying_string                        ), intent(inout), dimension(:) , allocatable :: descriptions
    !$GLC attributes unused :: time

    allocate(descriptions(self%elementCount_))
    descriptions       (1)="Dark matter only density at a given radius [M☉/Mpc³]."
    if (self%includeRadii)                                                             &
         & descriptions(2)="Radius at which dark matter only density is output [Mpc]."
    return
  end subroutine densityDMOProfileDescriptions

  subroutine densityDMOProfileColumnDescriptions(self,descriptions,values,valuesDescription,valuesUnits,time)
    !!{RST
    Return column descriptions of the ``densityDMOProfile`` property.
    !!}
    use :: Units_MetaData, only : unitType
    implicit none
    class           (nodePropertyExtractorDensityDMOProfile), intent(inout)                            :: self
    double precision                                        , intent(in   ), optional                  :: time
    type            (varying_string                        ), intent(inout), dimension(:), allocatable :: descriptions
    double precision                                        , intent(inout), dimension(:), allocatable :: values
    type            (varying_string                        ), intent(  out)                            :: valuesDescription
    type            (unitType                              ), intent(  out)                            :: valuesUnits
    !$GLC attributes unused :: time

    allocate(descriptions(self%radiiCount))
    allocate(values      (              0))
    valuesDescription=var_str('')
    valuesUnits      =unitType(1.0d0)
    descriptions     =self%radii%specifiers%name
    return
  end subroutine densityDMOProfileColumnDescriptions

  function densityDMOProfileUnitsInSI(self,time)
    !!{RST
    Return the units of the ``densityDMOProfile`` properties in the SI system.
    !!}
    use :: Numerical_Constants_Astronomical, only : massSolar, megaParsec
    implicit none
    double precision                                        , allocatable  , dimension(:) :: densityDMOProfileUnitsInSI
    class           (nodePropertyExtractorDensityDMOProfile), intent(inout)               :: self
    double precision                                        , intent(in   ), optional     :: time
    !$GLC attributes unused :: time

    allocate(densityDMOProfileUnitsInSI(self%elementCount_))
    densityDMOProfileUnitsInSI       (1)=massSolar/megaParsec**3
    if (self%includeRadii)                                       &
         & densityDMOProfileUnitsInSI(2)=          megaParsec
    return
  end function densityDMOProfileUnitsInSI

  function densityDMOProfileUnits(self,time) result(units)
    !!{RST
    Return the units of the ``densityDMOProfile`` properties.
    !!}
    use :: Numerical_Constants_Astronomical, only : massSolar, megaParsec
    use :: Units_MetaData                  , only : unitType
    implicit none
    type            (unitType                              ), dimension(:), allocatable :: units
    class           (nodePropertyExtractorDensityDMOProfile), intent(inout)             :: self
    double precision                                        , intent(in   ), optional   :: time
    !$GLC attributes unused :: time

    allocate(units(self%elementCount_))
    units       (1)=unitType(massSolar/megaParsec**3,description='M☉/Mpc³',quantity='solMass/Mpc^3')
    if (self%includeRadii)                                                                           &
         & units(2)=unitType(          megaParsec   ,description='Mpc'    ,quantity='Mpc'          )
    return
  end function densityDMOProfileUnits

