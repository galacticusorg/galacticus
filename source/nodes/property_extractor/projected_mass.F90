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
  Implements a property extractor class for the projected mass at a set of radii.
  !!}
  use :: Dark_Matter_Halo_Scales             , only : darkMatterHaloScale, darkMatterHaloScaleClass
  use :: Cosmology_Parameters                , only : cosmologyParametersClass
  use :: Galactic_Structure_Radii_Definitions, only : radiusDefinitions

  !![
  <nodePropertyExtractor name="nodePropertyExtractorProjectedMass" docformat="rst">
   <description>
   A property extractor class for the projected mass at a set of radii. The radii and types of projected mass to output is specified by the ``radiusSpecifiers`` parameter. This parameter's value can contain multiple entries, each of which should be a valid :ref:`radius specifier &lt;manual-sec-radiusspecifiers&gt;`.

   A radius specifier can evaluate to zero---most often because the component on which it is based is absent or empty in the node in question. The projected mass is well defined there: the fraction of each spherical shell lying inside the cylinder vanishes in that limit, leaving only the mass of any central point mass, such as a black hole.
   </description>
   <stateStorable>
    <!-- Not stored: radii - radius definitions, set by the constructor and never changed afterwards. -->
    <exclude variables="radii"/>
   </stateStorable>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorArray) :: nodePropertyExtractorProjectedMass
     !!{RST
     A property extractor class for the projected density at a set of radii.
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
     final     ::                       projectedMassDestructor
     procedure :: columnDescriptions => projectedMassColumnDescriptions
     procedure :: size               => projectedMassSize
     procedure :: elementCount       => projectedMassElementCount
     procedure :: extract            => projectedMassExtract
     procedure :: names              => projectedMassNames
     procedure :: descriptions       => projectedMassDescriptions
     procedure :: unitsInSI          => projectedMassUnitsInSI
     procedure :: units       => projectedMassUnits
  end type nodePropertyExtractorProjectedMass

  interface nodePropertyExtractorProjectedMass
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorProjectedMass` property extractor class.
     !!}
     module procedure projectedMassConstructorParameters
     module procedure projectedMassConstructorInternal
  end interface nodePropertyExtractorProjectedMass

  ! Module-scope variables used in integrands.
  double precision :: radius_
  !$omp threadprivate(radius_)

contains

  function projectedMassConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorProjectedMass` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type   (nodePropertyExtractorProjectedMass)                              :: self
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
      A list of radius specifiers at which to output the projected mass profile.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>includeRadii</name>
      <defaultValue>.false.</defaultValue>
      <description>
      Specifies whether or not the radii at which projected mass data are output should also be included in the output file.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
    !!]
    self=nodePropertyExtractorProjectedMass(radiusSpecifiers,includeRadii,darkMatterHaloScale_,cosmologyParameters_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    <objectDestructor name="cosmologyParameters_"/>
    !!]
    return
  end function projectedMassConstructorParameters

  function projectedMassConstructorInternal(radiusSpecifiers,includeRadii,darkMatterHaloScale_,cosmologyParameters_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorProjectedMass` property extractor class.
    !!}
    implicit none
    type   (nodePropertyExtractorProjectedMass)                              :: self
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
  end function projectedMassConstructorInternal

  subroutine projectedMassDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorProjectedMass` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorProjectedMass), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    <objectDestructor name="self%cosmologyParameters_"/>
    !!]
    return
  end subroutine projectedMassDestructor

  integer function projectedMassElementCount(self,time)
    !!{RST
    Return the number of elements in the ``projectedMass`` property extractors.
    !!}
    implicit none
    class           (nodePropertyExtractorProjectedMass), intent(inout) :: self
    double precision                                    , intent(in   ) :: time
    !$GLC attributes unused :: time

    projectedMassElementCount=self%elementCount_
    return
  end function projectedMassElementCount

  function projectedMassSize(self,time)
    !!{RST
    Return the number of array elements in the ``projectedMass`` property extractors.
    !!}
    implicit none
    integer         (c_size_t                          )                :: projectedMassSize
    class           (nodePropertyExtractorProjectedMass), intent(inout) :: self
    double precision                                    , intent(in   ) :: time
    !$GLC attributes unused :: time

    projectedMassSize=self%radiiCount
    return
  end function projectedMassSize

  function projectedMassExtract(self,node,time,instance) result(massProjected)
    !!{RST
    Implement a ``projectedMass`` property extractor.
    !!}
    use :: Galactic_Structure_Radii_Definitions, only : radiusResolver       , radiusUndefined
    use :: Galacticus_Nodes                    , only : treeNode
    use :: Numerical_Integration               , only : integrator           , GSL_Integ_Gauss15
    use :: Numerical_Comparison                , only : Values_Agree
    use :: Mass_Distributions                  , only : massDistributionClass
    implicit none
    double precision                                    , dimension(:,:), allocatable :: massProjected
    class           (nodePropertyExtractorProjectedMass), intent(inout) , target      :: self
    type            (treeNode                          ), intent(inout) , target      :: node
    double precision                                    , intent(in   )               :: time
    type            (multiCounter                      ), intent(inout) , optional    :: instance
    class           (massDistributionClass             ), pointer                     :: massDistribution_
    type            (radiusResolver                    )                              :: resolver
    double precision                                    , parameter                   :: toleranceRelative   =1.0d-2
    type            (integrator                        )                              :: integrator_
    integer                                                                           :: i
    double precision                                                                  :: radiusVirial               , radiusOuter          , &
         &                                                                               massProjectedCurrent       , massProjectedPrevious
    logical                                                                           :: converged
    !$GLC attributes unused :: time, instance

    allocate(massProjected(self%radiiCount,self%elementCount_))
    resolver    =radiusResolver(self%radii,node,self%darkMatterHaloScale_,fractionDarkMatter=self%fractionDarkMatter,radiusVirialRequired=.true.)
    radiusVirial=resolver%radiusVirial
    integrator_ =integrator(projectedMassIntegrand,toleranceRelative=1.0d-3,hasSingularities=.true.,integrationRule=GSL_Integ_Gauss15)
    do i=1,self%radiiCount
       call resolver%evaluate(i,radius_)
       if (radius_ < 0.0d0) then
          ! The radius is undefined in this node - report the sentinel. Note that this test must precede any arithmetic on the
          ! radius, since the sentinel would overflow (and so trap) under multiplication.
          massProjected       (i,1)=radiusUndefined
          if (self%includeRadii)                   &
               & massProjected(i,2)=radiusUndefined
          cycle
       end if
       massProjectedPrevious=0.0d0
       radiusOuter          =max(radius_*2.0d0,radiusVirial)
       ! Evaluate the integral, then add on the mass of the sphere entirely enclosed inside the cylinder.
       massDistribution_ => node%massDistribution(componentType=self%radii%specifiers(i)%component,massType=self%radii%specifiers(i)%mass)
       if (radius_ <= 0.0d0) then
          ! The radius is zero. The fraction of each spherical shell lying inside the cylinder vanishes in this limit, so only
          ! the mass enclosed by a sphere of zero radius - that of any central point mass - remains. (The integral below can
          ! not be evaluated here in any case, since it begins at log(radius_).)
          massProjected       (i,1)=massDistribution_%massEnclosedBySphere(0.0d0)
          if (self%includeRadii)                                                  &
               & massProjected(i,2)=                  radius_
          !![
          <objectDestructor name="massDistribution_"/>
          !!]
          cycle
       end if
       converged         =  .false.
       do while (.not.converged)
          massProjectedCurrent=integrator_%integrate(log(radius_),log(radiusOuter))
          converged           =Values_Agree(massProjectedCurrent,massProjectedPrevious,relTol=toleranceRelative)
          if (.not.converged) then
             radiusOuter          =2.0d0*radiusOuter
             massProjectedPrevious=      massProjectedCurrent
          end if
       end do
       massProjected(i,1)=+                  massProjectedCurrent          &
            &             +massDistribution_%massEnclosedBySphere(radius_)
       if (self%includeRadii) massProjected(i,2)=radius_
       !![
       <objectDestructor name="massDistribution_"/>
       !!]
    end do
    return

  contains

    double precision function projectedMassIntegrand(radiusLogarithmic)
      !!{RST
      Integrand function used for computing projected masses.
      !!}
      use :: Coordinates             , only : coordinateSpherical, assignment(=)
      use :: Numerical_Constants_Math, only : Pi
      implicit none
      double precision                     , intent(in   ) :: radiusLogarithmic
      double precision                                     :: radius
      type            (coordinateSpherical)                :: coordinates

      radius=exp(radiusLogarithmic)
      if (radius <= radius_) then
         projectedMassIntegrand=+0.0d0
      else
         coordinates           =[radius,0.0d0,0.0d0]
         projectedMassIntegrand=+4.0d0                                  & ! ⎫
              &                 *Pi                                     & ! ⎬ Surface area of the spherical shell.
              &                 *radius**2                              & ! ⎭
              &                 *(                                      & ! ⎫
              &                   +1.0d0                                & ! ⎪
              &                   -sqrt(                                & ! ⎪
              &                         +1.0d0                          & ! ⎪
              &                         -(                              & ! ⎪
              &                           +radius_                      & ! ⎬ Fraction of shell solid angle lying
              &                           /radius                       & ! ⎪ inside the cylinder
              &                          )**2                           & ! ⎪
              &                        )                                & ! ⎪
              &                  )                                      & ! ⎭
              &                 *massDistribution_%density(coordinates) & ! } Density of the spherical shell.
              &                 *radius                                   ! } Account for logarithmic integration variable. 
      end if
      return
    end function projectedMassIntegrand

  end function projectedMassExtract

  subroutine projectedMassNames(self,names,time)
    !!{RST
    Return the names of the ``projectedMass`` properties.
    !!}
    implicit none
    class           (nodePropertyExtractorProjectedMass), intent(inout)                             :: self
    double precision                                    , intent(in   ), optional                   :: time
    type            (varying_string                    ), intent(inout), dimension(:) , allocatable :: names
    !$GLC attributes unused :: time

    allocate(names(self%elementCount_))
    names       (1)="projectedMass"
    if (self%includeRadii)                &
         & names(2)="projectedMassRadius"
    return
  end subroutine projectedMassNames

  subroutine projectedMassDescriptions(self,descriptions,time)
    !!{RST
    Return descriptions of the ``projectedMass`` property.
    !!}
    implicit none
    class           (nodePropertyExtractorProjectedMass), intent(inout)                             :: self
    double precision                                    , intent(in   ), optional                   :: time
    type            (varying_string                    ), intent(inout), dimension(:) , allocatable :: descriptions
    !$GLC attributes unused :: time

    allocate(descriptions(self%elementCount_))
    descriptions       (1)="Projected mass at a given radius [M☉]."
    if (self%includeRadii)                                                      &
         & descriptions(2)="Radius at which projected density is output [Mpc]."
    return
  end subroutine projectedMassDescriptions

  subroutine projectedMassColumnDescriptions(self,descriptions,values,valuesDescription,valuesUnits,time)
    !!{RST
    Return column descriptions of the ``projectedMass`` property.
    !!}
    use            :: Units_MetaData, only : unitType
    use, intrinsic :: ISO_C_Binding , only : c_int
    implicit none
    class           (nodePropertyExtractorProjectedMass), intent(inout)                            :: self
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
  end subroutine projectedMassColumnDescriptions

  function projectedMassUnitsInSI(self,time)
    !!{RST
    Return the units of the ``projectedMass`` properties in the SI system.
    !!}
    use :: Numerical_Constants_Astronomical, only : massSolar, megaParsec
    implicit none
    double precision                                    , allocatable  , dimension(:) :: projectedMassUnitsInSI
    class           (nodePropertyExtractorProjectedMass), intent(inout)               :: self
    double precision                                    , intent(in   ), optional     :: time
    !$GLC attributes unused :: time

    allocate(projectedMassUnitsInSI(self%elementCount_))
    projectedMassUnitsInSI       (1)=massSolar
    if (self%includeRadii)                      &
         & projectedMassUnitsInSI(2)=megaParsec
    return
  end function projectedMassUnitsInSI

  function projectedMassUnits(self,time) result(units)
    !!{RST
    Return the units of the projectedMass properties.
    !!}
    use :: Numerical_Constants_Astronomical, only : megaParsec
    use :: Units_MetaData                  , only : unitType
    implicit none
    type            (unitType                          ), dimension(:) , allocatable :: units
    class           (nodePropertyExtractorProjectedMass), intent(inout)              :: self
    double precision                                    , intent(in   ), optional    :: time
    double precision                                    , dimension(:) , allocatable :: siValues
    integer                                                                          :: i

    siValues=self%unitsInSI(time)
    allocate(units(size(siValues)))
    do i=1,size(siValues)
       units(i)=unitType(siValues(i),description='Solar masses',quantity='solMass')
    end do
    if (self%includeRadii) units(2)=unitType(megaParsec,description='Mpc',quantity='Mpc')
    return
  end function projectedMassUnits
