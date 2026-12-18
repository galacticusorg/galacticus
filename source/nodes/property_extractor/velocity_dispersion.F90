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
  Implements a property extractor class for the velocity dispersion at a set of radii.
  !!}
  use :: Dark_Matter_Halo_Scales             , only : darkMatterHaloScale     , darkMatterHaloScaleClass
  use :: Cosmology_Parameters                , only : cosmologyParametersClass
  use :: Galactic_Structure_Radii_Definitions, only : radiusDefinitions
  use :: Galactic_Structure_Options          , only : enumerationWeightByType
  use :: Mass_Distributions                  , only : massDistributionClass   , kinematicsDistributionClass
  
  !![
  <nodePropertyExtractor name="nodePropertyExtractorVelocityDispersion" docformat="rst">
   <description>
   A property extractor class for the velocity dispersion at a set of radii. The radii and directions of velocity dispersion to
   output are specified by the ``radiusSpecifiers`` parameter. This parameter's value can contain multiple entries, each of which
   should be a valid :ref:`radius specifier &lt;manual-sec-radiusspecifiers&gt;`, but with an additional, colon-separated, value
   at the end indicating the direction in which the velocity dispersion should be computed. This direction should be one of
   ``radial`` (computes the radial component of velocity dispersion), ``lineOfSight{&lt;luminosity&gt;}`` (computes the
   line-of-sight velocity dispersion), ``lineOfSightInteriorAverage{&lt;luminosity&gt;}`` (computes the line-of-sight velocity
   dispersion averaged, weighted by surface density, over the projected aperture within the given radius), or
   ``lambdaR{&lt;luminosity&gt;}`` (computes the :math:`\lambda_\mathrm{R}` statistic of :cite:author:`cappellari_sauron_2007`
   :cite:year:`cappellari_sauron_2007`)---in the latter three cases ``{&lt;luminosity&gt;}`` specifies which band should be used
   to weight the velocity dispersion, alternatively setting ``{&lt;luminosity&gt;}``\ :math:`=`\ ``mass`` (or just leaving off
   this specifier entirely) will use mass weighting instead.
   For ``lambdaR`` the radius specifier must select the ``spheroid`` component and ``stellar`` mass type: the stellar spheroid is
   treated as the dispersion-supported component, and the stellar disk (always included) as the rotating component.
   </description>
   <stateStorable>
    <!-- Not stored: radii - radius definitions, set by the constructor and never changed afterwards. -->
    <exclude variables="radii"/>
   </stateStorable>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorArray) :: nodePropertyExtractorVelocityDispersion
     !!{RST
     A property extractor class for the velocity dispersion at a set of radii.
     !!}
     private
     class  (darkMatterHaloScaleClass), pointer                   :: darkMatterHaloScale_ => null()
     class  (cosmologyParametersClass), pointer                   :: cosmologyParameters_ => null()
     double precision                                             :: fractionDarkMatter
     integer                                                      :: radiiCount                    , elementCount_
     logical                                                      :: includeRadii                  , integrationFailureIsFatal
     double precision                                             :: toleranceRelative             , toleranceRelativeLambdaR
     type   (varying_string          ), allocatable, dimension(:) :: radiusSpecifiers
     type   (radiusDefinitions       )                            :: radii
   contains
     final     ::                       velocityDispersionDestructor
     procedure :: columnDescriptions => velocityDispersionColumnDescriptions
     procedure :: size               => velocityDispersionSize
     procedure :: elementCount       => velocityDispersionElementCount
     procedure :: extract            => velocityDispersionExtract
     procedure :: names              => velocityDispersionNames
     procedure :: descriptions       => velocityDispersionDescriptions
     procedure :: unitsInSI          => velocityDispersionUnitsInSI
     procedure :: units       => velocityDispersionUnits
  end type nodePropertyExtractorVelocityDispersion

  interface nodePropertyExtractorVelocityDispersion
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorVelocityDispersion` property extractor class.
     !!}
     module procedure velocityDispersionConstructorParameters
     module procedure velocityDispersionConstructorInternal
  end interface nodePropertyExtractorVelocityDispersion

  ! Module-scope variables used in integrands.
  class           (massDistributionClass                  ), pointer :: massDistribution_        , massDistributionStellarDisk_    , &
       &                                                                massDistributionWeighted_, massDistributionStellarSpheroid_, &
       &                                                                massDistributionTotal_
  class           (kinematicsDistributionClass            ), pointer :: kinematicsDistribution_
  class           (nodePropertyExtractorVelocityDispersion), pointer :: self_
  type            (enumerationWeightByType                )          :: weightBy_
  integer                                                            :: weightIndex_
  double precision                                                   :: radiusImpact_            , radiusOuter_
  !$omp threadprivate(massDistribution_,massDistributionWeighted_,massDistributionStellarDisk_,massDistributionStellarSpheroid_,massDistributionTotal_,kinematicsDistribution_,self_,weightBy_,weightIndex_,radiusImpact_,radiusOuter_)

contains

  function velocityDispersionConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorVelocityDispersion` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (nodePropertyExtractorVelocityDispersion)                              :: self
    type            (inputParameters                        ), intent(inout)               :: parameters
    type            (varying_string                         ), allocatable  , dimension(:) :: radiusSpecifiers
    class           (darkMatterHaloScaleClass               ), pointer                     :: darkMatterHaloScale_
    class           (cosmologyParametersClass               ), pointer                     :: cosmologyParameters_
    double precision                                                                       :: toleranceRelative   , toleranceRelativeLambdaR
    logical                                                                                :: includeRadii        , integrationFailureIsFatal

    allocate(radiusSpecifiers(parameters%count('radiusSpecifiers')))
    !![
    <inputParameter docformat="rst">
      <name>radiusSpecifiers</name>
      <description>
      A list of radius specifiers at which to output the velocity dispersion.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>includeRadii</name>
      <defaultValue>.false.</defaultValue>
      <description>
      Specifies whether or not the radii at which velocity dispersion data are output should also be included in the output file.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>integrationFailureIsFatal</name>
      <defaultValue>.true.</defaultValue>
      <description>
      If true, failure of any of the integrals used to compute the ``lineOfSight``, ``lineOfSightInteriorAverage``, and ``lambdaR``
      directions is fatal. Otherwise, such errors are tolerated, and the (possibly inaccurate) result of the integral is used.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelative</name>
      <defaultValue>1.0d-3</defaultValue>
      <description>
      The relative tolerance to use in the integrals used to compute the ``lineOfSight`` and ``lineOfSightInteriorAverage``
      directions.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelativeLambdaR</name>
      <defaultValue>1.0d-2</defaultValue>
      <description>
      The relative tolerance to use in the integrals used to compute the ``lambdaR`` direction. These include integrals nested
      inside the integrand of another integral, so a looser tolerance than ``toleranceRelative`` is used by default.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
    !!]
    self=nodePropertyExtractorVelocityDispersion(radiusSpecifiers,includeRadii,integrationFailureIsFatal,toleranceRelative,toleranceRelativeLambdaR,darkMatterHaloScale_,cosmologyParameters_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    <objectDestructor name="cosmologyParameters_"/>
    !!]
    return
  end function velocityDispersionConstructorParameters

  function velocityDispersionConstructorInternal(radiusSpecifiers,includeRadii,integrationFailureIsFatal,toleranceRelative,toleranceRelativeLambdaR,darkMatterHaloScale_,cosmologyParameters_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorVelocityDispersion` property extractor class.
    !!}
    use :: Display                             , only : displayGreen         , displayReset
    use :: Error                               , only : Error_Report
    use :: Galactic_Structure_Options          , only : componentTypeSpheroid, massTypeStellar
    use :: Galactic_Structure_Radii_Definitions, only : directionLambdaR
    implicit none
    type            (nodePropertyExtractorVelocityDispersion)                              :: self
    type            (varying_string                         ), intent(in   ), dimension(:) :: radiusSpecifiers
    class           (darkMatterHaloScaleClass               ), intent(in   ), target       :: darkMatterHaloScale_
    class           (cosmologyParametersClass               ), intent(in   ), target       :: cosmologyParameters_
    logical                                                  , intent(in   )               :: includeRadii        , integrationFailureIsFatal
    double precision                                         , intent(in   )               :: toleranceRelative   , toleranceRelativeLambdaR
    !![
    <constructorAssign variables="radiusSpecifiers, includeRadii, integrationFailureIsFatal, toleranceRelative, toleranceRelativeLambdaR, *darkMatterHaloScale_, *cosmologyParameters_"/>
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
    ! The λ_R statistic treats the selected component as the dispersion-supported one, and adds the stellar disk as the rotating
    ! one. So the selected component must be the stellar spheroid - any other choice would count the disk twice, or include gas.
    if     (                                                                                                                   &
         &  any(                                                                                                               &
         &            self%radii%specifiers%direction%ID == directionLambdaR     %ID                                           &
         &      .and.                                                                                                          &
         &       (                                                                                                             &
         &            self%radii%specifiers%component%ID /= componentTypeSpheroid%ID                                           &
         &        .or.                                                                                                         &
         &            self%radii%specifiers%mass     %ID /= massTypeStellar      %ID                                           &
         &       )                                                                                                             &
         &     )                                                                                                               &
         & )                                                                                                                   &
         & call Error_Report(                                                                                                  &
         &                   '"lambdaR" velocity dispersions require the "spheroid" component and "stellar" mass type'//       &
         &                   char(10)//displayGreen()//'HELP:'//displayReset()//                                               &
         &                   ' use a radius specifier of the form "<radius>:spheroid:stellar:lambdaR{<luminosity>}:<value>"'// &
         &                   {introspection:location}                                                                          &
         &                  )
    return
  end function velocityDispersionConstructorInternal

  subroutine velocityDispersionDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorVelocityDispersion` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorVelocityDispersion), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    <objectDestructor name="self%cosmologyParameters_"/>
    !!]
    return
  end subroutine velocityDispersionDestructor

  integer function velocityDispersionElementCount(self,time)
    !!{RST
    Return the number of elements in the ``velocityDispersion`` property extractors.
    !!}
    implicit none
    class           (nodePropertyExtractorVelocityDispersion), intent(inout) :: self
    double precision                                         , intent(in   ) :: time
    !$GLC attributes unused :: time

    velocityDispersionElementCount=self%elementCount_
    return
  end function velocityDispersionElementCount

  function velocityDispersionSize(self,time)
    !!{RST
    Return the number of array elements in the ``velocityDispersion`` property extractors.
    !!}
    implicit none
    integer         (c_size_t                               )                :: velocityDispersionSize
    class           (nodePropertyExtractorVelocityDispersion), intent(inout) :: self
    double precision                                         , intent(in   ) :: time
    !$GLC attributes unused :: time

    velocityDispersionSize=self%radiiCount
    return
  end function velocityDispersionSize

  function velocityDispersionExtract(self,node,time,instance)
    !!{RST
    Implement a ``velocityDispersion`` property extractor.
    !!}
    use :: Galactic_Structure_Options          , only : componentTypeDisk  , componentTypeSpheroid, componentTypeAll                   , massTypeStellar, &
          &                                             massTypeAll
    use :: Galactic_Structure_Radii_Definitions, only : directionLambdaR   , directionLineOfSight , directionLineOfSightInteriorAverage, directionRadial, &
          &                                             radiusResolver     , radiusUndefined
    use :: Galacticus_Nodes                    , only : treeNode
    use :: Coordinates                         , only : coordinateSpherical, assignment(=)
    use :: Numerical_Integration               , only : integrator
    implicit none
    double precision                                         , dimension(:,:), allocatable :: velocityDispersionExtract
    class           (nodePropertyExtractorVelocityDispersion), intent(inout) , target      :: self
    type            (treeNode                               ), intent(inout) , target      :: node
    double precision                                         , intent(in   )               :: time
    type            (multiCounter                           ), intent(inout) , optional    :: instance
    double precision                                         , parameter                   :: outerRadiusMultiplier           =10.0d0
    integer                                                                                :: i
    double precision                                                                       :: radius                                 , radiusScale             , &
         &                                                                                    densityIntegrand                       , velocityDensityIntegrand, &
         &                                                                                    radiusZero                             , numerator               , &
         &                                                                                    denominator                            , massDisk                , &
         &                                                                                    massSpheroid
    integer                                                                                :: statusVelocityDensity                  , statusDensity           , &
         &                                                                                    statusNumerator                        , statusDenominator
    logical                                                                                :: rangeIsDegenerate
    type            (radiusResolver                         )                              :: resolver
    type            (integrator                             )                              :: integratorApertureVelocityDensity      , integratorApertureDensity, &
         &                                                                                    integratorLambdaR2                     , integratorLambdaR1
    type            (coordinateSpherical                    )                              :: coordinates
    !$GLC attributes unused :: time, instance

    integratorApertureVelocityDensity=integrator(velocityDispersionApertureVelocityDensityIntegrand,toleranceRelative=self%toleranceRelative       )
    integratorApertureDensity        =integrator(velocityDispersionApertureDensityIntegrand        ,toleranceRelative=self%toleranceRelative       )
    integratorLambdaR1               =integrator(velocityDispersionLambdaRIntegrand1               ,toleranceRelative=self%toleranceRelativeLambdaR)
    integratorLambdaR2               =integrator(velocityDispersionLambdaRIntegrand2               ,toleranceRelative=self%toleranceRelativeLambdaR)
    allocate(velocityDispersionExtract(self%radiiCount,self%elementCount_))
    resolver=radiusResolver(self%radii,node,self%darkMatterHaloScale_,fractionDarkMatter=self%fractionDarkMatter)
    do i=1,self%radiiCount
       call resolver%evaluate(i,radius,radiusScale)
       if (radius < 0.0d0) then
          ! The radius is undefined in this node - report the sentinel. Note that this test must precede any arithmetic on the
          ! radius, since the sentinel would overflow (and so trap) under multiplication.
          velocityDispersionExtract       (i,1)=radiusUndefined
          if (self%includeRadii)                               &
               & velocityDispersionExtract(i,2)=radiusUndefined
          cycle
       end if
       radiusOuter_=max(radius,radiusScale)*outerRadiusMultiplier
       ! The line-of-sight integrals below run out to `radiusOuter_`. If that is not positive the integration range is
       ! degenerate - which happens whenever the component in whose units the radius is expressed has zero extent, and so is
       ! absent - and no dispersion can be computed.
       rangeIsDegenerate=(radiusOuter_ <= 0.0d0)
       if (rangeIsDegenerate) then
          ! Do not compute dispersions if the integration range is degenerate.
          velocityDispersionExtract(i,1)=0.0d0
       else
          massDistribution_         => node             %      massDistribution(componentType=self%radii%specifiers(i)%component       ,massType=self%radii%specifiers(i)%mass                                                                                                                    )
          massDistributionWeighted_ => node             %      massDistribution(componentType=self%radii%specifiers(i)%component       ,massType=self%radii%specifiers(i)%mass      ,weightBy=self%radii%specifiers(i)%integralWeightBy,weightIndex=self%radii%specifiers(i)%integralWeightByIndex)
          massDistributionTotal_    => node             %      massDistribution(componentType=                         componentTypeAll,massType=                        massTypeAll                                                                                                              )
          kinematicsDistribution_   => massDistribution_%kinematicsDistribution(                                                                                                                                                                                                                  ) 
          select case (self%radii%specifiers(i)%direction%ID)
          case (directionRadial                    %ID)
             ! Radial velocity dispersion.
             coordinates                   =[radius,0.0d0,0.0d0]
             velocityDispersionExtract(i,1)=kinematicsDistribution_%velocityDispersion1D(coordinates,massDistribution_,massDistributionTotal_)
          case (directionLineOfSight               %ID)
             ! Line-of-sight velocity dispersion.
             self_               => self
             weightBy_           =  self%radii%specifiers(i)%integralWeightBy
             weightIndex_        =  self%radii%specifiers(i)%integralWeightByIndex
             radiusImpact_       =  radius
             velocityDispersionExtract      (i,1) =  velocityDispersionLineOfSightVelocityDispersionIntegrand(radius)
          case (directionLineOfSightInteriorAverage%ID)
             ! Average of the line-of-sight velocity dispersion over the projected aperture within the radius.
             self_          => self
             weightBy_      =  self%radii%specifiers(i)%integralWeightBy
             weightIndex_   =  self%radii%specifiers(i)%integralWeightByIndex
             radiusZero     =  0.0d0
             radiusImpact_  =  radius
             ! The integrands change form at the aperture radius, so integrate inside and outside of it separately.
             velocityDensityIntegrand        =integratorApertureVelocityDensity%integrate(radiusZero,radius      ,status=statusVelocityDensity)
             densityIntegrand                =integratorApertureDensity        %integrate(radiusZero,radius      ,status=statusDensity        )
             call velocityDispersionIntegrationStatusCheck(statusVelocityDensity,statusDensity,'line-of-sight interior average')
             velocityDensityIntegrand        =+velocityDensityIntegrand                                                                       &
                  &                           +integratorApertureVelocityDensity%integrate(radius    ,radiusOuter_,status=statusVelocityDensity)
             densityIntegrand                =+densityIntegrand                                                                               &
                  &                           +integratorApertureDensity        %integrate(radius    ,radiusOuter_,status=statusDensity        )
             call velocityDispersionIntegrationStatusCheck(statusVelocityDensity,statusDensity,'line-of-sight interior average')
             if (velocityDensityIntegrand <= 0.0d0 .or. densityIntegrand <= 0.0d0) then
                velocityDispersionExtract(i,1)=0.0d0
             else
                velocityDispersionExtract(i,1)=sqrt(velocityDensityIntegrand/densityIntegrand)
             end if
          case (directionLambdaR                   %ID)
             ! The "lambdaR" parameter of Cappellari et al. (2007; MNRAS; 379; 418)
             self_          => self
             weightBy_      =  self%radii%specifiers(i)%integralWeightBy
             weightIndex_   =  self%radii%specifiers(i)%integralWeightByIndex
             ! Check the total masses of the disk and spheroid components. If either is zero we can use the solutions for the
             ! appropriate limiting case.
             massDistributionStellarDisk_     => node%massDistribution(componentType=componentTypeDisk    ,massType=massTypeStellar,weightBy=weightBy_,weightIndex=weightIndex_)
             massDistributionStellarSpheroid_ => node%massDistribution(componentType=componentTypeSpheroid,massType=massTypeStellar,weightBy=weightBy_,weightIndex=weightIndex_)
             massSpheroid=massDistributionStellarSpheroid_%massTotal()
             massDisk    =massDistributionStellarDisk_    %massTotal()
             if      (massDisk     <= 0.0d0) then
                velocityDispersionExtract(i,1)=0.0d0
             else if (massSpheroid <= 0.0d0) then
                velocityDispersionExtract(i,1)=1.0d0
             else
                ! Full calculation is required.
                radiusZero             =  0.0d0
                numerator              =  integratorLambdaR2%integrate(radiusZero,radius,status=statusNumerator  )
                denominator            =  integratorLambdaR1%integrate(radiusZero,radius,status=statusDenominator)
                call velocityDispersionIntegrationStatusCheck(statusNumerator,statusDenominator,'lambdaR')
                if (denominator <= 0.0d0) then
                   velocityDispersionExtract(i,1)=0.0d0
                else
                   velocityDispersionExtract(i,1)=numerator/denominator
                end if
             end if
             !![
	     <objectDestructor name="massDistributionStellarDisk_"    />
	     <objectDestructor name="massDistributionStellarSpheroid_"/>
	     !!]
          end select
          !![
	  <objectDestructor name="massDistribution_"        />
	  <objectDestructor name="massDistributionWeighted_"/>
	  <objectDestructor name="kinematicsDistribution_"  />
	  <objectDestructor name="massDistributionTotal_"   />
	  !!]
       end if
       if (self%includeRadii)                       &
            & velocityDispersionExtract(i,2)=radius
    end do
    return
  end function velocityDispersionExtract

  subroutine velocityDispersionNames(self,names,time)
    !!{RST
    Return the names of the ``velocityDispersion`` properties.
    !!}
    implicit none
    class           (nodePropertyExtractorVelocityDispersion), intent(inout)                             :: self
    double precision                                         , intent(in   ), optional                   :: time
    type            (varying_string                         ), intent(inout), dimension(:) , allocatable :: names
    !$GLC attributes unused :: time
    
    allocate(names(self%elementCount_))
    names       (1)="velocityDispersion"
    if (self%includeRadii)                                       &
         & names(2)="velocityDispersionRadius"
    return
  end subroutine velocityDispersionNames

  subroutine velocityDispersionDescriptions(self,descriptions,time)
    !!{RST
    Return descriptions of the ``velocityDispersion`` property.
    !!}
    implicit none
    class           (nodePropertyExtractorVelocityDispersion), intent(inout)                             :: self
    double precision                                         , intent(in   ), optional                   :: time
    type            (varying_string                         ), intent(inout), dimension(:) , allocatable :: descriptions
    !$GLC attributes unused :: time

    allocate(descriptions(self%elementCount_))
    descriptions       (1)="Velocity dispersion at a given radius [km s⁻¹]."
    if (self%includeRadii)                                                                          &
         & descriptions(2)="Radius at which velocity dispersion is output [Mpc]."
    return
  end subroutine velocityDispersionDescriptions

  subroutine velocityDispersionColumnDescriptions(self,descriptions,values,valuesDescription,valuesUnits,time)
    !!{RST
    Return column descriptions of the ``velocityDispersion`` property.
    !!}
    use            :: Units_MetaData, only : unitType
    use, intrinsic :: ISO_C_Binding , only : c_int
    implicit none
    class           (nodePropertyExtractorVelocityDispersion), intent(inout)                            :: self
    double precision                                         , intent(in   ), optional                  :: time
    type            (varying_string                         ), intent(inout), dimension(:), allocatable :: descriptions
    double precision                                         , intent(inout), dimension(:), allocatable :: values
    type            (varying_string                         ), intent(  out)                            :: valuesDescription
    type            (unitType                               ), intent(  out)                            :: valuesUnits
    !$GLC attributes unused :: time

    allocate(descriptions(self%radiiCount))
    allocate(values      (              0))
    valuesDescription=var_str('')
    valuesUnits      =unitType(0.0d0)
    descriptions     =self%radii%specifiers%name
    return
  end subroutine velocityDispersionColumnDescriptions

  function velocityDispersionUnitsInSI(self,time)
    !!{RST
    Return the units of the ``velocityDispersion`` properties in the SI system.
    !!}
    use :: Numerical_Constants_Astronomical, only : megaParsec
    use :: Numerical_Constants_Prefixes    , only : kilo
    implicit none
    double precision                                         , allocatable  , dimension(:) :: velocityDispersionUnitsInSI
    class           (nodePropertyExtractorVelocityDispersion), intent(inout)               :: self
    double precision                                         , intent(in   ), optional     :: time
    !$GLC attributes unused :: time

    allocate(velocityDispersionUnitsInSI(self%elementCount_))
    velocityDispersionUnitsInSI       (1)=kilo
    if (self%includeRadii)                           &
         & velocityDispersionUnitsInSI(2)=megaParsec
    return
  end function velocityDispersionUnitsInSI

  double precision function velocityDispersionLambdaRIntegrand1(radius)
    !!{RST
    Integrand function used for integrating the :math:`\lambda_\mathrm{R}` statistic of :cite:t:`cappellari_sauron_2007`. In this case we want to evaluate

    .. math::

       \int_0^r 2 \pi r^\prime \Sigma(r^\prime) \sqrt{\sigma^2(r^\prime)+V^2(r^\prime)} \mathrm{d}r^\prime,

    where :math:`\Sigma(r)` is the projected surface density (in mass or light) of the galaxy at radius :math:`r`, :math:`\sigma^2(r)` is the measured velocity dispersion and :math:`V(r)` the measured rotation speed. Assuming that the selected component is purely dispersion dominated with velocity dispersion :math:`\sigma_\mathrm{s}(r)`, and that rotation is present in only the disk component with rotation curve :math:`V_\mathrm{d}(r)` then we can model the velocity distribution, :math:`P(V)`, at :math:`r` as the sum of a Gaussian of width :math:`\sigma_\mathrm{s}(r)` and normalized area :math:`\Sigma_\mathrm{s}(r)`, and a delta function at :math:`V_\mathrm{d}(r)` with normalized area :math:`\Sigma_\mathrm{d}(r)`. The measured rotation speed is then:

    .. math::

       V(r) = \left. \int_{-\infty}^{+\infty} P(V) V \mathrm{d}V \right/ \int_{-\infty}^{+\infty} P(V) \mathrm{d}V = {\Sigma_\mathrm{d}(r) V_\mathrm{d}(r) \over [\Sigma_\mathrm{d}(r)+\Sigma_\mathrm{s}(r)]},

    and the measured velocity dispersion is:

    .. math::

       \sigma^2(r) = \left. \int_{-\infty}^{+\infty} P(V) [V-V(r)]^2 \mathrm{d}V \right/ \int_{-\infty}^{+\infty} P(V) \mathrm{d}V = {  \Sigma_\mathrm{s}(r) [\sigma_\mathrm{s}^2(r)] + \Sigma_\mathrm{d}(r) [V_\mathrm{d}(r)-V(r)]^2  \over [\Sigma_\mathrm{d}(r)+\Sigma_\mathrm{s}(r)]}.
    !!}
    use :: Error                   , only : errorStatusSuccess
    use :: Numerical_Constants_Math, only : Pi
    use :: Numerical_Integration   , only : integrator
    use :: Coordinates             , only : coordinateCylindrical, assignment(=)
    implicit none
    double precision                       , intent(in   ) :: radius
    double precision                       , parameter     :: fractionSmall                         =1.0d-3
    type            (integrator           )                :: integratorDensity                            , integratorVelocityDensity
    double precision                                       :: sigmaLineOfSightSquaredSpheroidDensity       , densitySpheroid          , &
         &                                                    densityDisk                                  , velocityDisk             , &
         &                                                    velocityMean                                 , sigmaLineOfSightSquared
    type            (coordinateCylindrical)                :: coordinates
    integer                                                :: statusDensity                                , statusVelocityDensity

    if (radius <= 0.0d0) then
       velocityDispersionLambdaRIntegrand1=0.0d0
    else
       radiusImpact_                 = radius
       coordinates                   =[radius,0.0d0,0.0d0]
       integratorDensity             =integrator                                 (velocityDispersionDensityIntegrand,toleranceRelative=self_%toleranceRelativeLambdaR                     )
       densitySpheroid               =integratorDensity           %integrate     (radius                            ,radiusOuter_                                    ,status=statusDensity)
       call velocityDispersionIntegrationStatusCheck(statusDensity,errorStatusSuccess,'lambdaR')
       densityDisk                   =massDistributionStellarDisk_%surfaceDensity(coordinates                                                                                             )
       velocityDisk                  =massDistributionTotal_      %rotationCurve (radius                                                                                                  )
       ! The integrals over the line of sight run from the plane of the sky to the outer radius, and so cover only half of the
       ! line of sight. Double them to obtain the projected surface density (and its product with the line-of-sight velocity
       ! dispersion squared) of the spheroid.
       densitySpheroid               =2.0d0*densitySpheroid
       ! Test if the spheroid density is significant....
       if (densitySpheroid < fractionSmall*densityDisk) then
          ! ...it is not, so we can avoid computing the spheroid velocity dispersion.
          velocityDispersionLambdaRIntegrand1=+2.0d0        &
               &                              *Pi           &
               &                              *radius       &
               &                              *densityDisk  &
               &                              *velocityDisk
       else
          ! ...it is, so we must do the full calculation.
          integratorVelocityDensity             =integrator                         (velocityDispersionVelocityDensityIntegrand,toleranceRelative=self_%toleranceRelativeLambdaR                             )
          sigmaLineOfSightSquaredSpheroidDensity=integratorVelocityDensity%integrate(radius                                    ,radiusOuter_                                    ,status=statusVelocityDensity)
          call velocityDispersionIntegrationStatusCheck(statusVelocityDensity,errorStatusSuccess,'lambdaR')
          sigmaLineOfSightSquaredSpheroidDensity=2.0d0*sigmaLineOfSightSquaredSpheroidDensity
          velocityMean                       =+densityDisk                              &
               &                              *velocityDisk                             &
               &                              /(densityDisk+densitySpheroid)
          sigmaLineOfSightSquared            =+(                                        &
               &                                +sigmaLineOfSightSquaredSpheroidDensity &
               &                                +densitySpheroid                        &
               &                                *              velocityMean **2         &
               &                                +densityDisk                            &
               &                                *(velocityDisk-velocityMean)**2         &
               &                               )                                        &
               & /(densityDisk+densitySpheroid)
          velocityDispersionLambdaRIntegrand1=+2.0d0                                    &
               &                              *Pi                                       &
               &                              *radius                                   &
               &                              *(densityDisk+densitySpheroid)            &
               &                              *sqrt(                                    &
               &                                    +sigmaLineOfSightSquared            &
               &                                    +velocityMean**2                    &
               &                                   )
       end if
    end if
    return
  end function velocityDispersionLambdaRIntegrand1

  double precision function velocityDispersionLambdaRIntegrand2(radius)
    !!{RST
    Integrand function used for integrating the :math:`\lambda_\mathrm{R}` statistic of :cite:t:`cappellari_sauron_2007`. In this case we want to evaluate

    .. math::

       \int_0^r 2 \pi r^\prime \Sigma(r^\prime) V(r^\prime) \mathrm{d}r^\prime,

    where :math:`\Sigma(r)` is the projected surface density (in mass or light) of the galaxy at radius :math:`r`, and :math:`V(r)` the measured rotation speed. Assuming that the selected component is purely dispersion dominated with velocity dispersion :math:`\sigma_\mathrm{ s}(r)`, and that rotation is present in only the disk component with rotation curve :math:`V_\mathrm{d}(r)` then we can model the velocity distribution, :math:`P(V)`, at :math:`r` as the sum of a Gaussian of width :math:`\sigma_\mathrm{s}(r)` and normalized area :math:`\Sigma_\mathrm{s}(r)`, and a delta function at :math:`V_\mathrm{d}(r)` with normalized area :math:`\Sigma_\mathrm{d}(r)`. The measured rotation speed is then:

    .. math::

       V(r) = \left. \int_{-\infty}^{+\infty} P(V) V \mathrm{d}V \right/ \int_{-\infty}^{+\infty} P(V) \mathrm{d}V = {\Sigma_\mathrm{d}(r) V_\mathrm{d}(r) \over [\Sigma_\mathrm{d}(r)+\Sigma_\mathrm{s}(r)]}.
    !!}
    use :: Numerical_Constants_Math, only : Pi
    use :: Coordinates             , only : coordinateCylindrical, assignment(=)
    implicit none
    double precision                       , intent(in   ) :: radius
    double precision                                       :: densityDisk, velocityDisk
    type            (coordinateCylindrical)                :: coordinates

    if (radius <= 0.0d0) then
       velocityDispersionLambdaRIntegrand2=0.0d0
    else
       coordinates                        =[radius,0.0d0,0.0d0]
       densityDisk                        =massDistributionStellarDisk_%surfaceDensity(coordinates)
       velocityDisk                       =massDistributionTotal_      %rotationCurve (radius     )
       velocityDispersionLambdaRIntegrand2=+2.0d0        &
            &                              *Pi           &
            &                              *radius       &
            &                              *densityDisk  &
            &                              *velocityDisk
    end if
    return
  end function velocityDispersionLambdaRIntegrand2

  double precision function velocityDispersionApertureVelocityDensityIntegrand(radius)
    !!{RST
    Integrand function used for averaging the line-of-sight velocity dispersion over a projected aperture of radius
    :math:`R_\mathrm{a}`. The aperture average is

    .. math::

       \langle \sigma_\mathrm{los}^2 \rangle = {\int_0^{R_\mathrm{a}} R \Sigma(R) \sigma_\mathrm{los}^2(R) \mathrm{d}R \over \int_0^{R_\mathrm{a}} R \Sigma(R) \mathrm{d}R},

    where, as for the line-of-sight velocity dispersion (see equation :eq:`eq-velocityDispersionDensityIntegral`), the
    spherically-averaged tracer density, :math:`\rho(r)`, and the spherical, isotropic Jeans equation give
    :math:`\Sigma(R) \sigma_\mathrm{los}^2(R) = 2 \int_R^{r_\mathrm{o}} \mathrm{G} M(<r) \rho(r) \sqrt{r^2-R^2} \mathrm{d}r / r^2`
    and :math:`\Sigma(R) = 2 \int_R^{r_\mathrm{o}} \rho(r) r \mathrm{d}r / \sqrt{r^2-R^2}`. Exchanging the order of
    integration, the integral over :math:`R` can be done analytically, giving for the numerator

    .. math::

       \int_0^{r_\mathrm{o}} {\mathrm{G} M(<r) \rho(r) \over r^2} {r^3 - (r^2-c^2)^{3/2} \over 3} \mathrm{d}r,

    with :math:`c = \mathrm{min}(r,R_\mathrm{a})`, which is the integrand returned here (dropping a common factor of 2).
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    double precision, intent(in   ) :: radius
    double precision                :: kernel, radiusCylinder

    if (radius <= 0.0d0) then
       velocityDispersionApertureVelocityDensityIntegrand=+0.0d0
    else
       if (radius <= radiusImpact_) then
          kernel=+radius**3
       else
          ! Use r³-s³ = (r-s)(r²+rs+s²), with r-s = R_a²/(r+s), to avoid cancellation at r ≫ R_a.
          radiusCylinder=sqrt(radius**2-radiusImpact_**2)
          kernel        =+radiusImpact_**2                                    &
               &         /(radius   +radiusCylinder                         ) &
               &         *(radius**2+radiusCylinder*radius+radiusCylinder**2)
       end if
       velocityDispersionApertureVelocityDensityIntegrand=+gravitationalConstant_internal                            &
            &                                             *massDistributionWeighted_%densitySphericalAverage(radius) &
            &                                             *massDistributionTotal_   %massEnclosedBySphere   (radius) &
            &                                             /radius**2                                                 &
            &                                             *kernel                                                    &
            &                                             /3.0d0
    end if
    return
  end function velocityDispersionApertureVelocityDensityIntegrand

  double precision function velocityDispersionApertureDensityIntegrand(radius)
    !!{RST
    Integrand function used for averaging the line-of-sight velocity dispersion over a projected aperture of radius
    :math:`R_\mathrm{a}`. Exchanging the order of integration as for the numerator (see
    ``velocityDispersionApertureVelocityDensityIntegrand``), the denominator becomes

    .. math::

       \int_0^{r_\mathrm{o}} \rho(r) r \left[ r - \sqrt{r^2-c^2} \right] \mathrm{d}r,

    with :math:`c = \mathrm{min}(r,R_\mathrm{a})`, which is the integrand returned here.
    !!}
    implicit none
    double precision, intent(in   ) :: radius
    double precision                :: kernel

    if (radius <= 0.0d0) then
       velocityDispersionApertureDensityIntegrand=+0.0d0
    else
       if (radius <= radiusImpact_) then
          kernel=+radius**2
       else
          ! Use r-s = R_a²/(r+s) to avoid cancellation at r ≫ R_a.
          kernel=+radius                                    &
               & *radiusImpact_**2                          &
               & /(radius+sqrt(radius**2-radiusImpact_**2))
       end if
       velocityDispersionApertureDensityIntegrand=+massDistributionWeighted_%densitySphericalAverage(radius) &
            &                                     *kernel
    end if
    return
  end function velocityDispersionApertureDensityIntegrand

  double precision function velocityDispersionLineOfSightVelocityDispersionIntegrand(radius)
    !!{RST
    Compute the line-of-sight velocity dispersion at the given ``radius``.
    !!}
    use :: Numerical_Integration, only : integrator
    implicit none
    double precision            , intent(in   ) :: radius
    type            (integrator)                :: integratorVelocityDensity, integratorDensity
    double precision                            :: densityIntegral          , velocityDensityIntegral
    integer                                     :: statusVelocityDensity    , statusDensity

    integratorVelocityDensity=integrator                         (velocityDispersionVelocityDensityIntegrand,toleranceRelative=self_%toleranceRelative                             )
    integratorDensity        =integrator                         (velocityDispersionDensityIntegrand        ,toleranceRelative=self_%toleranceRelative                             )
    velocityDensityIntegral  =integratorVelocityDensity%integrate(radius                                    ,radiusOuter_                             ,status=statusVelocityDensity)
    densityIntegral          =integratorDensity        %integrate(radius                                    ,radiusOuter_                             ,status=statusDensity        )
    call velocityDispersionIntegrationStatusCheck(statusVelocityDensity,statusDensity,'line-of-sight')
    if (velocityDensityIntegral <= 0.0d0) then
       velocityDispersionLineOfSightVelocityDispersionIntegrand=0.0d0
    else
       velocityDispersionLineOfSightVelocityDispersionIntegrand=sqrt(velocityDensityIntegral/densityIntegral)
    end if
    return
  end function velocityDispersionLineOfSightVelocityDispersionIntegrand

  subroutine velocityDispersionIntegrationStatusCheck(status1,status2,direction)
    !!{RST
    Check the status of a pair of integrations, reporting an error if either failed and integration failure is fatal.
    !!}
    use :: Error, only : Error_Report, errorStatusSuccess
    implicit none
    integer          , intent(in   ) :: status1  , status2
    character(len=*) , intent(in   ) :: direction

    if     (                                    &
         &   (                                  &
         &     status1 /= errorStatusSuccess    &
         &    .or.                              &
         &     status2 /= errorStatusSuccess    &
         &   )                                  &
         &  .and.                               &
         &   self_%integrationFailureIsFatal    &
         & ) call Error_Report(direction//' velocity dispersion integral failure'//{introspection:location})
    return
  end subroutine velocityDispersionIntegrationStatusCheck

  double precision function velocityDispersionDensityIntegrand(radius)
    !!{RST
    Integrand function used for computing line-of-sight velocity dispersions.
    !!}
    implicit none
    double precision, intent(in   ) :: radius

    if (radius <= radiusImpact_) then
       velocityDispersionDensityIntegrand=+0.0d0
    else
        velocityDispersionDensityIntegrand=+massDistributionWeighted_%densitySphericalAverage(radius) &
            &                             *     radius                                               &
            &                             /sqrt(radius**2-radiusImpact_**2)
    end if
    return
  end function velocityDispersionDensityIntegrand

  double precision function velocityDispersionVelocityDensityIntegrand(radius)
    !!{RST
    Integrand function used for computing line-of-sight velocity dispersions. Specifically, we wish to evaluate the integral:

    .. math::
       :label: eq-velocityDispersionDensityIntegral

       \int_{r_\mathrm{i}}^{r_\mathrm{o}} \sigma^2(r) \rho(r) {r \over \sqrt{r^2-r_\mathrm{i}^2}} \mathrm{d}r,

    where :math:`r_\mathrm{i}` is the impact parameter, :math:`r_\mathrm{o}` is an outer radius at which we assume :math:`\rho(r_\mathrm{ o})\sigma^2(r_\mathrm{o}) = 0` (i.e. it is the radius at which we begin integrating the Jeans equation), :math:`\rho(r)` is density, and :math:`\sigma(r)` is the velocity dispersion at radius :math:`r`. Assuming spherical symmetry and isotropic velocity dispersion, the Jeans equation tells us

    .. math::
       :label: eq-sphericalIsotropicJeans

       \rho(r) \sigma^2(r) = \int^{r_\mathrm{o}}_r {\mathrm{G} M(<r^\prime) \over r^{\prime 2}} \rho(r^\prime) \mathrm{d}r^\prime,

    where :math:`\mathrm{G}` is the gravitational constant, and :math:`M(<r)` is the total mass contained within radius :math:`r`. Equation (:eq:`eq-velocityDispersionDensityIntegral`) can then be simplified using integration by parts to give:

    .. math::

       \left[ \sigma^2(r)\rho(r)\sqrt{r^2-r_\mathrm{i}^2}\right]_{r_\mathrm{i}}^{r_\mathrm{o}} - \int_{r_\mathrm{i}}^{r_\mathrm{o}} {\mathrm{d}\over \mathrm{d}r} \left[ \sigma^2(r) \rho(r) \right] \sqrt{r^2-r_\mathrm{i}^2} \mathrm{d}r.

    The first term is zero at both limits (due to the constraint :math:`\rho(r_\mathrm{o})\sigma^2(r_\mathrm{o}) = 0` at :math:`r_\mathrm{o}` and due to :math:`\sqrt{r^2-r_\mathrm{i}^2}=0` at :math:`r_\mathrm{i}`), and the second term can be simplified using eqn. (:eq:`eq-sphericalIsotropicJeans`) to give

    .. math::

       \int_{r_\mathrm{i}}^{r_\mathrm{o}} {\mathrm{G} M(<r) \over r^2} \rho(r) \sqrt{r^2-r_\mathrm{i}^2} \mathrm{d}r.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    double precision, intent(in   ) :: radius

    if (radius <= radiusImpact_) then
       velocityDispersionVelocityDensityIntegrand=+0.0d0
    else
       velocityDispersionVelocityDensityIntegrand=+gravitationalConstant_internal                            &
            &                                     *massDistributionWeighted_%densitySphericalAverage(radius) &
            &                                     *massDistributionTotal_   %massEnclosedBySphere   (radius) &
            &                                     /     radius**2                                            &
            &                                     *sqrt(radius**2-radiusImpact_**2)
    end if
    return
  end function velocityDispersionVelocityDensityIntegrand

  function velocityDispersionUnits(self,time) result(units)
    !!{RST
    Return the units of the velocityDispersion properties.
    !!}
    use :: Numerical_Constants_Astronomical, only : megaParsec
    use :: Units_MetaData                  , only : unitType
    implicit none
    type            (unitType                               ), dimension(:) , allocatable :: units
    class           (nodePropertyExtractorVelocityDispersion), intent(inout)              :: self
    double precision                                         , intent(in   ), optional    :: time
    double precision                                         , dimension(:) , allocatable :: siValues
    integer                                                                               :: i

    siValues=self%unitsInSI(time)
    allocate(units(size(siValues)))
    do i=1,size(siValues)
       units(i)=unitType(siValues(i),description='km/s',quantity='km/s')
    end do
    if (self%includeRadii) units(2)=unitType(megaParsec,description='Mpc',quantity='Mpc')
    return
  end function velocityDispersionUnits
