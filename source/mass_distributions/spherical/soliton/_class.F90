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

  !+    Contributions to this file made by: Yu Zhao, Claude.

  !!{RST
  Implementation of a mass distribution class for fuzzy dark matter halos consisting of soliton profiles :cite:p:`schive_understanding_2014`.
  !!}
  
  !![
  <massDistribution name="massDistributionSoliton" docformat="rst">
    <description>
    A mass distribution class representing the solitonic core of fuzzy dark matter halos :cite:p:`schive_understanding_2014`.
    </description>
  </massDistribution>
  !!]
  type, public, extends(massDistributionSphericalTabulated) :: massDistributionSoliton
     !!{RST
     A mass distribution class representing the solitonic core of fuzzy dark matter halos :cite:p:`schive_understanding_2014`.
     !!}
     private
     double precision :: radiusCore, densitySolitonCentral
   contains
     procedure :: massTotal                       => solitonMassTotal
     procedure :: massEnclosedBySphere            => solitonMassEnclosedBySphere
     procedure :: density                         => solitonDensity
     procedure :: densityGradientRadial           => solitonDensityGradientRadial
     procedure :: densitySlopeLogarithmicCentral  => solitonDensitySlopeLogarithmicCentral
     procedure :: radiusEnclosingDensity          => solitonRadiusEnclosingDensity
     procedure :: radiusEnclosingDensityNumerical => solitonRadiusEnclosingDensityNumerical
     procedure :: parameters                      => solitonParameters
     procedure :: factoryTabulation               => solitonFactoryTabulation
     procedure :: descriptor                      => solitonDescriptor
     procedure :: suffix                          => solitonSuffix
  end type massDistributionSoliton
  
   interface massDistributionSoliton
     !!{RST
     Constructors for the ``soliton`` mass distribution class.
     !!}
     module procedure solitonConstructorParameters
     module procedure solitonConstructorInternal
   end interface massDistributionSoliton

   logical                                       :: containerSolitonInitialized=.false.
   type   (massDistributionContainer), pointer   :: containerSoliton
   !$omp threadprivate(containerSoliton,containerSolitonInitialized)

   !![
   <sourceDigest name="massDistributionSolitonSourceDigest"/>
   !!]
   
 contains
   
   function solitonConstructorParameters(parameters) result(self)
     !!{RST
     Constructor for the soliton mass distribution class which builds the object from a parameter set.
     !!}
     use :: Input_Parameters          , only : inputParameter                , inputParameters
     use :: Galactic_Structure_Options, only : enumerationComponentTypeEncode, enumerationMassTypeEncode
     implicit none
     type            (massDistributionSoliton)                :: self
     type            (inputParameters        ), intent(inout) :: parameters
     double precision                                         :: radiusCore                , &
          &                                                      densitySolitonCentral     , &
          &                                                      toleranceRelativePotential
     logical                                                  :: dimensionless
     type            (varying_string         )                :: componentType
     type            (varying_string         )                :: massType
     
     !![
     <inputParameter docformat="rst">
       <name>radiusCore</name>
       <description>
       The soliton core radius (in Mpc) characterizing the size of the quantum pressure-supported central core of the fuzzy dark matter halo; the density profile flattens inside this scale.
       </description>
       <source>parameters</source>
     </inputParameter>
     <inputParameter docformat="rst">
       <name>densitySolitonCentral</name>
       <description>
       The central density (in :math:`\mathrm{M}_\odot`/Mpc\ :math:`^3`) of the solitonic core at :math:`r=0`, which sets the overall normalization of the density profile :math:`\rho(r) = \rho_\mathrm{c} [1+0.091(r/r_\mathrm{c})^2]^{-8}`.
       </description>
       <source>parameters</source>
     </inputParameter>
     <inputParameter docformat="rst">
       <name>toleranceRelativePotential</name>
       <defaultValue>1.0d-3</defaultValue>
       <description>
       The relative tolerance used in numerical ODE solutions for the gravitational potential of the solitonic core profile.
       </description>
       <source>parameters</source>
     </inputParameter>
     <inputParameter docformat="rst">
       <name>dimensionless</name>
       <defaultValue>.false.</defaultValue>
       <description>
       If true the soliton profile is treated as dimensionless (scale-free), allowing its radial and density quantities to be specified in arbitrary units.
       </description>
       <source>parameters</source>
     </inputParameter>
     <inputParameter docformat="rst">
       <name>componentType</name>
       <defaultValue>var_str('unknown')</defaultValue>
       <description>
       The galactic structure component type (e.g. dark matter halo, disk, spheroid) represented by this mass distribution, used for component-specific queries.
       </description>
       <source>parameters</source>
     </inputParameter>
     <inputParameter docformat="rst">
       <name>massType</name>
       <defaultValue>var_str('unknown')</defaultValue>
       <description>
       The mass type (e.g. dark matter, baryonic, total) represented by this mass distribution, used for mass-type-specific queries.
       </description>
       <source>parameters</source>
     </inputParameter>
     <conditionalCall>
       <call>
	 self=massDistributionSoliton(toleranceRelativePotential=toleranceRelativePotential,componentType=enumerationComponentTypeEncode(componentType,includesPrefix=.false.),massType=enumerationMassTypeEncode(massType,includesPrefix=.false.){conditions})
       </call>
       <argument name="radiusCore"              value="radiusCore"              parameterPresent="parameters"/>
       <argument name="densitySolitonCentral"   value="densitySolitonCentral"   parameterPresent="parameters"/>
       <argument name="dimensionless"           value="dimensionless"           parameterPresent="parameters"/>
     </conditionalCall>
     <inputParametersValidate source="parameters"/>
     !!]
     return
   end function solitonConstructorParameters
   
   function solitonConstructorInternal(radiusCore,densitySolitonCentral,dimensionless,componentType,massType,toleranceRelativePotential) result(self)
     !!{RST
     Internal constructor for "soliton" mass distribution class.
     !!}
     use :: Error, only : Error_Report
     implicit none
     type            (massDistributionSoliton     )                       :: self
     double precision                              , intent(in), optional :: radiusCore                , &
          &                                                                  densitySolitonCentral     , &
          &                                                                  toleranceRelativePotential
     logical                                       , intent(in), optional :: dimensionless
     type            (enumerationComponentTypeType), intent(in), optional :: componentType
     type            (enumerationMassTypeType     ), intent(in), optional :: massType
     !![
     <constructorAssign variables="componentType, massType, toleranceRelativePotential"/>
     !!]
     
     if (present(radiusCore   )) then
        self%radiusCore             =+radiusCore
     else
        self%radiusCore             =+0.0d0
        call Error_Report('no means to determine core radius'//{introspection:location})
     end if
     if (present(densitySolitonCentral)) then
        self%densitySolitonCentral  =+densitySolitonCentral
     else
        self%densitySolitonCentral  =+0.0d0
        call Error_Report('densitySolitonCentral must be specified'//{introspection:location})
     end if
     if (present(dimensionless)) then
        self%dimensionless          =dimensionless
     else
        self%dimensionless          =.false.
     end if
     return
   end function solitonConstructorInternal
   
   function solitonFactoryTabulation(self,parameters) result(instance)
     !!{RST
     Construct an instance of this class using tabulation parameters.
     !!}
     implicit none
     class           (massDistributionSphericalTabulated), pointer                     :: instance
     class           (massDistributionSoliton           ), intent(inout)               :: self
     double precision                                    , intent(in   ), dimension(:) :: parameters
     
     allocate(massDistributionSoliton :: instance)
     select type(instance)
     type is (massDistributionSoliton)
        instance= massDistributionSoliton(                                                            &
             &                            radiusCore                =     1.0d0                     , &
             &                            densitySolitonCentral     =     1.0d0                     , &
             &                            toleranceRelativePotential=self%toleranceRelativePotential  &
             &                           )
     end select
     return
   end function solitonFactoryTabulation
   
   double precision function solitonMassEnclosedBySphere(self,radius) result(mass)
     !!{RST
     Return the mass at the specified ``coordinates`` in a soliton mass distribution.
     !!}
     use :: Mass_Distribution_Soliton_Schive2014, only : coefficientCore
     use :: Numerical_Constants_Math            , only : Pi
     implicit none
     class           (massDistributionSoliton), intent(inout), target :: self
     double precision                         , intent(in   )         :: radius
     double precision                         , parameter             :: fractionRadiusSmall=0.1d0
     double precision                                                 :: termArcTangent           , termPrefactor , &
          &                                                              termCore                 , termPolynomial
     
     if (radius <= 0.0d0) then
        ! Zero radius.
        mass           =+0.0d0
     else if (radius < fractionRadiusSmall*self%radiusCore) then
        ! At small radii use a Taylor series for numerical accuracy.
        mass          =+  4.0d0/3.0d0*Pi                   *self%densitySolitonCentral*radius**3                    &
             &         - 32.0d0/5.0d0*Pi*coefficientCore   *self%densitySolitonCentral*radius**5/self%radiusCore**2 &
             &         +144.0d0/7.0d0*Pi*coefficientCore**2*self%densitySolitonCentral*radius**7/self%radiusCore**4
     else
        ! Use the exact solution.
        termCore      =+sqrt(coefficientCore)                                        &
             &         *                 radius                                      &
             &         *                            self%radiusCore                  &
             &         /(coefficientCore*radius**2+self%radiusCore**2)**7
        termPolynomial=+  3465.0d0*coefficientCore**6*radius**12                     &
             &         + 23100.0d0*coefficientCore**5*radius**10*self%radiusCore** 2 &
             &         + 65373.0d0*coefficientCore**4*radius** 8*self%radiusCore** 4 &
             &         +101376.0d0*coefficientCore**3*radius** 6*self%radiusCore** 6 &
             &         + 92323.0d0*coefficientCore**2*radius** 4*self%radiusCore** 8 &
             &         + 48580.0d0*coefficientCore*   radius** 2*self%radiusCore**10 &
             &         -  3465.0d0                               *self%radiusCore**12
        termArcTangent=+3465.0d0                                                     &
             &         *atan(sqrt(coefficientCore)*radius/self%radiusCore)
        termPrefactor =+Pi                                                           &
             &         *self%densitySolitonCentral                                   &
             &         *self%radiusCore           **3                                &
             &         /(                                                            &
             &           +53760.0d0                                                  &
             &           *coefficientCore**1.5d0                                     &
             &         )
        mass          = + termPrefactor                                              &
             &         *(                                                            &
             &           +termArcTangent                                             &
             &           +termCore                                                   &
             &           *termPolynomial                                             &
             &          )
     end if
     return
   end function solitonMassEnclosedBySphere

   double precision function solitonMassTotal(self) result(mass)
     !!{RST
     Return the total mass in a soliton mass distribution. This is the :math:`r \rightarrow \infty` limit of the analytic
     solution used in ``massEnclosedBySphere()``, :math:`M = 33 \pi^2 \rho_\mathrm{c} r_\mathrm{c}^3 / (1024 c^{3/2})`, where
     :math:`c` is the coefficient of the dimensionless radius in the profile.
     !!}
     use :: Mass_Distribution_Soliton_Schive2014, only : coefficientCore
     use :: Numerical_Constants_Math            , only : Pi
     implicit none
     class(massDistributionSoliton), intent(inout) :: self

     mass=+33.0d0                       &
          & *Pi**2                      &
          & *self%densitySolitonCentral &
          & *self%radiusCore**3         &
          & /1024.0d0                   &
          & /coefficientCore**1.5d0
     return
   end function solitonMassTotal
   
   double precision function solitonDensity(self,coordinates) result(density)
     !!{RST
     Return the density at the specified ``coordinates`` in a soliton mass distribution.
     !!}
     use :: Mass_Distribution_Soliton_Schive2014, only : coefficientCore
     implicit none
     class           (massDistributionSoliton), intent(inout) :: self
     class           (coordinate             ), intent(in   ) :: coordinates
     double precision                                         :: radiusCoreFree
     
     radiusCoreFree =+coordinates%rSpherical()/self%radiusCore     
     if (coordinates%rSpherical() <= 0.0d0) then
        ! Zero radius.
        density=+self%densitySolitonCentral
     else
        density=+self%densitySolitonCentral/(+1.0d0+coefficientCore*radiusCoreFree**2)**8
     end if
     return
   end function solitonDensity
   
   double precision function solitonDensityGradientRadial(self,coordinates,logarithmic) result(densityGradient)
     !!{RST
     Return the radial density gradient at the specified ``coordinates`` in a soliton mass distribution.
     !!}
     use :: Mass_Distribution_Soliton_Schive2014, only : coefficientCore
     implicit none
     class           (massDistributionSoliton) , intent(inout), target   :: self
     class           (coordinate             ) , intent(in   )           :: coordinates
     logical                                   , intent(in   ), optional :: logarithmic
     double precision                                                    :: radiusCoreFree
     !![
     <optionalArgument name="logarithmic" defaultsTo=".false."/>
     !!]
     
     radiusCoreFree =+coordinates%rSpherical()/self%radiusCore     
     if (coordinates%rSpherical() <= 0.0d0) then
        ! Zero radius.
        densityGradient=+0.0d0
     else if (logarithmic_) then
        densityGradient=-16.0d0                                       &
             &          *       coefficientCore*radiusCoreFree**2     &
             &          /(1.0d0+coefficientCore*radiusCoreFree**2)
     else
        densityGradient=-16.0d0                                       &
             &          *self%densitySolitonCentral                   &
             &          /self%radiusCore                              &
             &          *       coefficientCore*radiusCoreFree        &
             &          /(1.0d0+coefficientCore*radiusCoreFree**2)**9
     end if
     return
   end function solitonDensityGradientRadial

   double precision function solitonDensitySlopeLogarithmicCentral(self) result(slope)
     !!{RST
     Return the central logarithmic slope of the density profile in a soliton mass distribution. The soliton has a flat core,
     so the density is evaluable at zero radius.
     !!}
     use :: Coordinates, only : coordinateSpherical, assignment(=)
     implicit none
     class(massDistributionSoliton), intent(inout) :: self
     type (coordinateSpherical    )                :: coordinates

     coordinates=[0.0d0,0.0d0,0.0d0]
     slope      =self%densityGradientRadial(coordinates,logarithmic=.true.)
     return
   end function solitonDensitySlopeLogarithmicCentral

   double precision function solitonRadiusEnclosingDensity(self,density,radiusGuess) result(radius)
     !!{RST
     Computes the radius enclosing a given mean density for soliton mass distributions.
     !!}
     implicit none
     class           (massDistributionSoliton), intent(inout), target   :: self
     double precision                         , intent(in   )           :: density
     double precision                         , intent(in   ), optional :: radiusGuess
     double precision                         , parameter               :: epsilonDeltaDensityFractional=5.0d-2
     
     if (density >= self%densitySolitonCentral) then
        ! Above the central density, return a radius of zero.
        radius=0.0d0
     else if (density >  self%densitySolitonCentral*(1.0d0-epsilonDeltaDensityFractional)) then
        ! For densities close to, but below the central density, use a series solution.
        radius=+self%radiusCore                                                                     &
             & *sqrt(solitonRadiusCoreFreeSquaredSeries(+1.0d0-density/self%densitySolitonCentral))
     else
        radius=sphericalTabulatedRadiusEnclosingDensity(self,density,radiusGuess)
     end if
     return
   end function solitonRadiusEnclosingDensity
   
   double precision function solitonRadiusEnclosingDensityNumerical(self,density,radiusGuess) result(radius)
     !!{RST
     Computes the radius enclosing a given mean density for soliton mass distributions.
     !!}
     implicit none
     class           (massDistributionSoliton), intent(inout), target   :: self
     double precision                         , intent(in   )           :: density
     double precision                         , intent(in   ), optional :: radiusGuess
     double precision                         , parameter               :: epsilonDeltaDensityFractional=1.0d-2
     
     if      (density >= self%densitySolitonCentral                                      ) then
        radius=0.0d0
     else if (density >  self%densitySolitonCentral*(1.0d0-epsilonDeltaDensityFractional)) then
        ! For densities close to, but below the central density, use a series solution.
        radius=+self%radiusCore                                                                     &
             & *sqrt(solitonRadiusCoreFreeSquaredSeries(+1.0d0-density/self%densitySolitonCentral))
     else
        radius=massDistributionRadiusEnclosingDensityNumerical(self,density,radiusGuess)
     end if
     return
   end function solitonRadiusEnclosingDensityNumerical
   
   double precision function solitonRadiusCoreFreeSquaredSeries(deltaDensityFractional) result(radiusCoreFreeSquared)
     !!{RST
     Return the series solution for the square of the radius, in units of the core radius, enclosing a mean density just below
     the central density of a :cite:t:`schive_understanding_2014` soliton profile. Writing the fractional shortfall of the mean
     enclosed density below the central density as :math:`u`, and :math:`y=\alpha(r/r_\mathrm{c})^2`, the mean enclosed density of
     the soliton profile gives :math:`u = 24y/5 - 108y^2/7 + 40y^3 - 90y^4 + \ldots`. The reversion of this series is returned,
     carried to fourth order, which holds the error in the radius below one part in a thousand for :math:`u \le 0.25`. (The
     leading term alone is in error by 1.7% at :math:`u=0.05`.)
     !!}
     use :: Mass_Distribution_Soliton_Schive2014, only : coefficientCore
     implicit none
     double precision, intent(in   ) :: deltaDensityFractional

     radiusCoreFreeSquared=+      deltaDensityFractional     &
          &                *(                                &
          &                  +           5.0d0/       24.0d0 &
          &                  +    deltaDensityFractional     &
          &                  *(                              &
          &                    +       125.0d0/      896.0d0 &
          &                    +  deltaDensityFractional     &
          &                    *(                            &
          &                      +  453125.0d0/  4064256.0d0 &
          &                      +deltaDensityFractional     &
          &                      *29078125.0d0/303464448.0d0 &
          &                     )                            &
          &                   )                              &
          &                 )                                &
          &                /coefficientCore
     return
   end function solitonRadiusCoreFreeSquaredSeries

   subroutine solitonParameters(self,densityNormalization,radiusNormalization,parameters,container)
     !!{RST
     Establish parameters for tabulation.
     !!}
     implicit none
     class           (massDistributionSoliton   ), intent(inout)                            :: self
     double precision                            , intent(  out)                            :: densityNormalization, radiusNormalization
     double precision                            , intent(inout), allocatable, dimension(:) :: parameters
     type             (massDistributionContainer), intent(  out), pointer                   :: container
     
     if (.not.containerSolitonInitialized) then
        allocate(containerSoliton)
        call containerSoliton%initialize(0)
        containerSoliton%mass                      %radiusCountPer       =+6_c_size_t
        containerSoliton%mass                      %parametersCountPer   =+6_c_size_t
        containerSoliton%radiusEnclosingDensity    %radiusCountPer       =+6_c_size_t
        containerSoliton%radiusEnclosingDensity    %parametersCountPer   =+6_c_size_t
        containerSoliton%potential                 %radiusCountPer       =+6_c_size_t
        containerSoliton%potential                 %parametersCountPer   =+6_c_size_t
        containerSoliton%velocityDispersion1D      %radiusCountPer       =+6_c_size_t
        containerSoliton%velocityDispersion1D      %parametersCountPer   =+6_c_size_t
        containerSoliton%energy                    %radiusCountPer       =+6_c_size_t
        containerSoliton%energy                    %parametersCountPer   =+6_c_size_t
        containerSoliton%radiusFreefall            %radiusCountPer       =+6_c_size_t
        containerSoliton%radiusFreefall            %parametersCountPer   =+6_c_size_t
        containerSoliton%radiusFreefallIncreaseRate%radiusCountPer       =+6_c_size_t
        containerSoliton%radiusFreefallIncreaseRate%parametersCountPer   =+6_c_size_t
        containerSoliton%densityRadialMoment0      %radiusCountPer       =+6_c_size_t
        containerSoliton%densityRadialMoment0      %parametersCountPer   =+6_c_size_t
        containerSoliton%densityRadialMoment1      %radiusCountPer       =+6_c_size_t
        containerSoliton%densityRadialMoment1      %parametersCountPer   =+6_c_size_t
        containerSoliton%densityRadialMoment2      %radiusCountPer       =+6_c_size_t
        containerSoliton%densityRadialMoment2      %parametersCountPer   =+6_c_size_t
        containerSoliton%densityRadialMoment3      %radiusCountPer       =+6_c_size_t
        containerSoliton%densityRadialMoment3      %parametersCountPer   =+6_c_size_t
        containerSoliton%fourierTransform          %radiusCountPer       =+6_c_size_t
        containerSoliton%fourierTransform          %parametersCountPer   =+6_c_size_t
        containerSolitonInitialized                                      =.true.
     end if
     allocate(parameters(0))
     densityNormalization =  self%densitySolitonCentral
     radiusNormalization  =  self%radiusCore
     container            => containerSoliton
     return
   end subroutine solitonParameters
   
   subroutine solitonDescriptor(self,descriptor,includeClass,includeFileModificationTimes,parameterName)
     !!{RST
     Return an input parameter list descriptor which could be used to recreate this object.
     !!}
     use :: Input_Parameters, only : inputParameters, descriptorParameterName
     implicit none
     class    (massDistributionSoliton), intent(inout)           :: self
     type     (inputParameters        ), intent(inout)           :: descriptor
     logical                           , intent(in   ), optional :: includeClass  , includeFileModificationTimes
     character(len=*                  ), intent(in   ), optional :: parameterName
     character(len=18                 )                          :: parameterLabel
     type     (inputParameters        )                          :: parameters
     !$GLC attributes unused :: includeFileModificationTimes
     
     if (.not.present(includeClass) .or. includeClass) call descriptor%addParameter(descriptorParameterName('massDistribution',parameterName),'soliton')
     parameters = descriptor%subparameters(descriptorParameterName('massDistribution',parameterName))
     write(parameterLabel,'(e17.10)') self%radiusCore
     call parameters%addParameter('radiusCore'             ,trim(adjustl(parameterLabel)))
     write(parameterLabel,'(e17.10)') self%densitySolitonCentral
     call parameters%addParameter('densitySolitonCentral'  ,trim(adjustl(parameterLabel)))
     return
   end subroutine solitonDescriptor
   
   function solitonSuffix(self) result(suffix)
     !!{RST
     Return a suffix for tabulated file names.
     !!}
     use :: String_Handling, only : String_C_To_Fortran
     implicit none
     type (varying_string         )                :: suffix
     class(massDistributionSoliton), intent(inout) :: self
     !$GLC attributes unused :: self
     
     suffix=String_C_To_Fortran(massDistributionSolitonSourceDigest)
     return
   end function solitonSuffix
   
