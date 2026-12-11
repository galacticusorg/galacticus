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
  Implementation of a :cite:t:`hernquist_analytical_1990` mass distribution class.
  !!}

  !![
  <massDistribution name="massDistributionHernquist" docformat="rst">
   <description>
   A :cite:t:`hernquist_analytical_1990` mass distribution class.
   </description>
  </massDistribution>
  !!]
  type, public, extends(massDistributionSpherical) :: massDistributionHernquist
     !!{RST
     The Hernquist :cite:p:`hernquist_analytical_1990` mass distribution.
     !!}
     private
     double precision :: densityNormalization, mass, &
          &              scaleLength
   contains
     procedure :: massTotal                      => hernquistMassTotal
     procedure :: density                        => hernquistDensity
     procedure :: densityGradientRadial          => hernquistDensityGradientRadial
     procedure :: densitySlopeLogarithmicCentral => hernquistDensitySlopeLogarithmicCentral
     procedure :: densityRadialMoment            => hernquistDensityRadialMoment
     procedure :: massEnclosedBySphere           => hernquistMassEnclosedBySphere
     procedure :: massEnclosedByCylinder         => hernquistMassEnclosedByCylinder
     procedure :: potentialIsAnalytic            => hernquistPotentialIsAnalytic
     procedure :: potential                      => hernquistPotential
     procedure :: radiusHalfMass                 => hernquistRadiusHalfMass
  end type massDistributionHernquist

  interface massDistributionHernquist
     !!{RST
     Constructors for the :galacticus-class:`massDistributionHernquist` mass distribution class.
     !!}
     module procedure hernquistConstructorParameters
     module procedure hernquistConstructorInternal
  end interface massDistributionHernquist

contains

  function hernquistConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`massDistributionHernquist` mass distribution class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters          , only : inputParameter                , inputParameters
    use :: Galactic_Structure_Options, only : enumerationComponentTypeEncode, enumerationMassTypeEncode
    use :: Numerical_Constants_Math  , only : Pi
    implicit none
    type            (massDistributionHernquist)                :: self
    type            (inputParameters          ), intent(inout) :: parameters
    double precision                                           :: mass                , scaleLength, &
         &                                                        densityNormalization
    logical                                                    :: dimensionless
    type            (varying_string           )                :: componentType
    type            (varying_string           )                :: massType

    !![
    <inputParameter docformat="rst">
      <name>densityNormalization</name>
      <defaultValue>0.5d0/Pi</defaultValue>
      <description>
      The density normalization of the Hernquist profile.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>scaleLength</name>
      <defaultValue>1.0d0</defaultValue>
      <description>
      The scale radius of the Hernquist profile.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>mass</name>
      <defaultValue>1.0d0</defaultValue>
      <description>
      The total mass (in :math:`\mathrm{M}_\odot`) of the Hernquist profile, used to set the density normalization when ``densityNormalization`` is not supplied directly.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>dimensionless</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true the Hernquist profile is considered to be dimensionless.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>componentType</name>
      <defaultValue>var_str('unknown')</defaultValue>
      <description>
      The component type that this mass distribution represents.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massType</name>
      <defaultValue>var_str('unknown')</defaultValue>
      <description>
      The mass type that this mass distribution represents.
      </description>
      <source>parameters</source>
    </inputParameter>
    <conditionalCall>
     <call>self=massDistributionHernquist(componentType=enumerationComponentTypeEncode(componentType,includesPrefix=.false.),massType=enumerationMassTypeEncode(massType,includesPrefix=.false.){conditions})</call>
     <argument name="densityNormalization" value="densityNormalization" parameterPresent="parameters"/>
     <argument name="mass"                 value="mass"                 parameterPresent="parameters"/>
     <argument name="scaleLength"          value="scaleLength"          parameterPresent="parameters"/>
     <argument name="dimensionless"        value="dimensionless"        parameterPresent="parameters"/>
    </conditionalCall>
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function hernquistConstructorParameters

  function hernquistConstructorInternal(densityNormalization,mass,scaleLength,dimensionless,componentType,massType) result(self)
    !!{RST
    Internal constructor for "hernquist" mass distribution class.
    !!}
    use :: Error                   , only : Error_Report
    use :: Numerical_Comparison    , only : Values_Differ
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    type            (massDistributionHernquist   )                          :: self
    double precision                              , intent(in   ), optional :: densityNormalization, mass, &
         &                                                                     scaleLength
    logical                                       , intent(in   ), optional :: dimensionless
    type            (enumerationComponentTypeType), intent(in   ), optional :: componentType
    type            (enumerationMassTypeType     ), intent(in   ), optional :: massType
    !![
    <constructorAssign variables="componentType, massType"/>
    !!]

    ! Determine if profile is dimensionless.
    self%dimensionless=.false.
    if (present(dimensionless)) self%dimensionless=dimensionless
    ! If dimensionless, then set scale length and mass to unity.
    if (self%dimensionless) then
       if (present(scaleLength         )) then
          if (Values_Differ(scaleLength         ,1.0d0   ,absTol=1.0d-6)) call Error_Report('scaleLength should be unity for a dimensionless profile (or simply do not specify a scale length)'                //{introspection:location})
       end if
       if (present(mass                )) then
          if (Values_Differ(mass                ,1.0d0   ,absTol=1.0d-6)) call Error_Report('mass should be unity for a dimensionless profile (or simply do not specify a mass)'                               //{introspection:location})
       end if
       if (present(densityNormalization)) then
          if (Values_Differ(densityNormalization,0.5d0/Pi,absTol=1.0d-6)) call Error_Report('densityNormalization should be 1/2π for a dimensionless profile (or simply do not specify a densityNormalization)'//{introspection:location})
       end if
       self%scaleLength         =1.0d0
       self%mass                =1.0d0
       self%densityNormalization=0.5d0/Pi
    else
       if      (present(scaleLength         )) then
          self%scaleLength=scaleLength
       else
          self%scaleLength=0.0d0
          call Error_Report('"scaleLength" must be specified'//{introspection:location})
       end if
       if      (present(densityNormalization)) then
          self%densityNormalization=densityNormalization
          self%mass                =densityNormalization*2.0d0*Pi*scaleLength**3
       else if (present(mass                )) then
          self%densityNormalization=mass                /2.0d0/Pi/scaleLength**3
          self%mass                =mass
       else
          self%densityNormalization=0.0d0
          self%mass                =0.0d0
          call Error_Report('one of "densityNormalization" or "mass" must be specified'//{introspection:location})
       end if
    end if
    return
  end function hernquistConstructorInternal

  double precision function hernquistMassTotal(self)
    !!{RST
    Return the total mass in an Hernquist mass distribution.
    !!}
    implicit none
    class(massDistributionHernquist), intent(inout) :: self

    hernquistMassTotal=self%mass
    return
  end function hernquistMassTotal

  double precision function hernquistDensity(self,coordinates)
    !!{RST
    Return the density at the specified ``coordinates`` in a Hernquist mass distribution.
    !!}
    implicit none
    class           (massDistributionHernquist), intent(inout) :: self
    class           (coordinate               ), intent(in   ) :: coordinates
    double precision                                           :: r

    ! Compute the density at this position.
    r               =+coordinates%rSpherical          () &
         &           /self       %scaleLength
    hernquistDensity=+self       %densityNormalization   &
         &           /        r                          &
         &           /(+1.0d0+r)**3
    return
  end function hernquistDensity

  double precision function hernquistDensityGradientRadial(self,coordinates,logarithmic)
    !!{RST
    Return the density gradient in the radial direction in a scaled spherical mass distribution.
    !!}
    implicit none
    class           (massDistributionHernquist), intent(inout), target   :: self
    class           (coordinate               ), intent(in   )           :: coordinates
    logical                                    , intent(in   ), optional :: logarithmic
    double precision                                                     :: r
    !![
    <optionalArgument name="logarithmic" defaultsTo=".false."/>
    !!]
    
    ! Compute the density at this position.
    r       =+coordinates%rSpherical () &
         &   /self       %scaleLength
    if (logarithmic_) then
       hernquistDensityGradientRadial=-(+1.0d0+4.0d0*r) &
            &                         /(+1.0d0+      r)
    else
       hernquistDensityGradientRadial=-self    %densityNormalization   &
            &                         /self    %scaleLength            &
            &                         *(+1.0d0+4.0d0*r)                &
            &                         /              r **2             &
            &                         /(+1.0d0+      r)**4
    end if
    return
  end function hernquistDensityGradientRadial

  double precision function hernquistDensitySlopeLogarithmicCentral(self) result(slope)
    !!{RST
    Return the central logarithmic slope of the density profile in a Hernquist :cite:p:`hernquist_analytical_1990` mass
    distribution. The profile is cuspy, :math:`\rho \propto r^{-1}` as :math:`r \rightarrow 0`, so the density is not
    evaluable at zero radius.
    !!}
    implicit none
    class(massDistributionHernquist), intent(inout) :: self
    !$GLC attributes unused :: self

    slope=-1.0d0
    return
  end function hernquistDensitySlopeLogarithmicCentral
  
  double precision function hernquistDensityRadialMoment(self,moment,radiusMinimum,radiusMaximum,isInfinite)
    !!{RST
    Returns a radial density moment, :math:`\int_{r_\mathrm{min}}^{r_\mathrm{max}} \rho(r) r^m \mathrm{d}r`, for the Hernquist mass
    distribution. Over the full range of radii the moment is computed analytically. Over a limited range the moment is computed
    analytically for :math:`m=1`, 2, and 3, and numerically otherwise.
    !!}
    use :: Error                   , only : Error_Report
    use :: Numerical_Comparison    , only : Values_Agree
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    class           (massDistributionHernquist), intent(inout)           :: self
    double precision                           , intent(in   )           :: moment
    double precision                           , intent(in   ), optional :: radiusMinimum         , radiusMaximum
    logical                                    , intent(  out), optional :: isInfinite
    double precision                                                     :: radiusMinimumScaleFree, radiusMaximumScaleFree
    integer                                                              :: momentInteger

    hernquistDensityRadialMoment=0.0d0
    if (present(isInfinite)) isInfinite=.false.
    ! Determine the limits of the range in units of the scale length.
    radiusMinimumScaleFree=0.0d0
    if (present(radiusMinimum)) radiusMinimumScaleFree=radiusMinimum/self%scaleLength
    radiusMaximumScaleFree=huge(0.0d0)
    if (present(radiusMaximum)) radiusMaximumScaleFree=radiusMaximum/self%scaleLength
    ! Handle cases where the moment is infinite. The integrand diverges at small radii for m ≤ 0, and at large radii for m ≥ 3.
    if     (                                                         &
         &   (moment <= 0.0d0 .and. radiusMinimumScaleFree <= 0.0d0) &
         &  .or.                                                     &
         &   (moment >= 3.0d0 .and. .not.present(radiusMaximum)    ) &
         & ) then
       if (present(isInfinite)) then
          isInfinite=.true.
          return
       else
          call Error_Report('requested radial density moment is infinite'//{introspection:location})
       end if
    end if
    ! Identify integer moments.
    momentInteger=nint(moment)
    if (.not.Values_Agree(moment,dble(momentInteger),absTol=1.0d-3)) momentInteger=-1
    if (.not.(present(radiusMinimum).or.present(radiusMaximum))) then
       ! Full range of radii.
       if (momentInteger == 1 .or. momentInteger == 2) then
          hernquistDensityRadialMoment=0.5d0
       else
          hernquistDensityRadialMoment=0.5d0*Pi*(moment-1.0d0)*(moment-2.0d0)/sin(Pi*moment)
       end if
    else if (momentInteger >= 1 .and. momentInteger <= 3) then
       ! Limited range of radii, integer moment - use the analytic solution.
       hernquistDensityRadialMoment=+momentCumulative(radiusMaximumScaleFree) &
            &                       -momentCumulative(radiusMinimumScaleFree)
    else
       ! Limited range of radii, general moment - compute numerically.
       if (.not.present(radiusMaximum)) call Error_Report('a maximum radius must be provided for non-integer moments over a limited range'//{introspection:location})
       hernquistDensityRadialMoment=self%densityRadialMomentNumerical(moment,radiusMinimum,radiusMaximum)
       return
    end if
    hernquistDensityRadialMoment=+hernquistDensityRadialMoment              &
         &                       *self%densityNormalization                 &
         &                       *self%scaleLength         **(moment+1.0d0)
    return

  contains

    double precision function momentCumulative(x)
      !!{RST
      Cumulative integral, :math:`\int_0^x x^{\prime m-1}/(1+x^\prime)^3 \mathrm{d}x^\prime`, of the scale-free Hernquist density
      moment, for integer :math:`m=1`, 2, or 3. For small :math:`x` the integral is evaluated from its power series,

      .. math::

         \int_0^x \frac{x^{\prime m-1}}{(1+x^\prime)^3} \mathrm{d}x^\prime = \sum_{k=0}^\infty (-1)^k \frac{(k+1)(k+2)}{2}
         \frac{x^{k+m}}{k+m},

      since the closed-form solutions are differences of terms of order unity which cancel catastrophically as :math:`x
      \rightarrow 0`.
      !!}
      implicit none
      double precision, intent(in   ) :: x
      double precision, parameter     :: xSeriesMaximum=1.0d-1
      integer         , parameter     :: countTermsMaximum=100
      double precision                :: term                 , power
      integer                         :: k

      if (x >= huge(0.0d0)) then
         ! The m=3 case is infinite here, but is excluded above, so only the m=1 and m=2 cases are reached.
         momentCumulative=0.5d0
      else if (x < xSeriesMaximum) then
         momentCumulative=0.0d0
         power           =x**momentInteger
         do k=0,countTermsMaximum
            term            =+dble((-1)**k*(k+1)*(k+2)/2) &
                 &           *power                       &
                 &           /dble(k+momentInteger)
            momentCumulative=+momentCumulative            &
                 &           +term
            if (abs(term) <= epsilon(0.0d0)*abs(momentCumulative)) exit
            power           =+power                       &
                 &           *x
         end do
      else
         select case (momentInteger)
         case (1)
            momentCumulative=+0.5d0                                                                       &
                 &           -0.5d0/(1.0d0+x)**2
         case (2)
            momentCumulative=+0.5d0                                                                       &
                 &           -1.0d0/(1.0d0+x)                                                             &
                 &           +0.5d0/(1.0d0+x)**2
         case (3)
            momentCumulative=+log(1.0d0+x)                                                                &
                 &           +2.0d0/(1.0d0+x)                                                             &
                 &           -0.5d0/(1.0d0+x)**2                                                          &
                 &           -1.5d0
         case default
            momentCumulative=0.0d0
         end select
      end if
      return
    end function momentCumulative

  end function hernquistDensityRadialMoment

  double precision function hernquistMassEnclosedBySphere(self,radius)
    !!{RST
    Computes the mass enclosed within a sphere of given ``radius`` for Hernquist mass distributions.
    !!}
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    class           (massDistributionHernquist), intent(inout), target :: self
    double precision                           , intent(in   )         :: radius
    double precision                           , parameter             :: fractionalRadiusLarge=1.0d6
    double precision                                                   :: fractionalRadius

    fractionalRadius=radius/self%scaleLength
    if (fractionalRadius > fractionalRadiusLarge) then
       ! For very large radius approximate the mass enclosed as the total mass.
       hernquistMassEnclosedBySphere=self%mass
    else
       hernquistMassEnclosedBySphere=self%mass*fractionalRadius**2/(1.0d0+fractionalRadius)**2
    end if
    return
  end function hernquistMassEnclosedBySphere

  double precision function hernquistMassEnclosedByCylinder(self,radius) result(mass)
    !!{RST
    Computes the mass enclosed within a cylinder of given ``radius`` for Hernquist mass distributions.
    !!}
    implicit none
    class           (massDistributionHernquist), intent(inout), target :: self
    double precision                           , intent(in   )         :: radius
    double precision                           , parameter             :: fractionalRadiusLarge=1.0d6
    double precision                                                   :: fractionalRadius           , X

    fractionalRadius=+     radius      &
         &           /self%scaleLength
    if (fractionalRadius > fractionalRadiusLarge) then
       ! For very large radius approximate the mass enclosed as the total mass.
       mass=self%mass
    else
       ! Use the analytic result - equation (37) of Hernquist (1990).
       if      (fractionalRadius <= 0.0d0) then
          mass      =+0.0d0
       else if (fractionalRadius == 1.0d0) then
          mass      =+self%mass                                 &
               &     /3.0d0
       else
          if (fractionalRadius >  1.0d0) then
             X      =+acos(                                     &
                  &        +1.0d0                               &
                  &        /fractionalRadius                    &
                  &       )                                     &
                  &  /sqrt(-1.0d0+fractionalRadius**2)
          else
             X      =+log   (                                   &
                  &          +(                                 &
                  &            +1.0d0                           &
                  &            +sqrt(1.0d0-fractionalRadius**2) &
                  &           )                                 &
                  &          /fractionalRadius                  &
                  &         )                                   &
                  &  /sqrt(+1.0d0-fractionalRadius**2)
          end if
          mass   =+self%mass                    &
               &  *        fractionalRadius**2  &
               &  *(-1.0d0+X                  ) &
               &  /(+1.0d0-fractionalRadius**2)
       end if
    end if
    return
  end function hernquistMassEnclosedByCylinder

  logical function hernquistPotentialIsAnalytic(self) result(isAnalytic)
    !!{RST
    Return that the potential has an analytic form.
    !!}
    implicit none
    class(massDistributionHernquist), intent(inout) :: self

    isAnalytic=.true.
    return
  end function hernquistPotentialIsAnalytic

  double precision function hernquistPotential(self,coordinates,status)
    !!{RST
    Return the potential at the specified ``coordinates`` in a Hernquist mass distribution.
    !!}
    use :: Coordinates                     , only : assignment(=)                 , coordinateSpherical
    use :: Galactic_Structure_Options      , only : structureErrorCodeSuccess
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class(massDistributionHernquist        ), intent(inout), target   :: self
    class(coordinate                       ), intent(in   )           :: coordinates
    type (enumerationStructureErrorCodeType), intent(  out), optional :: status
    type (coordinateSpherical              )                          :: position

    if (present(status)) status=structureErrorCodeSuccess
    ! Get position in spherical coordinate system.
    position=coordinates
    ! Compute the potential at this position.
    hernquistPotential=-self%mass/(self%scaleLength+position%r())
    if (.not.self%isDimensionless()) hernquistPotential=+gravitationalConstant_internal &
         &                                              *hernquistPotential
    return
  end function hernquistPotential

  double precision function hernquistRadiusHalfMass(self)
    !!{RST
    Return the half-mass radius of a Hernquist mass distribution.
    !!}
    implicit none
    class           (massDistributionHernquist), intent(inout) :: self
    double precision                           , parameter     :: radiusHalfMassToScaleRadius=1.0d0/(sqrt(2.0d0)-1.0d0)

    hernquistRadiusHalfMass=+radiusHalfMassToScaleRadius &
         &                  *self%scaleLength
    return
  end function hernquistRadiusHalfMass
