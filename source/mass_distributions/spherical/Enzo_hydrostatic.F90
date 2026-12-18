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
  Implementation of a mass distribution class that mimics the "hydrostatic" profile used by the Enzo simulation code.
  !!}

  !![
  <massDistribution name="massDistributionEnzoHydrostatic" docformat="rst">
    <description>
    A CGM mass distribution class which adopts a spherically symmetric density profile for the CGM motivated by the "hydrostatic"
    profile available in the :term:`ENZO` code. Specifically,

    .. math::

       \rho_\mathrm{CGM}(r) \propto \left\{ \begin{array}{ll} T^{-1}(r) r^{-3} &amp; \hbox{ if } r &gt; r_\mathrm{core} \\ T^{-1}(r_\mathrm{core})
       r_\mathrm{core}^{-3} &amp; \hbox{ if } r \le r_\mathrm{core}, \end{array} \right.

    (For a temperature :math:`T(r) = \mathrm{G} M(&lt;r) \mu m_\mathrm{H}/3 \mathrm{k}_\mathrm{B} r`, hydrostatic equilibrium
    gives :math:`\mathrm{d}\ln(\rho T)/\mathrm{d}\ln r = -3` for any :math:`M(r)`, so that :math:`\rho \propto T^{-1} r^{-3}`.)
    The core radius, :math:`r_\mathrm{core}`, is set using the selected cored profile core radius method (see
    :galacticus-class:`circumgalacticMediumCoreRadius`). The profile is normalized such that the current mass in the hot gas
    profile is contained within the outer radius of the CGM, :math:`r_\mathrm{hot, outer}`. Note that the :term:`ENZO`
    hydrostatic profile does not include this core, but without introducing this the profile mass can be divergent at small radii.
    </description>
  </massDistribution>
  !!]
  type, public, extends(massDistributionSpherical) :: massDistributionEnzoHydrostatic
     !!{RST
     The Enzo hydrostatic mass distribution.
     !!}
     private
     double precision :: radiusScale          , radiusOuter                 , &
          &              mass                 , normalizationDensity_
     logical          :: truncateAtOuterRadius, normalizationDensityComputed, &
          &              truncateDensity
   contains
     !![
     <methods docformat="rst">
       <method description="Return the normalization of the density profile." method="normalizationDensity" />
     </methods>
     !!]
     procedure :: normalizationDensity  => enzoHydrostaticNormalizationDensity
     procedure :: density               => enzoHydrostaticDensity
     procedure :: densityGradientRadial => enzoHydrostaticDensityGradientRadial
     procedure :: massEnclosedBySphere  => enzoHydrostaticMassEnclosedBySphere
  end type massDistributionEnzoHydrostatic

  interface massDistributionEnzoHydrostatic
     !!{RST
     Constructors for the :galacticus-class:`massDistributionEnzoHydrostatic` mass distribution class.
     !!}
     module procedure enzoHydrostaticConstructorParameters
     module procedure enzoHydrostaticConstructorInternal
  end interface massDistributionEnzoHydrostatic

contains

  function enzoHydrostaticConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`massDistributionEnzoHydrostatic` mass distribution class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters          , only : inputParameter                , inputParameters
    use :: Galactic_Structure_Options, only : enumerationComponentTypeEncode, enumerationMassTypeEncode
    implicit none
    type            (massDistributionEnzoHydrostatic)                :: self
    type            (inputParameters                ), intent(inout) :: parameters
    type            (varying_string                 )                :: componentType
    type            (varying_string                 )                :: massType
    double precision                                                 :: radiusScale          , radiusOuter, &
         &                                                              mass
    logical                                                          :: truncateAtOuterRadius

    !![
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
    <inputParameter docformat="rst">
      <name>mass</name>
      <description>
      The total mass (in :math:`\mathrm{M}_\odot`) of the hot gas distribution enclosed within ``radiusOuter``; used to normalize the Enzo hydrostatic density profile.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>radiusOuter</name>
      <description>
      The outer radius of the mass distribution.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>radiusScale</name>
      <description>
      The core radius of the mass distribution.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>truncateAtOuterRadius</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true then the mass distribution is truncated beyond the outer radius.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    self=massDistributionEnzoHydrostatic(mass,radiusOuter,radiusScale,truncateAtOuterRadius,enumerationComponentTypeEncode(componentType,includesPrefix=.false.),enumerationMassTypeEncode(massType,includesPrefix=.false.))
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function enzoHydrostaticConstructorParameters

  function enzoHydrostaticConstructorInternal(mass,radiusOuter,radiusScale,truncateAtOuterRadius,componentType,massType) result(self)
    !!{RST
    Internal constructor for "enzoHydrostatic" mass distribution class.
    !!}
    implicit none
    type            (massDistributionEnzoHydrostatic)                          :: self
    double precision                                 , intent(in   )           :: radiusScale          , radiusOuter, &
         &                                                                        mass
    logical                                          , intent(in   ), optional :: truncateAtOuterRadius
    type            (enumerationComponentTypeType   ), intent(in   ), optional :: componentType
    type            (enumerationMassTypeType        ), intent(in   ), optional :: massType
    !![
    <constructorAssign variables="radiusScale, radiusOuter, mass, componentType, massType"/>
    <optionalArgument name="truncateAtOuterRadius" defaultsTo=".false."/>
    !!]

    ! This distribution profile is never dimensionless.
    self%dimensionless               =.false.
    self%truncateAtOuterRadius       =truncateAtOuterRadius_
    self%truncateDensity             =truncateAtOuterRadius_
    self%normalizationDensityComputed=.false.
    self%normalizationDensity_       =-huge(0.0d0)
    return
  end function enzoHydrostaticConstructorInternal

  double precision function enzoHydrostaticNormalizationDensity(self) result(normalizationDensity)
    !!{RST
    Return the density normalization in a ``enzoHydrostatic`` mass distribution.
    !!}
    implicit none
    class           (massDistributionEnzoHydrostatic), intent(inout) :: self
    double precision                                                 :: massEnclosed

    if (.not.self%normalizationDensityComputed) then
       self%normalizationDensityComputed=.true.
       if     (                           &
            &   self%mass        <= 0.0d0 &
            &  .or.                       &
            &   self%radiusOuter <= 0.0d0 &
            & ) then
          self%normalizationDensity_=+0.0d0
       else
          ! Compute the normalization. Initially set this to 1, then compute the enclosed mass, then compute the multiplicative
          ! factor needed to get the required mass.
          self%normalizationDensity_=+1.0d0
          massEnclosed              =+self%massEnclosedBySphere(self%radiusOuter)
          self%normalizationDensity_=+self%mass                                   &
               &                     /     massEnclosed
          ! Discard the tabulation of enclosed mass built above, as it was computed for a normalization of 1.
          call self%tabulationReset()
       end if
    end if
    normalizationDensity=self%normalizationDensity_
    return
  end function enzoHydrostaticNormalizationDensity

  double precision function enzoHydrostaticDensity(self,coordinates) result(density)
    !!{RST
    Return the density at the specified ``coordinates`` in an Enzo hydrostatic mass distribution.
    !!}
    use :: Coordinates, only : coordinateSpherical, assignment(=)
    implicit none
    class           (massDistributionEnzoHydrostatic), intent(inout) :: self
    class           (coordinate                     ), intent(in   ) :: coordinates
    type            (coordinateSpherical            )                :: coordinatesEffective
    double precision                                                 :: radiusEffective

    density=0.0d0
    if (self%truncateDensity .and. coordinates%rSpherical() > self%radiusOuter) return
    radiusEffective     = max(coordinates%rSpherical(),self%radiusScale)
    coordinatesEffective= [radiusEffective,0.0d0,0.0d0]
    density             =+self                        %normalizationDensity(                    )    &
         &               /self%kinematicsDistribution_%temperature         (coordinatesEffective)    &
         &               /radiusEffective                                                        **3

    return
  end function enzoHydrostaticDensity

  double precision function enzoHydrostaticDensityGradientRadial(self,coordinates,logarithmic) result(densityGradientRadial)
    !!{RST
    Return the radial density gradient at the specified ``coordinates`` in an EnzoHydrostatic mass distribution.
    !!}
    implicit none
    class  (massDistributionEnzoHydrostatic), intent(inout), target   :: self
    class  (coordinate                     ), intent(in   )           :: coordinates
    logical                                 , intent(in   ), optional :: logarithmic
    !![
    <optionalArgument name="logarithmic" defaultsTo=".false."/>
    !!]

    densityGradientRadial=0.0d0
    if (self%truncateDensity .and. coordinates%rSpherical() > self%radiusOuter) return
    if (coordinates%rSpherical() > self%radiusScale) then
       densityGradientRadial                       =-self       %kinematicsDistribution_%temperatureGradientLogarithmic(coordinates) &
            &                                       -3.0d0
       if (.not.logarithmic_) densityGradientRadial=+                                    densityGradientRadial                       &
            &                                       *self                               %density                       (coordinates) &
            &                                       /coordinates                        %rSpherical                    (           )
    else
       densityGradientRadial                       =+0.0d0
    end if    
    return
  end function enzoHydrostaticDensityGradientRadial

  double precision function enzoHydrostaticMassEnclosedBySphere(self,radius) result(mass)
    !!{RST
    Return the mass enclosed within a sphere of the given ``radius`` in an Enzo hydrostatic mass distribution.

    The enclosed mass is found by interpolating in a tabulation of the integral of the density. Truncation is therefore applied to
    ``radius``, and the profile is tabulated without truncation. Otherwise, the interpolation would be inaccurate in the interval
    containing the outer radius.
    !!}
    implicit none
    class           (massDistributionEnzoHydrostatic), intent(inout), target :: self
    double precision                                 , intent(in   )         :: radius
    double precision                                                         :: radius_
    logical                                                                  :: truncateDensity

    radius_=radius
    if (self%truncateAtOuterRadius) radius_=min(radius_,self%radiusOuter)
    truncateDensity     =self%truncateDensity
    self%truncateDensity=.false.
    mass                =self%massEnclosedBySphereNumerical(radius_)
    self%truncateDensity=truncateDensity
    return
  end function enzoHydrostaticMassEnclosedBySphere
