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
Implements an N-body dark matter halo mass error class which implements a model for errors in spherical overdensity halo finders.
!!}

  use :: Dark_Matter_Halo_Scales , only : darkMatterHaloScale , darkMatterHaloScaleClass
  use :: Dark_Matter_Profiles_DMO, only : darkMatterProfileDMO, darkMatterProfileDMOClass

  !![
  <nbodyHaloMassError name="nbodyHaloMassErrorSOHaloFinder" docformat="rst">
   <description>
   An N-body dark matter halo mass error class that models the statistical errors in halo masses measured by spherical overdensity
   halo finders, accounting for shot noise due to the finite particle mass of the simulation. The simulation particle mass is set
   by the ``[massParticle]`` parameter.

   A halo of mass :math:`M` contains :math:`N = M/m_\mathrm{p}` particles, where :math:`m_\mathrm{p}` is the particle mass, so the
   Poisson fractional error in the mass within a sphere of fixed radius is :math:`\sigma_\mathrm{fixed} = N^{-1/2}`. A Poisson
   excess in the mass within that sphere also changes the radius at which the spherical overdensity criterion is met, and so
   changes the measured mass by a further amount. To first order the measured mass changes by :math:`r/(r-1)` times the excess,
   where :math:`r = \bar{\rho}/\rho(R)` is the ratio of the mean density within the halo outer radius, :math:`R`, to the density
   at that radius. These two contributions arise from the same fluctuation, so add linearly. A residual fractional error,
   :math:`\sigma_\mathrm{residual}`, set by the ``[errorFractionalResidual]`` parameter, represents errors arising from features
   not accounted for in this simple model (e.g. the non-spherical shapes of halos, and their substructure), and is assumed to be
   independent. The fractional error in the halo mass is then

   .. math::

      \sigma = \left[ \left( \frac{r}{r-1} \frac{1}{\sqrt{N}} \right)^2 + \sigma_\mathrm{residual}^2 \right]^{1/2}.
   </description>
  </nbodyHaloMassError>
  !!]
  type, extends(nbodyHaloMassErrorClass) :: nbodyHaloMassErrorSOHaloFinder
     !!{RST
     An N-body halo mass error class which implements a model for errors in spherical overdensity halo finders.
     !!}
     private
     double precision                                     :: massParticle                   , errorFractionalResidual
     class           (darkMatterHaloScaleClass ), pointer :: darkMatterHaloScale_  => null()
     class           (darkMatterProfileDMOClass), pointer :: darkMatterProfileDMO_ => null()
   contains
     final     ::                    soHaloFinderDestructor
     procedure :: errorFractional => soHaloFinderErrorFractional
     procedure :: correlation     => soHaloFinderCorrelation
  end type nbodyHaloMassErrorSOHaloFinder

  interface nbodyHaloMassErrorSOHaloFinder
     !!{RST
     Constructors for the :galacticus-class:`nbodyHaloMassErrorSOHaloFinder` N-body halo mass error class.
     !!}
     module procedure soHaloFinderConstructorParameters
     module procedure soHaloFinderConstructorInternal
  end interface nbodyHaloMassErrorSOHaloFinder

contains

  function soHaloFinderConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nbodyHaloMassErrorSOHaloFinder` N-body halo mass error class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (nbodyHaloMassErrorSOHaloFinder)                :: self
    type            (inputParameters               ), intent(inout) :: parameters
    class           (darkMatterHaloScaleClass      ), pointer       :: darkMatterHaloScale_
    class           (darkMatterProfileDMOClass     ), pointer       :: darkMatterProfileDMO_
    double precision                                                :: massParticle         , errorFractionalResidual

    ! Check and read parameters.
    !![
    <inputParameter docformat="rst">
      <name>massParticle</name>
      <source>parameters</source>
      <description>
      Mass of particle in the simulation to which the spherical overdensity algorithm was applied.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>errorFractionalResidual</name>
      <source>parameters</source>
      <defaultValue>0.014d0</defaultValue>
      <description>
      The residual fractional error in halo mass, :math:`\sigma_\mathrm{residual}`, added in quadrature to the particle shot noise
      error. It represents errors arising from features not accounted for in the simple spherical overdensity halo finder model
      (e.g. the non-spherical shapes of halos, and their substructure).
      </description>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
    <objectBuilder class="darkMatterProfileDMO" name="darkMatterProfileDMO_" source="parameters"/>
    !!]
    self=nbodyHaloMassErrorSOHaloFinder(darkMatterHaloScale_,darkMatterProfileDMO_,massParticle,errorFractionalResidual)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_" />
    <objectDestructor name="darkMatterProfileDMO_"/>
    !!]
    return
  end function soHaloFinderConstructorParameters

  function soHaloFinderConstructorInternal(darkMatterHaloScale_,darkMatterProfileDMO_,massParticle,errorFractionalResidual) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nbodyHaloMassErrorSOHaloFinder` N-body halo mass error class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (nbodyHaloMassErrorSOHaloFinder)                        :: self
    class           (darkMatterHaloScaleClass      ), target, intent(in   ) :: darkMatterHaloScale_
    class           (darkMatterProfileDMOClass     ), target, intent(in   ) :: darkMatterProfileDMO_
    double precision                                        , intent(in   ) :: massParticle         , errorFractionalResidual
    !![
    <constructorAssign variables="*darkMatterHaloScale_, *darkMatterProfileDMO_, massParticle, errorFractionalResidual"/>
    !!]

    if (errorFractionalResidual < 0.0d0) call Error_Report('[errorFractionalResidual] must be non-negative'//{introspection:location})
    return
  end function soHaloFinderConstructorInternal

  subroutine soHaloFinderDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nbodyHaloMassErrorSOHaloFinder` N-body halo mass error class.
    !!}
    implicit none
    type(nbodyHaloMassErrorSOHaloFinder), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_" />
    <objectDestructor name="self%darkMatterProfileDMO_"/>
    !!]
    return
  end subroutine soHaloFinderDestructor

  double precision function soHaloFinderErrorFractional(self,node,nodeReference)
    !!{RST
    Return the fractional error on the mass of an N-body halo in the spherical overdensity halo finder error model.
    !!}
    use :: Coordinates             , only : coordinateSpherical  , assignment(=)
    use :: Galacticus_Nodes        , only : nodeComponentBasic   , treeNode
    use :: Mass_Distributions      , only : massDistributionClass
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    class           (nbodyHaloMassErrorSOHaloFinder), intent(inout)           :: self
    type            (treeNode                      ), intent(inout)           :: node
    type            (treeNode                      ), intent(inout), optional :: nodeReference
    class           (nodeComponentBasic            ), pointer                 :: basic
    class           (massDistributionClass         ), pointer                 :: massDistribution_
    !$GLC attributes unused :: nodeReference
    type            (coordinateSpherical           )                          :: coordinates
    double precision                                                          :: radiusHalo                   , densityOuterRadius, &
         &                                                                       densityRatioInternalToSurface, particleCount     , &
         &                                                                       errorFractionalFixedSphere

    ! Get the basic component of the node.
    basic                         =>  node %basic       ()
    ! Determine number of particles in the halo.
    particleCount                 =  +basic%mass        () &
         &                           /self %massParticle
    ! Fractional error in mass within fixed sphere, assuming Poisson statistics (which should be valid for a halo which contains a
    ! fraction of all particles in the simulation that is much less than unity).
    errorFractionalFixedSphere    =  +1.0d0               &
         &                           /sqrt(particleCount)
    ! Get the outer radius of the halo.
    radiusHalo                    =  +self             %darkMatterHaloScale_ %radiusVirial(node       )
    ! Get the density at the edge of the halo.
    massDistribution_             =>  self             %darkMatterProfileDMO_%get         (node       )
    coordinates                   =  [radiusHalo,0.0d0,0.0d0]
    densityOuterRadius            =  +massDistribution_                      %density     (coordinates)
    !![
    <objectDestructor name="massDistribution_"/>
    !!]
    ! Find the ratio of the mean interior density in the halo to the density at the halo outer radius.
    densityRatioInternalToSurface =  +3.0d0                 &
         &                           *basic%mass()          &
         &                           /4.0d0                 &
         &                           /Pi                    &
         &                           /radiusHalo        **3 &
         &                           /densityOuterRadius
    ! Compute the total error accounting for the change in size of the spherical region defining the halo. A Poisson excess, δ,
    ! in the mass within the fixed sphere moves the spherical overdensity radius such that the measured mass changes by δ
    ! r/(r-1), where r is the ratio of mean interior density to the density at the halo outer radius. The fixed-sphere and
    ! radius-adjustment contributions therefore arise from the same fluctuation, and add linearly, not in quadrature. The residual
    ! error is assumed to be independent of these, so is added in quadrature.
    soHaloFinderErrorFractional   =  +sqrt(                                      &
         &                                 +(                                    &
         &                                   +errorFractionalFixedSphere         &
         &                                   *densityRatioInternalToSurface      &
         &                                   /(                                  &
         &                                     +densityRatioInternalToSurface    &
         &                                     -1.0d0                            &
         &                                    )                                  &
         &                                  )                                **2 &
         &                                 +self%errorFractionalResidual     **2 &
         &                                )
    return
  end function soHaloFinderErrorFractional

  double precision function soHaloFinderCorrelation(self,node1,node2)
    !!{RST
    Return the correlation of the masses of a pair of N-body halos.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, treeNode
    implicit none
    class(nbodyHaloMassErrorSOHaloFinder), intent(inout) :: self
    type (treeNode                      ), intent(inout) :: node1 , node2
    class(nodeComponentBasic            ), pointer       :: basic1, basic2
    !$GLC attributes unused :: self

    basic1 => node1%basic()
    basic2 => node2%basic()
    if     (                                &
         &   basic1%mass() == basic2%mass() &
         &  .and.                           &
         &   basic1%time() == basic2%time() &
         & ) then
       soHaloFinderCorrelation=1.0d0
    else
       soHaloFinderCorrelation=0.0d0
    end if
    return
  end function soHaloFinderCorrelation

