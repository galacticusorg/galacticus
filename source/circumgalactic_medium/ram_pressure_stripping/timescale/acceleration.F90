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

  !!{RST
  Implements a class for the timescale of ram pressure stripping of hot halos in which the timescale is estimated from the ram pressure acceleration.
  !!}

  use :: Dark_Matter_Halo_Scales                  , only : darkMatterHaloScaleClass
  use :: Circumgalactic_Medium_Ram_Pressure_Forces, only : circumgalacticMediumRamPressureForceClass

  !![
  <circumgalacticMediumRamPressureTimescale name="circumgalacticMediumRamPressureTimescaleAcceleration" docformat="rst">
   <description>
   A hot halo ram pressure timescale class which computes the ram pressure stripping timescale from the acceleration imparted by the ram pressure force. Following :cite:t:`roediger_ram_2007` this is approximated as:

   .. math::

      a_\mathrm{ram pressure} = P_\mathrm{ram pressure}/\Sigma,

   where :math:`P_\mathrm{ram pressure}` is the ram pressure force per unit area, and :math:`\Sigma` is the surface density of gas. The associated timescale to accelerate gas over a distance :math:`r_\mathrm{outer}` (the current outer radius of the hot halo) is then:

   .. math::

      \tau_\mathrm{ram pressure} = \sqrt{2 r_\mathrm{outer} \Sigma_\mathrm{outer} / P_\mathrm{ram pressure}}.
   </description>
  </circumgalacticMediumRamPressureTimescale>
  !!]
  type, extends(circumgalacticMediumRamPressureTimescaleClass) :: circumgalacticMediumRamPressureTimescaleAcceleration
     !!{RST
     Implementation of a hot halo ram pressure timescale class in which the timescale is estimated from the ram pressure acceleration.
     !!}
     private
     class(darkMatterHaloScaleClass                 ), pointer :: darkMatterHaloScale_                  => null()
     class(circumgalacticMediumRamPressureForceClass), pointer :: circumgalacticMediumRamPressureForce_ => null()
   contains
     final     ::              accelerationDestructor
     procedure :: timescale => accelerationTimescale
  end type circumgalacticMediumRamPressureTimescaleAcceleration

  interface circumgalacticMediumRamPressureTimescaleAcceleration
     !!{RST
     Constructors for the :galacticus-class:`circumgalacticMediumRamPressureTimescaleAcceleration` hot halo ram pressure timescale class.
     !!}
     module procedure accelerationConstructorParameters
     module procedure accelerationConstructorInternal
  end interface circumgalacticMediumRamPressureTimescaleAcceleration

contains

  function accelerationConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`circumgalacticMediumRamPressureTimescaleAcceleration` hot halo ram pressure timescale class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (circumgalacticMediumRamPressureTimescaleAcceleration)                :: self
    type (inputParameters                                     ), intent(inout) :: parameters
    class(darkMatterHaloScaleClass                            ), pointer       :: darkMatterHaloScale_
    class(circumgalacticMediumRamPressureForceClass           ), pointer       :: circumgalacticMediumRamPressureForce_

    !![
    <objectBuilder class="darkMatterHaloScale"                  name="darkMatterHaloScale_"                  source="parameters"/>
    <objectBuilder class="circumgalacticMediumRamPressureForce" name="circumgalacticMediumRamPressureForce_" source="parameters"/>
    !!]
    self=circumgalacticMediumRamPressureTimescaleAcceleration(darkMatterHaloScale_,circumgalacticMediumRamPressureForce_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"                 />
    <objectDestructor name="circumgalacticMediumRamPressureForce_"/>
    !!]
    return
  end function accelerationConstructorParameters

  function accelerationConstructorInternal(darkMatterHaloScale_,circumgalacticMediumRamPressureForce_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`circumgalacticMediumRamPressureTimescaleAcceleration` hot halo ram pressure timescale class.
    !!}
    implicit none
    type (circumgalacticMediumRamPressureTimescaleAcceleration)                        :: self
    class(darkMatterHaloScaleClass                            ), intent(in   ), target :: darkMatterHaloScale_
    class(circumgalacticMediumRamPressureForceClass           ), intent(in   ), target :: circumgalacticMediumRamPressureForce_
    !![
    <constructorAssign variables="*darkMatterHaloScale_, *circumgalacticMediumRamPressureForce_"/>
    !!]

    return
  end function accelerationConstructorInternal

  subroutine accelerationDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumRamPressureTimescaleAcceleration` hot halo ram pressure timescale class.
    !!}
    implicit none
    type(circumgalacticMediumRamPressureTimescaleAcceleration), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"                 />
    <objectDestructor name="self%circumgalacticMediumRamPressureForce_"/>
    !!]
    return
  end subroutine accelerationDestructor

  double precision function accelerationTimescale(self,node)
    !!{RST
    Computes the hot halo ram pressure stripping timescale, based on the acceleration due to ram pressure forces. This timescale is approximated as :cite:p:`roediger_ram_2007` :math:`\tau \approx \sqrt{2 r_\mathrm{outer} \Sigma_\mathrm{outer} / P_\mathrm{ ram}}`, where :math:`r_\mathrm{outer}` is the current outer radius of the hot halo, :math:`\Sigma_\mathrm{outer}` is the surface density at that radius, and :math:`P_\mathrm{ram}` is the ram pressure force (per unit area). The surface density is approximated as :math:`\Sigma_\mathrm{outer} \approx r_\mathrm{outer} \rho_\mathrm{outer}`, where :math:`\rho_\mathrm{outer}` is the density at the outer radius.
    !!}
    use :: Galacticus_Nodes                , only : nodeComponentCGM , treeNode
    use :: Numerical_Constants_Astronomical, only : gigaYear         , megaParsec
    use :: Numerical_Constants_Prefixes    , only : kilo
    use :: Mass_Distributions              , only : massDistributionClass
    use :: Coordinates                     , only : coordinateSpherical , assignment(=)
    use :: Galactic_Structure_Options      , only : componentTypeCGM    , massTypeGaseous
    implicit none
    class           (circumgalacticMediumRamPressureTimescaleAcceleration), intent(inout) :: self
    type            (treeNode                                            ), intent(inout) :: node
    class           (nodeComponentCGM                                    ), pointer       :: CGM
    type            (treeNode                                            ), pointer       :: nodeHost
    double precision                                                      , parameter     :: timescaleInfinite       =huge(1.0d0)
    double precision                                                      , parameter     :: velocityStrippingMaximum=     1.0d1
    class           (massDistributionClass                             )  , pointer       :: massDistribution_
    type            (coordinateSpherical                               )                  :: coordinates
    double precision                                                                      :: radiusOuter                         , densityOuter       , &
         &                                                                                   forceRamPressure                    , surfaceDensityOuter

    ! Evaluate surface density and ram pressure force.
    massDistribution_   =>  node                                   %massDistribution(componentTypeCGM,massTypeGaseous)
    CGM                 =>  node                                   %CGM             (                                )
    radiusOuter         =   CGM                                    %outerRadius     (                                )
    coordinates         =  [radiusOuter,0.0d0,0.0d0]
    densityOuter        =   massDistribution_                                      %density         (coordinates                         )
    forceRamPressure    =   self             %circumgalacticMediumRamPressureForce_%force           (node                                )
    surfaceDensityOuter =  +radiusOuter  &
         &                 *densityOuter
    !![
    <objectDestructor name="massDistribution_"/>
    !!]          
    ! Exit with infinite timescale for zero ram pressure force.
    if (forceRamPressure <= 0.0d0) then
       accelerationTimescale=timescaleInfinite
       return
    end if
    ! For zero density or radius, return the halo dynamical time (the timescale should be irrelevant in such cases anyway).
    if (radiusOuter <= 0.0d0 .or. surfaceDensityOuter <= 0.0d0) then
       accelerationTimescale=self%darkMatterHaloScale_%timescaleDynamical(node)
       return
    end if
    ! Find the hosting node.
    nodeHost => node%parent
    ! Evaluate the timescale.
    accelerationTimescale=+(                                                        &
         &                             +megaParsec                                             &
         &                             /kilo                                                   &
         &                             /gigaYear                                               &
         &                            )                                                        &
         &                           *max(                                                     &
         &                                +sqrt(                                               &
         &                                      +2.0d0                                         &
         &                                      *radiusOuter                                   &
         &                                      *surfaceDensityOuter                           &
         &                                      /forceRamPressure                              &
         &                                     )                                             , &
         &                                +radiusOuter                                         &
         &                                /velocityStrippingMaximum                            &
         &                                /self%darkMatterHaloScale_%velocityVirial(nodeHost)  &
         &                               )
    return
  end function accelerationTimescale
