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
  Implements a black hole CGM heating class where the coupling strength is determined by how quasistatic the :term:`CGM` is.
  !!}

  use :: Black_Hole_Accretion_Rates, only : blackHoleAccretionRateClass
  use :: Cooling_Radii             , only : coolingRadiusClass
  use :: Dark_Matter_Halo_Scales   , only : darkMatterHaloScaleClass

  !![
  <blackHoleCGMHeating name="blackHoleCGMHeatingQuasistatic" docformat="rst">
   <description>
   A black hole CGM heating class that models quasi-static AGN feedback, in which the rate of energy deposited into the circumgalactic medium depends on how closely the :term:`CGM` is in hydrostatic equilibrium. Specifically, the heating rate is

   .. math::

      \dot{E} = \epsilon_\mathrm{coupling} \epsilon_\mathrm{heat} \dot{M}_\bullet \clight^2,

   where :math:`\dot{M}_\bullet` is the total rest mass accretion rate onto the black hole, :math:`\epsilon_\mathrm{heat}=`\ ``[efficiencyHeating]`` is the overall coupling efficiency, and :math:`\epsilon_\mathrm{coupling}` measures the extent to which the halo is in the slow (quasi-static) cooling regime:

   .. math::

      \epsilon_\mathrm{coupling} = \left\{ \begin{array}{ll} 1 &amp; \hbox{ if } x &lt; 0.9 \\ y(x)^2[2 y(x) - 3]+1 &amp; \hbox{ if } 0.9 \le x \le 1.0 \\ 0 &amp; \hbox{ if } x &gt; 1.0, \end{array} \right.

   where :math:`x = r_\mathrm{cool}/r_\mathrm{virial}` and :math:`y(x)=[x-0.9]/[1.0-0.9]`. Heating therefore switches off smoothly as the cooling radius grows to the virial radius, i.e. as the halo leaves the slow cooling regime (see, for example, :cite:author:`benson_cold_2010` :cite:year:`benson_cold_2010`). No heating occurs for non-positive accretion rates.
   </description>
  </blackHoleCGMHeating>
  !!]
  type, extends(blackHoleCGMHeatingClass) :: blackHoleCGMHeatingQuasistatic
     !!{RST
     A black hole CGM heating class where the coupling strength is determined by how quasistatic the :term:`CGM` is.
     !!}
     private
     class           (blackHoleAccretionRateClass), pointer :: blackHoleAccretionRate_ => null()
     class           (darkMatterHaloScaleClass   ), pointer :: darkMatterHaloScale_    => null()
     class           (coolingRadiusClass         ), pointer :: coolingRadius_          => null()
     double precision                                       :: efficiencyHeating
   contains
     final     ::                quasistaticDestructor
     procedure :: heatingRate => quasistaticHeatingRate
  end type blackHoleCGMHeatingQuasistatic
  
  interface blackHoleCGMHeatingQuasistatic
     !!{RST
     Constructors for the :galacticus-class:`blackHoleCGMHeatingQuasistatic` black hole CGM heating class.
     !!}
     module procedure quasistaticConstructorParameters
     module procedure quasistaticConstructorInternal
  end interface blackHoleCGMHeatingQuasistatic

contains

  function quasistaticConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`blackHoleCGMHeatingQuasistatic` black hole CGM heating class which takes a parameter
    list as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type            (blackHoleCGMHeatingQuasistatic)                :: self
    type            (inputParameters               ), intent(inout) :: parameters
    class           (blackHoleAccretionRateClass   ), pointer       :: blackHoleAccretionRate_
    class           (darkMatterHaloScaleClass      ), pointer       :: darkMatterHaloScale_
    class           (coolingRadiusClass            ), pointer       :: coolingRadius_
    double precision                                                :: efficiencyHeating
    
    !![
    <inputParameter docformat="rst">
      <name>efficiencyHeating</name>
      <defaultValue>1.0d-3</defaultValue>
      <description>
      The efficiency with which accretion onto a black hole heats the :term:`CGM`.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="blackHoleAccretionRate" name="blackHoleAccretionRate_" source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"    name="darkMatterHaloScale_"    source="parameters"/>
    <objectBuilder class="coolingRadius"          name="coolingRadius_"          source="parameters"/>
    !!]
    self=blackHoleCGMHeatingQuasistatic(efficiencyHeating,blackHoleAccretionRate_,darkMatterHaloScale_,coolingRadius_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="blackHoleAccretionRate_"/>
    <objectDestructor name="darkMatterHaloScale_"   />
    <objectDestructor name="coolingRadius_"         />
    !!]
    return
  end function quasistaticConstructorParameters

  function quasistaticConstructorInternal(efficiencyHeating,blackHoleAccretionRate_,darkMatterHaloScale_,coolingRadius_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`blackHoleCGMHeatingQuasistatic` black hole CGM heating class.
    !!}
    implicit none
    type            (blackHoleCGMHeatingQuasistatic)                        :: self
    class           (blackHoleAccretionRateClass   ), target, intent(in   ) :: blackHoleAccretionRate_
    class           (darkMatterHaloScaleClass      ), target, intent(in   ) :: darkMatterHaloScale_
    class           (coolingRadiusClass            ), target, intent(in   ) :: coolingRadius_
    double precision                                        , intent(in   ) :: efficiencyHeating
    !![
    <constructorAssign variables="efficiencyHeating, *blackHoleAccretionRate_, *darkMatterHaloScale_, *coolingRadius_"/>
    !!]

    return
  end function quasistaticConstructorInternal

  subroutine quasistaticDestructor(self)
    !!{RST
    Destructor for the quasistatic black hole CGM heating class.
    !!}
    implicit none
    type(blackHoleCGMHeatingQuasistatic), intent(inout) :: self
    
    !![
    <objectDestructor name="self%blackHoleAccretionRate_"/>
    <objectDestructor name="self%darkMatterHaloScale_"   />
    <objectDestructor name="self%coolingRadius_"         />
    !!]
    return
  end subroutine quasistaticDestructor
  
  double precision function quasistaticHeatingRate(self,blackHole) result(rateHeating)
    !!{RST
    Compute the heating rate of the CGM as a fraction of the accretion power, :math:`\dot{M} \mathrm{c}^2`, of the black hole.
    !!}
    use :: Numerical_Constants_Physical, only : speedLight
    use :: Numerical_Constants_Prefixes, only : kilo
    implicit none
    class           (blackHoleCGMHeatingQuasistatic), intent(inout) :: self
    class           (nodeComponentBlackHole        ), intent(inout) :: blackHole
    double precision                                , parameter     :: radiusCoolingFractionalTransitionMinimum=0.9d0
    double precision                                , parameter     :: radiusCoolingFractionalTransitionMaximum=1.0d0
    double precision                                                :: rateAccretionSpheroid                         , rateAccretionCGM               , &
         &                                                             rateAccretion                                 , rateAccretionNuclearStarCluster, &
         &                                                             efficiencyCoupling                            , x                              , &
         &                                                             radiusCoolingFractional

    ! Compute accretion rate onto the black hole.
    call self%blackHoleAccretionRate_%rateAccretion(blackHole,rateAccretionSpheroid,rateAccretionCGM,rateAccretionNuclearStarCluster)
    rateAccretion=+rateAccretionSpheroid           &
         &        +rateAccretionCGM                &
         &        +rateAccretionNuclearStarCluster
    ! No heating for non-positive accretion rates.
    if (rateAccretion > 0.0d0) then
       ! Compute coupling efficiency based on whether halo is cooling quasistatically.
       radiusCoolingFractional=+self%coolingRadius_      %      radius(blackHole%hostNode) &
            &                  /self%darkMatterHaloScale_%radiusVirial(blackHole%hostNode)
       if      (radiusCoolingFractional < radiusCoolingFractionalTransitionMinimum) then
          efficiencyCoupling=1.0d0
       else if (radiusCoolingFractional > radiusCoolingFractionalTransitionMaximum) then
          efficiencyCoupling=0.0d0
       else
          x                 =     +(radiusCoolingFractional                 -radiusCoolingFractionalTransitionMinimum) &
               &                  /(radiusCoolingFractionalTransitionMaximum-radiusCoolingFractionalTransitionMinimum)
          efficiencyCoupling=x**2*(2.0d0*x-3.0d0)+1.0d0
       end if
       ! Compute the heating rate.
       rateHeating=+     efficiencyCoupling    &
            &      *self%efficiencyHeating     &
            &      *     rateAccretion         &
            &      *     speedLight**2/kilo**2
    else
       rateHeating=+0.0d0
    end if
    return
  end function quasistaticHeatingRate
