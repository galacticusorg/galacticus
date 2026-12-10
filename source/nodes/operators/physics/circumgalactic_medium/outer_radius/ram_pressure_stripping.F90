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
  Implements a node operator class that evolves the :term:`CGM` outer radius in response to ram pressure stripping.
  !!}

  use :: Cosmology_Parameters                                   , only : cosmologyParametersClass
  use :: Dark_Matter_Halo_Scales                                , only : darkMatterHaloScaleClass
  use :: Circumgalactic_Medium_Outflows_Reincorporations        , only : circumgalacticMediumOutflowReincorporationClass
  use :: Circumgalactic_Medium_Ram_Pressure_Stripping           , only : circumgalacticMediumRamPressureStrippingClass
  use :: Circumgalactic_Medium_Ram_Pressure_Stripping_Timescales, only : circumgalacticMediumRamPressureTimescaleClass
  use :: Circumgalactic_Medium_Outflows_Stripping               , only : circumgalacticMediumOutflowStrippingClass

  !![
  <nodeOperator name="nodeOperatorCGMOuterRadiusRamPressureStripping" docformat="rst">
   <description>
   A node operator class that evolves the :term:`CGM` outer radius in response to ram pressure stripping. The outer radius is
   driven toward the larger of the ram pressure stripping radius, :math:`r_\mathrm{rp}` (computed by a
   :galacticus-class:`circumgalacticMediumRamPressureStrippingClass` object), and a minimum radius, :math:`r_\mathrm{min}`, on
   the ram pressure stripping timescale, :math:`\tau_\mathrm{rp}` (computed by a
   :galacticus-class:`circumgalacticMediumRamPressureTimescaleClass` object):

   .. math::

      \dot{r}_\mathrm{hot, outer} = \left\{ \begin{array}{ll} {\mathrm{max}(r_\mathrm{rp},r_\mathrm{min}) - r_\mathrm{hot, outer} \over \tau_\mathrm{rp}} &amp; \hbox{ if } \mathrm{max}(r_\mathrm{rp},r_\mathrm{min}) &lt; r_\mathrm{hot, outer} \\ 0 &amp; \hbox{ otherwise.} \end{array} \right.

   That is, the outer radius shrinks when the stripping radius lies inside it, and is otherwise left unchanged---the radius is
   never allowed to grow back in response to a receding ram pressure. The minimum radius is a fraction of the virial radius given
   by the ``[outerRadiusOverVirialRadiusMinimum]`` parameter of the standard :term:`CGM` component, such that stripping (of both
   radius and mass) smoothly ceases as that minimum is approached. The corresponding rate of change of the :term:`CGM` gas mass is

   .. math::

      \dot{M}_\mathrm{hot} = 4 \pi \rho_\mathrm{hot}(r_\mathrm{hot, outer}) r_\mathrm{hot, outer}^2 \dot{r}_\mathrm{hot, outer},

   which is negative as the radius shrinks, with angular momentum, abundances, and chemicals removed in proportion to the
   mass. Where outflows from the halo are subject to stripping (see :galacticus-class:`circumgalacticMediumOutflowStrippingClass`)
   an equal and opposite rate is added to the stripped reservoir. Cold-mode gas, if tracked, is treated identically using the
   cold-mode density profile.

   For nodes which are not satellites the outer radius instead tracks the growth of the virial radius.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorCGMOuterRadiusRamPressureStripping
     !!{RST
     A node operator class that evolves the :term:`CGM` outer radius in response to ram pressure stripping.
     !!}
     private
     class(cosmologyParametersClass                        ), pointer :: cosmologyParameters_                        => null()
     class(darkMatterHaloScaleClass                        ), pointer :: darkMatterHaloScale_                        => null()
     class(circumgalacticMediumRamPressureStrippingClass   ), pointer :: circumgalacticMediumRamPressureStripping_   => null()
     class(circumgalacticMediumRamPressureTimescaleClass   ), pointer :: circumgalacticMediumRamPressureTimescale_   => null()
     class(circumgalacticMediumOutflowReincorporationClass ), pointer :: circumgalacticMediumOutflowReincorporation_ => null()
     class(circumgalacticMediumOutflowStrippingClass       ), pointer :: circumgalacticMediumOutflowStripping_       => null()
   contains
     final     ::                          cgmOuterRadiusRamPressureStrippingDestructor
     procedure :: differentialEvolution => cgmOuterRadiusRamPressureStrippingDifferentialEvolution
  end type nodeOperatorCGMOuterRadiusRamPressureStripping
  
  interface nodeOperatorCGMOuterRadiusRamPressureStripping
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorCGMOuterRadiusRamPressureStripping` node operator class.
     !!}
     module procedure cgmOuterRadiusRamPressureStrippingConstructorParameters
     module procedure cgmOuterRadiusRamPressureStrippingConstructorInternal
  end interface nodeOperatorCGMOuterRadiusRamPressureStripping
  
contains
  
  function cgmOuterRadiusRamPressureStrippingConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorCGMOuterRadiusRamPressureStripping` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type (nodeOperatorCGMOuterRadiusRamPressureStripping )                :: self
    type (inputParameters                                ), intent(inout) :: parameters
    class(cosmologyParametersClass                       ), pointer       :: cosmologyParameters_
    class(darkMatterHaloScaleClass                       ), pointer       :: darkMatterHaloScale_
    class(circumgalacticMediumRamPressureStrippingClass  ), pointer       :: circumgalacticMediumRamPressureStripping_
    class(circumgalacticMediumRamPressureTimescaleClass  ), pointer       :: circumgalacticMediumRamPressureTimescale_
    class(circumgalacticMediumOutflowReincorporationClass), pointer       :: circumgalacticMediumOutflowReincorporation_
    class(circumgalacticMediumOutflowStrippingClass      ), pointer       :: circumgalacticMediumOutflowStripping_

    !![
    <objectBuilder class="cosmologyParameters"                        name="cosmologyParameters_"                        source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"                        name="darkMatterHaloScale_"                        source="parameters"/>
    <objectBuilder class="circumgalacticMediumRamPressureStripping"   name="circumgalacticMediumRamPressureStripping_"   source="parameters"/>
    <objectBuilder class="circumgalacticMediumRamPressureTimescale"   name="circumgalacticMediumRamPressureTimescale_"   source="parameters"/>
    <objectBuilder class="circumgalacticMediumOutflowReincorporation" name="circumgalacticMediumOutflowReincorporation_" source="parameters"/>
    <objectBuilder class="circumgalacticMediumOutflowStripping"       name="circumgalacticMediumOutflowStripping_"       source="parameters"/>
    !!]
    self=nodeOperatorCGMOuterRadiusRamPressureStripping(cosmologyParameters_,darkMatterHaloScale_,circumgalacticMediumRamPressureStripping_,circumgalacticMediumRamPressureTimescale_,circumgalacticMediumOutflowReincorporation_,circumgalacticMediumOutflowStripping_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_"                       />
    <objectDestructor name="darkMatterHaloScale_"                       />
    <objectDestructor name="circumgalacticMediumRamPressureStripping_"  />
    <objectDestructor name="circumgalacticMediumRamPressureTimescale_"  />
    <objectDestructor name="circumgalacticMediumOutflowReincorporation_"/>
    <objectDestructor name="circumgalacticMediumOutflowStripping_"      />
    !!]
    return
  end function cgmOuterRadiusRamPressureStrippingConstructorParameters

  function cgmOuterRadiusRamPressureStrippingConstructorInternal(cosmologyParameters_,darkMatterHaloScale_,circumgalacticMediumRamPressureStripping_,circumgalacticMediumRamPressureTimescale_,circumgalacticMediumOutflowReincorporation_,circumgalacticMediumOutflowStripping_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorCGMOuterRadiusRamPressureStripping` node operator class.
    !!}
    implicit none
    type (nodeOperatorCGMOuterRadiusRamPressureStripping )                        :: self
    class(cosmologyParametersClass                       ), intent(in   ), target :: cosmologyParameters_
    class(darkMatterHaloScaleClass                       ), intent(in   ), target :: darkMatterHaloScale_
    class(circumgalacticMediumRamPressureStrippingClass  ), intent(in   ), target :: circumgalacticMediumRamPressureStripping_
    class(circumgalacticMediumRamPressureTimescaleClass  ), intent(in   ), target :: circumgalacticMediumRamPressureTimescale_
    class(circumgalacticMediumOutflowReincorporationClass), intent(in   ), target :: circumgalacticMediumOutflowReincorporation_
    class(circumgalacticMediumOutflowStrippingClass      ), intent(in   ), target :: circumgalacticMediumOutflowStripping_
    !![
    <constructorAssign variables="*cosmologyParameters_, *darkMatterHaloScale_, *circumgalacticMediumRamPressureStripping_, *circumgalacticMediumRamPressureTimescale_, *circumgalacticMediumOutflowReincorporation_, *circumgalacticMediumOutflowStripping_"/>
    !!]

    return
  end function cgmOuterRadiusRamPressureStrippingConstructorInternal

  subroutine cgmOuterRadiusRamPressureStrippingDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorCGMOuterRadiusRamPressureStripping` node operator class.
    !!}
    implicit none
    type(nodeOperatorCGMOuterRadiusRamPressureStripping), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyParameters_"                       />
    <objectDestructor name="self%darkMatterHaloScale_"                       />
    <objectDestructor name="self%circumgalacticMediumRamPressureStripping_"  />
    <objectDestructor name="self%circumgalacticMediumRamPressureTimescale_"  />
    <objectDestructor name="self%circumgalacticMediumOutflowReincorporation_"/>
    <objectDestructor name="self%circumgalacticMediumOutflowStripping_"      />
    !!]
    return
  end subroutine cgmOuterRadiusRamPressureStrippingDestructor
  
  subroutine cgmOuterRadiusRamPressureStrippingDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Compute the rate of change of the outer radius of the :term:`CGM` in response to ram pressure stripping (and return of gas).
    !!}
    use :: Coordinates                     , only : coordinateSpherical               , assignment(=)
    use :: Galacticus_Nodes                , only : nodeComponentBasic                , nodeComponentCGM
    use :: Galactic_Structure_Options      , only : componentTypeCGMHot               , componentTypeCGMCold, massTypeGaseous
    use :: Mass_Distributions              , only : massDistributionClass
    use :: Node_Component_CGM_Standard_Data, only : outerRadiusOverVirialRadiusMinimum
    use :: Numerical_Constants_Math        , only : Pi
    implicit none
    class           (nodeOperatorCGMOuterRadiusRamPressureStripping), intent(inout), target  :: self
    type            (treeNode                                      ), intent(inout), target  :: node
    logical                                                         , intent(inout)          :: interrupt
    procedure       (interruptTask                                 ), intent(inout), pointer :: functionInterrupt
    integer                                                         , intent(in   )          :: propertyType
    class           (nodeComponentBasic                            )               , pointer :: basic
    class           (nodeComponentCGM                              )               , pointer :: CGM
    class           (massDistributionClass                         )               , pointer :: massDistribution_
    type            (coordinateSpherical                           )                         :: coordinates
    double precision                                                                         :: massReturnRate       , radiusOuter         , &
         &                                                                                      radiusVirial         , densityAtOuterRadius, &
         &                                                                                      densityMinimum       , massGas             , &
         &                                                                                      radiusRamPressure    , massLossRate        , &
         &                                                                                      radiusOuterGrowthRate
    
    ! Get the CGM component to work with.
    CGM => node%CGM()
    select type (CGM)
    type is (nodeComponentCGM)
       ! No CGM exists - nothing to do.
    class default
       ! First handle return of mass to the circumgalactic medium, which makes the outer radius expand.    
       ! Get the rate at which mass is being returned to the circumgalactic medium.
       massReturnRate=self%circumgalacticMediumOutflowReincorporation_%rate(node)
       ! The outer radius must be increased as the halo fills up with gas.
       radiusOuter =CGM                      %outerRadius (    )
       radiusVirial=self%darkMatterHaloScale_%radiusVirial(node)
       if (radiusOuter < radiusVirial) then
          coordinates          =  [radiusOuter,0.0d0,0.0d0]
          basic                => node             %basic           (                                   )
          massDistribution_    => node             %massDistribution(componentTypeCGMHot,massTypeGaseous)
          densityAtOuterRadius =  massDistribution_%density         (coordinates                        )
          !![
	  <objectDestructor name="massDistribution_"/>
          !!]
          ! If the outer radius and density are non-zero we can expand the outer radius at a rate determined by the current
          ! density profile.
          if (radiusOuter > 0.0d0 .and. densityAtOuterRadius > 0.0d0) then
             ! Limit the density at the outer radius to one third of the mean virial density (for baryons, assuming a
             ! universal baryon fraction) to prevent arbitrarily rapid growth of the outer radius in halos containing almost
             ! no gas.
             densityMinimum=+self %cosmologyParameters_%omegaBaryon ()    &
                  &         /self %cosmologyParameters_%omegaMatter ()    &
                  &         *basic                     %mass        ()    &
                  &         /                           radiusVirial  **3 &
                  &         /4.0d0                                        &
                  &         /Pi
             call CGM%outerRadiusRate(                           &
                  &                   +massReturnRate            &
                  &                   /4.0d0                     &
                  &                   /Pi                        &
                  &                   /radiusOuter**2            &
                  &                   /max(                      &
                  &                        densityAtOuterRadius, &
                  &                        densityMinimum        &
                  &                       )                      &
                  &                  )
             ! Otherwise, if we have a positive rate of mass return, simply grow the radius at the virial velocity.
          else if (massReturnRate > 0.0d0) then
             ! Force some growth here so the radius is not trapped at zero.
             call CGM%outerRadiusRate(                       &
                  &                   +massReturnRate        &
                  &                   /basic         %mass() &
                  &                   *radiusVirial          &
                  &                  )
          end if
       end if
       ! Now handle ram pressure stripping.
       if (node%isSatellite()) then
          ! For satellites, first compute the outer radius growth rate due to ram pressure stripping.
          ! Limit the ram pressure radius to the minimum allowed outer radius, such that stripping smoothly ceases as that minimum is
          ! approached.
          radiusRamPressure=max(                                                                                         &
               &                +self%circumgalacticMediumRamPressureStripping_%radiusStripped                    (node), &
               &                +                                              outerRadiusOverVirialRadiusMinimum        &
               &                *                                              radiusVirial                              &
               &               )
          ! Test whether the ram pressure radius is smaller than the current outer radius of the hot gas profile.
          if     (                                       &
               &       radiusRamPressure   < radiusOuter &
               &  .and.                                  &
               &   CGM%angularMomentum  () > 0.0d0       &
               & ) then
             ! The ram pressure stripping radius is within the outer radius. Cause the outer radius to shrink to the ram pressure
             ! stripping radius on the ram pressure stripping timescale.
             radiusOuterGrowthRate=+(                                                              &
                  &                  +radiusRamPressure                                            &
                  &                  -radiusOuter                                                  &
                  &                 )                                                              &
                  &                /self%circumgalacticMediumRamPressureTimescale_%timescale(node)
          else
             radiusOuterGrowthRate=+0.0d0
          end if
          ! Now apply this growth rate and the associated rates of change of mass.
          if     (                                  &
               &   radiusOuterGrowthRate   /= 0.0d0 &
               &  .and.                             &
               &   CGM%mass             () >  0.0d0 &
               & ) then
             coordinates          =  [radiusOuter,0.0d0,0.0d0]
             massDistribution_    => node             %massDistribution(componentTypeCGMHot,massTypeGaseous)
             densityAtOuterRadius =  massDistribution_%density         (coordinates                        )
             !![
             <objectDestructor name="massDistribution_"/>
             !!]
             massGas=CGM%mass()
             if (massGas > 0.0d0) then
                massLossRate=+4.0d0                    &
                     &       *Pi                       &
                     &       *densityAtOuterRadius     &
                     &       *radiusOuter          **2 &
                     &       *radiusOuterGrowthRate
                call    CGM%       outerRadiusRate(                       +radiusOuterGrowthRate,interrupt,functionInterrupt)
                call    CGM%              massRate(                       +massLossRate         ,interrupt,functionInterrupt)
                call    CGM%   angularMomentumRate(CGM%angularMomentum()*(+massLossRate/massGas),interrupt,functionInterrupt)
                call    CGM%        abundancesRate(CGM%abundances     ()*(+massLossRate/massGas),interrupt,functionInterrupt)
                call    CGM%         chemicalsRate(CGM%chemicals      ()*(+massLossRate/massGas),interrupt,functionInterrupt)
                if (.not.self%circumgalacticMediumOutflowStripping_%neverStripped(node)) then
                   call CGM%      strippedMassRate(                       -massLossRate         ,interrupt,functionInterrupt)
                   call CGM%strippedAbundancesRate(CGM%abundances     ()*(-massLossRate/massGas),interrupt,functionInterrupt)
                   call CGM% strippedChemicalsRate(CGM%chemicals      ()*(-massLossRate/massGas),interrupt,functionInterrupt)
                end if
             end if
             ! Handle cold mode gas.
             if (CGM%massColdIsSettable()) then
                ! Compute the density at the outer radius for the cold mode component.
                coordinates          =  [radiusOuter,0.0d0,0.0d0]
                massDistribution_    => node             %massDistribution(componentType=componentTypeCGMCold,massType=massTypeGaseous)
                densityAtOuterRadius =  massDistribution_%density         (              coordinates                                  )
                !![
		<objectDestructor name="massDistribution_"/>
	        !!]
                massGas=CGM%massCold()
                if (massGas > 0.0d0) then
                   ! Compute the mass loss rate.
                   massLossRate=+4.0d0                    &
                        &       *Pi                       &
                        &       *densityAtOuterRadius     &
                        &       *radiusOuter          **2 &
                        &       *radiusOuterGrowthRate
                   ! Adjust the rates.
                   call CGM%           massColdRate(+                          massLossRate        ,interrupt,functionInterrupt)
                   call CGM%angularMomentumColdRate(+CGM%angularMomentumCold()*massLossRate/massGas,interrupt,functionInterrupt)
                   call CGM%     abundancesColdRate(+CGM%abundancesCold     ()*massLossRate/massGas,interrupt,functionInterrupt)
                   call CGM%       strippedMassRate(-                              massLossRate    ,interrupt,functionInterrupt)
                   call CGM% strippedAbundancesRate(-CGM%abundancesCold     ()*massLossRate/massGas,interrupt,functionInterrupt)
                end if
             end if
          end if
       else
          ! For isolated halos, the outer radius should grow with the virial radius.
          call CGM%outerRadiusRate(self%darkMatterHaloScale_%radiusVirialGrowthRate(node),interrupt,functionInterrupt)
       end if
    end select
    return
  end subroutine cgmOuterRadiusRamPressureStrippingDifferentialEvolution
