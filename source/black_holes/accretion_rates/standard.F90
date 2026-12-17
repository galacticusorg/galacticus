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
  Implements the standard black hole accretion rate calculation.
  !!}

  use :: Black_Hole_Binary_Separations             , only : blackHoleBinarySeparationGrowthRateClass
  use :: Accretion_Disks                           , only : accretionDisksClass
  use :: Circumgalactic_Medium_Temperature_Profiles, only : circumgalacticMediumTemperatureProfileClass
  use :: Cooling_Radii                             , only : coolingRadiusClass
  use :: Dark_Matter_Halo_Scales                   , only : darkMatterHaloScaleClass

  !![
  <blackHoleAccretionRate name="blackHoleAccretionRateStandard" docformat="rst">
   <description>
   Computes black hole accretion rates via Bondi-Hoyle accretion from spheroid gas, CGM gas, and nuclear star cluster
   gas. Enhancement factors above the classical Bondi rate are set independently via ``[bondiHoyleAccretionEnhancementSpheroid]``,
   ``[bondiHoyleAccretionEnhancementCGM]``, and ``[bondiHoyleAccretionEnhancementNuclearStarCluster]``. The gas temperature
   assumed for each component and whether to restrict CGM accretion to the hot-mode only are also configurable.

   For accretion from the CGM the Bondi radius is limited to the outer radius of the CGM, and the resulting accretion rate is
   further limited to

   .. math::

      \dot{M}_\mathrm{0,~hot~halo,~maximum} = M_\mathrm{hot}/\tau_\mathrm{sound~crossing},

   where :math:`\tau_\mathrm{sound~crossing}=r_\mathrm{hot~halo~outer}/c_\mathrm{s}`, :math:`r_\mathrm{hot~halo~outer}` is the
   outer radius of the CGM, and :math:`c_\mathrm{s}` is the speed of sound in the CGM.

   If ``[bondiHoyleAccretionHotModeOnly]``\ :math:`=`\ ``true`` then accretion occurs only from that fraction of the CGM gas which
   was accreted in the "hot mode". When the cold mode is explicitly tracked by the :term:`CGM` component that fraction is taken to
   be unity (since the hot and cold reservoirs are then separate). Otherwise, a simple estimate of the hot mode fraction is made
   by the ``hotModeFraction`` method:

   .. math::

      f_\mathrm{hot} = \left\{ \begin{array}{ll} 1 &amp; \hbox{ if } x &lt; 0.9 \\ y(x)^2[2 y(x) - 3]+1 &amp; \hbox{ if } 0.9 \le x \le 1.0 \\ 0 &amp; \hbox{ if } x &gt; 1.0, \end{array} \right.

   where :math:`x = r_\mathrm{cool}/r_\mathrm{virial}` and :math:`y(x)=[x-0.9]/[1.0-0.9]`. This smoothly switches off accretion
   from the CGM as the cooling radius grows to the virial radius (i.e. as the halo leaves the slow cooling regime). The density of
   CGM gas at the galactic center is scaled by :math:`f_\mathrm{hot}` before the Bondi-Hoyle rate is evaluated.

   Finally, the total accretion rate, :math:`\dot{M} = \dot{M}_\mathrm{spheroid}+\dot{M}_\mathrm{hot~halo}+\dot{M}_\mathrm{NSC}`,
   is limited such that the luminosity, :math:`\epsilon(\dot{M}) \dot{M} \mathrm{c}^2`, does not exceed the Eddington luminosity,
   where :math:`\epsilon` is the radiative efficiency of the accretion disk evaluated at the limited total rate (found
   iteratively, as :math:`\epsilon` may depend on the accretion rate; where more than one rate gives the Eddington luminosity, the
   largest is used). If the limit applies, each component is scaled down by the same factor.
   </description>
  </blackHoleAccretionRate>
  !!]
  type, extends(blackHoleAccretionRateClass) :: blackHoleAccretionRateStandard
     !!{RST
     The standard black hole accretion rate calculation.
     !!}
     private
     class           (blackHoleBinarySeparationGrowthRateClass   ), pointer :: blackHoleBinarySeparationGrowthRate_             => null()
     class           (accretionDisksClass                        ), pointer :: accretionDisks_                                  => null()
     class           (circumgalacticMediumTemperatureProfileClass), pointer :: circumgalacticMediumTemperatureProfile_          => null()
     class           (coolingRadiusClass                         ), pointer :: coolingRadius_                                   => null()
     class           (darkMatterHaloScaleClass                   ), pointer :: darkMatterHaloScale_                             => null()
     ! Enhancement factors for the accretion rate.
     double precision                                                       :: bondiHoyleAccretionEnhancementCGM                         , bondiHoyleAccretionEnhancementSpheroid          , &
      &                                                                        bondiHoyleAccretionEnhancementNuclearStarCluster
     ! Temperature of accreting gas.
     double precision                                                       :: bondiHoyleAccretionTemperatureSpheroid                    , bondiHoyleAccretionTemperatureNuclearStarCluster
     ! Control for hot mode only accretion.
     logical                                                                :: bondiHoyleAccretionHotModeOnly
     ! Record of whether cold mode is explicitly tracked.
     logical                                                                :: coldModeTracked

   contains
     !![
     <methods docformat="rst">
       <method method="hotModeFraction"      description="Compute the fraction of a halo which is in the hot accretion mode."                                     />
       <method method="rateEddingtonLimited" description="Limit a total accretion rate so that the resulting luminosity does not exceed the Eddington luminosity."/>
     </methods>
     !!]
     final     ::                         standardDestructor
     procedure :: rateAccretion        => standardRateAccretion
     procedure :: hotModeFraction      => standardHotModeFraction
     procedure :: rateEddingtonLimited => standardRateEddingtonLimited
  end type blackHoleAccretionRateStandard

  interface blackHoleAccretionRateStandard
     !!{RST
     Constructors for the :galacticus-class:`blackHoleAccretionRateStandard` black hole accretion rate class.
     !!}
     module procedure standardConstructorParameters
     module procedure standardConstructorInternal
  end interface blackHoleAccretionRateStandard

contains

  function standardConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`blackHoleAccretionRateStandard` black hole accretion rate class which takes a parameter list as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type            (blackHoleAccretionRateStandard             )                :: self
    type            (inputParameters                            ), intent(inout) :: parameters
    class           (blackHoleBinarySeparationGrowthRateClass   ), pointer       :: blackHoleBinarySeparationGrowthRate_
    class           (accretionDisksClass                        ), pointer       :: accretionDisks_
    class           (circumgalacticMediumTemperatureProfileClass), pointer       :: circumgalacticMediumTemperatureProfile_
    class           (coolingRadiusClass                         ), pointer       :: coolingRadius_
    class           (darkMatterHaloScaleClass                   ), pointer       :: darkMatterHaloScale_
    double precision                                                             :: bondiHoyleAccretionEnhancementCGM               , bondiHoyleAccretionEnhancementSpheroid, &
         &                                                                          bondiHoyleAccretionEnhancementNuclearStarCluster, bondiHoyleAccretionTemperatureSpheroid, &
         &                                                                          bondiHoyleAccretionTemperatureNuclearStarCluster
    logical                                                                   ::    bondiHoyleAccretionHotModeOnly

    !![
    <inputParameter docformat="rst">
      <name>bondiHoyleAccretionEnhancementSpheroid</name>
      <defaultValue>5.0d0</defaultValue>
      <description>
      The factor by which the Bondi-Hoyle accretion rate of spheroid gas onto black holes is enhanced.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>bondiHoyleAccretionEnhancementCGM</name>
      <defaultValue>6.0d0</defaultValue>
      <description>
      The factor by which the Bondi-Hoyle accretion rate of circumgalactic medium gas onto black holes is enhanced.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>bondiHoyleAccretionEnhancementNuclearStarCluster</name>
      <defaultValue>5.0d0</defaultValue>
      <description>
      The factor by which the Bondi-Hoyle accretion rate of :term:`NSC` gas onto black holes is enhanced.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>bondiHoyleAccretionHotModeOnly</name>
      <defaultValue>.true.</defaultValue>
      <description>
      Determines whether accretion from the CGM should only occur if the halo is in the hot accretion mode.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>bondiHoyleAccretionTemperatureSpheroid</name>
      <defaultValue>1.0d2</defaultValue>
      <description>
      The assumed temperature (in Kelvin) of gas in the spheroid when computing Bondi-Hoyle accretion rates onto black holes.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>bondiHoyleAccretionTemperatureNuclearStarCluster</name>
      <defaultValue>1.0d2</defaultValue>
      <description>
      The assumed temperature (in Kelvin) of gas in the :term:`NSC` when computing Bondi-Hoyle accretion rates onto black holes.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="accretionDisks"                         name="accretionDisks_"                         source="parameters"/>
    <objectBuilder class="blackHoleBinarySeparationGrowthRate"    name="blackHoleBinarySeparationGrowthRate_"    source="parameters"/>
    <objectBuilder class="circumgalacticMediumTemperatureProfile" name="circumgalacticMediumTemperatureProfile_" source="parameters"/>
    <objectBuilder class="coolingRadius"                          name="coolingRadius_"                          source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"                    name="darkMatterHaloScale_"                    source="parameters"/>
    !!]
    self=blackHoleAccretionRateStandard(bondiHoyleAccretionEnhancementCGM,bondiHoyleAccretionEnhancementSpheroid,bondiHoyleAccretionEnhancementNuclearStarCluster,bondiHoyleAccretionTemperatureSpheroid,bondiHoyleAccretionTemperatureNuclearStarCluster,bondiHoyleAccretionHotModeOnly,blackHoleBinarySeparationGrowthRate_,circumgalacticMediumTemperatureProfile_,accretionDisks_,coolingRadius_,darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="accretionDisks_"                        />
    <objectDestructor name="blackHoleBinarySeparationGrowthRate_"   />
    <objectDestructor name="circumgalacticMediumTemperatureProfile_"/>
    <objectDestructor name="coolingRadius_"                         />
    <objectDestructor name="darkMatterHaloScale_"                   />
    !!]
    return
  end function standardConstructorParameters

  function standardConstructorInternal(bondiHoyleAccretionEnhancementCGM,bondiHoyleAccretionEnhancementSpheroid,bondiHoyleAccretionEnhancementNuclearStarCluster,bondiHoyleAccretionTemperatureSpheroid,bondiHoyleAccretionTemperatureNuclearStarCluster,bondiHoyleAccretionHotModeOnly,blackHoleBinarySeparationGrowthRate_,circumgalacticMediumTemperatureProfile_,accretionDisks_,coolingRadius_,darkMatterHaloScale_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`blackHoleAccretionRateStandard` black hole accretion rate class.
    !!}
    use :: Galacticus_Nodes, only : defaultCGMComponent
    implicit none
    type            (blackHoleAccretionRateStandard             )                        :: self
    class           (blackHoleBinarySeparationGrowthRateClass   ), target, intent(in   ) :: blackHoleBinarySeparationGrowthRate_
    class           (accretionDisksClass                        ), target, intent(in   ) :: accretionDisks_
    class           (circumgalacticMediumTemperatureProfileClass), target, intent(in   ) :: circumgalacticMediumTemperatureProfile_
    class           (coolingRadiusClass                         ), target, intent(in   ) :: coolingRadius_
    class           (darkMatterHaloScaleClass                   ), target, intent(in   ) :: darkMatterHaloScale_
    double precision                                                     , intent(in   ) :: bondiHoyleAccretionEnhancementCGM               , bondiHoyleAccretionEnhancementSpheroid          , &
         &                                                                                  bondiHoyleAccretionEnhancementNuclearStarCluster, bondiHoyleAccretionTemperatureNuclearStarCluster, &
         &                                                                                  bondiHoyleAccretionTemperatureSpheroid
    logical                                                              , intent(in   ) :: bondiHoyleAccretionHotModeOnly
    !![
    <constructorAssign variables="bondiHoyleAccretionEnhancementCGM, bondiHoyleAccretionEnhancementSpheroid, bondiHoyleAccretionEnhancementNuclearStarCluster, bondiHoyleAccretionTemperatureSpheroid, bondiHoyleAccretionTemperatureNuclearStarCluster, bondiHoyleAccretionHotModeOnly, *blackHoleBinarySeparationGrowthRate_, *circumgalacticMediumTemperatureProfile_, *accretionDisks_, *coolingRadius_, *darkMatterHaloScale_"/>
    !!]

    ! Check if cold mode is explicitly tracked.
    self%coldModeTracked=defaultCGMComponent%massColdIsGettable()
    return
  end function standardConstructorInternal

  subroutine standardDestructor(self)
    !!{RST
    Destructor for the standard black hole accretion rate class.
    !!}
    implicit none
    type(blackHoleAccretionRateStandard), intent(inout) :: self

    !![
    <objectDestructor name="self%accretionDisks_"                        />
    <objectDestructor name="self%blackHoleBinarySeparationGrowthRate_"   />
    <objectDestructor name="self%circumgalacticMediumTemperatureProfile_"/>
    <objectDestructor name="self%coolingRadius_"                         />
    <objectDestructor name="self%darkMatterHaloScale_"                   />
    !!]
    return
  end subroutine standardDestructor

  subroutine standardRateAccretion(self,blackHole,rateMassAccretionSpheroid,rateMassAccretionCGM,rateMassAccretionNuclearStarCluster)
    !!{RST
    Compute the accretion rate onto a black hole.
    !!}
    use :: Bondi_Hoyle_Lyttleton_Accretion , only : Bondi_Hoyle_Lyttleton_Accretion_Radius, Bondi_Hoyle_Lyttleton_Accretion_Rate
    use :: Galactic_Structure_Options      , only : componentTypeCGMCold                  , componentTypeCGMHot                 , componentTypeSpheroid, componentTypeNuclearStarCluster, &
          &                                         coordinateSystemCylindrical           , massTypeGaseous
    use :: Galacticus_Nodes                , only : nodeComponentBlackHole                , nodeComponentCGM                    , nodeComponentSpheroid, nodeComponentNSC               , &
          &                                         treeNode
    use :: Ideal_Gases_Thermodynamics      , only : Ideal_Gas_Jeans_Length                , Ideal_Gas_Sound_Speed
    use :: Numerical_Constants_Astronomical, only : MpcPerKmPerSToGyr                     , gigaYear                            , megaParsec
    use :: Numerical_Constants_Prefixes    , only : kilo
    use :: Mass_Distributions              , only : massDistributionClass                 , kinematicsDistributionClass
    use :: Coordinates                     , only : coordinateSpherical                   , assignment(=)
    implicit none
    class           (blackHoleAccretionRateStandard), intent(inout) :: self
    class           (nodeComponentBlackHole        ), intent(inout) :: blackHole
    double precision                                , intent(  out) :: rateMassAccretionSpheroid                ,rateMassAccretionCGM                 , &
         &                                                             rateMassAccretionNuclearStarCluster
    type            (treeNode                      ), pointer       :: node
    class           (nodeComponentSpheroid         ), pointer       :: spheroid
    class           (nodeComponentCGM              ), pointer       :: CGM
    class           (nodeComponentNSC              ), pointer       :: nuclearStarCluster
    class           (massDistributionClass         ), pointer       :: massDistributionSpheroid_                , massDistributionCGMHot_             , &
         &                                                             massDistributionCGMCold_                 , massDistributionNuclearStarCluster_
    class           (kinematicsDistributionClass   ), pointer       :: kinematicsDistribution_
    type            (coordinateSpherical           )                :: coordinates
    ! Lowest gas density to consider when computing accretion rates onto black hole (in units of M☉/Mpc³).
    double precision                                , parameter     :: densityGasMinimum                  =1.0d0
    double precision                                                :: radiusAccretion                          , rateAccretionMaximum                , &
         &                                                             massBlackHole                            , densityGas                          , &
         &                                                             temperatureCGMHot                        , fractionHotMode                     , &
         &                                                             lengthJeans                              , fractionColdMode                    , &
         &                                                             velocityRelative                         , rateAccretionTotal                  , &
         &                                                             rateAccretionLimited                     , fractionLimited
         
    ! Get the host node.
    node          => blackHole%host()
    ! Get black hole mass.
    massBlackHole =  blackHole%mass()

    ! Check black hole mass is positive.
    if (massBlackHole > 0.0d0) then
       ! Compute the relative velocity of black hole and gas. We assume that relative motion arises only from the radial
       ! migration of the black hole.
       velocityRelative=+self%blackHoleBinarySeparationGrowthRate_%growthRate(blackHole) &
            &           *MpcPerKmPerSToGyr
       ! Contribution from spheroid:
       ! Get the accretion radius. We take this to be the larger of the Bondi-Hoyle radius and the current radius position of
       ! the black hole. The Bondi-Hoyle radius must include the relative velocity, as the Bondi-Hoyle-Lyttleton rate used below
       ! assumes the gas density at that radius, G M/(c_s²+v²).
       radiusAccretion=max(                                                                                                                    &
            &               Bondi_Hoyle_Lyttleton_Accretion_Radius(massBlackHole,self%bondiHoyleAccretionTemperatureSpheroid,velocityRelative) &
            &              ,blackHole%radialPosition()                                                                                         &
            &             )
       ! Set the position.
       coordinates               =  [radiusAccretion,0.0d0,0.0d0]
       ! Get density of gas at the galactic center.
       massDistributionSpheroid_ => node                     %massDistribution(componentTypeSpheroid,massTypeGaseous)
       densityGas                =  massDistributionSpheroid_%density         (coordinates                          )
       ! Check if we have a non-negligible gas density.
       if (densityGas > densityGasMinimum) then
          ! Get the spheroid component.
          spheroid => node%spheroid()
          ! Get the Jeans length scale.
          lengthJeans=Ideal_Gas_Jeans_Length(self%bondiHoyleAccretionTemperatureSpheroid,densityGas)
          ! Limit the smoothing scale to the scale of the spheroid.
          lengthJeans=min(lengthJeans,spheroid%radius())
          ! If the Jeans length exceeds the Bondi-Hoyle-Lyttleton accretion radius, then recompute gas density for a larger
          ! radius, as the gas should be smoothly distributed on scales below the Jeans length.
          if (lengthJeans > radiusAccretion) then
             ! Set the position.
             coordinates=[lengthJeans,0.0d0,0.0d0]
             ! Get density of gas at the galactic center.
             densityGas =massDistributionSpheroid_%density(coordinates)
          end if
          ! Compute the accretion rate.
          rateMassAccretionSpheroid=max(                                                                                                                              &
               &                        +self%bondiHoyleAccretionEnhancementSpheroid                                                                                  &
               &                        *Bondi_Hoyle_Lyttleton_Accretion_Rate(massBlackHole,densityGas,velocityRelative,self%bondiHoyleAccretionTemperatureSpheroid), &
               &                        +0.0d0                                                                                                                        &
               &                       )
       else
          ! Gas density is negative - set zero accretion rate.
          rateMassAccretionSpheroid=0.0d0
       end if
        ! Get the nuclear star cluster component
         nuclearStarCluster => node%NSC()
         ! Get the accretion radius, including the relative velocity as for the spheroid.
         radiusAccretion    =  max(                                                                                                                              &
               &                   Bondi_Hoyle_Lyttleton_Accretion_Radius(massBlackHole,self%bondiHoyleAccretionTemperatureNuclearStarCluster,velocityRelative), &
               &                   blackHole%radialPosition()                                                                                                    &
               &                  )
         ! Set the position.
         coordinates                         = [radiusAccretion,0.0d0,0.0d0]
         massDistributionNuclearStarCluster_ => node                               %massDistribution(componentTypeNuclearStarCluster,massTypeGaseous)
         ! Get density of gas at the galactic center.
         densityGas                          =  massDistributionNuclearStarCluster_%density         (coordinates                                    )
         ! Check if we have a non-negligible gas density.
         if (densityGas > densityGasMinimum) then
            lengthJeans=Ideal_Gas_Jeans_Length(self%bondiHoyleAccretionTemperatureNuclearStarCluster,densityGas)
            ! Limit the smoothing scale to the scale of the nuclear star cluster.
            lengthJeans=min(lengthJeans,nuclearStarCluster%radius())
            ! If the Jeans length exceeds the Bondi-Hoyle-Lyttleton accretion radius, then recompute gas density for a larger
            ! radius, as the gas should be smoothly distributed on scales below the Jeans length.
            if (lengthJeans > radiusAccretion) then
               ! Set the position.
               coordinates=[lengthJeans,0.0d0,0.0d0]
               ! Get density of gas at the galactic center.
               densityGas =massDistributionNuclearStarCluster_%density(coordinates)
            end if
            ! Compute the accretion rate.
            rateMassAccretionNuclearStarCluster=max(                                                                                                                                        &
                 &                                  +self%bondiHoyleAccretionEnhancementNuclearStarCluster                                                                                  &
                 &                                  *Bondi_Hoyle_Lyttleton_Accretion_Rate(massBlackHole,densityGas,velocityRelative,self%bondiHoyleAccretionTemperatureNuclearStarCluster), &
                 &                                  +0.0d0                                                                                                                                  &
                 &                                 )
         else
            ! Gas density is negative - set zero accretion rate.
            rateMassAccretionNuclearStarCluster=0.0d0
         end if
       ! Contribution from CGM:
       ! Get the CGM component.
       CGM => node%CGM()
       ! Get halo gas temperature.
       massDistributionCGMHot_ => node                   %massDistribution      (componentType=componentTypeCGMHot,massType=massTypeGaseous)
       kinematicsDistribution_ => massDistributionCGMHot_%kinematicsDistribution(                                                          )
       coordinates             =  [0.0d0,0.0d0,0.0d0]
       temperatureCGMHot       =  kinematicsDistribution_%temperature           (coordinates                                               )
       ! Get the accretion radius. This must include the relative velocity, as the flux form of the accretion rate used below
       ! equals the Bondi-Hoyle-Lyttleton rate only when evaluated at the Bondi-Hoyle-Lyttleton radius, G M/(c_s²+v²).
       radiusAccretion=Bondi_Hoyle_Lyttleton_Accretion_Radius(massBlackHole,temperatureCGMHot,velocityRelative)
       radiusAccretion=min(radiusAccretion,CGM%outerRadius())
       ! Set the position.
       coordinates=[radiusAccretion,0.0d0,0.0d0]
       ! Find the fraction of gas in the halo which is in the hot mode. Set this to unity if hot/cold mode is not to be
       ! considered.
       select case (self%bondiHoyleAccretionHotModeOnly)
       case (.true.)
          if (self%coldModeTracked) then
             fractionHotMode=1.0d0
          else
             fractionHotMode=self%hotModeFraction(node)
          end if
          fractionColdMode=0.0d0
       case (.false.)
          fractionHotMode=1.0d0
          if (self%coldModeTracked) then
             fractionColdMode=1.0d0
          else
             fractionColdMode=0.0d0
          end if
       end select
       ! Get density of gas at the galactic center - scaled by the fraction in the hot accretion mode.
       densityGas                   =  +fractionHotMode                                                                  &
            &                          *massDistributionCGMHot_%density           (coordinates                         )
       if (self%coldModeTracked.and.fractionColdMode > 0.0d0) then
          massDistributionCGMCold_ =>   node                     %massDistribution(componentTypeCGMCold,massTypeGaseous)
          densityGas                =  +densityGas                                                                       &
            &                          +fractionColdMode                                                                 &
            &                          *massDistributionCGMCold_%density          (coordinates                         )
          !![
          <objectDestructor name="massDistributionCGMCold_"/>
          !!]
       end if
       ! Check if we have a non-zero gas density.
       if (densityGas > densityGasMinimum) then
          ! Compute the accretion rate.
          rateMassAccretionCGM=max(                                                                                                                         &
               &                   +self%bondiHoyleAccretionEnhancementCGM                                                                              &
               &                   *Bondi_Hoyle_Lyttleton_Accretion_Rate(massBlackHole,densityGas,velocityRelative,temperatureCGMHot ,radiusAccretion), &
               &                   +0.0d0                                                                                                               &
               &                  )
          ! Limit the accretion rate to the total mass of the CGM, divided by the sound crossing time.
          rateAccretionMaximum=max(                                              &
               &                   +CGM%mass()                                   &
               &                   /(                                            &
               &                     +CGM%outerRadius()                          &
               &                     /Ideal_Gas_Sound_Speed(temperatureCGMHot)   &
               &                     *MpcPerKmPerSToGyr                          &
               &                    )                                          , &
               &                   +0.0d0                                        &
               &                  )
          rateMassAccretionCGM=min(rateMassAccretionCGM,rateAccretionMaximum)
       else
          ! No gas density, so zero accretion rate.
          rateMassAccretionCGM=0.0d0
       end if
       ! Limit the total accretion rate to the Eddington limit, with the radiative efficiency evaluated at the limited total
       ! rate. Each component is scaled down by the same factor, so that the components keep their proportions.
       rateAccretionTotal=+rateMassAccretionSpheroid           &
            &             +rateMassAccretionCGM                &
            &             +rateMassAccretionNuclearStarCluster
       if (rateAccretionTotal > 0.0d0) then
          rateAccretionLimited=self%rateEddingtonLimited(blackHole,rateAccretionTotal)
          if (rateAccretionLimited < rateAccretionTotal) then
             fractionLimited                    =+rateAccretionLimited                &
                  &                              /rateAccretionTotal
             rateMassAccretionSpheroid          =+rateMassAccretionSpheroid           &
                  &                              *fractionLimited
             rateMassAccretionCGM               =+rateMassAccretionCGM                &
                  &                              *fractionLimited
             rateMassAccretionNuclearStarCluster=+rateMassAccretionNuclearStarCluster &
                  &                              *fractionLimited
          end if
       end if
       !![
       <objectDestructor name="massDistributionSpheroid_"          />
       <objectDestructor name="massDistributionCGMHot_"            />
       <objectDestructor name="massDistributionNuclearStarCluster_"/>
       <objectDestructor name="kinematicsDistribution_"            />
       !!]
    else
       rateMassAccretionSpheroid          =0.0d0
       rateMassAccretionCGM               =0.0d0
       rateMassAccretionNuclearStarCluster=0.0d0
    end if
    return
  end subroutine standardRateAccretion

  double precision function standardRateEddingtonLimited(self,blackHole,rateAccretion) result(rateAccretionLimited)
    !!{RST
    Limit the total accretion rate, :math:`\dot{M}_0`, onto a black hole such that the resulting luminosity,
    :math:`\epsilon(\dot{M}) \dot{M} \mathrm{c}^2`, does not exceed the Eddington luminosity, with the radiative efficiency,
    :math:`\epsilon`, evaluated at the limited rate. If the luminosity at :math:`\dot{M}_0` exceeds the Eddington luminosity
    the limited rate is a solution of :math:`f(\dot{M}) \equiv \epsilon(\dot{M}) \dot{M} - \dot{M}_\mathrm{Eddington} = 0`
    with :math:`\dot{M} < \dot{M}_0`. Where :math:`\epsilon(\dot{M}) \dot{M}` is not monotonic in :math:`\dot{M}` there may be
    several such solutions, and the largest is sought: it is the rate reached by reducing the accretion rate from
    :math:`\dot{M}_0` until the luminosity first falls to the Eddington luminosity.

    The solution is approached from above. From the current upper rate, :math:`\dot{M}_\mathrm{u}` (at which
    :math:`f>0`), the fixed-point step :math:`\dot{M}_\mathrm{Eddington}/\epsilon(\dot{M}_\mathrm{u})` is taken. A solution
    can lie between that step and :math:`\dot{M}_\mathrm{u}` only if :math:`\epsilon` is lower there than at
    :math:`\dot{M}_\mathrm{u}`, so where :math:`\epsilon` does not increase with :math:`\dot{M}` the step cannot pass the
    largest solution. Once two rates above the solution are known, the step is instead the secant step through them, if that
    reaches further (by at most a factor ``factorStepMaximum``), which accelerates convergence where the fixed-point
    iteration converges slowly. If a step that spans more than a factor ``factorStepMaximum`` either lands where
    :math:`\epsilon` is lower than at :math:`\dot{M}_\mathrm{u}`, or is a secant step beyond the fixed-point step, the rates
    it passed over are checked in steps of that factor for a point at or below the Eddington luminosity. Once the
    solution is bracketed it is refined by the Illinois variant of the regula falsi (secant) method.

    The largest solution is therefore found unless :math:`\epsilon`, within a single step, falls below its value at both ends of
    that step (that is, has a local minimum inside it) and the step triggers no check. For accretion disk classes with a
    rate-independent :math:`\epsilon` the first step gives the solution, :math:`\dot{M}_\mathrm{Eddington}/\epsilon`, exactly. For
    the :galacticus-class:`accretionDisksSwitched` class, :math:`\epsilon = \epsilon_\mathrm{thin} + (s \epsilon_\mathrm{ADAF} -
    \epsilon_\mathrm{thin}) f_\mathrm{ADAF}`, where the ADAF fraction, :math:`f_\mathrm{ADAF}`, is the sum of a falling and a
    rising logistic function of :math:`\log \dot{M}`, and so has no local maximum, and :math:`s` is the optional scaling of the
    ADAF efficiency (unity, except below the minimum accretion rate for a thin disk, where it falls in proportion to the
    rate). Where :math:`s \epsilon_\mathrm{ADAF} \le \epsilon_\mathrm{thin}` (the ADAF efficiency tied to that of the thin disk,
    or fixed below it), given that the class requires the minimum accretion rate for a thin disk to be below the maximum,
    :math:`\epsilon` therefore has no local minimum where :math:`s` is constant, and the largest solution is found (as confirmed
    by a numerical check of several thousand random configurations of this kind). A fixed ADAF efficiency above that of the thin
    disk instead gives :math:`\epsilon` a minimum in the thin-disk regime, and a single step (or the check of the rates it passed
    over) can then pass over that whole regime and return a smaller solution.
    !!}
    use :: Black_Hole_Fundamentals, only : Black_Hole_Eddington_Accretion_Rate
    use :: Error                  , only : Error_Report
    implicit none
    class           (blackHoleAccretionRateStandard), intent(inout) :: self
    class           (nodeComponentBlackHole        ), intent(inout) :: blackHole
    double precision                                , intent(in   ) :: rateAccretion
    integer                                         , parameter     :: countIterationsMaximum=100
    double precision                                , parameter     :: toleranceRelative     =1.0d-6, factorStepMaximum=2.0d0
    integer                                                         :: countIterations              , sideRetained
    double precision                                                :: rateAccretionEddington       , rateFixedPoint         , &
         &                                                             rateUpper                    , rateLower              , &
         &                                                             ratePrevious                 , rateTrial              , &
         &                                                             rateScan                     , rateSecant             , &
         &                                                             excessUpper                  , excessLower            , &
         &                                                             excessPrevious               , excessTrial            , &
         &                                                             excessScan                   , efficiencyUpper        , &
         &                                                             efficiencyTrial              , efficiencyScan
    logical                                                         :: converged                    , bracketed              , &
         &                                                             previousExists

    rateAccretionLimited=rateAccretion
    if (rateAccretion <= 0.0d0) return
    ! Return the rate unchanged if its luminosity does not exceed the Eddington luminosity. Luminosities are measured by the
    ! excess, f, of ε Ṁ over the Eddington accretion rate.
    rateAccretionEddington=Black_Hole_Eddington_Accretion_Rate(blackHole)
    efficiencyUpper       =self%accretionDisks_%efficiencyRadiative(blackHole,rateAccretion)
    excessUpper           =efficiencyUpper*rateAccretion-rateAccretionEddington
    if (excessUpper <= 0.0d0) return
    ! Descend from the initial rate until the solution is found, or is bracketed.
    rateUpper     =rateAccretion
    ratePrevious  =0.0d0
    excessPrevious=0.0d0
    rateLower     =0.0d0
    excessLower   =0.0d0
    previousExists=.false.
    converged     =.false.
    bracketed     =.false.
    do countIterations=1,countIterationsMaximum
       ! Take the fixed-point step, or the secant step through the two most recent upper rates if that reaches further.
       rateFixedPoint=rateAccretionEddington/efficiencyUpper
       rateTrial     =rateFixedPoint
       if (previousExists .and. excessUpper < excessPrevious) then
          rateSecant=+rateUpper                    &
               &     -excessUpper                  &
               &     *(rateUpper  -ratePrevious  ) &
               &     /(excessUpper-excessPrevious)
          if (rateSecant < rateTrial) rateTrial=max(rateSecant,rateUpper/factorStepMaximum)
       end if
       efficiencyTrial=self%accretionDisks_%efficiencyRadiative(blackHole,rateTrial)
       excessTrial    =efficiencyTrial*rateTrial-rateAccretionEddington
       ! If this step could have passed over a larger solution, check the rates it passed over.
       if     (                                                                     &
            &   (efficiencyTrial < efficiencyUpper .or. rateTrial < rateFixedPoint) &
            &  .and.                                                                &
            &   rateUpper > factorStepMaximum*rateTrial                             &
            & ) then
          rateScan=rateUpper
          do while (rateScan/factorStepMaximum > rateTrial)
             rateScan      =rateScan/factorStepMaximum
             efficiencyScan=self%accretionDisks_%efficiencyRadiative(blackHole,rateScan)
             excessScan    =efficiencyScan*rateScan-rateAccretionEddington
             if (excessScan <= 0.0d0) then
                rateLower  =rateScan
                excessLower=excessScan
                bracketed  =.true.
                exit
             end if
             ratePrevious   =rateUpper
             excessPrevious =excessUpper
             previousExists =.true.
             rateUpper      =rateScan
             excessUpper    =excessScan
             efficiencyUpper=efficiencyScan
          end do
          if (bracketed) exit
       end if
       ! Test for convergence.
       if (abs(excessTrial) <= toleranceRelative*rateAccretionEddington .or. abs(rateTrial-rateUpper) <= toleranceRelative*rateTrial) then
          rateAccretionLimited=rateTrial
          converged           =.true.
          exit
       end if
       if (excessTrial > 0.0d0) then
          ! Still above the solution - continue the descent from this rate.
          ratePrevious   =rateUpper
          excessPrevious =excessUpper
          previousExists =.true.
          rateUpper      =rateTrial
          excessUpper    =excessTrial
          efficiencyUpper=efficiencyTrial
       else
          ! The solution is bracketed.
          rateLower  =rateTrial
          excessLower=excessTrial
          bracketed  =.true.
          exit
       end if
    end do
    ! Refine a bracketed solution using the Illinois variant of the regula falsi method. The excess retained at an end of the
    ! bracket which is kept for two successive steps is halved, which avoids the slow convergence of plain regula falsi.
    if (bracketed) then
       sideRetained=0
       do countIterations=1,countIterationsMaximum
          rateTrial  =+rateUpper                   &
               &      -excessUpper                 &
               &      *(rateUpper  -rateLower  )   &
               &      /(excessUpper-excessLower)
          excessTrial=+self%accretionDisks_%efficiencyRadiative(blackHole,rateTrial) &
               &      *rateTrial                                                     &
               &      -rateAccretionEddington
          if (excessTrial > 0.0d0) then
             rateUpper  =rateTrial
             excessUpper=excessTrial
             if (sideRetained == -1) excessLower=0.5d0*excessLower
             sideRetained=-1
          else
             rateLower  =rateTrial
             excessLower=excessTrial
             if (sideRetained == +1) excessUpper=0.5d0*excessUpper
             sideRetained=+1
          end if
          if (rateUpper-rateLower <= toleranceRelative*rateUpper .or. abs(excessTrial) <= toleranceRelative*rateAccretionEddington) then
             rateAccretionLimited=rateTrial
             converged           =.true.
             exit
          end if
       end do
    end if
    if (.not.converged) call Error_Report('failed to converge on the Eddington-limited accretion rate'//{introspection:location})
    return
  end function standardRateEddingtonLimited

  double precision function standardHotModeFraction(self,node)
    !!{RST
    A simple interpolating function which is used as a measure of the fraction of a halo which is in the hot accretion mode.
    !!}
    use :: Galacticus_Nodes, only : treeNode
    implicit none
    class           (blackHoleAccretionRateStandard), intent(inout) :: self
    type            (treeNode                      ), intent(inout) :: node
    double precision                                , parameter     :: coolingRadiusFractionalTransitionMinimum=0.9d0
    double precision                                , parameter     :: coolingRadiusFractionalTransitionMaximum=1.0d0
    double precision                                                :: coolingRadiusFractional                       , x

    coolingRadiusFractional=+self%coolingRadius_      %      radius(node) &
         &                  /self%darkMatterHaloScale_%radiusVirial(node)
    if      (coolingRadiusFractional < coolingRadiusFractionalTransitionMinimum) then
       standardHotModeFraction=1.0d0
    else if (coolingRadiusFractional > coolingRadiusFractionalTransitionMaximum) then
       standardHotModeFraction=0.0d0
    else
       x=      (coolingRadiusFractional                 -coolingRadiusFractionalTransitionMinimum) &
            & /(coolingRadiusFractionalTransitionMaximum-coolingRadiusFractionalTransitionMinimum)
       standardHotModeFraction=x**2*(2.0d0*x-3.0d0)+1.0d0
    end if
    return
  end function standardHotModeFraction
