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
  Implements a node operator class that implements inflow/outflow of gas from the :term:`CGM` due to cooling/heating.
  !!}

  use :: Cooling_Rates                           , only : coolingRateClass
  use :: Cooling_Infall_Radii                    , only : coolingInfallRadiusClass
  use :: Cooling_Infall_Torques                  , only : coolingInfallTorqueClass
  use :: Cooling_Specific_Angular_Momenta        , only : coolingSpecificAngularMomentumClass
  use :: Circumgalactic_Medium_Heating           , only : circumgalacticMediumHeatingClass
  use :: Dark_Matter_Halo_Scales                 , only : darkMatterHaloScaleClass
  use :: Galactic_Structure_Options              , only : enumerationComponentTypeType
  use :: Circumgalactic_Medium_Outflows_Stripping, only : circumgalacticMediumOutflowStrippingClass
  use :: Cooling_Options                         , only : enumerationCoolingFromType

  !![
  <nodeOperator name="nodeOperatorCGMCoolingHeating" docformat="rst">
   <description>
   A node operator class that drives cooling-driven gas infall from the :term:`CGM` into a galaxy component and, optionally,
   heating-driven gas expulsion. ``component`` selects the destination (disk or spheroid); ``coolingFrom`` specifies whether the
   composition, infall radius and angular momentum of cooling gas are computed from ``currentNode`` or ``formationNode``. Cooling
   rates and angular momenta are supplied by :galacticus-class:`coolingRateClass` and
   :galacticus-class:`coolingSpecificAngularMomentumClass`.

   Any heating of the :term:`CGM` (supplied by a :galacticus-class:`circumgalacticMediumHeatingClass` object, e.g. from an active galactic nucleus) is converted to an equivalent mass rate

   .. math::

      \dot{M}_\mathrm{heating} = \dot{E}_\mathrm{input} / V_\mathrm{virial}^2,

   where :math:`\dot{E}_\mathrm{input}` is the rate of energy input and :math:`V_\mathrm{virial}` is the virial velocity of the halo. This is subtracted from the cooling rate, and the net cooling rate is never allowed to drop below zero.

   If the mass heating rate exceeds the mass cooling rate and ``[excessHeatDrivesOutflow]``\ :math:`=`\ ``false`` then the excess energy is simply not used, and no gas is expelled. Alternatively, if ``[excessHeatDrivesOutflow]``\ :math:`=`\ ``true`` then gas is expelled from the :term:`CGM` at a rate

   .. math::

      \dot{M}_\mathrm{expelled} = \hbox{min}\left( \dot{M}_\mathrm{heating} - \dot{M}_\mathrm{cooling}, \alpha_\mathrm{expel} M_\mathrm{hot}/\tau_\mathrm{dynamical} \right),

   where :math:`\alpha_\mathrm{expel}=`\ ``[rateMaximumExpulsion]`` limits the maximum rate at which mass can be expelled from the
   halo in units of the inverse halo dynamical time. Angular momentum, abundances, and chemicals are removed in proportion to the
   mass. For satellite nodes whose outflows are subject to stripping (see
   :galacticus-class:`circumgalacticMediumOutflowStrippingClass`) the expelled material is instead moved to the stripped
   reservoir.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorCGMCoolingHeating
     !!{RST
     A node operator class that implements inflow/outflow of gas from the :term:`CGM` due to cooling/heating.
     !!}
     private
     class           (coolingRateClass                         ), pointer :: coolingRate_                          => null()
     class           (circumgalacticMediumHeatingClass         ), pointer :: circumgalacticMediumHeating_          => null()
     class           (darkMatterHaloScaleClass                 ), pointer :: darkMatterHaloScale_                  => null()
     class           (circumgalacticMediumOutflowStrippingClass), pointer :: circumgalacticMediumOutflowStripping_ => null()
     class           (coolingInfallRadiusClass                 ), pointer :: coolingInfallRadius_                  => null()
     class           (coolingSpecificAngularMomentumClass      ), pointer :: coolingSpecificAngularMomentum_       => null()
     class           (coolingInfallTorqueClass                 ), pointer :: coolingInfallTorque_                  => null()
     type            (enumerationComponentTypeType             )          :: component
     type            (enumerationCoolingFromType               )          :: coolingFrom
     logical                                                              :: excessHeatDrivesOutflow
     double precision                                                     :: rateMaximumExpulsion
   contains
     final     ::                          cgmCoolingHeatingDestructor
     procedure :: differentialEvolution => cgmCoolingHeatingDifferentialEvolution
  end type nodeOperatorCGMCoolingHeating
  
  interface nodeOperatorCGMCoolingHeating
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorCGMCoolingHeating` node operator class.
     !!}
     module procedure cgmCoolingHeatingConstructorParameters
     module procedure cgmCoolingHeatingConstructorInternal
  end interface nodeOperatorCGMCoolingHeating
  
contains
  
  function cgmCoolingHeatingConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorCGMCoolingHeating` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters          , only : inputParameters
    use :: Galactic_Structure_Options, only : enumerationComponentTypeEncode
    use :: Cooling_Options           , only : enumerationCoolingFromEncode
    implicit none
    type            (nodeOperatorCGMCoolingHeating            )                :: self
    type            (inputParameters                          ), intent(inout) :: parameters
    class           (coolingRateClass                         ), pointer       :: coolingRate_
    class           (circumgalacticMediumHeatingClass         ), pointer       :: circumgalacticMediumHeating_
    class           (darkMatterHaloScaleClass                 ), pointer       :: darkMatterHaloScale_
    class           (circumgalacticMediumOutflowStrippingClass), pointer       :: circumgalacticMediumOutflowStripping_
    class           (coolingInfallRadiusClass                 ), pointer       :: coolingInfallRadius_
    class           (coolingSpecificAngularMomentumClass      ), pointer       :: coolingSpecificAngularMomentum_
    class           (coolingInfallTorqueClass                 ), pointer       :: coolingInfallTorque_
    type            (varying_string                           )                :: component                            , coolingFrom
    logical                                                                    :: excessHeatDrivesOutflow
    double precision                                                           :: rateMaximumExpulsion

    !![
    <inputParameter docformat="rst">
      <name>component</name>
      <source>parameters</source>
      <description>
      The component to which cooling gas should be directed.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>coolingFrom</name>
      <defaultValue>var_str('currentNode')</defaultValue>
      <description>
      Specifies whether the properties of cooling gas should be computed from the ``currentNode`` or the ``formationNode``. This
      selects the node whose hot halo supplies the composition of the cooling gas (its metal and chemical abundances are those of
      that hot halo), and the node from which the infall radius (evaluated at the current time) and the specific angular momentum of
      the cooling gas are computed. The mass cooling rate itself is always that given by the :galacticus-class:`coolingRateClass`
      object for the current node, and the cooled mass, metals, chemicals and angular momentum are always removed from the hot halo of
      the current node.
      </description>
      <source>parameters</source>
      <variable>coolingFrom</variable>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>excessHeatDrivesOutflow</name>
      <defaultValue>.true.</defaultValue>
      <source>parameters</source>
      <description>
      Specifies whether heating of the halo in excess of its cooling rate will drive an outflow from the halo.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>rateMaximumExpulsion</name>
      <defaultValue>1.0d0</defaultValue>
      <description>
      Specifies the maximum rate at which mass can be expelled from the hot halo in units of the inverse halo dynamical time.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="coolingRate"                          name="coolingRate_"                          source="parameters"/>
    <objectBuilder class="coolingInfallRadius"                  name="coolingInfallRadius_"                  source="parameters"/>
    <objectBuilder class="coolingSpecificAngularMomentum"       name="coolingSpecificAngularMomentum_"       source="parameters"/>
    <objectBuilder class="coolingInfallTorque"                  name="coolingInfallTorque_"                  source="parameters"/>
    <objectBuilder class="circumgalacticMediumHeating"          name="circumgalacticMediumHeating_"          source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"                  name="darkMatterHaloScale_"                  source="parameters"/>
    <objectBuilder class="circumgalacticMediumOutflowStripping" name="circumgalacticMediumOutflowStripping_" source="parameters"/>
    !!]
    self=nodeOperatorCGMCoolingHeating(enumerationComponentTypeEncode(char(component),includesPrefix=.false.),enumerationCoolingFromEncode(char(coolingFrom),includesPrefix=.false.),excessHeatDrivesOutflow,rateMaximumExpulsion,coolingRate_,coolingInfallRadius_,coolingSpecificAngularMomentum_,coolingInfallTorque_,circumgalacticMediumHeating_,circumgalacticMediumOutflowStripping_,darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="coolingRate_"                         />
    <objectDestructor name="coolingInfallRadius_"                 />
    <objectDestructor name="coolingSpecificAngularMomentum_"      />
    <objectDestructor name="coolingInfallTorque_"                 />
    <objectDestructor name="circumgalacticMediumHeating_"         />
    <objectDestructor name="darkMatterHaloScale_"                 />
    <objectDestructor name="circumgalacticMediumOutflowStripping_"/>
    !!]
    return
  end function cgmCoolingHeatingConstructorParameters

  function cgmCoolingHeatingConstructorInternal(component,coolingFrom,excessHeatDrivesOutflow,rateMaximumExpulsion,coolingRate_,coolingInfallRadius_,coolingSpecificAngularMomentum_,coolingInfallTorque_,circumgalacticMediumHeating_,circumgalacticMediumOutflowStripping_,darkMatterHaloScale_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorCGMCoolingHeating` node operator class.
    !!}
    use :: Galactic_Structure_Options, only : componentTypeDisk, componentTypeSpheroid, componentTypeNone
    use :: Error                     , only : Error_Report
    implicit none
    type            (nodeOperatorCGMCoolingHeating            )                        :: self
    type            (enumerationComponentTypeType             ), intent(in   )         :: component
    type            (enumerationCoolingFromType               ), intent(in   )         :: coolingFrom
    logical                                                    , intent(in   )         :: excessHeatDrivesOutflow
    double precision                                           , intent(in   )         :: rateMaximumExpulsion
    class           (coolingRateClass                         ), intent(in   ), target :: coolingRate_
    class           (coolingInfallRadiusClass                 ), intent(in   ), target :: coolingInfallRadius_
    class           (coolingSpecificAngularMomentumClass      ), intent(in   ), target :: coolingSpecificAngularMomentum_
    class           (circumgalacticMediumHeatingClass         ), intent(in   ), target :: circumgalacticMediumHeating_
    class           (coolingInfallTorqueClass                 ), intent(in   ), target :: coolingInfallTorque_
    class           (darkMatterHaloScaleClass                 ), intent(in   ), target :: darkMatterHaloScale_
    class           (circumgalacticMediumOutflowStrippingClass), intent(in   ), target :: circumgalacticMediumOutflowStripping_
    !![
    <constructorAssign variables="component, coolingFrom, excessHeatDrivesOutflow, rateMaximumExpulsion, *coolingRate_, *coolingInfallRadius_, *coolingSpecificAngularMomentum_, *coolingInfallTorque_, *circumgalacticMediumHeating_, *circumgalacticMediumOutflowStripping_, *darkMatterHaloScale_"/>
    !!]

    if     (                                                                                                            &
         &   component /= componentTypeNone                                                                             &
         &  .and.                                                                                                       &
         &   component /= componentTypeDisk                                                                             &
         &  .and.                                                                                                       &
         &   component /= componentTypeSpheroid                                                                         &
         & ) call Error_Report("only 'disk' 'spheroid', and 'none' components are supported"//{introspection:location})
    return
  end function cgmCoolingHeatingConstructorInternal

  subroutine cgmCoolingHeatingDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorCGMCoolingHeating` node operator class.
    !!}
    implicit none
    type(nodeOperatorCGMCoolingHeating), intent(inout) :: self

    !![
    <objectDestructor name="self%coolingRate_"                         />
    <objectDestructor name="self%coolingInfallRadius_"                 />
    <objectDestructor name="self%coolingSpecificAngularMomentum_"      />
    <objectDestructor name="self%coolingInfallTorque_"                 />
    <objectDestructor name="self%circumgalacticMediumHeating_"         />
    <objectDestructor name="self%darkMatterHaloScale_"                 />
    <objectDestructor name="self%circumgalacticMediumOutflowStripping_"/>
    !!]
    return
  end subroutine cgmCoolingHeatingDestructor

  subroutine cgmCoolingHeatingDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Perform inflow/outflow of :term:`CGM` gas due to cooling/heating.
    !!}
    use :: Abundances_Structure         , only : abundances            , operator(*)
    use :: Chemical_Abundances_Structure, only : chemicalAbundances
    use :: Cooling_Options              , only : coolingFromCurrentNode, coolingFromFormationNode
    use :: Galacticus_Nodes             , only : nodeComponentCGM      , nodeComponentDisk       , nodeComponentSpheroid, nodeComponentBasic
    use :: Galactic_Structure_Options   , only : componentTypeDisk     , componentTypeSpheroid   , componentTypeNone
    use :: Error                        , only : Error_Report
    use :: Nodes_Formation_Node         , only : nodeFormationRequired
    implicit none
    class           (nodeOperatorCGMCoolingHeating), intent(inout), target  :: self
    type            (treeNode                     ), intent(inout), target  :: node
    logical                                        , intent(inout)          :: interrupt
    procedure       (interruptTask                ), intent(inout), pointer :: functionInterrupt
    integer                                        , intent(in   )          :: propertyType
    type            (treeNode                     )               , pointer :: nodeCooling
    class           (nodeComponentCGM             )               , pointer :: CGM                        , CGMCooling
    class           (nodeComponentDisk            )               , pointer :: disk
    class           (nodeComponentSpheroid        )               , pointer :: spheroid
    class           (nodeComponentBasic           )               , pointer :: basic
    type            (abundances                   )                         :: rateMassAbundancesCooling  , rateMassAbundancesOutflow
    type            (chemicalAbundances           )                         :: rateMassChemicalsCooling   , rateMassChemicalsOutflow
    logical                                                                 :: hasAngularMomentum         , hasOuterRadius            , &
         &                                                                     hasChemicals
    double precision                                                        :: rateMassCooling            , rateMassHeating           , &
         &                                                                     rateAngularMomentumCooling , rateAngularMomentumOutflow, &
         &                                                                     rateMassOutflow            , radiusInfall              , &
         &                                                                     fractionLossAngularMomentum
    !$GLC attributes unused :: propertyType

    ! Ignore cases with unphysical mass.
    CGM => node%CGM()
    if (CGM%mass() <= 0.0d0) return
    ! Find available properties.
    hasAngularMomentum=CGM%angularMomentumIsGettable()
    hasOuterRadius    =CGM%    outerRadiusIsGettable()
    hasChemicals      =CGM%      chemicalsIsGettable()
    ! Ignore cases with unphysical angular momentum or outer radius.
    if     (                                                           &
         &   (hasAngularMomentum .and. CGM%angularMomentum() <= 0.0d0) &
         &  .or.                                                       &
         &   (hasOuterRadius     .and. CGM%    outerRadius() <= 0.0d0) &
         & ) return
    ! Compute the rate of cooling.
    rateMassCooling=+self%coolingRate_                %rate          (node)
    ! Compute the heating rate.
    rateMassHeating=+self%circumgalacticMediumHeating_%heatingRate   (node)    &
         &          /self%darkMatterHaloScale_        %velocityVirial(node)**2
    ! Determine if we have net heating or cooling.
    if (rateMassHeating > rateMassCooling) then
       if (self%excessHeatDrivesOutflow) then
          rateMassOutflow           =min(                                                          &
               &                         +                             rateMassHeating             &
               &                         -                             rateMassCooling           , &
               &                         +self   %                     rateMaximumExpulsion        &
               &                         *CGM                         %mass                (    )  &
               &                         /self   %darkMatterHaloScale_%timescaleDynamical  (node)  &
               &                        )
          ! Get the rate of change of abundances, chemicals, and angular momentum.
          rateMassAbundancesOutflow        =CGM%abundances     ()*(rateMassOutflow/CGM%mass())
          if (hasAngularMomentum) &
               & rateAngularMomentumOutflow=CGM%angularMomentum()*(rateMassOutflow/CGM%mass())
          if (hasChemicals      ) &
               & rateMassChemicalsOutflow  =CGM%chemicals      ()*(rateMassOutflow/CGM%mass())
          call        CGM%           massRate(-rateMassOutflow           )
          call        CGM%     abundancesRate(-rateMassAbundancesOutflow )
          if (hasAngularMomentum) &
               & call CGM%angularMomentumRate(-rateAngularMomentumOutflow)
          if (hasChemicals      ) &
               & call CGM%      chemicalsRate(-rateMassChemicalsOutflow  )
          ! If this node is a satellite and stripped gas is being tracked, move mass and abundances to the stripped reservoir.
          if (.not.self%circumgalacticMediumOutflowStripping_%neverStripped(node)) then
             call CGM%      strippedMassRate(rateMassOutflow          )
             call CGM%strippedAbundancesRate(rateMassAbundancesOutflow)
             call CGM% strippedChemicalsRate(rateMassChemicalsOutflow )
          end if
          ! Trigger an event to allow other processes to respond to this outflow.
          !![
	  <eventHook name="CGMMassEjection">
	    <import>
	      <module name="Galacticus_Nodes" symbols="nodeComponentCGM"/>
	    </import>
	    <interface>
	      class           (nodeComponentCGM), intent(inout) :: CGM
	      double precision                  , intent(in   ) :: rateMassOutflow
	    </interface>
	    <callWith>CGM,rateMassOutflow</callWith>
	  </eventHook>
          !!]
       end if
    else if (rateMassCooling > rateMassHeating) then
       ! Reduce the cooling rate by the heating rate.
       rateMassCooling=max(0.0d0,rateMassCooling-rateMassHeating)
       ! Find the node to use for cooling calculations.
       select case (self%coolingFrom%ID)
       case (coolingFromCurrentNode  %ID)
          nodeCooling => node
       case (coolingFromFormationNode%ID)
          nodeCooling => nodeFormationRequired(node,'[coolingFrom]=formationNode in the [CGMCoolingHeating] node operator')
       case default
          nodeCooling => null()
          call Error_Report('unknown `coolingFrom` - this should not happen'//{introspection:location})
       end select
       CGMCooling => nodeCooling%CGM()
       !! Angular momentum.
       if (hasAngularMomentum) then
          ! Find the infall radius. If cooling is computed from the formation node, the infall radius is that of the formation node,
          ! but at the current time (as for the cooling rate itself, e.g. for the Cole et al. (2000) model).
          select case (self%coolingFrom%ID)
          case (coolingFromFormationNode%ID)
             basic                   =>  node                                      %basic                      (                        )
             radiusInfall            =  +self      %coolingInfallRadius_           %radius                     (nodeCooling,basic%time())
          case default
             radiusInfall            =  +self      %coolingInfallRadius_           %radius                     (node                    )
          end select
          ! Find the fraction of angular momentum lost during infall.
          fractionLossAngularMomentum =  self      %coolingInfallTorque_           %fractionAngularMomentumLoss(node                    )
          ! Calculate cooling rates of other quantities.
          rateAngularMomentumCooling =  +                                               rateMassCooling                                   &
               &                        *self      %coolingSpecificAngularMomentum_%angularMomentumSpecific    (nodeCooling,radiusInfall)
       else
          rateAngularMomentumCooling =  +0.0d0
       end if
       !! Abundances.
       rateMassAbundancesCooling     =  +                                           rateMassCooling                                       &
            &                           *CGMCooling                                %abundances                 (                        ) &
            &                           /CGMCooling                                %mass                       (                        )
       !! Chemicals.
       if (hasChemicals      ) then
          rateMassChemicalsCooling   =   CGMCooling                                %chemicals                  (                        )
          call rateMassChemicalsCooling%scale(                                &
               &                              -               rateMassCooling &
               &                              /CGMCooling%mass           ()   &
               &                             )
       end if
       ! Apply cooling.
       call        CGM     %massRate           (-rateMassCooling                                                                           )
       if (hasAngularMomentum) &
            & call CGM     %angularMomentumRate(-rateAngularMomentumCooling                                                                )
       call        CGM     %abundancesRate     (-rateMassAbundancesCooling                                                                 )
       if (hasChemicals      ) &
            & call CGM     %chemicalsRate      (+rateMassChemicalsCooling                                                                  )
       if      (self%component == componentTypeDisk    ) then
          disk     => node%disk    ()
          call     disk    %massGasRate        (+rateMassCooling                                               ,interrupt,functionInterrupt)
          call     disk    %abundancesGasRate  (+rateMassAbundancesCooling                                     ,interrupt,functionInterrupt)
          if (hasAngularMomentum) &
            & call disk    %angularMomentumRate(+rateAngularMomentumCooling*(1.0d0-fractionLossAngularMomentum),interrupt,functionInterrupt)
       else if (self%component == componentTypeSpheroid) then
          spheroid => node%spheroid()
          call     spheroid%massGasRate        (+rateMassCooling                                               ,interrupt,functionInterrupt)
          call     spheroid%abundancesGasRate  (+rateMassAbundancesCooling                                     ,interrupt,functionInterrupt)
          if (hasAngularMomentum) &
            & call spheroid%angularMomentumRate(+rateAngularMomentumCooling*(1.0d0-fractionLossAngularMomentum),interrupt,functionInterrupt)
       else if (self%component /= componentTypeNone    ) then
          call Error_Report('unexpected component - this should not happen'//{introspection:location})
       end if
       ! Trigger an event to allow other processes to respond to this inflow.
       !![
       <eventHook name="CGMMassInflow">
	 <import>
	   <module name="Galacticus_Nodes" symbols="nodeComponentCGM"/>
	 </import>
	 <interface>
	   class           (nodeComponentCGM), intent(inout) :: CGM
	   double precision                  , intent(in   ) :: rateMassCooling
	 </interface>
	 <callWith>CGM,rateMassCooling</callWith>
       </eventHook>
       !!]
    end if
    return
  end subroutine cgmCoolingHeatingDifferentialEvolution
  
