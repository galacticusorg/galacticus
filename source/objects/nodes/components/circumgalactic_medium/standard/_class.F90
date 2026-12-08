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
Contains a module which implements the standard hot halo node component.
!!}

module Node_Component_CGM_Standard
  !!{RST
  Implements the standard hot halo node component.
  !!}
  use :: Chemical_Reaction_Rates                                , only : chemicalReactionRateClass
  use :: Chemical_States                                        , only : chemicalStateClass
  use :: Cosmology_Functions                                    , only : cosmologyFunctionsClass
  use :: Cosmology_Parameters                                   , only : cosmologyParametersClass
  use :: Cooling_Infall_Torques                                 , only : coolingInfallTorqueClass
  use :: Dark_Matter_Halo_Scales                                , only : darkMatterHaloScaleClass
  use :: Circumgalactic_Medium_Mass_Distributions               , only : circumgalacticMediumMassDistributionClass
  use :: Circumgalactic_Medium_Temperature_Profiles             , only : circumgalacticMediumTemperatureProfileClass
  use :: Circumgalactic_Medium_Outflows_Reincorporations        , only : circumgalacticMediumOutflowReincorporationClass
  use :: Circumgalactic_Medium_Outflows_Stripping               , only : circumgalacticMediumOutflowStrippingClass
  use :: Circumgalactic_Medium_Ram_Pressure_Stripping           , only : circumgalacticMediumRamPressureStrippingClass
  use :: Circumgalactic_Medium_Ram_Pressure_Stripping_Timescales, only : circumgalacticMediumRamPressureTimescaleClass
  use :: Kind_Numbers                                           , only : kind_int8
  use :: Radiation_Fields                                       , only : radiationFieldClass
  implicit none
  private
  public :: Node_Component_CGM_Standard_Initialize         , Node_Component_CGM_Standard_Thread_Initialize, &
       &    Node_Component_CGM_Standard_Scale_Set          , Node_Component_CGM_Standard_Post_Step        , &
       &    Node_Component_CGM_Standard_State_Restore      , Node_Component_CGM_Standard_Pre_Evolve       , &
       &    Node_Component_CGM_Standard_Thread_Uninitialize, Node_Component_CGM_Standard_State_Store

  !![
  <component docformat="rst">
   <class>CGM</class>
   <name>standard</name>
   <description>
   The circumgalactic medium of a halo: a hot gaseous atmosphere with mass, abundances, chemical species, and angular momentum, bounded by an outer radius. Separate reservoirs track gas which has been ejected by feedback (``outflowed*``), gas which has been stripped from the halo (``stripped*``), and gas which failed to accrete from the intergalactic medium in the first place (``unaccreted*``). Virtual, deferred-rate properties provide connection points for other components: ``outflowing*`` receives outflows from galactic components, and ``massSink`` removes gas with proportionate angular momentum and elements.
   </description>
   <isDefault>true</isDefault>
   <properties>
    <property>
      <name>isInitialized</name>
      <type>logical</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="false" />
    </property>
    <property>
      <name>mass</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" createIfNeeded="true" isNonNegative="true" />
      <output name="hotHaloMass" unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of gas in the hot halo."/>
    </property>
    <property>
      <name>abundances</name>
      <type>abundances</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" createIfNeeded="true" isNonNegative="true" />
      <output name="hotHaloAbundances" unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of metals in the hot phase of the hot halo."/>
    </property>
    <property>
      <name>chemicals</name>
      <type>chemicalAbundances</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" createIfNeeded="true" isNonNegative="true" />
      <output name="hotHaloChemicals" unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of chemicals in the hot phase of the hot halo."/>
    </property>
    <property>
      <name>angularMomentum</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" createIfNeeded="true" isNonNegative="true" />
      <output name="hotHaloAngularMomentum" unitsInSI="massSolar*megaParsec*kilo" unitsDescription="Msun Mpc km/s" unitsQuantity="solMass Mpc km/s" comment="Angular momentum of gas in the hot halo."/>
    </property>
    <property>
      <name>outflowedMass</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
      <output name="hotHaloOutflowedMass" unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of outflowed gas in the hot halo."/>
    </property>
    <property>
      <name>outflowedAngularMomentum</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
      <output name="hotHaloOutflowedAngularMomentum" unitsInSI="massSolar*megaParsec*kilo" unitsDescription="Msun Mpc km/s" unitsQuantity="solMass Mpc km/s" comment="Angular momentum of outflowed gas in the hot halo."/>
    </property>
    <property>
      <name>outflowedAbundances</name>
      <type>abundances</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
      <output name="hotHaloOutflowedAbundances" unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of metals in the outflowed phase of the hot halo."/>
    </property>
    <property>
      <name>outflowedChemicals</name>
      <type>chemicalAbundances</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
      <output name="hotHaloOutflowedChemicals" unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of chemicals in the outflowed phase of the hot halo."/>
    </property>
    <property>
      <name>outflowingMass</name>
      <attributes isSettable="false" isGettable="false" isEvolvable="true" isDeferred="rate" isVirtual="true" />
      <type>double</type>
      <rank>0</rank>
    </property>
    <property>
      <name>outflowingAngularMomentum</name>
      <attributes isSettable="false" isGettable="false" isEvolvable="true" isDeferred="rate" isVirtual="true" />
      <type>double</type>
      <rank>0</rank>
    </property>
    <property>
      <name>outflowingAbundances</name>
      <attributes isSettable="false" isGettable="false" isEvolvable="true" isDeferred="rate" isVirtual="true" />
      <type>abundances</type>
      <rank>0</rank>
    </property>
    <property>
      <name>unaccretedMass</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" createIfNeeded="true" isNonNegative="true" />
      <output name="hotHaloUnaccretedMass" unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of gas that failed to accrete into the hot halo."/>
    </property>
    <property>
      <name>unaccretedAbundances</name>
      <type>abundances</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" createIfNeeded="true" isNonNegative="true" />
      <output name="hotHaloUnaccretedAbundances" unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of metals that failed to accrete into the hot halo."/>
    </property>
    <property>
      <name>outerRadius</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isDeferred="get" isNonNegative="true" />
      <output name="hotHaloOuterRadius" unitsInSI="megaParsec" unitsDescription="Mpc" unitsQuantity="Mpc" comment="Outer radius of the hot halo."/>
    </property>
    <property>
      <name>strippedMass</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
    </property>
    <property>
      <name>strippedAbundances</name>
      <type>abundances</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
    </property>
    <property>
      <name>strippedChemicals</name>
      <type>chemicalAbundances</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
    </property>
    <property>
      <name>massSink</name>
      <attributes isSettable="false" isGettable="false" isEvolvable="true" isDeferred="rate" isVirtual="true" />
      <type>double</type>
      <rank>0</rank>
    </property>
   </properties>
   <bindings>
     <binding method="massDistribution" isDeferred="true" >
      <interface>
       <type>class(massDistributionClass), pointer</type>
       <rank>0</rank>
       <module>Galactic_Structure_Options, only : enumerationWeightByType, enumerationComponentTypeType, enumerationMassTypeType</module>
       <module>Mass_Distributions        , only : massDistributionClass                                                         </module>
       <self pass="true" intent="inout" />
       <argument>type   (enumerationComponentTypeType), intent(in   ), optional :: componentType</argument>
       <argument>type   (enumerationMassTypeType     ), intent(in   ), optional :: massType     </argument>
       <argument>type   (enumerationWeightByType     ), intent(in   ), optional :: weightBy     </argument>
       <argument>integer                              , intent(in   ), optional :: weightIndex  </argument>
      </interface>
     </binding>
     <binding method="massBaryonic" function="Node_Component_CGM_Standard_Mass_Baryonic"/>
   </bindings>
   <functions>objects/nodes/components/circumgalactic_medium/standard/bound_functions.inc</functions>
  </component>
  !!]

  ! Objects used by this component.
  class(cosmologyFunctionsClass                         ), pointer :: cosmologyFunctions_
  class(darkMatterHaloScaleClass                        ), pointer :: darkMatterHaloScale_
  class(circumgalacticMediumMassDistributionClass       ), pointer :: circumgalacticMediumMassDistribution_
  class(circumgalacticMediumTemperatureProfileClass     ), pointer :: circumgalacticMediumTemperatureProfile_
  class(coolingInfallTorqueClass                        ), pointer :: coolingInfallTorque_
  class(circumgalacticMediumRamPressureStrippingClass   ), pointer :: circumgalacticMediumRamPressureStripping_
  class(circumgalacticMediumRamPressureTimescaleClass   ), pointer :: circumgalacticMediumRamPressureTimescale_
  class(circumgalacticMediumOutflowReincorporationClass ), pointer :: circumgalacticMediumOutflowReincorporation_
  class(circumgalacticMediumOutflowStrippingClass       ), pointer :: circumgalacticMediumOutflowStripping_
  class(chemicalStateClass                              ), pointer :: chemicalState_
  class(cosmologyParametersClass                        ), pointer :: cosmologyParameters_
  !$omp threadprivate(cosmologyFunctions_,darkMatterHaloScale_,circumgalacticMediumMassDistribution_,circumgalacticMediumTemperatureProfile_,chemicalState_,circumgalacticMediumRamPressureStripping_,circumgalacticMediumRamPressureTimescale_,cosmologyParameters_,circumgalacticMediumOutflowReincorporation_,circumgalacticMediumOutflowStripping_,coolingInfallTorque_)

  ! Internal count of abundances and chemicals.
  integer                                                                    :: abundancesCount                                      , chemicalsCount

  ! Radiation structure.
  class           (radiationFieldClass                          ), pointer   :: radiation
  !$omp threadprivate(radiation)

  ! Parameters controlling absolute tolerance scales.
  double precision                                               , parameter :: scaleMassRelative                             =1.0d-3
  double precision                                               , parameter :: scaleRadiusRelative                           =1.0d-1

  ! Procedure pointer to mass distribution function.
  procedure       (Node_Component_CGM_Standard_Mass_Distribution), pointer   :: Node_Component_CGM_Standard_Mass_Distribution_
  
  ! A threadprivate object used to track to which thread events are attached.
  integer                                                                    :: thread
  !$omp threadprivate(thread)

contains

  !![
  <nodeComponentInitializationTask function="Node_Component_CGM_Standard_Initialize"/>
  !!]
  subroutine Node_Component_CGM_Standard_Initialize(parameters)
    !!{RST
    Initializes the standard hot halo component module.
    !!}
    use :: Abundances_Structure            , only : Abundances_Property_Count      , abundances
    use :: Chemical_Abundances_Structure   , only : Chemicals_Property_Count
    use :: Error                           , only : Error_Report
    use :: Galacticus_Nodes                , only : defaultCGMComponent            , nodeComponentCGMStandard
    use :: ISO_Varying_String              , only : var_str                        , varying_string          , char
    use :: Input_Parameters                , only : inputParameter                 , inputParameters
    use :: Node_Component_CGM_Standard_Data, only : fractionBaryonLimitInNodeMerger, outflowReturnOnFormation, starveSatellites, starveSatellitesOutflowed, &
         &                                          angularMomentumAlwaysGrows     , outerRadiusOverVirialRadiusMinimum
    implicit none
    type(inputParameters         ), intent(inout) :: parameters
    type(nodeComponentCGMStandard)                :: CGM
    type(inputParameters         )                :: subParameters

    ! Initialize the module if necessary.
    !$omp critical (Node_Component_CGM_Standard_Initialize)
    if (defaultCGMComponent%standardIsActive()) then

       ! Get numbers of abundance and chemicals properties.
       abundancesCount=Abundances_Property_Count()
       chemicalsCount =Chemicals_Property_Count ()

       ! Find our parameters.
       subParameters=parameters%subParameters('componentCGM')
       ! Determine whether satellite nodes will be starved of gas.
       !![
       <inputParameter docformat="rst">
         <name>starveSatellites</name>
         <defaultValue>.false.</defaultValue>
         <description>
         Specifies whether or not the hot halo should be removed ("starved") when a node becomes a satellite.
         </description>
         <source>subParameters</source>
       </inputParameter>
       !!]

       !![
       <inputParameter docformat="rst">
         <name>starveSatellitesOutflowed</name>
         <defaultValue>.false.</defaultValue>
         <description>
         Specifies whether or not the outflowed hot halo should be removed ("starved") when a node becomes a satellite.
         </description>
         <source>subParameters</source>
       </inputParameter>
       !!]

       ! Determine whether outflowed gas should be restored to the hot reservoir on halo formation events.
       !![
       <inputParameter docformat="rst">
         <name>outflowReturnOnFormation</name>
         <defaultValue>.false.</defaultValue>
         <description>
         Specifies whether or not outflowed gas should be returned to the hot reservoir on halo formation events.
         </description>
         <source>subParameters</source>
       </inputParameter>
       !!]

       ! Determine whether negative angular momentum accretion rates onto the halo should be treated as positive for the purposes
       ! of computing the hot halo angular momentum.
       !![
       <inputParameter docformat="rst">
         <name>angularMomentumAlwaysGrows</name>
         <defaultValue>.false.</defaultValue>
         <description>
         Specifies whether or not negative rates of accretion of angular momentum into the hot halo will be treated as positive for the purposes of computing the hot halo angular momentum.
         </description>
         <source>subParameters</source>
       </inputParameter>
       !!]

       ! Get option controlling limiting of baryon fraction during node mergers.
       !![
       <inputParameter docformat="rst">
         <name>fractionBaryonLimitInNodeMerger</name>
         <defaultValue>.false.</defaultValue>
         <description>
         Controls whether the hot gas content of nodes should be limited to not exceed the universal baryon fraction at node merger events. If set to ``true``, hot gas (and angular momentum, abundances, and chemicals proportionally) will be removed from the merged halo to the unaccreted gas reservoir to limit the baryonic mass to the universal baryon fraction where possible.
         </description>
         <source>subParameters</source>
       </inputParameter>
       !!]
       ! Get the minimum allowed outer radius.
       !![
       <inputParameter docformat="rst">
         <name>outerRadiusOverVirialRadiusMinimum</name>
         <defaultValue>0.1d0</defaultValue>
         <description>
         The minimum outer radius of the hot halo, in units of the virial radius. Ram pressure stripping does not reduce the outer
         radius below this limit. A non-zero limit is needed as, otherwise, the outer radius can become arbitrarily small
         (including below the tolerance of the ODE solver) while the hot halo still contains gas, resulting in a point-like
         concentration of mass.
         </description>
         <minimum inclusive="false">0.0</minimum>
         <maximum>1.0</maximum>
         <source>subParameters</source>
       </inputParameter>
       !!]
       ! Bind the outer radius get function.
       call CGM%                  outerRadiusFunction(Node_Component_CGM_Standard_Outer_Radius              )
       ! Bind outflowing material pipes to the functions that will handle input of outflowing material to the hot halo.
       call CGM%           outflowingMassRateFunction(Node_Component_CGM_Standard_Outflowing_Mass_Rate      )
       call CGM%outflowingAngularMomentumRateFunction(Node_Component_CGM_Standard_Outflowing_Ang_Mom_Rate   )
       call CGM%     outflowingAbundancesRateFunction(Node_Component_CGM_Standard_Outflowing_Abundances_Rate)
       ! Bind the mass distribution function.
       Node_Component_CGM_Standard_Mass_Distribution_ => Node_Component_CGM_Standard_Mass_Distribution
       call CGM%             massDistributionFunction(Node_Component_CGM_Standard_Mass_Distribution_        )
       ! Bind the mass sink function.
       call CGM%                 massSinkRateFunction(Node_Component_CGM_Standard_Mass_Sink                 )
    end if
    !$omp end critical (Node_Component_CGM_Standard_Initialize)
    return
  end subroutine Node_Component_CGM_Standard_Initialize

  !![
  <nodeComponentThreadInitializationTask function="Node_Component_CGM_Standard_Thread_Initialize"/>
  !!]
  subroutine Node_Component_CGM_Standard_Thread_Initialize(parameters)
    !!{RST
    Initializes the tree node hot halo methods module.
    !!}
    use :: Events_Hooks    , only : haloFormationEvent      , postEvolveEvent, openMPThreadBindingAtLevel, dependencyRegEx, &
         &                          dependencyDirectionAfter
    use :: Error           , only : Error_Report
    use :: Galacticus_Nodes, only : defaultCGMComponent
    use :: Input_Parameters, only : inputParameter          , inputParameters
    use :: Radiation_Fields, only : radiationFieldNull
    implicit none
    type(inputParameters), intent(inout) :: parameters
    type(dependencyRegEx), dimension(1)  :: dependencies
    type(inputParameters)                :: subParameters

    ! Check if this implementation is selected. Define the radiation component to include both the CMB and the intergalactic background if it is.
    if (defaultCGMComponent%standardIsActive()) then
       ! Find our parameters.
       subParameters=parameters%subParameters('componentCGM')
       !![
       <objectBuilder class="cosmologyParameters"                        name="cosmologyParameters_"                        source="subParameters"/>
       <objectBuilder class="cosmologyFunctions"                         name="cosmologyFunctions_"                         source="subParameters"/>
       <objectBuilder class="darkMatterHaloScale"                        name="darkMatterHaloScale_"                        source="subParameters"/>
       <objectBuilder class="circumgalacticMediumMassDistribution"       name="circumgalacticMediumMassDistribution_"       source="subParameters"/>
       <objectBuilder class="circumgalacticMediumTemperatureProfile"     name="circumgalacticMediumTemperatureProfile_"     source="subParameters"/>
       <objectBuilder class="coolingInfallTorque"                        name="coolingInfallTorque_"                        source="subParameters"/>
       <objectBuilder class="chemicalState"                              name="chemicalState_"                              source="subParameters"/>
       <objectBuilder class="circumgalacticMediumRamPressureStripping"   name="circumgalacticMediumRamPressureStripping_"   source="subParameters"/>
       <objectBuilder class="circumgalacticMediumRamPressureTimescale"   name="circumgalacticMediumRamPressureTimescale_"   source="subParameters"/>
       <objectBuilder class="circumgalacticMediumOutflowReincorporation" name="circumgalacticMediumOutflowReincorporation_" source="subParameters"/>
       <objectBuilder class="circumgalacticMediumOutflowStripping"       name="circumgalacticMediumOutflowStripping_"       source="subParameters"/>
       !!]
       dependencies(1)=dependencyRegEx(dependencyDirectionAfter,'^remnantStructure:')
       call postEvolveEvent     %attach(thread,postEvolve     ,openMPThreadBindingAtLevel,label='nodeComponentCGMStandard')
       call haloFormationEvent  %attach(thread,haloFormation  ,openMPThreadBindingAtLevel,label='nodeComponentCGMStandard')
       if (parameters%isPresent('radiationFieldIntergalacticBackground')) then
          !![
          <objectBuilder class="radiationField" name="radiation" parameterName="radiationFieldIntergalacticBackground" source="parameters"/>
          !!]
       else
          allocate(radiationFieldNull :: radiation)
          select type (radiation)
          type is (radiationFieldNull)
             !![
	     <referenceConstruct object="radiation" constructor="radiationFieldNull()"/>
             !!]
          end select
       end if
    end if
    return
  end subroutine Node_Component_CGM_Standard_Thread_Initialize

  !![
  <nodeComponentThreadUninitializationTask function="Node_Component_CGM_Standard_Thread_Uninitialize"/>
  !!]
  subroutine Node_Component_CGM_Standard_Thread_Uninitialize()
    !!{RST
    Uninitializes the tree node hot halo methods module.
    !!}
    use :: Events_Hooks    , only : haloFormationEvent , postEvolveEvent
    use :: Galacticus_Nodes, only : defaultCGMComponent
    implicit none

    if (defaultCGMComponent%standardIsActive()) then
       !![
       <objectDestructor name="cosmologyParameters_"                       />
       <objectDestructor name="cosmologyFunctions_"                        />
       <objectDestructor name="darkMatterHaloScale_"                       />
       <objectDestructor name="circumgalacticMediumMassDistribution_"      />
       <objectDestructor name="circumgalacticMediumTemperatureProfile_"    />
       <objectDestructor name="coolingInfallTorque_"                       />
       <objectDestructor name="chemicalState_"                             />
       <objectDestructor name="circumgalacticMediumRamPressureStripping_"  />
       <objectDestructor name="circumgalacticMediumRamPressureTimescale_"  />
       <objectDestructor name="circumgalacticMediumOutflowReincorporation_"/>
       <objectDestructor name="circumgalacticMediumOutflowStripping_"      />
       <objectDestructor name="radiation"                                  />
       !!]
       if (postEvolveEvent   %isAttached(thread,postEvolve   )) call postEvolveEvent   %detach(thread,postEvolve   )
       if (haloFormationEvent%isAttached(thread,haloFormation)) call haloFormationEvent%detach(thread,haloFormation)
    end if
    return
  end subroutine Node_Component_CGM_Standard_Thread_Uninitialize

  double precision function Node_Component_CGM_Standard_Outer_Radius(self)
    !!{RST
    Return the outer radius in the standard hot halo. This is limited to lie between a minimum fraction of the virial radius, and
    the virial radius itself.
    !!}
    use :: Galacticus_Nodes                , only : nodeComponentCGMStandard          , treeNode
    use :: Node_Component_CGM_Standard_Data, only : outerRadiusOverVirialRadiusMinimum
    implicit none
    class           (nodeComponentCGMStandard), intent(inout) :: self
    type            (treeNode                ), pointer       :: selfHost
    double precision                                          :: radiusVirial

    selfHost     => self%host                        (        )
    radiusVirial =  darkMatterHaloScale_%radiusVirial(selfHost)
    Node_Component_CGM_Standard_Outer_Radius=max(                                                     &
         &                                       min(                                                 &
         &                                           self%outerRadiusValue()                        , &
         &                                                                              radiusVirial  &
         &                                          )                                               , &
         &                                           outerRadiusOverVirialRadiusMinimum*radiusVirial  &
         &                                       )
    return
  end function Node_Component_CGM_Standard_Outer_Radius

  !![
  <postStepTask function="Node_Component_CGM_Standard_Post_Step"/>
  !!]
  subroutine Node_Component_CGM_Standard_Post_Step(node,status)
    !!{RST
    Do processing of the node required after evolution.
    !!}
    use :: Abundances_Structure            , only : zeroAbundances
    use :: Chemical_Abundances_Structure   , only : chemicalAbundances                , zeroChemicalAbundances
    use :: Galacticus_Nodes                , only : nodeComponentCGM                  , nodeComponentCGMStandard, treeNode   , defaultCGMComponent
    use :: Interface_GSL                   , only : GSL_Success                       , GSL_Continue            , GSL_Failure
    use :: Node_Component_CGM_Standard_Data, only : outerRadiusOverVirialRadiusMinimum
    implicit none
    type            (treeNode            ), intent(inout), pointer :: node
    integer                               , intent(inout)          :: status
    class           (nodeComponentCGM  )               , pointer   :: CGM
    type            (chemicalAbundances), save                     :: chemicalMasses
    !$omp threadprivate(chemicalMasses)
    integer                                                        :: i
    double precision                                               :: massChemicals     , massChemicalsPositive, &
         &                                                            radiusOuterMinimum

    ! Return immediately if this class is not in use.
    if (.not.defaultCGMComponent%standardIsActive()) return
    ! Limit hot gas mass to be non-negative, and outer radius to be no smaller than its minimum value.
    CGM => node%CGM()
    select type (CGM)
    class is (nodeComponentCGMStandard)
       ! Note that "status" is not set to failure for the outer radius as this change in state of the hot halo does not change any
       ! calculation of differential evolution rates, as those see only the limited outer radius.
       if (CGM%       mass() < 0.0d0) then
          ! A negative mass is an overshoot by some process removing gas from the hot halo. That process removes metals and
          ! chemicals along with the gas, in proportion to their content, so these overshoot together. Reset them to zero
          ! together - the overshoot is then replaced by gas of the composition of the gas which was removed, rather than by
          ! metal-free gas, and no metals are left in a hot halo which contains no gas. Angular momentum is not necessarily
          ! removed in proportion (negative accretion removes it at the specific angular momentum of accreted gas, for example),
          ! but is reset also, as any left in a hot halo containing no gas would be given to the next gas to arrive, with a
          ! spurious specific angular momentum.
          call        CGM%           massSet(                 0.0d0)
          call        CGM%     abundancesSet(        zeroAbundances)
          call        CGM%angularMomentumSet(                 0.0d0)
          if (chemicalsCount > 0) &
               & call CGM%chemicalsSet      (zeroChemicalAbundances)
          ! Mark ODE failure here to force derivatives to be recomputed, as rates may depend on the metals, chemicals, or angular
          ! momentum which were reset.
          status=GSL_Failure
       end if
       ! The stored value of the outer radius must be tested here, as the value returned by "outerRadius()" is already limited. If
       ! the stored value were left below the minimum then the outer radius could not increase in response to gas being returned to
       ! the hot halo until the deficit had been made up.
       radiusOuterMinimum=+outerRadiusOverVirialRadiusMinimum      &
            &             *darkMatterHaloScale_%radiusVirial(node)
       if (CGM%outerRadiusValue() < radiusOuterMinimum) then
          call CGM%outerRadiusSet(radiusOuterMinimum)
          ! Indicate that ODE evolution should continue after this state change.
          if (status == GSL_Success) status=GSL_Continue
       end if
       ! Truncate negative chemical species, keeping total mass of chemicals fixed.
       if (chemicalsCount > 0) then
          massChemicals        =0.0d0
          massChemicalsPositive=0.0d0
          chemicalMasses       =CGM%chemicals()
          do i=1,chemicalsCount
             massChemicals=+massChemicals               &
                  &        +chemicalMasses%abundance(i)
             if (chemicalMasses%abundance(i) < 0.0d0) then
                call chemicalMasses%abundanceSet(i,0.0d0)
             else
                massChemicalsPositive=+massChemicalsPositive       &
                     &                +chemicalMasses%abundance(i)
             end if
          end do
          if (massChemicalsPositive > massChemicals) then
             ! Mark ODE failure here to force derivatives to be recomputed.
             status=GSL_Failure
             if (massChemicalsPositive > 0.0d0) then
                call chemicalMasses%scale(                                  &
                     &                    +max(0.0d0,massChemicals        ) &
                     &                    /          massChemicalsPositive  &
                     &                   )
             else
                call chemicalMasses%reset()
             end if
             call CGM%chemicalsSet(chemicalMasses)
          end if
          if (chemicalMasses%sumOver() > CGM%mass()) then
             ! Ensure total mass of chemicals can not exceed the mass of the hot halo gas.
             call chemicalMasses%scale(                          &
                  &                    +CGM           %mass   () &
                  &                    /chemicalMasses%sumOver() &
                  &                   )
             call CGM%chemicalsSet(chemicalMasses)
             ! Mark ODE failure here to force derivatives to be recomputed.
             status=GSL_Failure
          end if
       end if
    end select
    return
  end subroutine Node_Component_CGM_Standard_Post_Step

  subroutine postEvolve(self,node)
    !!{RST
    Do processing of the node required after evolution.
    !!}
    use :: Abundances_Structure         , only : zeroAbundances
    use :: Chemical_Abundances_Structure, only : zeroChemicalAbundances 
    use :: Galacticus_Nodes             , only : nodeComponentCGM  , nodeComponentCGMStandard, nodeComponentSpin, nodeComponentBasic, &
         &                                       treeNode
    implicit none
    class(*                 ), intent(inout) :: self
    type (treeNode          ), intent(inout) :: node
    type (treeNode          ), pointer       :: nodeParent
    class(nodeComponentBasic), pointer       :: basicParent
    class(nodeComponentCGM  ), pointer       :: CGMParent, CGM
    class(nodeComponentSpin ), pointer       :: spinParent
    !$GLC attributes unused :: self

    ! Process hot gas for satellites.
    if (node%isSatellite()) then
       ! Check if stripped mass is being tracked.
       if (.not.circumgalacticMediumOutflowStripping_%neverStripped(node)) then
          CGM => node%CGM()
          select type (CGM)
          class is (nodeComponentCGMStandard)
             ! Transfer any stripped gas to the host halo.
             nodeParent => node%parent
             do while (nodeParent%isSatellite())
                nodeParent => nodeParent%parent
             end do
             call Node_Component_CGM_Standard_Create(nodeParent)
             basicParent => nodeParent%basic(                 )
             CGMParent   => nodeParent%CGM  (autoCreate=.true.)
             spinParent  => nodeParent%spin (                 )
             call CGMParent%outflowedAngularMomentumSet(                                        &
                  &                                      CGMParent  %outflowedAngularMomentum() &
                  &                                     +CGM        %strippedMass            () &
                  &                                     *spinParent %angularMomentum         () &
                  &                                     /basicParent%mass                    () &
                  &                                    )
             call CGMParent%outflowedMassSet           (                                        &
                  &                                      CGMParent  %outflowedMass           () &
                  &                                     +CGM        %strippedMass            () &
                  &                                    )
             call CGM      %strippedMassSet            (                                        &
                  &                                                  0.0d0                      &
                  &                                    )
             call CGMParent%outflowedAbundancesSet     (                                        &
                  &                                      CGMParent  %outflowedAbundances     () &
                  &                                     +CGM        %strippedAbundances      () &
                  &                                    )
             call CGM      %strippedAbundancesSet      (                                        &
                  &                                                 zeroAbundances              &
                  &                                    )
             call CGMParent%outflowedChemicalsSet      (                                        &
                  &                                      CGMParent  %outflowedChemicals      () &
                  &                                     +CGM        %strippedChemicals       () &
                  &                                    )
             call CGM      %strippedChemicalsSet       (                                        &
                  &                                                  zeroChemicalAbundances     &
                  &                                    )
          end select
       end if
    end if
    return
  end subroutine postEvolve

  subroutine Node_Component_CGM_Standard_Outflowing_Mass_Rate(self,rate,interrupt,interruptProcedure)
    !!{RST
    Accept outflowing gas from a galaxy and deposit it into the outflowed and stripped reservoirs.
    !!}
    use :: Abundances_Structure             , only : abundances
    use :: Chemical_Abundances_Structure    , only : chemicalAbundances
    use :: Chemical_Reaction_Rates_Utilities, only : Chemicals_Mass_To_Density_Conversion
    use :: Galacticus_Nodes                 , only : interruptTask                        , nodeComponentCGM, nodeComponentCGMStandard, nodeComponentBasic, &
         &                                           treeNode
    use :: Numerical_Constants_Atomic       , only : atomicMassHydrogen
    implicit none
    class           (nodeComponentCGM  ), intent(inout)                    :: self
    double precision                    , intent(in   )                    :: rate
    logical                             , intent(inout), optional          :: interrupt
    procedure       (interruptTask     ), intent(inout), optional, pointer :: interruptProcedure
    type            (treeNode          )                         , pointer :: node
    class           (nodeComponentBasic)                         , pointer :: basic
    type            (abundances        ), save                             :: outflowedAbundances
    !$omp threadprivate(outflowedAbundances)
    type            (chemicalAbundances), save                             :: chemicalDensities      , chemicalMassesRates
    !$omp threadprivate(chemicalDensities,chemicalMassesRates)
    double precision                                                       :: fractionOutflowStripped, massToDensityConversion, &
         &                                                                    hydrogenByMass         , numberDensityHydrogen  , &
         &                                                                    temperature
    !$GLC attributes unused :: interrupt, interruptProcedure

    select type (self)
    class is (nodeComponentCGMStandard)
       ! Get the host node.
       node                    => self                                 %host            (    )
       fractionOutflowStripped =  circumgalacticMediumOutflowStripping_%fractionStripped(node)
       ! Funnel the outflow gas into the outflowed and stripped reservoirs in the computed proportions.
       call self% strippedMassRate(rate*       fractionOutflowStripped )
       call self%outflowedMassRate(rate*(1.0d0-fractionOutflowStripped))
       ! If we have a non-zero return rate, compute associated chemical rates.
       if (chemicalsCount > 0 .and. rate /= 0.0d0 .and. self%outflowedMass() > 0.0d0) then
          ! Get required objects.
          basic => node%basic()
          ! Compute coefficient in conversion of mass to density for this node.
          massToDensityConversion=Chemicals_Mass_To_Density_Conversion(self%outerRadius())/3.0d0
          ! Get the abundances of the outflowed material.
          outflowedAbundances    =self%outflowedAbundances()/self%outflowedMass()
          ! Get the hydrogen mass fraction in outflowed gas.
          hydrogenByMass         =outflowedAbundances%hydrogenMassFraction()
          ! Compute the temperature and density of material in the hot halo.
          temperature            =darkMatterHaloScale_%temperatureVirial(node)
          numberDensityHydrogen  =hydrogenByMass*self%outflowedMass()*massToDensityConversion/atomicMassHydrogen
          ! Set the radiation field.
          call radiation%timeSet(basic%time())
          ! Get the chemical densities.
          call chemicalState_%chemicalDensities(chemicalDensities,numberDensityHydrogen,temperature,outflowedAbundances,radiation)
          ! Convert from densities to mass rates. The scaling factor is, algebraically,
          !  rate*hydrogenByMass/numberDensityHydrogen/atomicMassHydrogen,
          ! but substituting the definition of numberDensityHydrogen above shows that both
          ! hydrogenByMass and atomicMassHydrogen cancel exactly, leaving the form used here. Written
          ! in the original form the expression evaluates to 0/0 (raising a floating point exception,
          ! and giving a NaN if exceptions are not trapped) whenever the outflowing gas contains no
          ! hydrogen, since numberDensityHydrogen is then zero. The equivalent form below has no such
          ! removable singularity: self%outflowedMass() is guaranteed non-zero by the enclosing
          ! conditional, and massToDensityConversion is strictly positive for any non-zero outer
          ! radius (it diverges, rather than vanishing, as that radius tends to zero).
          call chemicalDensities  %numberToMass(chemicalMassesRates                              )
          call chemicalMassesRates%scale       (rate/self%outflowedMass()/massToDensityConversion)
          ! Compute the rate at which chemicals are returned to the hot reservoir.
          if (.not.circumgalacticMediumOutflowStripping_%neverStripped(node)) &
               &  call self% strippedChemicalsRate(chemicalMassesRates*       fractionOutflowStripped ,interrupt,interruptProcedure)
          call         self%outflowedChemicalsRate(chemicalMassesRates*(1.0d0-fractionOutflowStripped),interrupt,interruptProcedure)
       end if
    end select
    return
  end subroutine Node_Component_CGM_Standard_Outflowing_Mass_Rate

  subroutine Node_Component_CGM_Standard_Outflowing_Ang_Mom_Rate(self,rate,interrupt,interruptProcedure)
    !!{RST
    Accept outflowing gas angular momentum from a galaxy and deposit it into the outflowed reservoir.
    !!}
    use :: Galacticus_Nodes, only : interruptTask, nodeComponentCGM, nodeComponentCGMStandard, treeNode
    implicit none
    class           (nodeComponentCGM), intent(inout)                    :: self
    double precision                  , intent(in   )                    :: rate
    logical                           , intent(inout), optional          :: interrupt
    procedure       (interruptTask   ), intent(inout), optional, pointer :: interruptProcedure
    type            (treeNode        )                         , pointer :: node
    double precision                                                     :: fractionOutflowStripped, fractionLossAngularMomentum
    !$GLC attributes unused :: interrupt, interruptProcedure

    select type (self)
    class is (nodeComponentCGMStandard)
       ! Get the host node.
       node                        => self                                 %host                       (    )
       fractionOutflowStripped     =  circumgalacticMediumOutflowStripping_%fractionStripped           (node)
       fractionLossAngularMomentum =  coolingInfallTorque_                 %fractionAngularMomentumLoss(node)
       call self%outflowedAngularMomentumRate(                                     &
            &                                 +rate                                &
            &                                 *(1.0d0-fractionOutflowStripped    ) &
            &                                 /(1.0d0-fractionLossAngularMomentum) &
            &                                )
    end select
    return
  end subroutine Node_Component_CGM_Standard_Outflowing_Ang_Mom_Rate

  subroutine Node_Component_CGM_Standard_Outflowing_Abundances_Rate(self,rate,interrupt,interruptProcedure)
    !!{RST
    Accept outflowing gas abundances from a galaxy and deposit them into the outflowed and stripped reservoirs.
    !!}
    use :: Abundances_Structure, only : abundances
    use :: Galacticus_Nodes    , only : interruptTask, nodeComponentCGM, nodeComponentCGMStandard, treeNode
    implicit none
    class           (nodeComponentCGM), intent(inout)                    :: self
    type            (abundances      ), intent(in   )                    :: rate
    logical                           , intent(inout), optional          :: interrupt
    procedure       (interruptTask   ), intent(inout), optional, pointer :: interruptProcedure
    type            (treeNode        )                         , pointer :: node
    double precision                                                     :: fractionOutflowStripped
    !$GLC attributes unused :: interrupt, interruptProcedure

    select type (self)
    class is (nodeComponentCGMStandard)
       ! Get the host node.
       node                    => self                                 %host            (    )
       fractionOutflowStripped =  circumgalacticMediumOutflowStripping_%fractionStripped(node)
       ! Funnel the outflowing abundances into the outflowed and stripped reservoirs in the same proportions as the mass.
       if (.not.circumgalacticMediumOutflowStripping_%neverStripped(node)) &
            & call self% strippedAbundancesRate(rate*       fractionOutflowStripped )
       call        self%outflowedAbundancesRate(rate*(1.0d0-fractionOutflowStripped))
    end select
    return
  end subroutine Node_Component_CGM_Standard_Outflowing_Abundances_Rate

  !![
  <preEvolveTask function="Node_Component_CGM_Standard_Pre_Evolve"/>
  !!]
  subroutine Node_Component_CGM_Standard_Pre_Evolve(node)
    !!{RST
    Ensure the standard hot halo has been initialized.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentCGM, nodeComponentCGMStandard, treeNode, defaultCGMComponent
    implicit none
    type (treeNode        ), intent(inout), pointer :: node
    class(nodeComponentCGM)               , pointer :: CGM

    ! Check if we are the default method.
    if (.not.defaultCGMComponent%standardIsActive()) return
    ! Get the hot halo component.
    CGM => node%CGM()
    ! Check if a standard hot halo component exists.
    select type (CGM)
    class is (nodeComponentCGMStandard)
       ! Initialize the hot halo.
       call Node_Component_CGM_Standard_Initializor(CGM)
    end select
    return
  end subroutine Node_Component_CGM_Standard_Pre_Evolve

  subroutine Node_Component_CGM_Standard_Mass_Sink(self,setValue,interrupt,interruptProcedure)
    !!{RST
    Account for a sink of gaseous material in the standard hot halo hot gas.
    !!}
    use :: Error           , only : Error_Report
    use :: Galacticus_Nodes, only : interruptTask, nodeComponentCGM, nodeComponentCGMStandard
    implicit none
    class           (nodeComponentCGM), intent(inout)                    :: self
    double precision                  , intent(in   )                    :: setValue
    logical                           , intent(inout), optional          :: interrupt
    procedure       (interruptTask   ), intent(inout), optional, pointer :: interruptProcedure

    select type (self)
    class is (nodeComponentCGMStandard)
       ! Trap cases where an attempt is made to add gas via this sink function.
       if (setValue > 0.0d0) call Error_Report('attempt to add mass via sink in hot halo'//{introspection:location})
       ! Proportionally adjust the rates of all components of the hot gas reservoir.
       call Node_Component_CGM_Standard_Hot_Gas_All_Rate(self,setValue,interrupt,interruptProcedure)
    end select
    return
  end subroutine Node_Component_CGM_Standard_Mass_Sink

  subroutine Node_Component_CGM_Standard_Hot_Gas_All_Rate(self,gasMassRate,interrupt,interruptProcedure)
    !!{RST
    Adjusts the rates of all components of the hot gas reservoir under the assumption of uniformly distributed properties (e.g. fully-mixed metals).
    !!}
    use :: Galacticus_Nodes, only : interruptTask, nodeComponentCGMStandard
    implicit none
    class           (nodeComponentCGMStandard), intent(inout)                    :: self
    double precision                          , intent(in   )                    :: gasMassRate
    logical                                   , intent(inout), optional          :: interrupt
    procedure       (interruptTask           ), intent(inout), optional, pointer :: interruptProcedure
    double precision                                                             :: gasMass

    ! Exit immediately for zero rate.
    if (gasMassRate == 0.0d0) return
    ! Get the gas mass present.
    gasMass=self%mass()
    ! If gas is present, adjust the rates.
    if (gasMass > 0.0d0) then
       ! Mass.
       call self%           massRate(                        gasMassRate         ,interrupt,interruptProcedure)
       ! Angular momentum.
       call self%angularMomentumRate(self%angularMomentum()*(gasMassRate/gasMass),interrupt,interruptProcedure)
       ! Metal abundances.
       call self%     abundancesRate(self%abundances     ()*(gasMassRate/gasMass),interrupt,interruptProcedure)
       ! Chemical abundances.
       call self%      chemicalsRate(self%chemicals      ()*(gasMassRate/gasMass),interrupt,interruptProcedure)
    end if
    return
  end subroutine Node_Component_CGM_Standard_Hot_Gas_All_Rate

  !![
  <scaleSetTask function="Node_Component_CGM_Standard_Scale_Set"/>
  !!]
  subroutine Node_Component_CGM_Standard_Scale_Set(node)
    !!{RST
    Set scales for properties of ``node``.
    !!}
    use :: Abundances_Structure         , only : unitAbundances
    use :: Chemical_Abundances_Structure, only : unitChemicalAbundances
    use :: Galacticus_Nodes             , only : nodeComponentBasic     , nodeComponentCGM, nodeComponentCGMStandard, treeNode, &
         &                                       defaultCGMComponent
    implicit none
    type            (treeNode          ), intent(inout), pointer :: node
    class           (nodeComponentCGM  )               , pointer :: CGM
    class           (nodeComponentBasic)               , pointer :: basic
    double precision                                             :: massVirial    , radiusVirial, &
         &                                                          velocityVirial

    ! Check if we are the default method.
    if (.not.defaultCGMComponent%standardIsActive()) return
    ! Get the hot halo component.
    CGM => node%CGM()
    ! Ensure that it is of the standard class.
    select type (CGM)
    class is (nodeComponentCGMStandard)
       ! The the basic component.
       basic => node%basic()
       ! Get virial properties.
       massVirial    =basic%mass()
       radiusVirial  =darkMatterHaloScale_%radiusVirial  (node)
       velocityVirial=darkMatterHaloScale_%velocityVirial(node)
       call    CGM%                    massScale(                        massVirial                            *scaleMassRelative   )
       call    CGM%           outflowedMassScale(                        massVirial                            *scaleMassRelative   )
       call    CGM%          unaccretedMassScale(                        massVirial                            *scaleMassRelative   )
       call    CGM%              abundancesScale(unitAbundances        *(massVirial                            *scaleMassRelative  ))
       call    CGM%    unaccretedAbundancesScale(unitAbundances        *(massVirial                            *scaleMassRelative  ))
       call    CGM%     outflowedAbundancesScale(unitAbundances        *(massVirial                            *scaleMassRelative  ))
       call    CGM%               chemicalsScale(unitChemicalAbundances*(massVirial                            *scaleMassRelative  ))
       call    CGM%      outflowedChemicalsScale(unitChemicalAbundances*(massVirial                            *scaleMassRelative  ))
       call    CGM%         angularMomentumScale(                        massVirial*radiusVirial*velocityVirial*scaleMassRelative   )
       call    CGM%outflowedAngularMomentumScale(                        massVirial*radiusVirial*velocityVirial*scaleMassRelative   )
       call    CGM%             outerRadiusScale(                                   radiusVirial               *scaleRadiusRelative )
       if (.not.circumgalacticMediumOutflowStripping_%neverStripped(node)) then
          call CGM%            strippedMassScale(                        massVirial                            *scaleMassRelative   )
          call CGM%      strippedAbundancesScale(unitAbundances        *(massVirial                            *scaleMassRelative  ))
          call CGM%       strippedChemicalsScale(unitChemicalAbundances*(massVirial                            *scaleMassRelative  ))
       end if
    end select
    return
  end subroutine Node_Component_CGM_Standard_Scale_Set

  subroutine Node_Component_CGM_Standard_Create(node)
    !!{RST
    Creates a hot halo component for ``node``.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentCGM, nodeComponentCGMStandard, treeNode
    implicit none
    type (treeNode        ), intent(inout), pointer :: node
    class(nodeComponentCGM)               , pointer :: CGM

    ! Create the component.
    CGM => node%CGM(autoCreate=.true.)
    ! Initialize.
    select type (CGM)
    class is (nodeComponentCGMStandard)
       call Node_Component_CGM_Standard_Initializor(CGM)
    end select
    return
  end subroutine Node_Component_CGM_Standard_Create

  subroutine Node_Component_CGM_Standard_Initializor(self,timeEnd)
    !!{RST
    Initializes a standard hot halo component.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentCGMStandard, treeNode
    implicit none
    type            (nodeComponentCGMStandard), intent(inout)           :: self
    double precision                          , intent(in   ), optional :: timeEnd
    type            (treeNode                ), pointer                 :: node
    !$GLC attributes unused :: timeEnd
    
    ! Return if already initialized.
    if (self%isInitialized()) return
    ! Get the hosting node.
    node => self%hostNode
    ! Initialize the outer boundary to the virial radius.
    call self%outerRadiusSet(darkMatterHaloScale_%radiusVirial(node))
    ! Record that the spheroid has been initialized.
    call self%isInitializedSet(.true.)
    return
  end subroutine Node_Component_CGM_Standard_Initializor

  subroutine haloFormation(self,node)
    !!{RST
    Updates the hot halo gas distribution at a formation event, if requested.
    !!}
    use :: Abundances_Structure             , only : abundances                          , zeroAbundances
    use :: Chemical_Abundances_Structure    , only : chemicalAbundances                  , zeroChemicalAbundances
    use :: Chemical_Reaction_Rates_Utilities, only : Chemicals_Mass_To_Density_Conversion
    use :: Galacticus_Nodes                 , only : nodeComponentBasic                  , nodeComponentCGM  , nodeComponentCGMStandard, treeNode
    use :: Node_Component_CGM_Standard_Data , only : outflowReturnOnFormation
    use :: Numerical_Constants_Atomic       , only : atomicMassHydrogen
    implicit none
    class           (*                 ), intent(inout) :: self
    type            (treeNode          ), intent(inout) :: node
    class           (nodeComponentBasic), pointer       :: basic
    class           (nodeComponentCGM  ), pointer       :: CGM
    type            (abundances        ), save          :: outflowedAbundances
    type            (chemicalAbundances), save          :: chemicalDensities    , chemicalMasses
    !$omp threadprivate(outflowedAbundances,chemicalDensities,chemicalMasses)
    double precision                                      :: hydrogenByMass       , massToDensityConversion, &
         &                                                   numberDensityHydrogen, temperature
    !$GLC attributes unused :: self

    ! Return immediately if return of outflowed gas on formation events is not requested.
    if (.not.outflowReturnOnFormation) return

    ! Get the hot halo component.
    CGM => node%CGM()
    ! Ensure that it is of unspecified class.
    select type (CGM)
    class is (nodeComponentCGMStandard)

       ! Compute mass of chemicals transferred to the hot halo.
       if (chemicalsCount > 0 .and. CGM%outflowedMass() > 0.0d0) then
          ! Compute coefficient in conversion of mass to density for this node.
          massToDensityConversion=Chemicals_Mass_To_Density_Conversion(CGM%outerRadius())/3.0d0
          ! Get abundance mass fractions of the outflowed material.
          outflowedAbundances= CGM%outflowedAbundances() &
               &              /CGM%outflowedMass      ()
          ! Get the hydrogen mass fraction in outflowed gas.
          hydrogenByMass=outflowedAbundances%hydrogenMassFraction()
          ! Compute the temperature and density of material in the hot halo.
          temperature          =darkMatterHaloScale_%temperatureVirial(node)
          numberDensityHydrogen=hydrogenByMass*CGM%outflowedMass()*massToDensityConversion/atomicMassHydrogen
          ! Set the radiation field.
          basic => node%basic()
          call radiation%timeSet(basic%time())
           ! Get the chemical densities.
          call chemicalState_%chemicalDensities(chemicalDensities,numberDensityHydrogen,temperature,outflowedAbundances,radiation)
          ! Convert from densities to masses.
          call chemicalDensities%numberToMass(chemicalMasses)
          chemicalMasses=chemicalMasses*CGM%outflowedMass()*hydrogenByMass/numberDensityHydrogen/atomicMassHydrogen
          ! Add chemicals to the hot component.
          call CGM%chemicalsSet(                      &
               &                      CGM%chemicals() &
               &                     +chemicalMasses  &
               &                    )
       end if
       ! Transfer mass, angular momentum and abundances.
       call CGM%                    massSet(&
            &                                CGM%         mass           () &
            &                               +CGM%outflowedMass           () &
            &                              )
       call CGM%         angularMomentumSet(                                &
            &                                CGM%         angularMomentum() &
            &                               +CGM%outflowedAngularMomentum() &
            &                              )
       call CGM%              abundancesSet(                                &
            &                                CGM%         abundances     () &
            &                               +CGM%outflowedAbundances     () &
            &                              )
       call CGM%           outflowedMassSet(                                &
            &                                    0.0d0                      &
            &                              )
       call CGM%outflowedAngularMomentumSet(                                &
            &                                    0.0d0                      &
            &                              )
       call CGM%     outflowedAbundancesSet(                                &
            &                                    zeroAbundances             &
            &                              )
       call CGM%      outflowedChemicalsSet(                                &
            &                                    zeroChemicalAbundances     &
            &                              )
    end select

    return
  end subroutine haloFormation

  !![
  <stateStoreTask function="Node_Component_CGM_Standard_State_Store"/>
  !!]
  subroutine Node_Component_CGM_Standard_State_Store(stateFile,gslStateFile,stateOperationID)
    !!{RST
    Store object state,
    !!}
    use            :: Display      , only : displayMessage, verbosityLevelInfo
    use, intrinsic :: ISO_C_Binding, only : c_ptr         , c_size_t
    implicit none
    integer          , intent(in   ) :: stateFile
    integer(c_size_t), intent(in   ) :: stateOperationID
    type   (c_ptr   ), intent(in   ) :: gslStateFile

    call displayMessage('Storing state for: componentCGM -> standard',verbosity=verbosityLevelInfo)
    !![
    <stateStore variables="cosmologyFunctions_ darkMatterHaloScale_ circumgalacticMediumMassDistribution_ circumgalacticMediumTemperatureProfile_ chemicalState_ circumgalacticMediumRamPressureStripping_ circumgalacticMediumRamPressureTimescale_ cosmologyParameters_ circumgalacticMediumOutflowReincorporation_ circumgalacticMediumOutflowStripping_ coolingInfallTorque_"/>
    !!]
    return
  end subroutine Node_Component_CGM_Standard_State_Store

  !![
  <stateRetrieveTask function="Node_Component_CGM_Standard_State_Restore"/>
  !!]
  subroutine Node_Component_CGM_Standard_State_Restore(stateFile,gslStateFile,stateOperationID)
    !!{RST
    Retrieve object state.
    !!}
    use            :: Display      , only : displayMessage, verbosityLevelInfo
    use, intrinsic :: ISO_C_Binding, only : c_ptr         , c_size_t
    implicit none
    integer          , intent(in   ) :: stateFile
    integer(c_size_t), intent(in   ) :: stateOperationID
    type   (c_ptr   ), intent(in   ) :: gslStateFile

    call displayMessage('Retrieving state for: componentCGM -> standard',verbosity=verbosityLevelInfo)
    !![
    <stateRestore variables="cosmologyFunctions_ darkMatterHaloScale_ circumgalacticMediumMassDistribution_ circumgalacticMediumTemperatureProfile_ chemicalState_ circumgalacticMediumRamPressureStripping_ circumgalacticMediumRamPressureTimescale_ cosmologyParameters_ circumgalacticMediumOutflowReincorporation_ circumgalacticMediumOutflowStripping_ coolingInfallTorque_"/>
    !!]
    return
  end subroutine Node_Component_CGM_Standard_State_Restore

  function Node_Component_CGM_Standard_Mass_Distribution(self,componentType,massType,weightBy,weightIndex) result(massDistribution_)
    !!{RST
    Return the mass distribution associated with the hot halo.
    !!}
    use :: Galacticus_Nodes          , only : nodeComponentCGMStandard
    use :: Galactic_Structure_Options, only : enumerationWeightByType , enumerationComponentTypeType, enumerationMassTypeType , massTypeGaseous, &
         &                                    componentTypeCGM
    use :: Mass_Distributions        , only : massDistributionClass   , kinematicsDistributionClass , massDistributionMatches_
    implicit none
    class  (massDistributionClass       ), pointer                 :: massDistribution_
    class  (kinematicsDistributionClass ), pointer                 :: kinematicsDistribution_
    class  (nodeComponentCGMStandard    ), intent(inout)           :: self
    type   (enumerationComponentTypeType), intent(in   ), optional :: componentType
    type   (enumerationMassTypeType     ), intent(in   ), optional :: massType
    type   (enumerationWeightByType     ), intent(in   ), optional :: weightBy
    integer                              , intent(in   ), optional :: weightIndex
    !$GLC attributes unused :: weightIndex

    if (massDistributionMatches_(componentTypeCGM,massTypeGaseous,componentType,massType)) then
       massDistribution_ => circumgalacticMediumMassDistribution_%get(self%hostNode,weightBy,weightIndex)
       if (associated(massDistribution_)) then
          kinematicsDistribution_ => circumgalacticMediumTemperatureProfile_%get(self%hostNode)
          call massDistribution_%setKinematicsDistribution(kinematicsDistribution_)
          !![
          <objectDestructor name="kinematicsDistribution_"/>
          !!]
        end if
    else
       massDistribution_ => null()
    end if
    return
  end function Node_Component_CGM_Standard_Mass_Distribution

end module Node_Component_CGM_Standard
