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
  Implements a node operator class that accumulates an estimate of the energy radiated from the hot halo due to cooling following the model of :cite:t:`benson_galaxy_2010-1`.
  !!}

  use :: Radiation_Fields       , only : radiationFieldCosmicMicrowaveBackground
  use :: Cooling_Functions      , only : coolingFunctionClass
  use :: Cosmology_Functions    , only : cosmologyFunctionsClass
  use :: Chemical_States        , only : chemicalStateClass
  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass
  use :: Cooling_Times          , only : coolingTimeClass

  !![
  <nodeOperator name="nodeOperatorCoolingEnergyRadiated" docformat="rst">
   <description>
   A node operator class that accumulates an estimate of the energy radiated from the hot halo due to cooling following the model
   of :cite:t:`benson_galaxy_2010-1`, :math:`\mathcal{E} = \int \Lambda n_\mathrm{H} N \mathrm{d}t`, where the cooling function,
   :math:`\Lambda`, and hydrogen number density, :math:`n_\mathrm{H}`, are evaluated at the mean density of the notional hot halo
   profile, and :math:`N` is the number of particles in that profile. The time available for cooling (see
   :galacticus-class:`coolingTimeAvailableBensonBower2010`) is then :math:`\mathcal{E}/\dot{\mathcal{E}}`.

   :cite:t:`benson_galaxy_2010-1` limit :math:`\mathcal{E}` such that the radiated energy can not exceed the thermal energy of the
   notional profile (scaled by the ratio of its mean density to its density at the virial radius), i.e. such that the time
   available for cooling can not exceed the time required for the entire halo to cool. A limit motivated by the same reasoning is
   applied here, but formulated to be consistent with the cooling radius classes, which find the cooling radius in the actual hot
   halo profile: after each step :math:`\mathcal{E}` is limited to :math:`t_\mathrm{cool}(r_\mathrm{outer}) \dot{\mathcal{E}}`,
   where :math:`t_\mathrm{cool}(r_\mathrm{outer})` is the cooling time (see :galacticus-class:`coolingTime`) of the hot halo gas
   at the outer radius of the hot halo. Once the entire hot halo is able to cool, therefore, no excess radiated energy accumulates
   which would allow the halo to continue cooling should its cooling time subsequently increase.
   </description>
   <deepCopy>
    <functionClass variables="radiation"/>
   </deepCopy>
   <stateStorable>
    <functionClass variables="radiation"/>
   </stateStorable>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorCoolingEnergyRadiated
     !!{RST
     A node operator class that accumulates an estimate of the energy radiated from the hot halo due to cooling following the model of :cite:t:`benson_galaxy_2010-1`.
     !!}
     private
     class  (cosmologyFunctionsClass                ), pointer :: cosmologyFunctions_  => null()
     class  (coolingFunctionClass                   ), pointer :: coolingFunction_     => null()
     class  (darkMatterHaloScaleClass               ), pointer :: darkMatterHaloScale_ => null()
     class  (chemicalStateClass                     ), pointer :: chemicalState_       => null()
     type   (radiationFieldCosmicMicrowaveBackground), pointer :: radiation            => null()
     class  (coolingTimeClass                       ), pointer :: coolingTime_         => null()
     integer                                                   :: energyRadiatedID
   contains
     final     ::                                  coolingEnergyRadiatedDestructor
     procedure :: differentialEvolutionScales   => coolingEnergyRadiatedDifferentialEvolutionScales
     procedure :: differentialEvolution         => coolingEnergyRadiatedDifferentialEvolution
     procedure :: differentialEvolutionPostStep => coolingEnergyRadiatedDifferentialEvolutionPostStep
     procedure :: galaxiesMerge                 => coolingEnergyRadiatedGalaxiesMerge
     procedure :: nodePromote                   => coolingEnergyRadiatedNodePromote
     procedure :: autoHook                      => coolingEnergyRadiatedAutoHook
  end type nodeOperatorCoolingEnergyRadiated
  
  interface nodeOperatorCoolingEnergyRadiated
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorCoolingEnergyRadiated` node operator class.
     !!}
     module procedure coolingEnergyRadiatedConstructorParameters
     module procedure coolingEnergyRadiatedConstructorInternal
  end interface nodeOperatorCoolingEnergyRadiated
  
contains

  function coolingEnergyRadiatedConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorCoolingEnergyRadiated` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type (nodeOperatorCoolingEnergyRadiated)                :: self
    class(coolingTimeClass                 ), pointer       :: coolingTime_
    type (inputParameters                  ), intent(inout) :: parameters
    class(darkMatterHaloScaleClass         ), pointer       :: darkMatterHaloScale_
    class(cosmologyFunctionsClass          ), pointer       :: cosmologyFunctions_
    class(coolingFunctionClass             ), pointer       :: coolingFunction_
    class(chemicalStateClass               ), pointer       :: chemicalState_

    !![
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    <objectBuilder class="coolingFunction"     name="coolingFunction_"     source="parameters"/>
    <objectBuilder class="cosmologyFunctions"  name="cosmologyFunctions_"  source="parameters"/>
    <objectBuilder class="chemicalState"       name="chemicalState_"       source="parameters"/>
    <objectBuilder class="coolingTime"         name="coolingTime_"         source="parameters"/>
    !!]
     self=nodeOperatorCoolingEnergyRadiated(cosmologyFunctions_,coolingFunction_,chemicalState_,darkMatterHaloScale_,coolingTime_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    <objectDestructor name="coolingFunction_"    />
    <objectDestructor name="cosmologyFunctions_" />
    <objectDestructor name="chemicalState_"      />
    <objectDestructor name="coolingTime_"        />
    !!]
    return
  end function coolingEnergyRadiatedConstructorParameters

  function coolingEnergyRadiatedConstructorInternal(cosmologyFunctions_,coolingFunction_,chemicalState_,darkMatterHaloScale_,coolingTime_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorCoolingEnergyRadiated` node operator class.
    !!}
    implicit none
    type (nodeOperatorCoolingEnergyRadiated)                        :: self
    class(cosmologyFunctionsClass          ), intent(in   ), target :: cosmologyFunctions_
    class(coolingFunctionClass             ), intent(in   ), target :: coolingFunction_
    class(darkMatterHaloScaleClass         ), intent(in   ), target :: darkMatterHaloScale_
    class(chemicalStateClass               ), intent(in   ), target :: chemicalState_
    class(coolingTimeClass                 ), intent(in   ), target :: coolingTime_
    !![
    <constructorAssign variables="*cosmologyFunctions_, *coolingFunction_, *chemicalState_, *darkMatterHaloScale_, *coolingTime_"/>
    !!]

    allocate(self%radiation)
    !![
    <referenceConstruct isResult="yes" owner="self" object="radiation" constructor="radiationFieldCosmicMicrowaveBackground(cosmologyFunctions_)"/>
    <addMetaProperty component="CGM" name="energyRadiatedBensonBower2010" id="self%energyRadiatedID" isEvolvable="yes" isCreator="yes"/>
    !!]
    return
  end function coolingEnergyRadiatedConstructorInternal

  subroutine coolingEnergyRadiatedAutoHook(self)
    !!{RST
    Attach to various event hooks.
    !!}
    use :: Events_Hooks, only : openMPThreadBindingAtLevel, CGMMassEjectionEvent
    implicit none
    class(nodeOperatorCoolingEnergyRadiated), intent(inout) :: self

    call CGMMassEjectionEvent%attach(self,coolingEnergyRadiatedCGMMassEjection,openMPThreadBindingAtLevel,label='coolingEnergyRadiated')
    return
  end subroutine coolingEnergyRadiatedAutoHook

  subroutine coolingEnergyRadiatedDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorCoolingEnergyRadiated` node operator class.
    !!}
    use :: Events_Hooks, only : CGMMassEjectionEvent
    implicit none
    type(nodeOperatorCoolingEnergyRadiated), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyFunctions_" />
    <objectDestructor name="self%coolingFunction_"    />
    <objectDestructor name="self%darkMatterHaloScale_"/>
    <objectDestructor name="self%chemicalState_"      />
    <objectDestructor name="self%radiation"           />
    <objectDestructor name="self%coolingTime_"        />
    !!]
    if (CGMMassEjectionEvent%isAttached(self,coolingEnergyRadiatedCGMMassEjection)) call CGMMassEjectionEvent%detach(self,coolingEnergyRadiatedCGMMassEjection)
    return
  end subroutine coolingEnergyRadiatedDestructor

  subroutine coolingEnergyRadiatedDifferentialEvolutionScales(self,node)
    !!{RST
    Set absolute ODE solver scale for the energy radiated from the hot halo due to cooling following the model of :cite:t:`benson_galaxy_2010-1`.
    !!}
    use :: Galacticus_Nodes                , only : nodeComponentCGM, nodeComponentBasic
    use :: Numerical_Constants_Prefixes    , only : kilo
    use :: Numerical_Constants_Astronomical, only : gigaYear            , massSolar
    use :: Numerical_Constants_Units       , only : ergs
    implicit none
    class           (nodeOperatorCoolingEnergyRadiated), intent(inout) :: self
    type            (treeNode                         ), intent(inout) :: node
    ! The radiated energy is ∫ Λ n N dt, with (Λ n) in units of ergs s⁻¹ and t in units of Gyr. A suitable scale for the thermal
    ! energy of the halo is mv². The following provides the unit conversion needed to put mv² in units of ergs s⁻¹ Gyr.
    double precision                                   , parameter     :: unitEnergyRadiated=+massSolar    &
         &                                                                                   *kilo     **2 &
         &                                                                                   /ergs         &
         &                                                                                   /gigaYear
    double precision                                 , parameter     :: scaleRelative     =+1.0d-3
    class           (nodeComponentCGM               ), pointer       :: CGM
    class           (nodeComponentBasic             ), pointer       :: basic
    double precision                                                 :: massVirial                      , velocityVirial
   
    CGM => node%CGM()
    select type (CGM)
    type is (nodeComponentCGM)
       ! Hot halo does not exist - nothing to do here.
    class default
       basic         => node                      %basic         (    )
       massVirial    =  basic                     %mass          (    )
       velocityVirial=  self %darkMatterHaloScale_%velocityVirial(node)
       call CGM%floatRank0MetaPropertyScale(self%energyRadiatedID,unitEnergyRadiated*massVirial*velocityVirial**2*scaleRelative)
    end select
    return
  end subroutine coolingEnergyRadiatedDifferentialEvolutionScales
  
  subroutine coolingEnergyRadiatedDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Accumulates an estimate of the energy radiated from the hot halo due to cooling following the model of :cite:t:`benson_galaxy_2010-1`.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentCGM
    implicit none
    class    (nodeOperatorCoolingEnergyRadiated), intent(inout), target  :: self
    type     (treeNode                         ), intent(inout), target  :: node
    logical                                     , intent(inout)          :: interrupt
    procedure(interruptTask                    ), intent(inout), pointer :: functionInterrupt
    integer                                     , intent(in   )          :: propertyType
    class    (nodeComponentCGM             )               , pointer     :: CGM
    !$GLC attributes unused :: interrupt, functionInterrupt, propertyType

    CGM => node%CGM()
    select type (CGM)
    type is (nodeComponentCGM)
       ! Hot halo does not exist - nothing to do here.
    class default
       call CGM%floatRank0MetaPropertyRate(self%energyRadiatedID,coolingEnergyRadiatedRate(self,node))
    end select
    return
  end subroutine coolingEnergyRadiatedDifferentialEvolution

  subroutine coolingEnergyRadiatedDifferentialEvolutionPostStep(self,node,status)
    !!{RST
    Limit the energy radiated from the hot halo such that the time available for cooling does not exceed the cooling time of the hot
    halo gas at the outer radius of the hot halo.
    !!}
    use :: Galacticus_Nodes                 , only : nodeComponentCGM                 , nodeComponentBasic
    use :: Abundances_Structure             , only : abundances
    use :: Chemical_Abundances_Structure    , only : chemicalAbundances                   , Chemicals_Property_Count
    use :: Chemical_Reaction_Rates_Utilities, only : Chemicals_Mass_To_Fraction_Conversion
    use :: Mass_Distributions               , only : massDistributionClass                , kinematicsDistributionClass, massDistributionZero
    use :: Coordinates                      , only : coordinateSpherical                  , assignment(=)
    use :: Galactic_Structure_Options       , only : componentTypeCGM                     , massTypeGaseous
    use :: Interface_GSL                    , only : GSL_Failure
    implicit none
    class           (nodeOperatorCoolingEnergyRadiated), intent(inout) :: self
    type            (treeNode                         ), intent(inout) :: node
    integer                                            , intent(inout) :: status
    class           (nodeComponentCGM                 ), pointer       :: CGM
    class           (nodeComponentBasic               ), pointer       :: basic
    class           (massDistributionClass            ), pointer       :: massDistribution_
    class           (kinematicsDistributionClass      ), pointer       :: kinematicsDistribution_
    type            (coordinateSpherical              )                :: coordinates
    type            (abundances                       )                :: abundances_
    type            (chemicalAbundances               )                :: chemicalMasses_        , densityChemicals_
    double precision                                                   :: rate                   , density          , &
         &                                                                temperature            , energyMaximum

    ! Benson & Bower (2010) limit the radiated energy such that it can not exceed the thermal energy of the (notional) hot halo
    ! profile, scaled by the ratio of mean density to that at the virial radius, such that the time available for cooling can not
    ! exceed the time required for the entire halo to cool. Here we apply the same reasoning, but in a form consistent with the
    ! cooling radius classes, which solve for the cooling radius in the actual hot halo profile: since the time available for
    ! cooling is the radiated energy divided by its rate of increase, we limit the radiated energy to the cooling time of the hot
    ! halo gas at the outer radius of the hot halo multiplied by the current rate of increase of the radiated energy. Once the entire
    ! hot halo is able to cool, the radiated energy therefore no longer accumulates an excess which would allow the halo to continue
    ! cooling should its cooling time subsequently increase.
    CGM => node%CGM()
    select type (CGM)
    type is (nodeComponentCGM)
       ! Hot halo does not exist - nothing to do here.
    class default
       if (CGM%mass() <= 0.0d0 .or. CGM%outerRadius() <= 0.0d0) return
       rate=coolingEnergyRadiatedRate(self,node)
       if (rate <= 0.0d0) return
       ! Find the density and temperature of the hot halo gas at the outer radius.
       massDistribution_       => node             %massDistribution      (componentType=componentTypeCGM,massType=massTypeGaseous)
       kinematicsDistribution_ => massDistribution_%kinematicsDistribution(                                                       )
       select type (massDistribution_)
       type is (massDistributionZero)
          ! No mass distribution exists for the hot halo (most likely it is in an unphysical state).
          !![
          <objectDestructor name="massDistribution_"      />
          <objectDestructor name="kinematicsDistribution_"/>
          !!]
          return
       end select
       coordinates=[CGM%outerRadius(),0.0d0,0.0d0]
       density    =massDistribution_      %density    (coordinates)
       temperature=kinematicsDistribution_%temperature(coordinates)
       !![
       <objectDestructor name="massDistribution_"      />
       <objectDestructor name="kinematicsDistribution_"/>
       !!]
       if (density <= 0.0d0 .or. temperature <= 0.0d0) return
       ! Get the composition of the hot halo gas, as is used by the cooling radius classes.
       abundances_=CGM%abundances()
       call abundances_%massToMassFraction(CGM%mass())
       if (Chemicals_Property_Count() > 0) then
          chemicalMasses_=CGM%chemicals()
          call chemicalMasses_  %massToNumber(densityChemicals_                                        )
          call densityChemicals_%scale       (Chemicals_Mass_To_Fraction_Conversion(CGM%mass())*density)
       end if
       ! Find the maximum allowed radiated energy, and limit the radiated energy to this value.
       basic => node%basic()
       call self%radiation%timeSet(basic%time())
       energyMaximum=+self%coolingTime_%time(node,temperature,density,abundances_,densityChemicals_,self%radiation) &
            &        *rate
       if (CGM%floatRank0MetaPropertyGet(self%energyRadiatedID) > energyMaximum) then
          call CGM%floatRank0MetaPropertySet(self%energyRadiatedID,energyMaximum)
          ! The radiated energy determines the time available for cooling, and therefore the cooling rate. Mark ODE failure here
          ! to force derivatives to be recomputed.
          status=GSL_Failure
       end if
    end select
    return
  end subroutine coolingEnergyRadiatedDifferentialEvolutionPostStep

  double precision function coolingEnergyRadiatedRate(self,node) result(rate)
    !!{RST
    Return the rate at which energy is radiated from the hot halo due to cooling following the model of :cite:t:`benson_galaxy_2010-1` (in units of ergs s⁻¹).
    !!}
    use :: Cooling_Benson_Bower_2010, only : coolingBensonBower2010Properties
    implicit none
    class           (nodeOperatorCoolingEnergyRadiated), intent(inout), target :: self
    type            (treeNode                         ), intent(inout), target :: node
    double precision                                                           :: numberDensityHydrogen, coolingFunction, &
         &                                                                        countParticles

    if (coolingBensonBower2010Properties(node,self%coolingFunction_,self%chemicalState_,self%radiation,coolingFunction,numberDensityHydrogen,countParticles)) then
       ! Set the rate. Note that the "cooling function" here is λ(T,Z) = Λ(T,Z) nₕ², where Λ(T,Z) is the usual cooling function and
       ! nₕ is the number density of hydrogen atoms. We want to evaluate the integral ∫ dt Λ(T,Z) nₕ N where N is the total number of
       ! particles in the halo. This can be written as ∫ dt λ(T,Z) nₕ⁻¹ N.
       rate   =+coolingFunction       &
            &  /numberDensityHydrogen &
            &  *countParticles
    else
       rate=0.0d0
    end if
    return
  end function coolingEnergyRadiatedRate

  subroutine coolingEnergyRadiatedNodePromote(self,node)
    !!{RST
    Zero the radiated energy of the hot halo component of nodes about to merge.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentCGM
    implicit none
    class(nodeOperatorCoolingEnergyRadiated), intent(inout) :: self
    type (treeNode                         ), intent(inout) :: node
    class(nodeComponentCGM                 ), pointer       :: CGM, CGMParent

    ! Update the energy radiated to include any energy radiated in the parent node.
    CGM => node%CGM()
    select type (CGM)
    type is (nodeComponentCGM)
       ! Component has not yet been created - therefore we do not need to do anything here.
    class default
       CGMParent => node%parent%CGM(autoCreate=.true.)
       call CGM%floatRank0MetaPropertySet(                                                                    &
            &                                                                          self%energyRadiatedID, &
            &                                 +CGM      %floatRank0MetaPropertyGet(self%energyRadiatedID)     &
            &                                 +CGMParent%floatRank0MetaPropertyGet(self%energyRadiatedID)     &
            &                                )
    end select
    return
  end subroutine coolingEnergyRadiatedNodePromote
  
  subroutine coolingEnergyRadiatedGalaxiesMerge(self,node)
    !!{RST
    Zero the radiated energy of the hot halo component of galaxies about to merge.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentCGM
    implicit none
    class(nodeOperatorCoolingEnergyRadiated), intent(inout) :: self
    type (treeNode                         ), intent(inout) :: node
    class(nodeComponentCGM                 ), pointer       :: CGM

    ! We do not add the energy radiated from this node to that of its parent, as we assume that, on merging, the hot halo gas of
    ! this node is shock heated to the virial temperature of the parent, effectively negating the energy radiated.
    CGM => node%CGM()
    select type (CGM)
    type is (nodeComponentCGM)
       ! Hot halo does not exist - nothing to do here.
    class default
       call CGM%floatRank0MetaPropertySet(                            &
            &                                  self%energyRadiatedID, &
            &                                 +0.0d0                  &
            &                                )
    end select
    return
  end subroutine coolingEnergyRadiatedGalaxiesMerge
  
  subroutine coolingEnergyRadiatedCGMMassEjection(self,CGM,massRate)
    !!{RST
    Respond to mass ejection from the hot halo component.
    !!}
    use :: Error                     , only : Error_Report
    use :: Galacticus_Nodes          , only : nodeComponentBasic   , nodeComponentCGM
    use :: Galactic_Structure_Options, only : massTypeGalactic
    use :: Mass_Distributions        , only : massDistributionClass
    use :: ISO_Varying_String        , only : char
    use :: Function_Classes          , only : functionClass
    implicit none
    class           (*                )    , intent(inout) :: self
    class           (nodeComponentCGM )    , intent(inout) :: CGM
    double precision                       , intent(in   ) :: massRate
    class           (nodeComponentBasic   ), pointer       :: basic
    type            (treeNode             ), pointer       :: node
    class           (massDistributionClass), pointer       :: massDistribution_
    double precision                                       :: massNotional

    select type (self)
    class is (nodeOperatorCoolingEnergyRadiated)
       ! Compute the mass in the notional hot halo.
       node              =>  CGM              %hostNode
       basic             =>  node             %basic           (                         )
       massDistribution_ =>  node             %massDistribution(massType=massTypeGalactic)
       massNotional      =  +CGM              %mass            (                         ) &
            &               +CGM              %outflowedMass   (                         ) &
            &               +massDistribution_%massTotal       (                         )
       !![
       <objectDestructor name="massDistribution_"/>
       !!]
       if (massNotional > 0.0d0) &
            & call CGM%floatRank0MetaPropertyRate(self%energyRadiatedID,-CGM%floatRank0MetaPropertyGet(self%energyRadiatedID)*massRate/massNotional)
    class is (functionClass)
       call Error_Report('object is not of [nodeOperatorCoolingEnergyRadiated] class, but of ['//char(self%objectType())//'] class'//{introspection:location})
    class default
       call Error_Report('object is not of [nodeOperatorCoolingEnergyRadiated] class'//{introspection:location})
    end select
    return
  end subroutine coolingEnergyRadiatedCGMMassEjection
