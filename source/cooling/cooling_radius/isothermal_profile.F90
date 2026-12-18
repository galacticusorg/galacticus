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
  Implementation of a cooling radius class for isothermal halos, assuming collisional ionization equilibrium such that cooling time scales as inverse density.
  !!}

  use :: Cooling_Times          , only : coolingTimeClass
  use :: Cooling_Times_Available, only : coolingTimeAvailableClass
  use :: Cosmology_Functions    , only : cosmologyFunctions       , cosmologyFunctionsClass

  !![
  <coolingRadius name="coolingRadiusIsothermal" docformat="rst">
   <description>
   A cooling radius class that computes the cooling radius by assuming an isothermal density profile, and a cooling rate proportional to density squared. This implies a cooling time:

   .. math::

      t_\mathrm{cool} \equiv {E\over\dot{E}} \propto \rho(r)^{-1}.

   The cooling radius is then derived using

   .. math::

      \rho(r_\mathrm{cool}) \propto t_\mathrm{available}^{-1}

   which implies

   .. math::

      r_\mathrm{cool} = r_\mathrm{outer} \left( { t_\mathrm{available} \over t_\mathrm{cool,outer}} \right)^{1/2},

   where :math:`r_\mathrm{outer}` is the outer radius of the CGM, and :math:`t_\mathrm{cool,outer}` is the cooling time at that
   radius. The cooling radius is limited to be no larger than :math:`r_\mathrm{outer}`.
   </description>
  </coolingRadius>
  !!]
  type, extends(coolingRadiusCoolingTime) :: coolingRadiusIsothermal
     !!{RST
     Implementation of cooling radius class in which the cooling radius is defined as that radius at which the time available for cooling equals the cooling time.
     !!}
     private
   contains
     final     ::                     isothermalDestructor
     procedure :: radius           => isothermalRadius
     procedure :: radiusGrowthRate => isothermalRadiusGrowthRate
  end type coolingRadiusIsothermal

  interface coolingRadiusIsothermal
     !!{RST
     Constructors for the isothermal cooling radius class.
     !!}
     module procedure isothermalConstructorParameters
     module procedure isothermalConstructorInternal
  end interface coolingRadiusIsothermal

contains

  function isothermalConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the isothermal cooling radius class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (coolingRadiusIsothermal  )                :: self
    type (inputParameters          ), intent(inout) :: parameters
    class(coolingTimeAvailableClass), pointer       :: coolingTimeAvailable_
    class(coolingTimeClass         ), pointer       :: coolingTime_
    class(cosmologyFunctionsClass  ), pointer       :: cosmologyFunctions_

    !![
    <objectBuilder class="cosmologyFunctions"   name="cosmologyFunctions_"   source="parameters"/>
    <objectBuilder class="coolingTimeAvailable" name="coolingTimeAvailable_" source="parameters"/>
    <objectBuilder class="coolingTime"          name="coolingTime_"          source="parameters"/>
    !!]
    self=coolingRadiusIsothermal(cosmologyFunctions_,coolingTimeAvailable_,coolingTime_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"  />
    <objectDestructor name="coolingTimeAvailable_"/>
    <objectDestructor name="coolingTime_"         />
    !!]
    return
  end function isothermalConstructorParameters

  function isothermalConstructorInternal(cosmologyFunctions_,coolingTimeAvailable_,coolingTime_) result(self)
    !!{RST
    Internal constructor for the isothermal cooling radius class.
    !!}
    implicit none
    type (coolingRadiusIsothermal  )                        :: self
    class(cosmologyFunctionsClass  ), intent(in   ), target :: cosmologyFunctions_
    class(coolingTimeAvailableClass), intent(in   ), target :: coolingTimeAvailable_
    class(coolingTimeClass         ), intent(in   ), target :: coolingTime_
    !![
    <constructorAssign variables="*cosmologyFunctions_, *coolingTimeAvailable_, *coolingTime_"/>
    !!]

    ! Initialize the state shared with other cooling time-based classes.
    call self%initialize()
    return
  end function isothermalConstructorInternal

  subroutine isothermalDestructor(self)
    !!{RST
    Destructor for the isothermal cooling radius class.
    !!}
    use :: Events_Hooks, only : calculationResetEvent
    implicit none
    type(coolingRadiusIsothermal), intent(inout) :: self

    !![
    <objectDestructor name="self%coolingTimeAvailable_"/>
    <objectDestructor name="self%coolingTime_"         />
    <objectDestructor name="self%cosmologyFunctions_"  />
    <objectDestructor name="self%radiation"            />
    !!]
    if (calculationResetEvent%isAttached(self,coolingTimeCalculationReset)) call calculationResetEvent%detach(self,coolingTimeCalculationReset)
    return
  end subroutine isothermalDestructor

  double precision function isothermalRadiusGrowthRate(self,node,time)
    !!{RST
    Return the growth rate of the cooling radius. If ``time`` is given, results are computed at that time, and are not memoized (as
    ``node`` may then be a formation node, which shares the unique ID of its host node but not its structure).
    !!}
    use :: Kind_Numbers, only : kind_int8
    implicit none
    class           (coolingRadiusIsothermal), intent(inout)           :: self
    type            (treeNode               ), intent(inout)           :: node
    double precision                         , intent(in   ), optional :: time

    if (present(time)) then
       call self%calculationReset(node,-1_kind_int8)
       isothermalRadiusGrowthRate=isothermalRadiusGrowthRateEvaluate(self,node,time)
       call self%calculationReset(node,-1_kind_int8)
    else
       isothermalRadiusGrowthRate=isothermalRadiusGrowthRateEvaluate(self,node)
    end if
    return
  end function isothermalRadiusGrowthRate

  double precision function isothermalRadiusGrowthRateEvaluate(self,node,time)
    !!{RST
    Returns the cooling radius growth rate (in Mpc/Gyr) in the hot atmosphere.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentCGM
    implicit none
    class           (coolingRadiusIsothermal), intent(inout)           :: self
    type            (treeNode               ), intent(inout)           :: node
    double precision                         , intent(in   ), optional :: time
    class           (nodeComponentCGM       ), pointer                 :: CGM
    double precision                                                   :: radiusCooling, radiusOuter

    ! Check if node differs from previous one for which we performed calculations.
    if (node%uniqueID() /= self%lastUniqueID) call self%calculationReset(node,node%uniqueID())

    ! Check if cooling radius growth rate is already computed.
    if (.not.self%radiusGrowthRateComputed) then
      ! Get the cooling radius.
       radiusCooling =  self%radius     (node,time)
       ! Get the outer radius of the CGM.
       CGM           => node%CGM        (         )
       radiusOuter   =  CGM %outerRadius(         )
       ! Check if cooling radius has reached the outer radius. Also, at the instant of halo formation the time available, and so
       ! the cooling radius, is zero - the growth rate (proportional to the cooling radius divided by the time available) is then
       ! taken to be zero, as the cooling rate (proportional to the square of the cooling radius times its growth rate) tends to
       ! zero there.
       if (radiusCooling >= radiusOuter .or. radiusCooling <= 0.0d0) then
          self%radiusGrowthRateStored=0.0d0
       else
          ! Compute the growth rate of the cooling radius.
          self%radiusGrowthRateStored=+0.5d0                                                           &
               &                      *radiusCooling                                                   &
               &                      *self%coolingTimeAvailable_%timeAvailableIncreaseRate(node,time) &
               &                      /self%coolingTimeAvailable_%timeAvailable            (node,time)
       end if
       ! Flag that cooling radius is now computed.
       self%radiusGrowthRateComputed=.true.
    end if
    ! Return the stored value.
    isothermalRadiusGrowthRateEvaluate=self%radiusGrowthRateStored
    return
  end function isothermalRadiusGrowthRateEvaluate

  double precision function isothermalRadius(self,node,time)
    !!{RST
    Return the cooling radius. If ``time`` is given, results are computed at that time, and are not memoized (as
    ``node`` may then be a formation node, which shares the unique ID of its host node but not its structure).
    !!}
    use :: Kind_Numbers, only : kind_int8
    implicit none
    class           (coolingRadiusIsothermal), intent(inout), target   :: self
    type            (treeNode               ), intent(inout), target   :: node
    double precision                         , intent(in   ), optional :: time

    if (present(time)) then
       call self%calculationReset(node,-1_kind_int8)
       isothermalRadius=isothermalRadiusEvaluate(self,node,time)
       call self%calculationReset(node,-1_kind_int8)
    else
       isothermalRadius=isothermalRadiusEvaluate(self,node)
    end if
    return
  end function isothermalRadius

  double precision function isothermalRadiusEvaluate(self,node,time)
    !!{RST
    Return the cooling radius in the isothermal model.
    !!}
    use :: Abundances_Structure         , only : abundances
    use :: Chemical_Abundances_Structure, only : chemicalAbundances
    use :: Galacticus_Nodes             , only : nodeComponentBasic   , nodeComponentCGM           , treeNode
    use :: Mass_Distributions           , only : massDistributionClass, kinematicsDistributionClass
    use :: Coordinates                  , only : coordinateSpherical  , assignment(=)
    use :: Galactic_Structure_Options   , only : componentTypeCGMHot  , massTypeGaseous
    implicit none
    class           (coolingRadiusIsothermal    ), intent(inout), target   :: self
    type            (treeNode                   ), intent(inout), target   :: node
    double precision                             , intent(in   ), optional :: time
    class           (nodeComponentBasic         )               , pointer  :: basic
    class           (nodeComponentCGM           )               , pointer  :: CGM
    class           (massDistributionClass      )               , pointer  :: massDistribution_
    class           (kinematicsDistributionClass)               , pointer  :: kinematicsDistribution_
    type            (coordinateSpherical        )                          :: coordinates
    double precision                                                       :: coolingTime                   , timeAvailable, &
         &                                                                    density                       , temperature  , &
         &                                                                    radiusOuter
    ! Tolerance (relative to the time available for cooling) within which the cooling time at the outer radius is treated as
    ! equal to the time available. This matches the tolerance used by the coolingRadiusSimple class.
    double precision                             , parameter               :: toleranceRelative      =1.0d-6
    type            (abundances                 )                          :: hotAbundances
    type            (chemicalAbundances         )                          :: chemicalFractions

    ! Check if node differs from previous one for which we performed calculations.
    if (node%uniqueID() /= self%lastUniqueID) call self%calculationReset(node,node%uniqueID())
    ! Check if cooling radius is already computed.
    if (.not.self%radiusComputed) then
       ! Get the time available for cooling in node.
       timeAvailable=self%coolingTimeAvailable_%timeAvailable(node,time)
       ! Get the abundances and chemicals for this node.
       call self%CGMComposition(node,hotAbundances,chemicalFractions)
       ! Set epoch for radiation field.
       basic => node%basic()
       if (present(time)) then
          call self%radiation%timeSet(time        )
       else
          call self%radiation%timeSet(basic%time())
       end if
       ! Get the outer radius of the CGM. This can be smaller than the virial radius (e.g. due to ram pressure stripping), and there
       ! is no gas beyond it.
       CGM         => node%CGM        ()
       radiusOuter =  CGM %outerRadius()
       ! Get the mass distribution.
       massDistribution_       => node             %massDistribution      (componentTypeCGMHot,massTypeGaseous)
       kinematicsDistribution_ => massDistribution_%kinematicsDistribution(                                   )
       ! Compute density, temperature and abundances.
       coordinates=[radiusOuter,0.0d0,0.0d0]
       density    =massDistribution_      %density    (coordinates)
       temperature=kinematicsDistribution_%temperature(coordinates)
       !![
       <objectDestructor name="massDistribution_"      />
       <objectDestructor name="kinematicsDistribution_"/>
       !!]          
       ! Compute the cooling time at the outer radius.
       coolingTime =self                  %coolingTime_%time       (node,temperature,density,hotAbundances,chemicalFractions*density,self%radiation)
       if (coolingTime-timeAvailable <= toleranceRelative*timeAvailable) then
          ! Cooling time available reaches the cooling time at the outer radius, return the outer radius. The time available for
          ! cooling can be limited to the cooling time at the outer radius (see the "coolingEnergyRadiated" node operator), so the
          ! two are then equal up to rounding errors. Any difference within the tolerance is therefore treated as the outer radius
          ! having been reached.
          self%radiusStored=radiusOuter
       else
          ! Cooling radius is between zero and outer radii.
          self%radiusStored=radiusOuter*sqrt(timeAvailable/coolingTime)
       end if
       ! Flag that cooling radius is now computed.
       self%radiusComputed=.true.
    end if
    isothermalRadiusEvaluate=self%radiusStored
    return
  end function isothermalRadiusEvaluate
