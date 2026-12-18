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
  Implementation of a cooling radius class for :math:`\beta`-profile halos, assuming collisional ionization equilibrium such that cooling time scales as inverse density.
  !!}

  use :: Cooling_Times          , only : coolingTimeClass
  use :: Cooling_Times_Available, only : coolingTimeAvailableClass
  use :: Cosmology_Functions    , only : cosmologyFunctions       , cosmologyFunctionsClass

  !![
  <coolingRadius name="coolingRadiusBetaProfile" docformat="rst">
   <description>
   A cooling radius class for :math:`\beta`-profile halos. Computes the cooling radius by assuming that the hot gas density profile is a :math:`\beta`-profile (:math:`\rho(r) \propto [r^2+r_\mathrm{c}^2]^{-1}`), and that the cooling rate scales as density squared, :math:`\dot{E}\propto \rho^2`, such that the cooling time scales as inverse density, :math:`t_\mathrm{cool} \propto \rho^{-1}`. Consequently, the cooling radius is given by

   .. math::

      r_\mathrm{cool} = r_\mathrm{outer} \left( \left[ {t_\mathrm{avail} \over t_0} - 1 \right] \left[ {t_\mathrm{outer} \over t_0} - 1 \right]^{-1} \right)^{1/2},

   where :math:`r_\mathrm{outer}` is the outer radius of the :term:`CGM`, and :math:`t_0` and :math:`t_\mathrm{outer}` are the
   cooling times at zero radius and the outer radius respectively.
   </description>
  </coolingRadius>
  !!]
  type, extends(coolingRadiusCoolingTime) :: coolingRadiusBetaProfile
     !!{RST
     Implementation of cooling radius class in which the cooling radius is defined as that radius at which the time available for cooling equals the cooling time.
     !!}
     private
   contains
     !![
     <methods docformat="rst">
       <method description="Compute the time available for cooling, the outer radius of the hot atmosphere, and the cooling times at zero radius and at that outer radius." method="coolingTimes" />
     </methods>
     !!]
     final     ::                     betaProfileDestructor
     procedure :: radius           => betaProfileRadius
     procedure :: radiusGrowthRate => betaProfileRadiusGrowthRate
     procedure :: coolingTimes     => betaProfileCoolingTimes
  end type coolingRadiusBetaProfile

  interface coolingRadiusBetaProfile
     !!{RST
     Constructors for the betaProfile cooling radius class.
     !!}
     module procedure betaProfileConstructorParameters
     module procedure betaProfileConstructorInternal
  end interface coolingRadiusBetaProfile

contains

  function betaProfileConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :math:`\beta`-profile cooling radius class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (coolingRadiusBetaProfile )                :: self
    type (inputParameters          ), intent(inout) :: parameters
    class(coolingTimeAvailableClass), pointer       :: coolingTimeAvailable_
    class(coolingTimeClass         ), pointer       :: coolingTime_
    class(cosmologyFunctionsClass  ), pointer       :: cosmologyFunctions_

    !![
    <objectBuilder class="cosmologyFunctions"   name="cosmologyFunctions_"   source="parameters"/>
    <objectBuilder class="coolingTimeAvailable" name="coolingTimeAvailable_" source="parameters"/>
    <objectBuilder class="coolingTime"          name="coolingTime_"          source="parameters"/>
    !!]
    self=coolingRadiusBetaProfile(cosmologyFunctions_,coolingTimeAvailable_,coolingTime_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"  />
    <objectDestructor name="coolingTimeAvailable_"/>
    <objectDestructor name="coolingTime_"         />
    !!]
    return
  end function betaProfileConstructorParameters

  function betaProfileConstructorInternal(cosmologyFunctions_,coolingTimeAvailable_,coolingTime_) result(self)
    !!{RST
    Internal constructor for the :math:`\beta`-profile cooling radius class.
    !!}
    implicit none
    type (coolingRadiusBetaProfile )                        :: self
    class(cosmologyFunctionsClass  ), intent(in   ), target :: cosmologyFunctions_
    class(coolingTimeAvailableClass), intent(in   ), target :: coolingTimeAvailable_
    class(coolingTimeClass         ), intent(in   ), target :: coolingTime_
    !![
    <constructorAssign variables="*cosmologyFunctions_, *coolingTimeAvailable_, *coolingTime_"/>
    !!]

    ! Initialize the state shared with other cooling time-based classes.
    call self%initialize()
    return
  end function betaProfileConstructorInternal

  subroutine betaProfileDestructor(self)
    !!{RST
    Destructor for the :math:`\beta`-profile cooling radius class.
    !!}
    use :: Events_Hooks, only : calculationResetEvent
    implicit none
    type(coolingRadiusBetaProfile), intent(inout) :: self

    !![
    <objectDestructor name="self%coolingTimeAvailable_"/>
    <objectDestructor name="self%coolingTime_"         />
    <objectDestructor name="self%cosmologyFunctions_"  />
    <objectDestructor name="self%radiation"            />
    !!]
    if (calculationResetEvent%isAttached(self,coolingTimeCalculationReset)) call calculationResetEvent%detach(self,coolingTimeCalculationReset)
    return
  end subroutine betaProfileDestructor

  subroutine betaProfileCoolingTimes(self,node,time,timeAvailable,outerRadius,coolingTimeZero,coolingTimeOuter)
    !!{RST
    Compute the time available for cooling in ``node``, the outer radius of its hot atmosphere, and the cooling times at zero
    radius and at that outer radius (both evaluated at the temperature at the outer radius).
    !!}
    use :: Abundances_Structure         , only : abundances
    use :: Chemical_Abundances_Structure, only : chemicalAbundances
    use :: Galacticus_Nodes             , only : nodeComponentBasic   , nodeComponentCGM           , treeNode
    use :: Mass_Distributions           , only : massDistributionClass, kinematicsDistributionClass
    use :: Coordinates                  , only : coordinateSpherical  , assignment(=)
    use :: Galactic_Structure_Options   , only : componentTypeCGMHot  , massTypeGaseous
    implicit none
    class           (coolingRadiusBetaProfile   ), intent(inout)           :: self
    type            (treeNode                   ), intent(inout)           :: node
    double precision                             , intent(in   ), optional :: time
    double precision                             , intent(  out)           :: timeAvailable          , outerRadius     , &
         &                                                                    coolingTimeZero        , coolingTimeOuter
    class           (nodeComponentBasic         ), pointer                 :: basic
    class           (nodeComponentCGM           ), pointer                 :: CGM
    class           (massDistributionClass      ), pointer                 :: massDistribution_
    class           (kinematicsDistributionClass), pointer                 :: kinematicsDistribution_
    type            (coordinateSpherical        )                          :: coordinates
    double precision                                                       :: densityZero            , densityOuter    , &
         &                                                                    temperature
    type            (abundances                 )                          :: hotAbundances
    type            (chemicalAbundances         )                          :: chemicalFractions

    ! Get the time available for cooling in node.
    timeAvailable=self%coolingTimeAvailable_%timeAvailable(node,time)
    ! Get the abundances and chemicals for this node.
    call self%CGMComposition(node,hotAbundances,chemicalFractions)
    CGM => node%CGM()
    ! Set epoch for radiation field.
    basic => node%basic()
    if (present(time)) then
       call self%radiation%timeSet(time        )
    else
       call self%radiation%timeSet(basic%time())
    end if
    ! Get the outer radius.
    outerRadius=CGM%outerRadius()
    ! Get the mass distribution.
    massDistribution_       => node             %massDistribution      (componentTypeCGMHot,massTypeGaseous)
    kinematicsDistribution_ => massDistribution_%kinematicsDistribution(                                   )
    ! Get the temperature.
    coordinates             =  [outerRadius,0.0d0,0.0d0]
    temperature             =  kinematicsDistribution_       %temperature(coordinates                                                                              )
    ! Compute density and cooling time at outer radius and zero radius.
    densityOuter            =  massDistribution_             %density    (coordinates                                                                              )
    coordinates             =  [0.0d0      ,0.0d0,0.0d0]
    densityZero             =  massDistribution_             %density    (coordinates                                                                              )
    coolingTimeZero         =  self             %coolingTime_%time       (node,temperature,densityZero ,hotAbundances,chemicalFractions*densityZero ,self%radiation)
    coolingTimeOuter        =  self             %coolingTime_%time       (node,temperature,densityOuter,hotAbundances,chemicalFractions*densityOuter,self%radiation)
    !![
    <objectDestructor name="massDistribution_"      />
    <objectDestructor name="kinematicsDistribution_"/>
    !!]          
    return
  end subroutine betaProfileCoolingTimes

  double precision function betaProfileRadiusGrowthRate(self,node,time)
    !!{RST
    Return the growth rate of the cooling radius. If ``time`` is given, results are computed at that time, and are not memoized (as
    ``node`` may then be a formation node, which shares the unique ID of its host node but not its structure).
    !!}
    use :: Kind_Numbers, only : kind_int8
    implicit none
    class           (coolingRadiusBetaProfile), intent(inout)           :: self
    type            (treeNode                ), intent(inout)           :: node
    double precision                          , intent(in   ), optional :: time

    if (present(time)) then
       call self%calculationReset(node,-1_kind_int8)
       betaProfileRadiusGrowthRate=betaProfileRadiusGrowthRateEvaluate(self,node,time)
       call self%calculationReset(node,-1_kind_int8)
    else
       betaProfileRadiusGrowthRate=betaProfileRadiusGrowthRateEvaluate(self,node)
    end if
    return
  end function betaProfileRadiusGrowthRate

  double precision function betaProfileRadiusGrowthRateEvaluate(self,node,time)
    !!{RST
    Returns the cooling radius growth rate (in Mpc/Gyr) in the hot atmosphere.
    !!}
    implicit none
    class           (coolingRadiusBetaProfile), intent(inout)           :: self
    type            (treeNode                ), intent(inout)           :: node
    double precision                          , intent(in   ), optional :: time
    ! Tolerance (relative to the time available for cooling) within which the cooling time at the outer radius is treated as
    ! equal to the time available (see betaProfileRadius).
    double precision                          , parameter               :: toleranceRelative=1.0d-6
    double precision                                                    :: timeAvailable            , outerRadius     , &
         &                                                                 coolingTimeZero          , coolingTimeOuter

    ! Check if node differs from previous one for which we performed calculations.
    if (node%uniqueID() /= self%lastUniqueID) call self%calculationReset(node,node%uniqueID())

    ! Check if cooling radius growth rate is already computed.
    if (.not.self%radiusGrowthRateComputed) then
       ! Get the time available for cooling, the outer radius, and the cooling times at zero and outer radii.
       call self%coolingTimes(node,time,timeAvailable,outerRadius,coolingTimeZero,coolingTimeOuter)
       if     (                                                                    &
            &   coolingTimeOuter-timeAvailable <= toleranceRelative*timeAvailable  &
            &  .or.                                                                &
            &   coolingTimeZero                >=                   timeAvailable  &
            & ) then
          ! Cooling radius is static: it has reached the outer radius (and so is equal to it, see betaProfileRadius), or is
          ! zero. (When the time available exactly equals the cooling time at zero radius, the growth rate of a cooling radius
          ! that is just starting to grow is formally infinite, so is taken to be zero here, avoiding a division by zero.)
          self%radiusGrowthRateStored=0.0d0
       else
          ! Cooling radius is between zero and outer radii.
          self%radiusGrowthRateStored=+0.5d0                                                           &
               &                      *outerRadius                                                     &
               &                      /coolingTimeZero                                                 &
               &                      /sqrt(                                                           &
               &                            +(timeAvailable   /coolingTimeZero-1.0d0)                  &
               &                            *(coolingTimeOuter/coolingTimeZero-1.0d0)                  &
               &                           )                                                           &
               &                      *self%coolingTimeAvailable_%timeAvailableIncreaseRate(node,time)
       end if
       ! Flag that cooling radius is now computed.
       self%radiusGrowthRateComputed=.true.
    end if
    ! Return the stored value.
    betaProfileRadiusGrowthRateEvaluate=self%radiusGrowthRateStored
    return
  end function betaProfileRadiusGrowthRateEvaluate

  double precision function betaProfileRadius(self,node,time)
    !!{RST
    Return the cooling radius. If ``time`` is given, results are computed at that time, and are not memoized (as
    ``node`` may then be a formation node, which shares the unique ID of its host node but not its structure).
    !!}
    use :: Kind_Numbers, only : kind_int8
    implicit none
    class           (coolingRadiusBetaProfile), intent(inout), target   :: self
    type            (treeNode                ), intent(inout), target   :: node
    double precision                          , intent(in   ), optional :: time

    if (present(time)) then
       call self%calculationReset(node,-1_kind_int8)
       betaProfileRadius=betaProfileRadiusEvaluate(self,node,time)
       call self%calculationReset(node,-1_kind_int8)
    else
       betaProfileRadius=betaProfileRadiusEvaluate(self,node)
    end if
    return
  end function betaProfileRadius

  double precision function betaProfileRadiusEvaluate(self,node,time)
    !!{RST
    Return the cooling radius in the :math:`\beta`-profile model.
    !!}
    implicit none
    class           (coolingRadiusBetaProfile), intent(inout), target   :: self
    type            (treeNode                ), intent(inout), target   :: node
    double precision                          , intent(in   ), optional :: time
    ! Tolerance (relative to the time available for cooling) within which the cooling time at the outer radius is treated as
    ! equal to the time available. This matches the tolerance used by the coolingRadiusSimple class.
    double precision                          , parameter               :: toleranceRelative=1.0d-6
    double precision                                                    :: timeAvailable           , outerRadius     , &
         &                                                                 coolingTimeZero         , coolingTimeOuter

    ! Check if node differs from previous one for which we performed calculations.
    if (node%uniqueID() /= self%lastUniqueID) call self%calculationReset(node,node%uniqueID())
    ! Check if cooling radius is already computed.
    if (.not.self%radiusComputed) then
       ! Get the time available for cooling, the outer radius, and the cooling times at zero and outer radii.
       call self%coolingTimes(node,time,timeAvailable,outerRadius,coolingTimeZero,coolingTimeOuter)
       if (coolingTimeOuter-timeAvailable <= toleranceRelative*timeAvailable) then
          ! Cooling time available reaches the cooling time at the outer radius, return the outer radius. The time available for
          ! cooling can be limited to the cooling time at the outer radius once the entire CGM is able to cool (see the
          ! "coolingEnergyRadiated" node operator), so the two are then equal up to rounding errors. Therefore, any difference
          ! within the tolerance is treated as the outer radius having been reached. Otherwise, if the cooling times at zero and
          ! outer radii are also equal (as they are when Compton cooling dominates, such that the cooling time is independent of
          ! density), the expression for the cooling radius below would evaluate to 0/0.
          self%radiusStored=outerRadius
       else if (coolingTimeZero > timeAvailable) then
          ! Gas at zero radius can not cool.
          self%radiusStored=0.0d0
       else
          ! Cooling radius is between zero and outer radii.
          self%radiusStored=+outerRadius                                    &
               &            *sqrt(                                          &
               &                  +(timeAvailable   /coolingTimeZero-1.0d0) &
               &                  /(coolingTimeOuter/coolingTimeZero-1.0d0) &
               &                 )
       end if
       ! Flag that cooling radius is now computed.
       self%radiusComputed=.true.
    end if
    betaProfileRadiusEvaluate=self%radiusStored
    return
  end function betaProfileRadiusEvaluate
