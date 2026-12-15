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
  Implementation of a simple cooling radius class.
  !!}

  use :: Abundances_Structure         , only : abundances
  use :: Chemical_Abundances_Structure, only : chemicalAbundances
  use :: Cooling_Times                , only : coolingTimeClass
  use :: Cooling_Times_Available      , only : coolingTimeAvailableClass
  use :: Cosmology_Functions          , only : cosmologyFunctions       , cosmologyFunctionsClass
  use :: Root_Finder                  , only : rootFinder

  !![
  <coolingRadius name="coolingRadiusSimple" docformat="rst">
   <description>
   A cooling radius class that computes the cooling radius by seeking the radius at which the time available for cooling (see
   :galacticus-class:`coolingTimeAvailable`) equals the cooling time (see :galacticus-class:`coolingTime`). The growth rate is
   determined consistently based on the slope of the density profile, the density dependence of the cooling function and the rate
   at which the time available for cooling is increasing. This method assumes that the cooling time is a monotonic function of
   radius: if the cooling time decreases with radius at the cooling radius, the cooling radius would shrink as the time available
   for cooling increases, and an error is reported. The CGM mass distribution must provide a kinematics distribution, from
   which the temperature of the gas is found.
   </description>
  </coolingRadius>
  !!]
  type, extends(coolingRadiusCoolingTime) :: coolingRadiusSimple
     !!{RST
     Implementation of cooling radius class in which the cooling radius is defined as that radius at which the time available for cooling equals the cooling time.
     !!}
     private
     type(rootFinder) :: finder
   contains
     final     ::                     simpleDestructor
     procedure :: radius           => simpleRadius
     procedure :: radiusGrowthRate => simpleRadiusGrowthRate
  end type coolingRadiusSimple

  interface coolingRadiusSimple
     !!{RST
     Constructors for the simple cooling radius class.
     !!}
     module procedure simpleConstructorParameters
     module procedure simpleConstructorInternal
  end interface coolingRadiusSimple

  ! Module scope variables used in root finding.
  class           (coolingRadiusSimple), pointer   :: self_
  type            (treeNode           ), pointer   :: node_
  double precision                                 :: coolingTimeAvailable_
  type            (abundances         )            :: abundancesGas_
  type            (chemicalAbundances )            :: fractionsChemical_
  !$omp threadprivate(self_,node_,coolingTimeAvailable_,abundancesGas_,fractionsChemical_)

  ! Tolerances used in root finding.
  double precision                     , parameter :: toleranceAbsolute    =0.0d0, toleranceRelative=1.0d-6

contains

  function simpleConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the simple cooling radius class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (coolingRadiusSimple      )                :: self
    type (inputParameters          ), intent(inout) :: parameters
    class(coolingTimeAvailableClass), pointer       :: coolingTimeAvailable_
    class(coolingTimeClass         ), pointer       :: coolingTime_
    class(cosmologyFunctionsClass  ), pointer       :: cosmologyFunctions_

    !![
    <objectBuilder class="cosmologyFunctions"   name="cosmologyFunctions_"   source="parameters"/>
    <objectBuilder class="coolingTimeAvailable" name="coolingTimeAvailable_" source="parameters"/>
    <objectBuilder class="coolingTime"          name="coolingTime_"          source="parameters"/>
    !!]
    self=coolingRadiusSimple(cosmologyFunctions_,coolingTimeAvailable_,coolingTime_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"  />
    <objectDestructor name="coolingTimeAvailable_"/>
    <objectDestructor name="coolingTime_"         />
    !!]
    return
  end function simpleConstructorParameters

  function simpleConstructorInternal(cosmologyFunctions_,coolingTimeAvailable_,coolingTime_) result(self)
    !!{RST
    Internal constructor for the simple cooling radius class.
    !!}
    implicit none
    type            (coolingRadiusSimple      )                        :: self
    class           (cosmologyFunctionsClass  ), intent(in   ), target :: cosmologyFunctions_
    class           (coolingTimeAvailableClass), intent(in   ), target :: coolingTimeAvailable_
    class           (coolingTimeClass         ), intent(in   ), target :: coolingTime_
    !![
    <constructorAssign variables="*cosmologyFunctions_, *coolingTimeAvailable_, *coolingTime_"/>
    !!]

    ! Initialize the state shared with other cooling time-based classes.
    call self%initialize()
    ! Initialize a root finder.
    self%finder=rootFinder(                                     &
         &                 rootFunction     =coolingRadiusRoot, &
         &                 toleranceAbsolute=toleranceAbsolute, &
         &                 toleranceRelative=toleranceRelative  &
         &                )
    return
  end function simpleConstructorInternal

  subroutine simpleDestructor(self)
    !!{RST
    Destructor for the simple cooling radius class.
    !!}
    use :: Events_Hooks, only : calculationResetEvent
    implicit none
    type(coolingRadiusSimple), intent(inout) :: self

    !![
    <objectDestructor name="self%coolingTimeAvailable_"/>
    <objectDestructor name="self%coolingTime_"         />
    <objectDestructor name="self%cosmologyFunctions_"  />
    <objectDestructor name="self%radiation"            />
    !!]
    if (calculationResetEvent%isAttached(self,coolingTimeCalculationReset)) call calculationResetEvent%detach(self,coolingTimeCalculationReset)
    return
  end subroutine simpleDestructor

  double precision function simpleRadiusGrowthRate(self,node,time)
    !!{RST
    Return the growth rate of the cooling radius. If ``time`` is given, results are computed at that time, and are not memoized (as
    ``node`` may then be a formation node, which shares the unique ID of its host node but not its structure).
    !!}
    use :: Kind_Numbers, only : kind_int8
    implicit none
    class           (coolingRadiusSimple), intent(inout)           :: self
    type            (treeNode           ), intent(inout)           :: node
    double precision                     , intent(in   ), optional :: time

    if (present(time)) then
       call self%calculationReset(node,-1_kind_int8)
       simpleRadiusGrowthRate=simpleRadiusGrowthRateEvaluate(self,node,time)
       call self%calculationReset(node,-1_kind_int8)
    else
       simpleRadiusGrowthRate=simpleRadiusGrowthRateEvaluate(self,node     )
    end if
    return
  end function simpleRadiusGrowthRate

  double precision function simpleRadiusGrowthRateEvaluate(self,node,time)
    !!{RST
    Returns the cooling radius growth rate (in Mpc/Gyr) in the hot atmosphere.
    !!}
    use :: Galacticus_Nodes          , only : nodeComponentBasic   , nodeComponentCGM           , treeNode
    use :: Mass_Distributions        , only : massDistributionClass, kinematicsDistributionClass
    use :: Coordinates               , only : coordinateSpherical  , assignment(=)
    use :: Error                     , only : Error_Report
    use :: Galactic_Structure_Options, only : componentTypeCGMHot  , massTypeGaseous
    implicit none
    class           (coolingRadiusSimple        ), intent(inout)           :: self
    type            (treeNode                   ), intent(inout)           :: node
    double precision                             , intent(in   ), optional :: time
    class           (nodeComponentBasic         ), pointer                 :: basic
    class           (nodeComponentCGM           ), pointer                 :: CGM
    class           (massDistributionClass      ), pointer                 :: massDistribution_
    class           (kinematicsDistributionClass), pointer                 :: kinematicsDistribution_
    type            (coordinateSpherical        )                          :: coordinates
    type            (abundances                 )                          :: abundancesGas
    type            (chemicalAbundances         )                          :: fractionsChemical
    double precision                                                       :: coolingRadius                   , coolingTimeAvailable      , &
         &                                                                    coolingTimeAvailableIncreaseRate, coolingTimeDensityLogSlope, &
         &                                                                    coolingTimeTemperatureLogSlope  , density                   , &
         &                                                                    densityLogSlope                 , outerRadius               , &
         &                                                                    temperature                     , temperatureLogSlope       , &
         &                                                                    slope

    ! Check if node differs from previous one for which we performed calculations.
    if (node%uniqueID() /= self%lastUniqueID) call self%calculationReset(node,node%uniqueID())
    ! Check if cooling radius growth rate is already computed.
    if (.not.self%radiusGrowthRateComputed) then
       ! Flag that cooling radius is now computed.
       self%radiusGrowthRateComputed=.true.
       ! Get node components.
       CGM => node%CGM()
       ! Get the outer radius.
       outerRadius=CGM%outerRadius()
       ! Get the cooling radius.
       coolingRadius=self%radius(node,time)
       ! Check if cooling radius has reached the outer radius.
       if (coolingRadius >= outerRadius) then
          self%radiusGrowthRateStored=0.0d0
       else
          ! Set epoch for radiation field.
          basic => node%basic()
          if (present(time)) then
             call self%radiation%timeSet(time        )
          else
             call self%radiation%timeSet(basic%time())
          end if
          ! Get density and temperature  at the cooling radius, plus their gradients.
          coordinates             =  [coolingRadius,0.0d0,0.0d0]
          massDistribution_       => node                   %massDistribution              (componentTypeCGMHot,massTypeGaseous)
          kinematicsDistribution_ => massDistribution_      %kinematicsDistribution        (                                   )
          if (.not.associated(kinematicsDistribution_)) call Error_Report('the CGM mass distribution has no kinematics distribution, so its temperature is unknown'//{introspection:location})
          density                 =  massDistribution_      %density                       (coordinates                        )
          temperature             =  kinematicsDistribution_%temperature                   (coordinates                        )
          densityLogSlope         =  massDistribution_      %densityGradientRadial         (coordinates,logarithmic=.true.     )
          temperatureLogSlope     =  kinematicsDistribution_%temperatureGradientLogarithmic(coordinates                        )
          !![
          <objectDestructor name="massDistribution_"      />
          <objectDestructor name="kinematicsDistribution_"/>
          !!]
          ! Get the time available for cooling in node and its rate of increase.
          coolingTimeAvailable            =self%coolingTimeAvailable_%timeAvailable            (node,time)
          coolingTimeAvailableIncreaseRate=self%coolingTimeAvailable_%timeAvailableIncreaseRate(node,time)
          ! Get the abundances and chemicals for this node. These are obtained afresh, rather than taken from the module-scope
          ! variables set when the cooling radius was computed, as the cooling radius may have been retrieved from this object's
          ! memoized value, while those variables (shared by all instances on this thread) may since have been set for another node.
          call self%CGMComposition(node,abundancesGas,fractionsChemical)
          ! Get gradients of cooling time with density and temperature.
          coolingTimeDensityLogSlope    =self%coolingTime_%gradientDensityLogarithmic    (node,temperature,density,abundancesGas,fractionsChemical*density,self%radiation)
          coolingTimeTemperatureLogSlope=self%coolingTime_%gradientTemperatureLogarithmic(node,temperature,density,abundancesGas,fractionsChemical*density,self%radiation)
          ! Compute rate at which cooling radius grows.
          if (coolingRadius > 0.0d0) then
             slope                      =+    densityLogSlope*coolingTimeDensityLogSlope     &
                  &                      +temperatureLogSlope*coolingTimeTemperatureLogSlope
             if (slope < 0.0d0) then
                ! The cooling time decreases with radius at the cooling radius. The cooling radius would then shrink as the time
                ! available for cooling increases, giving a negative cooling rate. This class assumes a cooling time which is
                ! monotonic in radius, so this is not supported.
                call Error_Report('the cooling time decreases with radius at the cooling radius - this class requires a cooling time which increases monotonically with radius'//{introspection:location})
             else if (slope == 0.0d0) then
                ! The slope of the cooling radius vs. time available curve can be zero in cases where there are discontinuities in
                ! the cooling function. Catch such behavior here.
                self%radiusGrowthRateStored=0.0d0
             else
                self%radiusGrowthRateStored=+coolingRadius                                   &
                     &                      /coolingTimeAvailable                            &
                     &                      *coolingTimeAvailableIncreaseRate                &
                     &                      /slope
             end if
          else
             self%radiusGrowthRateStored=0.0d0
          end if
       end if
    end if
    ! Return the stored value.
    simpleRadiusGrowthRateEvaluate=self%radiusGrowthRateStored
    return
  end function simpleRadiusGrowthRateEvaluate

  double precision function simpleRadius(self,node,time)
    !!{RST
    Return the cooling radius. If ``time`` is given, results are computed at that time, and are not memoized (as
    ``node`` may then be a formation node, which shares the unique ID of its host node but not its structure).
    !!}
    use :: Kind_Numbers, only : kind_int8
    implicit none
    class           (coolingRadiusSimple), intent(inout), target   :: self
    type            (treeNode           ), intent(inout), target   :: node
    double precision                     , intent(in   ), optional :: time

    if (present(time)) then
       call self%calculationReset(node,-1_kind_int8)
       simpleRadius=simpleRadiusEvaluate(self,node,time)
       call self%calculationReset(node,-1_kind_int8)
    else
       simpleRadius=simpleRadiusEvaluate(self,node)
    end if
    return
  end function simpleRadius

  double precision function simpleRadiusEvaluate(self,node,time)
    !!{RST
    Return the cooling radius in the simple model.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, nodeComponentCGM, treeNode
    implicit none
    class           (coolingRadiusSimple ), intent(inout), target   :: self
    type            (treeNode            ), intent(inout), target   :: node
    double precision                      , intent(in   ), optional :: time
    class           (nodeComponentBasic)  , pointer                 :: basic
    class           (nodeComponentCGM  )  , pointer                 :: CGM
    double precision                      , parameter               :: zeroRadius =0.0d0
    double precision                                                :: outerRadius      , rootZero, &
         &                                                             rootOuter

    ! Check if node differs from previous one for which we performed calculations.
    if (node%uniqueID() /= self%lastUniqueID) call self%calculationReset(node,node%uniqueID())
    ! Check if cooling radius is already computed.
    if (.not.self%radiusComputed) then
       ! Flag that cooling radius is now computed.
       self%radiusComputed=.true.
       ! Get the time available for cooling in node.
       coolingTimeAvailable_=self%coolingTimeAvailable_%timeAvailable(node,time)
       ! Get node components.
       CGM => node%CGM()
       ! Get the abundances and chemicals for this node.
       call self%CGMComposition(node,abundancesGas_,fractionsChemical_)
       ! Set epoch for radiation field.
       basic => node%basic()
       if (present(time)) then
          call self%radiation%timeSet(time        )
       else
          call self%radiation%timeSet(basic%time())
       end if
       ! Set module-scope pointers.
       self_ => self
       node_ => node
       ! Check if cooling time at CGM outer radius is reached. The time available for cooling can be limited to the cooling time at
       ! the outer radius once the entire CGM is able to cool (see the "coolingEnergyRadiated" node operator), so the two are
       ! then equal up to rounding errors. Therefore, any difference within the tolerance of the root finder is treated as the outer
       ! radius having been reached. Otherwise, if the cooling time is independent of radius (as it is when Compton cooling
       ! dominates), the root function would be zero (up to rounding errors) at all radii, and a cooling radius of zero could be
       ! returned instead.
       outerRadius=CGM%outerRadius()
       rootOuter  =coolingRadiusRoot(outerRadius)
       if (rootOuter <= toleranceRelative*coolingTimeAvailable_) then
          ! Cooling time available exceeds cooling time at outer radius radius, return outer radius.
          self%radiusStored   =     outerRadius
          simpleRadiusEvaluate=self%radiusStored
          return
       end if
       ! Check if cooling time at halo center is reached.
       rootZero=coolingRadiusRoot(zeroRadius)
       if (rootZero > 0.0d0) then
          ! Cooling time at halo center exceeds the time available, return zero radius.
          self%radiusStored   =     zeroRadius
          simpleRadiusEvaluate=self%radiusStored
          return
       end if
       ! Cooling radius is between zero and outer radii. Search for the cooling radius.
       self%radiusStored      =self%finder      %find(rootRange=[zeroRadius,outerRadius],rootRangeValues=[rootZero,rootOuter])
       simpleRadiusEvaluate   =self%radiusStored
    else
       simpleRadiusEvaluate   =self%radiusStored
    end if
    return
  end function simpleRadiusEvaluate

  double precision function coolingRadiusRoot(radius)
    !!{RST
    Root function which evaluates the difference between the cooling time at ``radius`` and the time available for cooling.
    !!}
    use :: Mass_Distributions        , only : massDistributionClass, kinematicsDistributionClass
    use :: Coordinates               , only : coordinateSpherical  , assignment(=)
    use :: Error                     , only : Error_Report
    use :: Galactic_Structure_Options, only : componentTypeCGMHot  , massTypeGaseous
    implicit none
    double precision                             , intent(in   ) :: radius
    double precision                                             :: coolingTime            , density, &
         &                                                          temperature
    class           (massDistributionClass      ), pointer       :: massDistribution_
    class           (kinematicsDistributionClass), pointer       :: kinematicsDistribution_
    type            (chemicalAbundances         ), save          :: densityChemicals
    !$omp threadprivate(densityChemicals)
    type            (coordinateSpherical        )                :: coordinates
   
    ! Compute density, temperature and abundances.
    coordinates             =   [radius,0.0d0,0.0d0]
    massDistribution_       =>  node_                  %massDistribution      (componentTypeCGMHot,massTypeGaseous)
    kinematicsDistribution_ =>  massDistribution_      %kinematicsDistribution(                                   )
    if (.not.associated(kinematicsDistribution_)) call Error_Report('the CGM mass distribution has no kinematics distribution, so its temperature is unknown'//{introspection:location})
    density                 =   massDistribution_      %density               (coordinates                        )
    temperature             =   kinematicsDistribution_%temperature           (coordinates                        )
    !![
    <objectDestructor name="massDistribution_"      />
    <objectDestructor name="kinematicsDistribution_"/>
    !!]          
    densityChemicals=fractionsChemical_
    call densityChemicals%scale(density)
    ! Compute the cooling time at the specified radius.
    coolingTime=self_%coolingTime_%time(node_,temperature,density,abundancesGas_,densityChemicals,self_%radiation)
    ! Return the difference between cooling time and time available.
    coolingRadiusRoot=coolingTime-coolingTimeAvailable_
    return
  end function coolingRadiusRoot
