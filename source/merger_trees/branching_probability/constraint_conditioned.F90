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
Implements a merger tree branching probability class which conditions a branch on reaching a specified progenitor.
!!}

  use :: Cosmological_Density_Field        , only : cosmologicalMassVarianceClass, criticalOverdensityClass
  use :: Cosmology_Functions               , only : cosmologyFunctionsClass
  use :: ISO_Varying_String                , only : varying_string
  use :: Linear_Growth                     , only : linearGrowthClass
  use :: Merger_Trees_Build_Mass_Resolution, only : mergerTreeMassResolutionClass
  use :: Numerical_Integration             , only : integrator
  use :: Root_Finder                       , only : rootFinder

  !![
  <mergerTreeBranchingProbability name="mergerTreeBranchingProbabilityConstraintConditioned" docformat="rst">
   <description>
   A merger tree branching probability class for the branch of a tree which is required to pass through a progenitor of mass
   :math:`M_1` at critical overdensity :math:`\delta_1`. Branching rates are those of a wrapped
   :galacticus-class:`mergerTreeBranchingProbabilityGeneralizedPressSchechter` or
   :galacticus-class:`mergerTreeBranchingProbabilityParkinsonColeHelly` object (or a subclass of these), conditioned on the branch
   reaching the constraint.

   Under the tree process a halo of mass :math:`M` draws a mass :math:`D` at rate :math:`p(D)` per unit :math:`\delta`, and
   splits into :math:`D` and :math:`M-D`. If the wrapped object uses the full range of its distribution function (as can
   :galacticus-class:`mergerTreeBranchingProbabilityGeneralizedPressSchechter`), :math:`p(D)=n(D)/2` for :math:`D &lt; M`, where
   :math:`n` is the rate given by that object. If it draws only the smaller member of each split (as do
   :galacticus-class:`mergerTreeBranchingProbabilityParkinsonColeHelly`, and
   :galacticus-class:`mergerTreeBranchingProbabilityGeneralizedPressSchechter` with
   ``[distributionFunctionLowerHalfOnly]``\ :math:`=`\ ``true``), :math:`p(D)=n(D)` for :math:`D \le M/2`, and zero above. The
   expected number, :math:`H(M,\delta)`, of progenitors in a narrow window about :math:`M_1` at :math:`\delta_1` satisfies the
   backward equation

   .. math::

      -{\partial H \over \partial \delta} = -v {\partial H \over \partial M} + \int_{M_\mathrm{res}}^M p(D) \left[ H(D) + H(M-D) - H(M) \right] \mathrm{d}D,

   where :math:`v` is the mass loss rate from progenitors too small to resolve, and :math:`H(M-D)` is omitted if :math:`M-D` is
   below the resolution. This equation is solved numerically, using the rates of the wrapped object. The branch then moves to mass
   :math:`M^\prime`, with complement :math:`M_2=M-M^\prime`, at rate

   .. math::

      R(M^\prime) = \left[ p(M^\prime) + p(M_2) \right] {H(M^\prime,\delta) \over H(M,\delta)},

   where the :math:`p(M_2)` term is omitted if :math:`M_2` is below the resolution. Sub-resolution mass loss is unchanged by the
   conditioning, and so is taken directly from the wrapped object.

   Since :math:`H` is an expected number, trees are weighted by the number of progenitors that they have in the window. This is
   equivalent to conditioning on the tree having such a progenitor when that number is rarely more than one, that is, when
   :math:`H(M_0,\delta_0) \ll 1` for the root halo, or when no two progenitors can both lie in the window.

   The window is :math:`|\ln(M/M_1)| &lt; w`, where :math:`w` is ``[windowLogMass]``, so the branch reaches :math:`\delta_1` with
   a mass within a factor :math:`\exp(w)` of :math:`M_1`. When used by
   :galacticus-class:`mergerTreeBuildControllerConstrained`, a branch arriving above :math:`M_1` is split into :math:`M_1` and a
   second progenitor, while one arriving below :math:`M_1` is raised to it, creating a mass of at most :math:`[1-\exp(-w)]M_1`.
   A window lying entirely above :math:`M_1` would avoid creating mass, but biases the mass of the branch high just before
   :math:`\delta_1` by about half the width of the window, so the window is centered on :math:`M_1`.

   For a branch whose mass lies outside the window, :math:`H` vanishes as :math:`\delta \rightarrow \delta_1`, so the rate at
   which it moves into the window grows as :math:`1/(\delta_1-\delta)`. The tree builder evaluates rates at the start of each
   step and holds them fixed across it, so a step reaching :math:`\delta_1` would give such a branch a finite chance of never
   moving into the window. Steps are therefore limited to a fraction ``[stepFractionRemaining]`` of the distance remaining to
   :math:`\delta_1`, until that distance falls below :math:`10^{-6}\delta_1`.

   The tabulation of :math:`H` is shared by all copies of the object, and is rebuilt only if a larger range is needed. A rebuilt
   table agrees exactly with the one that it replaces over their common range, provided that the objects from which it is built
   (the mass variance, critical overdensity, and so on) return the same values for both. Some of those objects change their values
   slightly when they are retabulated over a larger range, so the order in which trees are built can still affect them.
   A separate table is needed for each distinct mass resolution, so a resolution which varies from tree to tree, as with
   :galacticus-class:`mergerTreeMassResolutionScaled`, can make the cost of tabulation significant.

   The relation between critical overdensity and time is evaluated at :math:`M_1`, both here and by
   :galacticus-class:`mergerTreeBuildControllerConstrained`, so a critical overdensity which depends on mass, or a growth of the
   variance which depends on mass, is not supported, and is reported as an error. The table is shared between trees, so a
   critical overdensity which depends on the tree or on the node is likewise reported as an error.
   </description>
   <stateStorable>
    <exclude variables="table_"/>
   </stateStorable>
  </mergerTreeBranchingProbability>
  !!]

  type :: constraintConditionedTable
     !!{RST
     A tabulation of the expected number of progenitors in the constraint window, :math:`H(M,\delta)`. Tables are immutable once
     built, so they can be shared freely between copies of an object.
     !!}
     type            (varying_string            )                              :: hash
     double precision                                                          :: massResolution          , logMassStep   , &
          &                                                                       logMassMinimum          , logMassMaximum, &
          &                                                                       deltaMaximum            , deltaMinimum  , &
          &                                                                       deltaStep               , massRequested , &
          &                                                                       deltaRequested
     integer                                                                   :: countMass               , countDelta
     double precision                            , allocatable, dimension(:,:) :: H
     type            (constraintConditionedTable), pointer                     :: next           => null()
  end type constraintConditionedTable

  type, extends(mergerTreeBranchingProbabilityClass) :: mergerTreeBranchingProbabilityConstraintConditioned
     !!{RST
     A merger tree branching probability class which conditions a branch on reaching a specified progenitor.
     !!}
     private
     class           (mergerTreeBranchingProbabilityClass), pointer :: mergerTreeBranchingProbability_ => null()
     class           (mergerTreeMassResolutionClass      ), pointer :: mergerTreeMassResolution_       => null()
     class           (cosmologyFunctionsClass            ), pointer :: cosmologyFunctions_             => null()
     class           (criticalOverdensityClass           ), pointer :: criticalOverdensity_            => null()
     class           (cosmologicalMassVarianceClass      ), pointer :: cosmologicalMassVariance_       => null()
     class           (linearGrowthClass                  ), pointer :: linearGrowth_                   => null()
     type            (constraintConditionedTable         ), pointer :: table_                          => null()
     type            (rootFinder                         )          :: finder
     type            (integrator                         )          :: integrator_
     type            (varying_string                     )          :: hash
     ! The constraint, and the numerical controls for the tabulation.
     double precision                                               :: criticalOverdensityConstrained           , &
          &                                                            varianceConstrained                      , &
          &                                                            massConstrained                          , &
          &                                                            redshiftConstrained                      , &
          &                                                            windowLogMass                            , &
          &                                                            stepLogMass                              , &
          &                                                            stepDelta                                , &
          &                                                            stepFractionRemaining                    , &
          &                                                            massComplementMinimum
     ! Whether the wrapped object draws only the smaller member of each split.
     logical                                                        :: drawsLowerHalfOnly
     ! The parent halo for which integrals are currently being evaluated.
     double precision                                               :: massParent                               , &
          &                                                            deltaParent                              , &
          &                                                            timeParent                               , &
          &                                                            massResolutionParent                     , &
          &                                                            probabilitySeek
   contains
     !![
     <methods docformat="rst">
       <method method="progenitorExpectation" description="Return the expected number of progenitors in the window about the constraint, for a halo of given mass and critical overdensity."/>
     </methods>
     !!]
     final     ::                          constraintConditionedDestructor
     procedure :: rate                  => constraintConditionedRate
     procedure :: probability           => constraintConditionedProbability
     procedure :: probabilityBound      => constraintConditionedProbabilityBound
     procedure :: fractionSubresolution => constraintConditionedFractionSubresolution
     procedure :: massBranch            => constraintConditionedMassBranch
     procedure :: stepMaximum           => constraintConditionedStepMaximum
     procedure :: progenitorExpectation => constraintConditionedProgenitorExpectation
  end type mergerTreeBranchingProbabilityConstraintConditioned

  interface mergerTreeBranchingProbabilityConstraintConditioned
     !!{RST
     Constructors for the :galacticus-class:`mergerTreeBranchingProbabilityConstraintConditioned` merger tree branching probability class.
     !!}
     module procedure constraintConditionedConstructorParameters
     module procedure constraintConditionedConstructorInternal
  end interface mergerTreeBranchingProbabilityConstraintConditioned

  ! All tables built so far. A table is never removed, because other copies of the object may still point to it. Tables are few,
  ! as one is needed for each combination of object and mass resolution, plus any extensions to larger halo masses.
  type            (constraintConditionedTable                         ), pointer   :: tables           => null()

  ! Module-scope pointers used in integrands and root functions.
  class           (mergerTreeBranchingProbabilityConstraintConditioned), pointer   :: self_
  type            (treeNode                                           ), pointer   :: node_
  !$omp threadprivate(self_,node_)

  ! Factors by which a table is made larger than is currently needed, so that extensions are rare.
  double precision                                                     , parameter :: massMarginFactor =  4.0d0 , deltaMargin=0.2d0

contains

  function constraintConditionedConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`mergerTreeBranchingProbabilityConstraintConditioned` merger tree branching probability class which reads parameters from a provided parameter list.
    !!}
    use :: Error           , only : Error_Report
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (mergerTreeBranchingProbabilityConstraintConditioned)                :: self
    type            (inputParameters                                    ), intent(inout) :: parameters
    class           (mergerTreeBranchingProbabilityClass                ), pointer       :: mergerTreeBranchingProbability_
    class           (mergerTreeMassResolutionClass                      ), pointer       :: mergerTreeMassResolution_
    class           (cosmologyFunctionsClass                            ), pointer       :: cosmologyFunctions_
    class           (criticalOverdensityClass                           ), pointer       :: criticalOverdensity_
    class           (cosmologicalMassVarianceClass                      ), pointer       :: cosmologicalMassVariance_
    class           (linearGrowthClass                                  ), pointer       :: linearGrowth_
    double precision                                                                     :: criticalOverdensityConstrained , &
         &                                                                                  varianceConstrained            , &
         &                                                                                  redshiftConstrained            , &
         &                                                                                  massConstrained                , &
         &                                                                                  timeConstrained                , &
         &                                                                                  timePresent                    , &
         &                                                                                  windowLogMass                  , &
         &                                                                                  stepLogMass                    , &
         &                                                                                  stepDelta                      , &
         &                                                                                  stepFractionRemaining

    !![
    <inputParameter docformat="rst">
      <name>windowLogMass</name>
      <defaultValue>0.05d0</defaultValue>
      <description>
      The half-width, in :math:`\ln M`, of the window about the constrained mass into which the branch is conditioned to arrive.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>stepLogMass</name>
      <defaultValue>0.1d0*windowLogMass</defaultValue>
      <description>
      The step in :math:`\ln M` of the tabulation of the expected number of progenitors at the constraint, which also sets the
      spacing of the quadrature used in the tabulation. Must resolve the window, so may be at most one fifth of
      ``[windowLogMass]``.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>stepDelta</name>
      <defaultValue>0.01d0</defaultValue>
      <description>
      The step in critical overdensity of the tabulation of the expected number of progenitors at the constraint.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>stepFractionRemaining</name>
      <defaultValue>0.1d0</defaultValue>
      <description>
      The largest step in critical overdensity that the branch may take, as a fraction of the distance remaining to the constraint.
      Must be less than 1.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="mergerTreeBranchingProbability" name="mergerTreeBranchingProbability_" source="parameters"/>
    <objectBuilder class="mergerTreeMassResolution"       name="mergerTreeMassResolution_"       source="parameters"/>
    <objectBuilder class="cosmologyFunctions"             name="cosmologyFunctions_"             source="parameters"/>
    <objectBuilder class="criticalOverdensity"            name="criticalOverdensity_"            source="parameters"/>
    <objectBuilder class="cosmologicalMassVariance"       name="cosmologicalMassVariance_"       source="parameters"/>
    <objectBuilder class="linearGrowth"                   name="linearGrowth_"                   source="parameters"/>
    !!]
    timePresent=cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0)
    if      (parameters%isPresent('criticalOverdensityConstrained')) then
       if     (                                                                                                                                                                       &
            &  .not.parameters%isPresent('varianceConstrained')                                                                                                                       &
            & ) call Error_Report('both "criticalOverdensityConstrained" and "varianceConstrained" must be provided'                                      //{introspection:location})
       if     (                                                                                                                                                                       &
            &       parameters%isPresent('redshiftConstrained')                                                                                                                       &
            &  .or.                                                                                                                                                                   &
            &       parameters%isPresent('massConstrained'    )                                                                                                                       &
            & ) call Error_Report('can not mix "criticalOverdensityConstrained/varianceConstrained" and "redshiftConstrained/massConstrained" constraints'//{introspection:location})
       !![
       <inputParameter docformat="rst">
         <name>criticalOverdensityConstrained</name>
         <source>parameters</source>
         <description>
         The critical overdensity :math:`\delta_1` (extrapolated to the present epoch) at which the branch must reach the constraint.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>varianceConstrained</name>
         <source>parameters</source>
         <description>
         The mass variance :math:`\sigma^2(M_1)`, at the present epoch, of the mass which the branch must reach.
         </description>
       </inputParameter>
       !!]
    else if (parameters%isPresent('redshiftConstrained'           )) then
       if     (                                                                                                                                                                       &
            &  .not.parameters%isPresent('massConstrained'    )                                                                                                                       &
            & ) call Error_Report('both "redshiftConstrained" and "massConstrained" must be provided'                                                     //{introspection:location})
       if     (                                                                                                                                                                       &
            &       parameters%isPresent('varianceConstrained')                                                                                                                       &
            & ) call Error_Report('can not mix "criticalOverdensityConstrained/varianceConstrained" and "redshiftConstrained/massConstrained" constraints'//{introspection:location})
       !![
       <inputParameter docformat="rst">
         <name>redshiftConstrained</name>
         <source>parameters</source>
         <description>
         The redshift at which the branch must reach the constraint.
         </description>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>massConstrained</name>
         <source>parameters</source>
         <description>
         The mass (:math:`\mathrm{M}_\odot`) which the branch must reach.
         </description>
       </inputParameter>
       !!]
       timeConstrained               =+cosmologyFunctions_      %cosmicTime  (cosmologyFunctions_%expansionFactorFromRedshift(redshiftConstrained))
       criticalOverdensityConstrained=+criticalOverdensity_     %value       (time=timeConstrained,mass=massConstrained)                            &
            &                         /linearGrowth_            %value       (time=timeConstrained                     )
       varianceConstrained           =+cosmologicalMassVariance_%rootVariance(time=timePresent    ,mass=massConstrained)**2
    else
       criticalOverdensityConstrained=0.0d0
       varianceConstrained           =0.0d0
       call Error_Report('must provide either [criticalOverdensityConstrained] and [varianceConstrained], or [redshiftConstrained] and [massConstrained]'//{introspection:location})
    end if
    self=mergerTreeBranchingProbabilityConstraintConditioned(criticalOverdensityConstrained,varianceConstrained,windowLogMass,stepLogMass,stepDelta,stepFractionRemaining,mergerTreeBranchingProbability_,mergerTreeMassResolution_,cosmologyFunctions_,criticalOverdensity_,cosmologicalMassVariance_,linearGrowth_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="mergerTreeBranchingProbability_"/>
    <objectDestructor name="mergerTreeMassResolution_"      />
    <objectDestructor name="cosmologyFunctions_"            />
    <objectDestructor name="criticalOverdensity_"           />
    <objectDestructor name="cosmologicalMassVariance_"      />
    <objectDestructor name="linearGrowth_"                  />
    !!]
    return
  end function constraintConditionedConstructorParameters

  function constraintConditionedConstructorInternal(criticalOverdensityConstrained,varianceConstrained,windowLogMass,stepLogMass,stepDelta,stepFractionRemaining,mergerTreeBranchingProbability_,mergerTreeMassResolution_,cosmologyFunctions_,criticalOverdensity_,cosmologicalMassVariance_,linearGrowth_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`mergerTreeBranchingProbabilityConstraintConditioned` merger tree branching probability class.
    !!}
    use :: Error                , only : Error_Report
    use :: ISO_Varying_String   , only : assignment(=)
    use :: Numerical_Integration, only : GSL_Integ_Gauss15
    implicit none
    type            (mergerTreeBranchingProbabilityConstraintConditioned)                        :: self
    class           (mergerTreeBranchingProbabilityClass                ), intent(in   ), target :: mergerTreeBranchingProbability_
    class           (mergerTreeMassResolutionClass                      ), intent(in   ), target :: mergerTreeMassResolution_
    class           (cosmologyFunctionsClass                            ), intent(in   ), target :: cosmologyFunctions_
    class           (criticalOverdensityClass                           ), intent(in   ), target :: criticalOverdensity_
    class           (cosmologicalMassVarianceClass                      ), intent(in   ), target :: cosmologicalMassVariance_
    class           (linearGrowthClass                                  ), intent(in   ), target :: linearGrowth_
    double precision                                                     , intent(in   )         :: criticalOverdensityConstrained         , &
         &                                                                                          varianceConstrained                    , &
         &                                                                                          windowLogMass                          , &
         &                                                                                          stepLogMass                            , &
         &                                                                                          stepDelta                              , &
         &                                                                                          stepFractionRemaining
    double precision                                                     , parameter             :: toleranceRelativeRoot          =1.0d-09, &
         &                                                                                          toleranceIntegral              =1.0d-02, &
         &                                                                                          toleranceIntegralAbsolute      =1.0d-10, &
         &                                                                                          stepLogMassWindowMaximum       =0.2d+00
    !![
    <constructorAssign variables="criticalOverdensityConstrained, varianceConstrained, windowLogMass, stepLogMass, stepDelta, stepFractionRemaining, *mergerTreeBranchingProbability_, *mergerTreeMassResolution_, *cosmologyFunctions_, *criticalOverdensity_, *cosmologicalMassVariance_, *linearGrowth_"/>
    !!]

    ! A coarser tabulation does not resolve the window, and the expectation is then not converged.
    if (stepLogMass > stepLogMassWindowMaximum*windowLogMass) call Error_Report('[stepLogMass] must be at most one fifth of [windowLogMass]'//{introspection:location})
    ! A step of the whole distance remaining would reach the constraint without the build controller's limit on the step being the
    ! binding one, so that the controller would never insert the constrained node.
    if (stepFractionRemaining <= 0.0d0 .or. stepFractionRemaining >= 1.0d0) call Error_Report('[stepFractionRemaining] must lie in the range (0,1)'//{introspection:location})
    ! The conditioning requires the process by which the wrapped object builds trees: each split into a pair of progenitors occurs
    ! at a rate given by that object, and the mass of the pair is found from that rate. Objects which draw the smaller member of
    ! the pair do so at the full rate, while those which draw either member do so at half of it.
    select type (wrapped => self%mergerTreeBranchingProbability_)
    class is (mergerTreeBranchingProbabilityGeneralizedPressSchechter)
       self%drawsLowerHalfOnly=wrapped%distributionFunctionLowerHalfOnly
       if (.not.self%drawsLowerHalfOnly .and. .not.wrapped%distributionFunctionNormalize) call Error_Report('if the wrapped generalized Press-Schechter object has [distributionFunctionLowerHalfOnly]=false it must have [distributionFunctionNormalize]=true'//{introspection:location})
       ! σ(M) is never needed for a complement far below the minimum mass used by the wrapped object for sub-resolution accretion.
       self%massComplementMinimum=1.0d-3*wrapped%massMinimum
    class is (mergerTreeBranchingProbabilityParkinsonColeHelly       )
       self%drawsLowerHalfOnly   =.true.
       ! Complements are always at least half of the parent mass, so need no limit.
       self%massComplementMinimum=0.0d0
    class default
       call Error_Report('the wrapped merger tree branching probability object must be of the "generalizedPressSchechter" or "parkinsonColeHelly" class, or a subclass of these'//{introspection:location})
    end select
    ! The tabulation, and the constrained merger tree build controller, relate critical overdensity to time at the mass of the
    ! constraint only, which is correct only if that relation is the same at all masses.
    if (self%criticalOverdensity_%isMassDependent() .or. self%cosmologicalMassVariance_%growthIsMassDependent()) call Error_Report('mass-dependent critical overdensities, and mass-dependent growth of the variance, are not supported'//{introspection:location})
    ! The table is shared between trees, and so between nodes, so must not depend on either.
    if (self%criticalOverdensity_%isTreeDependent() .or. self%criticalOverdensity_%isNodeDependent()) call Error_Report('tree- and node-dependent critical overdensities are not supported'//{introspection:location})
    ! Find the mass and redshift of the constraint, as is done by the constrained merger tree build controller.
    self%massConstrained    =self%cosmologicalMassVariance_%mass                       (time               =self%cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0),rootVariance=sqrt(self%varianceConstrained))
    self%redshiftConstrained=self%cosmologyFunctions_      %redshiftFromExpansionFactor(                                                                                                                            &
         &                   self%cosmologyFunctions_      %expansionFactor            (                                                                                                                            &
         &                   self%criticalOverdensity_     %timeOfCollapse             (criticalOverdensity=self%criticalOverdensityConstrained                       ,mass=             self%massConstrained     ) &
         &                                                                             )                                                                                                                            &
         &                                                                             )
    self%hash               =''
    self%finder             =rootFinder(                                                       &
         &                              rootFunction     =constraintConditionedMassBranchRoot, &
         &                              toleranceAbsolute=0.0d0                              , &
         &                              toleranceRelative=toleranceRelativeRoot                &
         &                             )
    ! Far from the constraint, the expectation in the window can underflow, so that a purely relative tolerance is unattainable
    ! there. The integral is a probability per unit change in δ_crit, so an absolute tolerance of this size is negligible.
    self%integrator_        =integrator(                                                       &
         &                                                constraintConditionedIntegrand     , &
         &                              toleranceAbsolute=toleranceIntegralAbsolute          , &
         &                              toleranceRelative=toleranceIntegral                  , &
         &                              integrationRule  =GSL_Integ_Gauss15                    &
         &                             )
    return
  end function constraintConditionedConstructorInternal

  subroutine constraintConditionedDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`mergerTreeBranchingProbabilityConstraintConditioned` merger tree branching probability class.
    !!}
    implicit none
    type(mergerTreeBranchingProbabilityConstraintConditioned), intent(inout) :: self

    !![
    <objectDestructor name="self%mergerTreeBranchingProbability_"/>
    <objectDestructor name="self%mergerTreeMassResolution_"      />
    <objectDestructor name="self%cosmologyFunctions_"            />
    <objectDestructor name="self%criticalOverdensity_"           />
    <objectDestructor name="self%cosmologicalMassVariance_"      />
    <objectDestructor name="self%linearGrowth_"                  />
    !!]
    return
  end subroutine constraintConditionedDestructor

  double precision function constraintConditionedRate(self,mass,deltaCritical,time,massBranch,node)
    !!{RST
    Return the rate per unit mass and per unit change in :math:`\delta_\mathrm{crit}` at which the branch moves to ``massBranch``.
    !!}
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout), target :: self
    double precision                                                     , intent(in   )         :: mass          , deltaCritical, &
         &                                                                                          time          , massBranch
    type            (treeNode                                           ), intent(inout), target :: node
    double precision                                                                             :: massResolution

    massResolution=self%mergerTreeMassResolution_%resolution(node%hostTree)
    call constraintConditionedTableEnsure(self,mass,deltaCritical,massResolution,node)
    constraintConditionedRate=constraintConditionedRateEvaluate(self,mass,deltaCritical,time,massBranch,massResolution,node)
    return
  end function constraintConditionedRate

  double precision function constraintConditionedRateEvaluate(self,mass,deltaCritical,time,massBranch,massResolution,node) result(rate)
    !!{RST
    Evaluate the conditioned rate at which a branch of the given mass moves to ``massBranch``.
    !!}
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout)         :: self
    double precision                                                     , intent(in   )         :: mass          , deltaCritical, &
         &                                                                                          time          , massBranch   , &
         &                                                                                          massResolution
    type            (treeNode                                           ), intent(inout), target :: node
    double precision                                                                             :: massComplement, ratio        , &
         &                                                                                          massDrawn

    rate          =0.0d0
    massComplement=mass-massBranch
    if (massComplement <= 0.0d0) return
    ratio=constraintConditionedLookup(self,log(mass      ),deltaCritical)
    if (ratio <= 0.0d0) return
    ratio=constraintConditionedLookup(self,log(massBranch),deltaCritical)/ratio
    if (ratio <= 0.0d0) return
    ! The wrapped object evaluates σ(M) for the complement, so keep that mass away from zero.
    massDrawn=min(massBranch,mass-self%massComplementMinimum)
    rate     =constraintConditionedRateDraw(self,mass,deltaCritical,time,massDrawn,node)
    if (massComplement >= massResolution) rate=+rate+constraintConditionedRateDraw(self,mass,deltaCritical,time,massComplement,node)
    rate     =+ratio*rate
    return
  end function constraintConditionedRateEvaluate

  double precision function constraintConditionedRateDraw(self,mass,deltaCritical,time,massDrawn,node) result(rate)
    !!{RST
    Return the rate per unit mass and per unit change in :math:`\delta_\mathrm{crit}` at which the wrapped object draws the given
    mass in a split, the other member of the pair being the complement. This is half of the rate given by the wrapped object if
    either member may be drawn, and all of it if only the smaller member may be drawn (and zero for a mass above half of the
    parent).
    !!}
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout)         :: self
    double precision                                                     , intent(in   )         :: mass, deltaCritical, &
         &                                                                                          time, massDrawn
    type            (treeNode                                           ), intent(inout), target :: node

    if (self%drawsLowerHalfOnly) then
       if (massDrawn > 0.5d0*mass) then
          rate=+0.0d0
       else
          rate=+      self%mergerTreeBranchingProbability_%rate(mass,deltaCritical,time,massDrawn,node)
       end if
    else
       rate   =+0.5d0*self%mergerTreeBranchingProbability_%rate(mass,deltaCritical,time,massDrawn,node)
    end if
    return
  end function constraintConditionedRateDraw

  double precision function constraintConditionedIntegrand(massBranch) result(integrand)
    !!{RST
    Integrand for the probability of branching.
    !!}
    implicit none
    double precision, intent(in   ) :: massBranch

    integrand=constraintConditionedRateEvaluate(self_,self_%massParent,self_%deltaParent,self_%timeParent,massBranch,self_%massResolutionParent,node_)
    return
  end function constraintConditionedIntegrand

  double precision function constraintConditionedIntegrate(massLower,massUpper) result(integral)
    !!{RST
    Integrate the conditioned branching rate between the given masses, splitting the range at the sharp features of the integrand.
    !!}
    implicit none
    double precision, intent(in   ) :: massLower, massUpper
    double precision, dimension(4)  :: breaks
    double precision                :: massStart, value_
    integer                         :: i        , j

    breaks=[                                                                    &
         &        self_%massConstrained*exp(-3.0d0*self_%windowLogMass       ), &
         &        self_%massConstrained*exp(+3.0d0*self_%windowLogMass       ), &
         &  0.5d0*self_%massParent                                            , &
         &        self_%massParent     -           self_%massResolutionParent   &
         & ]
    do i=2,size(breaks)
       value_=breaks(i)
       j     =i-1
       do while (j >= 1)
          if (breaks(j) <= value_) exit
          breaks(j+1)=breaks(j)
          j          =j-1
       end do
       breaks(j+1)=value_
    end do
    integral =0.0d0
    massStart=massLower
    do i=1,size(breaks)
       if (breaks(i) <= massStart .or. breaks(i) >= massUpper) cycle
       integral =+integral+self_%integrator_%integrate(massStart,breaks(i))
       massStart=breaks(i)
    end do
    if (massUpper > massStart) integral=+integral+self_%integrator_%integrate(massStart,massUpper)
    return
  end function constraintConditionedIntegrate

  double precision function constraintConditionedProbability(self,haloMass,deltaCritical,time,massResolution,node)
    !!{RST
    Return the probability per unit change in :math:`\delta_\mathrm{crit}` that the branch undergoes a resolved branching.
    !!}
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout), target :: self
    double precision                                                     , intent(in   )         :: deltaCritical , haloMass, &
         &                                                                                          massResolution, time
    type            (treeNode                                           ), intent(inout), target :: node

    constraintConditionedProbability=0.0d0
    if (haloMass <= massResolution) return
    call constraintConditionedTableEnsure(self,haloMass,deltaCritical     ,massResolution,node)
    call constraintConditionedParentSet  (self,haloMass,deltaCritical,time,massResolution,node)
    constraintConditionedProbability=constraintConditionedIntegrate(massResolution,haloMass)
    return
  end function constraintConditionedProbability

  double precision function constraintConditionedProbabilityBound(self,haloMass,deltaCritical,time,massResolution,bound,node)
    !!{RST
    Return a bound on the probability per unit change in :math:`\delta_\mathrm{crit}` that the branch undergoes a resolved branching. The probability is computed exactly, so this is used for both bounds.
    !!}
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout)         :: self
    double precision                                                     , intent(in   )         :: deltaCritical , haloMass, &
         &                                                                                          massResolution, time
    type            (enumerationMergerTreeBranchingBoundType            ), intent(in   )         :: bound
    type            (treeNode                                           ), intent(inout), target :: node
    !$GLC attributes unused :: bound

    constraintConditionedProbabilityBound=self%probability(haloMass,deltaCritical,time,massResolution,node)
    return
  end function constraintConditionedProbabilityBound

  double precision function constraintConditionedFractionSubresolution(self,haloMass,deltaCritical,time,massResolution,node)
    !!{RST
    Return the fraction of mass accreted in sub-resolution halos per unit change in :math:`\delta_\mathrm{crit}`. This is unaffected by the conditioning, as such halos are side branches, separate from the mass element which reaches the constraint.
    !!}
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout), target :: self
    double precision                                                     , intent(in   )         :: deltaCritical , haloMass, &
         &                                                                                          massResolution, time
    type            (treeNode                                           ), intent(inout), target :: node

    constraintConditionedFractionSubresolution=self%mergerTreeBranchingProbability_%fractionSubresolution(haloMass,deltaCritical,time,massResolution,node)
    return
  end function constraintConditionedFractionSubresolution

  double precision function constraintConditionedStepMaximum(self,haloMass,deltaCritical,time,massResolution)
    !!{RST
    Return the maximum allowed step in :math:`\delta_\mathrm{crit}`. This is that given by the wrapped object, limited to a
    fraction ``[stepFractionRemaining]`` of the distance remaining to the constraint (see the class description), until that
    distance is negligible.
    !!}
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout) :: self
    double precision                                                     , intent(in   ) :: deltaCritical            , haloMass   , &
         &                                                                                  massResolution           , time
    double precision                                                     , parameter     :: toleranceRemaining=1.0d-6
    double precision                                                                     :: deltaRemaining           , timePresent

    constraintConditionedStepMaximum=self%mergerTreeBranchingProbability_%stepMaximum(haloMass,deltaCritical,time,massResolution)
    ! Here δ_crit is scaled to the present day, while steps are in the critical overdensity at the current time, as for the
    ! rates, so the distance remaining is converted using the growth factor of the root variance.
    deltaRemaining=self%criticalOverdensityConstrained-deltaCritical
    if (deltaRemaining <= toleranceRemaining*self%criticalOverdensityConstrained) return
    timePresent                     =self%cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0)
    constraintConditionedStepMaximum=min(                                                                              &
         &                               constraintConditionedStepMaximum                                            , &
         &                               self%stepFractionRemaining                                                    &
         &                               *deltaRemaining                                                               &
         &                               *self%cosmologicalMassVariance_%rootVariance(mass=haloMass,time=time       )  &
         &                               /self%cosmologicalMassVariance_%rootVariance(mass=haloMass,time=timePresent)  &
         &                              )
    return
  end function constraintConditionedStepMaximum

  double precision function constraintConditionedMassBranch(self,haloMass,deltaCritical,time,massResolution,probabilityFraction,randomNumberGenerator_,node)
    !!{RST
    Return the mass to which the branch moves, given the cumulative branching probability ``probabilityFraction``.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout), target :: self
    double precision                                                     , intent(in   )         :: deltaCritical                  , &
         &                                                                                          haloMass                       , &
         &                                                                                          massResolution                 , &
         &                                                                                          probabilityFraction            , &
         &                                                                                          time
    class           (randomNumberGeneratorClass                         ), intent(inout)         :: randomNumberGenerator_
    type            (treeNode                                           ), intent(inout), target :: node
    double precision                                                     , parameter             :: smallProbabilityFraction=1.0d-3
    double precision                                                                             :: rootFunctionLower              , &
         &                                                                                          rootFunctionUpper
    !$GLC attributes unused :: randomNumberGenerator_

    call constraintConditionedTableEnsure(self,haloMass,deltaCritical     ,massResolution,node)
    call constraintConditionedParentSet  (self,haloMass,deltaCritical,time,massResolution,node)
    self%probabilitySeek=probabilityFraction
    rootFunctionLower   =constraintConditionedMassBranchRoot(massResolution)
    rootFunctionUpper   =constraintConditionedMassBranchRoot(haloMass      )
    if (rootFunctionLower*rootFunctionUpper >= 0.0d0) then
       ! The probability sought lies at the top of the range. This is acceptable only if it does so to within numerical accuracy.
       if (rootFunctionUpper > probabilityFraction*smallProbabilityFraction) call Error_Report('numerical accuracy lost in root finding calculation'//{introspection:location})
       constraintConditionedMassBranch=haloMass
       return
    end if
    constraintConditionedMassBranch=self%finder%find(rootRange=[massResolution,haloMass],rootRangeValues=[rootFunctionLower,rootFunctionUpper])
    return
  end function constraintConditionedMassBranch

  double precision function constraintConditionedMassBranchRoot(massMaximum)
    !!{RST
    Root function used in solving for the branch mass.
    !!}
    implicit none
    double precision, intent(in   ) :: massMaximum

    constraintConditionedMassBranchRoot=+self_%probabilitySeek                                                  &
         &                              -constraintConditionedIntegrate(self_%massResolutionParent,massMaximum)
    return
  end function constraintConditionedMassBranchRoot

  double precision function constraintConditionedProgenitorExpectation(self,mass,deltaCritical,massResolution,node)
    !!{RST
    Return the expected number of progenitors in the window about the constraint, for a halo of the given mass and critical overdensity.
    !!}
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout)         :: self
    double precision                                                     , intent(in   )         :: mass          , deltaCritical, &
         &                                                                                          massResolution
    type            (treeNode                                           ), intent(inout), target :: node

    call constraintConditionedTableEnsure(self,mass,deltaCritical,massResolution,node)
    constraintConditionedProgenitorExpectation=constraintConditionedLookup(self,log(mass),deltaCritical)
    return
  end function constraintConditionedProgenitorExpectation

  subroutine constraintConditionedParentSet(self,mass,deltaCritical,time,massResolution,node)
    !!{RST
    Record the parent halo for which integrals are to be evaluated.
    !!}
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout), target :: self
    double precision                                                     , intent(in   )         :: mass, deltaCritical , &
         &                                                                                          time, massResolution
    type            (treeNode                                           ), intent(inout), target :: node

    self_                     => self
    node_                     => node
    self%massParent           =  mass
    self%deltaParent          =  deltaCritical
    self%timeParent           =  time
    self%massResolutionParent =  massResolution
    return
  end subroutine constraintConditionedParentSet

  double precision function constraintConditionedLookup(self,logMass,delta) result(H)
    !!{RST
    Interpolate in the table of the expected number of progenitors at the constraint. This is zero below the mass resolution.
    !!}
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(in   ) :: self
    double precision                                                     , intent(in   ) :: logMass, delta
    double precision                                                                     :: u      , v
    integer                                                                              :: i      , j

    H      =0.0d0
    u      =(logMass-self%table_%logMassMinimum)/self%table_%logMassStep
    if (u < 0.0d0) return
    i      =min(int(u),self%table_%countMass-2)
    u      =min(u-dble(i),1.0d0)
    v      =max(min((self%table_%deltaMaximum-delta)/self%table_%deltaStep,dble(self%table_%countDelta-1)),0.0d0)
    j      =min(int(v),self%table_%countDelta-2)
    v      =v-dble(j)
    H      =+(1.0d0-v)*((1.0d0-u)*self%table_%H(i+1,j+1)+u*self%table_%H(i+2,j+1)) &
         &  +       v *((1.0d0-u)*self%table_%H(i+1,j+2)+u*self%table_%H(i+2,j+2))
    return
  end function constraintConditionedLookup

  subroutine constraintConditionedTableEnsure(self,mass,deltaCritical,massResolution,node)
    !!{RST
    Ensure that this object points to a table which covers the given mass and critical overdensity at the given resolution. Thread-safe, as the first thread to need a table builds it for all others.
    !!}
    use :: ISO_Varying_String, only : assignment(=), operator(==)
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout)         :: self
    double precision                                                     , intent(in   )         :: mass          , deltaCritical, &
         &                                                                                          massResolution
    type            (treeNode                                           ), intent(inout), target :: node
    type            (constraintConditionedTable                         ), pointer               :: table
    double precision                                                                             :: massCovered   , deltaCovered

    if (associated(self%table_)) then
       if     (                                                          &
            &   self%table_%massResolution ==             massResolution &
            &  .and.                                                     &
            &   log(mass)                  <= self%table_%logMassMaximum &
            &  .and.                                                     &
            &   deltaCritical              >= self%table_%deltaMinimum   &
            & ) return
    end if
    if (self%hash == '') self%hash=self%hashedDescriptor()
    !$omp critical(mergerTreeBranchingConstraintConditioned)
    massCovered =mass
    ! Tables always extend from the constraint, and lookups above it are clamped to the terminal column.
    deltaCovered=min(deltaCritical,self%criticalOverdensityConstrained)
    nullify(self%table_)
    table => tables
    do while (associated(table))
       if (table%hash == self%hash .and. table%massResolution == massResolution) then
          if (log(mass) <= table%logMassMaximum .and. deltaCritical >= table%deltaMinimum) then
             self%table_ => table
             exit
          end if
          ! Any replacement must also cover everything that was requested of this table. The requested range, rather than the
          ! range actually covered, is used here, as the latter already includes the margins, which would otherwise compound with
          ! each extension.
          massCovered =max(massCovered ,table%massRequested )
          deltaCovered=min(deltaCovered,table%deltaRequested)
       end if
       table => table%next
    end do
    if (.not.associated(self%table_)) then
       allocate(table)
       call constraintConditionedTableBuild(self,table,massCovered*massMarginFactor,deltaCovered-deltaMargin,massResolution,node)
       table  %hash           =  self%hash
       table  %massRequested  =  massCovered
       table  %deltaRequested =  deltaCovered
       table  %next           => tables
       tables                 => table
       self   %table_         => table
    end if
    !$omp end critical(mergerTreeBranchingConstraintConditioned)
    return
  end subroutine constraintConditionedTableEnsure

  subroutine constraintConditionedTableBuild(self,table,massMaximum,deltaMinimum,massResolution,node)
    !!{RST
    Solve the backward equation for the expected number of progenitors in the window about the constraint, stepping from the
    constraint toward lower critical overdensity. Both grids are anchored (at the mass resolution, and at the constraint), and the
    solution at each mass is computed using only the solution at that and lower masses, so a larger table has exactly the same
    values at the points that it shares with a smaller one (provided that the objects wrapped return the same values for both).
    This requires three things. First, the solution is interpolated with a monotone (Fritsch-Butland) cubic Hermite polynomial,
    whose slope at each point depends on the next point above it, except in the interval which ends at the mass being computed,
    where the slope at that mass is instead estimated from the solution at that and lower masses. Second, the interpolation uses
    the masses of the grid points exactly as computed for the table, rather than a general purpose spline object, whose points are
    computed from the ends of its range, and so differ in their final bits between tables of different extents. Third, the
    sub-resolution fraction, which is evaluated at only a subset of masses, is evaluated on a lattice of masses fixed by the mass
    resolution and the constraint, and not by the extent of the table.
    !!}
    use :: Display                        , only : displayMessage      , verbosityLevelWorking
    use :: Numerical_Integration_Tabulated, only : integrateTrapezoidal
    implicit none
    class           (mergerTreeBranchingProbabilityConstraintConditioned), intent(inout)               :: self
    type            (constraintConditionedTable                         ), intent(inout)               :: table
    double precision                                                     , intent(in   )               :: massMaximum                 , &
         &                                                                                                deltaMinimum                , &
         &                                                                                                massResolution
    type            (treeNode                                           ), intent(inout), target       :: node
    integer                                                              , parameter                   :: countDrift           =200   , &
         &                                                                                                stepsRebuild         =25    , &
         &                                                                                                countSample          =20    , &
         &                                                                                                kindSplit            =1     , &
         &                                                                                                kindSecondary        =2
    ! Splits in which the smaller member is less than a fraction of the parent are treated as a continuous drift of the larger
    ! member, with the smaller one counted as a secondary. Treating them as discrete jumps instead makes the explicit steps in
    ! critical overdensity inaccurate where the rate of such splits is large (as for a lower-half extended Press-Schechter
    ! distribution with no modifier), since each moves the larger member by less than one cell of the mass grid. That fraction
    ! must be small compared to the window, as otherwise the drift smears out the edges of the window.
    double precision                                                     , parameter                   :: fractionDriftMaximum =0.03d0, &
         &                                                                                                fractionDriftWindow  =0.10d0, &
         &                                                                                                stepLogMassCoarse    =0.02d0, &
         &                                                                                                stepLogSubresolution =0.20d0
    double precision                                                                                   :: fractionDrift               , &
         &                                                                                                logMassEdge
    double precision                                                     , allocatable  , dimension(:) :: logMass                     , &
         &                                                                                                H                           , &
         &                                                                                                gain                        , &
         &                                                                                                loss                        , &
         &                                                                                                drift                       , &
         &                                                                                                HShifted                    , &
         &                                                                                                logDrawn                    , &
         &                                                                                                logComplement               , &
         &                                                                                                weight                      , &
         &                                                                                                fractionSubresolution       , &
         &                                                                                                growthFactor                , &
         &                                                                                                slope
    integer                                                              , allocatable  , dimension(:) :: offset
    integer                                                                                            :: i                           , &
         &                                                                                                k                           , &
         &                                                                                                n                           , &
         &                                                                                                count_                      , &
         &                                                                                                countNodes                  , &
         &                                                                                                indexActive                 , &
         &                                                                                                strideSubresolution
    double precision                                                                                   :: delta                       , &
         &                                                                                                timePresent                 , &
         &                                                                                                growthCurrent

    call displayMessage('tabulating progenitor expectation for constrained branch',verbosityLevelWorking)
    table%massResolution=massResolution
    table%logMassStep   =self%stepLogMass
    table%logMassMinimum=log(massResolution)
    table%countMass     =ceiling((log(massMaximum)-table%logMassMinimum)/table%logMassStep)+3
    table%logMassMaximum=table%logMassMinimum+dble(table%countMass-3)*table%logMassStep
    table%deltaStep     =self%stepDelta
    table%deltaMaximum  =self%criticalOverdensityConstrained
    table%countDelta    =ceiling((table%deltaMaximum-deltaMinimum)/table%deltaStep)+2
    table%deltaMinimum  =table%deltaMaximum-dble(table%countDelta-2)*table%deltaStep
    allocate(table%H(table%countMass,table%countDelta))
    allocate(logMass              (table%countMass  ))
    allocate(H                    (table%countMass  ))
    allocate(gain                 (table%countMass  ))
    allocate(loss                 (table%countMass  ))
    allocate(drift                (table%countMass  ))
    allocate(HShifted             (table%countMass  ))
    allocate(fractionSubresolution(table%countMass  ))
    allocate(growthFactor         (table%countMass  ))
    allocate(slope                (table%countMass  ))
    allocate(offset               (table%countMass+1))
    fractionDrift      =min(fractionDriftMaximum,fractionDriftWindow*self%windowLogMass)
    strideSubresolution=max(1,nint(stepLogSubresolution/table%logMassStep))
    ! Halos can not gain mass going back in time, so the expectation vanishes, at all critical overdensities, for masses below the
    ! window. Two cells of margin allow for the terminal condition and the interpolation. Masses below this edge need no quadrature.
    logMassEdge=log(self%massConstrained)-self%windowLogMass-2.0d0*table%logMassStep
    do i=1,table%countMass
       logMass(i)=table%logMassMinimum+dble(i-1)*table%logMassStep
    end do
    indexActive=table%countMass+1
    do i=1,table%countMass
       if (logMass(i) >= logMassEdge) then
          indexActive=i
          exit
       end if
    end do
    countNodes=0
    do i=indexActive,table%countMass
       call quadratureMass(exp(logMass(i)),countNodes)
    end do
    allocate(logDrawn     (countNodes))
    allocate(logComplement(countNodes))
    allocate(weight       (countNodes))
    ! The terminal condition is the fraction of each cell which lies inside the window.
    do i=1,table%countMass
       count_=0
       do k=-countSample,countSample
          if (abs(logMass(i)+0.5d0*dble(k)/dble(countSample)*table%logMassStep-log(self%massConstrained)) < self%windowLogMass) count_=count_+1
       end do
       H(i)=dble(count_)/dble(2*countSample+1)
    end do
    table%H(:,1)=H
    timePresent =self%cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0)
    do n=2,table%countDelta
       delta=table%deltaMaximum-dble(n-1)*table%deltaStep
       if (mod(n-2,stepsRebuild) == 0) call rebuild(delta)
       ! Fritsch-Butland slopes for the monotone interpolation of the current solution. That at the final point is never used.
       slope(1)=(H(2)-H(1))/table%logMassStep
       do i=2,table%countMass-1
          slope(i)=slopeMonotone((H(i)-H(i-1))/table%logMassStep,(H(i+1)-H(i))/table%logMassStep)
       end do
       slope(table%countMass)=0.0d0
       do i=1,table%countMass
          gain(i)=0.0d0
          do k=offset(i),offset(i+1)-1
             gain(i)=+gain(i)+weight(k)*(interpolate(logDrawn(k),i)+interpolate(logComplement(k),i))
          end do
          HShifted(i)=interpolate(logMass(i)-drift(i)*table%deltaStep,i)
       end do
       H           =max(HShifted+table%deltaStep*(gain-loss*H),0.0d0)
       table%H(:,n)=H
    end do
    return

  contains

    subroutine rebuild(deltaNow)
      !!{RST
      Compute the quadrature weights, loss rates, and drift rates for all masses at the given critical overdensity. Splits whose
      smaller member is small are treated as a continuous drift of the larger member.
      !!}
      double precision, intent(in   )            :: deltaNow
      double precision, dimension(countDrift)    :: logSmallerDrift, integrandDrift
      double precision                           :: time           , massParent                , &
           &                                        massLower      , massUpper                 , &
           &                                        step           , x                         , &
           &                                        integral       , fractionSubresolutionUpper
      integer                                    :: iMass          , j                         , &
           &                                        k              , k_                        , &
           &                                        iLower
      logical                                    :: computedBeyond

      time=self%criticalOverdensity_%timeOfCollapse(criticalOverdensity=deltaNow,mass=self%massConstrained,node=node)
      ! Branching rates are per unit critical overdensity at the current time, while the critical overdensity used here is scaled
      ! to the present day. The tree builder converts between these using the growth factor of the root variance, and so must we.
      do iMass=1,table%countMass
         growthFactor(iMass)=+self%cosmologicalMassVariance_%rootVariance(time=time       ,mass=exp(logMass(iMass))) &
              &              /self%cosmologicalMassVariance_%rootVariance(time=timePresent,mass=exp(logMass(iMass)))
      end do
      ! The sub-resolution fraction is expensive, but smooth in mass, so is evaluated only on a coarse lattice of masses, and
      ! interpolated linearly between them. The lattice is anchored at the first active mass, and continues past the end of the
      ! table if necessary, so that the interpolated values do not depend on the extent of the table.
      fractionSubresolution=0.0d0
      do iMass=indexActive,table%countMass,strideSubresolution
         fractionSubresolution(iMass)=fractionSubresolutionAt(iMass,deltaNow,time)
      end do
      computedBeyond=.false.
      do iMass=indexActive,table%countMass
         if (mod(iMass-indexActive,strideSubresolution) == 0) cycle
         iLower=indexActive+strideSubresolution*((iMass-indexActive)/strideSubresolution)
         j     =iLower+strideSubresolution
         if (j <= table%countMass) then
            fractionSubresolutionUpper=fractionSubresolution(j)
         else if (.not.computedBeyond) then
            ! The lattice point beyond the end of the table is the same for all remaining masses, so is evaluated only once.
            fractionSubresolutionUpper=fractionSubresolutionAt(j,deltaNow,time)
            computedBeyond            =.true.
         end if
         fractionSubresolution(iMass)=+fractionSubresolution(iLower)                              &
              &                       +(fractionSubresolutionUpper-fractionSubresolution(iLower)) &
              &                       *dble(iMass-iLower)                                         &
              &                       /dble(j    -iLower)
      end do
      k_=1
      do iMass=1,table%countMass
         massParent   =exp(logMass(iMass))
         growthCurrent=growthFactor(iMass)
         offset(iMass)=k_
         loss  (iMass)=0.0d0
         drift (iMass)=0.0d0
         if (iMass < indexActive) cycle
         call quadratureMass(massParent,k_,deltaNow,time,loss(iMass))
         ! Drift from splits whose smaller member, of mass x, is small, integrated over ln x in two parts, divided at the resolution,
         ! where draws of the smaller member begin to contribute.
         integral=0.0d0
         do j=1,2
            if (j == 1) then
               ! If only the smaller member of a split is drawn, no draws have a sub-resolution complement.
               if (self%drawsLowerHalfOnly) cycle
               massLower=log(max(1.0d-10*massParent,self%massComplementMinimum))
               massUpper=log(min(massResolution,fractionDrift*massParent))
            else
               massLower=log(    massResolution                          )
               massUpper=log(                   fractionDrift*massParent )
            end if
            if (massUpper <= massLower) cycle
            step=(massUpper-massLower)/dble(countDrift-1)
            do k=1,countDrift
               logSmallerDrift(k)=massLower+dble(k-1)*step
               x                 =exp(logSmallerDrift(k))
               integrandDrift (k)=x*pairRate(massParent,deltaNow,time,x,j == 2)*x
            end do
            integral=integral+integrateTrapezoidal(logSmallerDrift,integrandDrift)
         end do
         drift(iMass)=integral/massParent+fractionSubresolution(iMass)
      end do
      offset(table%countMass+1)=k_
      return
    end subroutine rebuild

    double precision function fractionSubresolutionAt(iMass,deltaNow,time)
      !!{RST
      The sub-resolution fraction, per unit present-day-scaled critical overdensity, at the given point of the mass lattice, which
      may lie beyond the end of the table.
      !!}
      integer         , intent(in   ) :: iMass
      double precision, intent(in   ) :: deltaNow   , time
      double precision                :: massLattice

      massLattice           =+exp(table%logMassMinimum+dble(iMass-1)*table%logMassStep)
      fractionSubresolutionAt=+  self%mergerTreeBranchingProbability_%fractionSubresolution(     massLattice,deltaNow,     time       ,min(massResolution,massLattice),node) &
           &                  *(                                                                                                                                             &
           &                    +self%cosmologicalMassVariance_      %rootVariance         (mass=massLattice         ,time=time                                            ) &
           &                    /self%cosmologicalMassVariance_      %rootVariance         (mass=massLattice         ,time=timePresent                                     ) &
           &                   )
      return
    end function fractionSubresolutionAt

    subroutine quadratureMass(massParent,countNodes,deltaNow,time,loss)
      !!{RST
      Count, or, if ``deltaNow`` is present, also set, the quadrature nodes for a parent halo, in terms of the smaller member of each
      split: splits above the drift zone, and resolved secondaries inside the drift zone, which can host progenitors while the
      larger member is handled by the drift.
      !!}
      double precision, intent(in   )           :: massParent
      integer         , intent(inout)           :: countNodes
      double precision, intent(in   ), optional :: deltaNow    , time
      double precision, intent(inout), optional :: loss
      double precision                          :: logMassLower

      ! Splits are divided at the resolution, where draws of the smaller member begin to contribute. Below it, only draws of the
      ! larger member do so, and there are none of these if only the smaller member of a split is drawn.
      logMassLower=log(fractionDrift*massParent)
      if (fractionDrift*massParent < massResolution) then
         if (.not.self%drawsLowerHalfOnly) call quadratureSegment(massParent,logMassLower,log(min(massResolution,0.5d0*massParent)),kindSplit,countNodes,deltaNow,time,loss)
         logMassLower=log(massResolution)
      end if
      call quadratureSegment(massParent,logMassLower,log(0.5d0*massParent),kindSplit,countNodes,deltaNow,time,loss)
      if (fractionDrift*massParent > massResolution) call quadratureSegment(massParent,log(massResolution),log(fractionDrift*massParent),kindSecondary,countNodes,deltaNow,time,loss)
      return
    end subroutine quadratureMass

    subroutine quadratureSegment(massParent,logMassLower,logMassUpper,kind,countNodes,deltaNow,time,loss)
      !!{RST
      Count, or set, the trapezoidal quadrature nodes for one segment, in :math:`\ln x` where :math:`x` is the smaller member of
      the split. Above the window edge, where the expectation at :math:`x` can be non-zero, nodes are
      spaced no more widely than the mass grid, so that the window is resolved and the quadrature is refined along with the grid.
      Below it only the expectation at :math:`M-x` matters, which varies more slowly with :math:`\ln x` by a factor
      :math:`x/(M-x)`, so coarser nodes suffice, and secondaries there can host no progenitors.
      !!}
      double precision, intent(in   )           :: massParent  , logMassLower, &
           &                                       logMassUpper
      integer         , intent(in   )           :: kind
      integer         , intent(inout)           :: countNodes
      double precision, intent(in   ), optional :: deltaNow    , time
      double precision, intent(inout), optional :: loss
      double precision                          :: logMassSplit, a           , &
           &                                       b           , spacing     , &
           &                                       step        , x
      logical                                   :: resolved
      integer                                   :: part        , count       , &
           &                                       j

      ! Segments either lie wholly below the resolution or begin at or above it.
      resolved    =logMassLower >= log(massResolution)
      logMassSplit=max(min(logMassEdge,logMassUpper),logMassLower)
      do part=1,2
         if (part == 1) then
            if (kind == kindSecondary) cycle
            a      =logMassLower
            b      =logMassSplit
            spacing=min(stepLogMassCoarse,table%logMassStep*(massParent-exp(b))/exp(b))
         else
            a      =logMassSplit
            b      =logMassUpper
            spacing=table%logMassStep
         end if
         if (b <= a) cycle
         count=max(ceiling((b-a)/spacing),1)+1
         if (.not.present(deltaNow)) then
            countNodes=countNodes+count
            cycle
         end if
         step=(b-a)/dble(count-1)
         do j=1,count
            x=exp(a+dble(j-1)*step)
            select case (kind)
            case (kindSplit    )
               logDrawn     (countNodes)= log (           x)
               logComplement(countNodes)= log (massParent-x)
            case (kindSecondary)
               logDrawn     (countNodes)=-huge(0.0d0       )
               logComplement(countNodes)= log (           x)
            end select
            weight(countNodes)=pairRate(massParent,deltaNow,time,x,resolved)*x*step
            if (j == 1 .or. j == count) weight(countNodes)=0.5d0*weight(countNodes)
            if (kind /= kindSecondary) loss=loss+weight(countNodes)
            countNodes=countNodes+1
         end do
      end do
      return
    end subroutine quadratureSegment

    double precision function drawRate(massParent,deltaNow,time,massDrawn)
      !!{RST
      The rate per unit mass and per unit present-day-scaled critical overdensity at which the given mass is drawn.
      !!}
      double precision, intent(in   ) :: massParent, deltaNow , &
           &                             time      , massDrawn

      drawRate=constraintConditionedRateDraw(self,massParent,deltaNow,time,massDrawn,node)*growthCurrent
      return
    end function drawRate

    double precision function pairRate(massParent,deltaNow,time,massSmaller,resolved)
      !!{RST
      The rate per unit mass of the smaller member, and per unit present-day-scaled critical overdensity, of splits whose smaller
      member has the given mass, :math:`x \le M/2`. This is :math:`p(x)+p(M-x)`. The first term is omitted unless ``resolved`` is
      true, since draws below the resolution are sub-resolution accretion, included in the drift through the sub-resolution
      fraction. The caller states this for a whole segment, rather than it being decided by comparing :math:`x` with the
      resolution, since a node at the end of a segment which lies at the resolution may round to either side of it. The second is
      non-zero only if the wrapped object uses the full range of its distribution function, and is omitted otherwise, since at
      :math:`x=M/2` it would count the draw twice.
      !!}
      double precision, intent(in   ) :: massParent, deltaNow   , &
           &                             time      , massSmaller
      logical         , intent(in   ) :: resolved

      pairRate=0.0d0
      ! The node at the end of a segment at M/2 may round to slightly above it, where an object which draws only the smaller member
      ! of a split gives zero rate, so the mass is limited to M/2.
      if (resolved                     ) pairRate=         drawRate(massParent,deltaNow,time,min(massSmaller,0.5d0*massParent))
      if (.not.self%drawsLowerHalfOnly ) pairRate=pairRate+drawRate(massParent,deltaNow,time,massParent-massSmaller           )
      return
    end function pairRate

    double precision function interpolate(x,iMass)
      !!{RST
      Monotone cubic interpolation of the current solution, using only the solution at masses up to that of point ``iMass``, which is
      being computed. Zero below the mass resolution.
      !!}
      double precision, intent(in   ) :: x
      integer         , intent(in   ) :: iMass
      double precision                :: slopeUpper   , slopeBelow, &
           &                             slopeInterval, u         , &
           &                             t
      integer                         :: k

      interpolate=0.0d0
      if (x < table%logMassMinimum) return
      if (iMass == 1) then
         interpolate=H(1)
         return
      end if
      ! Find the interval, of which point k is the lower end. Points lie exactly on the lattice of masses, so all tables agree on the
      ! interval and the position within it.
      u=(x-table%logMassMinimum)/table%logMassStep
      k=min(int(u)+1,iMass-1)
      t=min(u-dble(k-1),1.0d0)
      if (k+1 == iMass) then
         ! In the interval ending at the point being computed, the Fritsch-Butland slope at that point would depend on the solution
         ! at the next point. Use instead the one-sided, three-point (second order) estimate, limited to preserve monotonicity, that
         ! is commonly used at the ends of monotone splines. A first order estimate here (the slope of the interval) makes the drift
         ! diffusive, and smears the edges of the window.
         slopeInterval=(H(iMass)-H(iMass-1))/table%logMassStep
         if (iMass == 2) then
            slopeUpper=slopeInterval
         else
            slopeBelow=(H(iMass-1)-H(iMass-2))/table%logMassStep
            slopeUpper=0.5d0*(3.0d0*slopeInterval-slopeBelow)
            if      (slopeUpper*slopeInterval <= 0.0d0                                                     ) then
               slopeUpper=0.0d0
            else if (slopeBelow*slopeInterval <= 0.0d0 .and. abs(slopeUpper) > 3.0d0*abs(slopeInterval)) then
               slopeUpper=3.0d0*slopeInterval
            end if
         end if
      else
         slopeUpper=slope(k+1)
      end if
      interpolate=+H         (k  )                  *(+2.0d0*t**3-3.0d0*t**2+1.0d0) &
           &      +slope     (k  )*table%logMassStep*(+      t**3-2.0d0*t**2+t    ) &
           &      +H         (k+1)                  *(-2.0d0*t**3+3.0d0*t**2      ) &
           &      +slopeUpper     *table%logMassStep*(+      t**3-      t**2      )
      return
    end function interpolate

    double precision function slopeMonotone(slopeLower,slopeUpper)
      !!{RST
      The Fritsch-Butland slope at a point, given the slopes of the intervals below and above it: zero at an extremum, and otherwise
      the harmonic mean of those slopes, which preserves monotonicity.
      !!}
      double precision, intent(in   ) :: slopeLower, slopeUpper

      if (slopeLower*slopeUpper <= 0.0d0) then
         slopeMonotone=0.0d0
      else
         slopeMonotone=2.0d0/(1.0d0/slopeLower+1.0d0/slopeUpper)
      end if
      return
    end function slopeMonotone

  end subroutine constraintConditionedTableBuild
