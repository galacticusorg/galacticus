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
Contains a module which provides a class that implements critical overdensity.
!!}

module Cosmological_Density_Field
  !!{RST
  Provides an object that implements critical overdensities and halo environments.
  !!}
  use :: Cosmology_Functions, only : cosmologyFunctionsClass
  use :: Galacticus_Nodes   , only : treeNode
  use :: Linear_Growth      , only : linearGrowthClass
  use :: Tables             , only : table1DLinearLinear
  use :: Root_Finder        , only : rootFinder

  private

  !![
  <functionClass docformat="rst">
   <name>criticalOverdensity</name>
   <descriptiveName>Critical Overdensity</descriptiveName>
   <description>
   Object providing critical overdensities for gravitational collapse---the linear theory overdensity :math:`\delta_\mathrm{c}` that a region must have in order to have collapsed by a given cosmic time. In the Einstein-de Sitter cosmology :math:`\delta_\mathrm{c} \approx 1.686`; implementations may include corrections for dark energy, ellipsoidal collapse, or environmental density. The critical overdensity enters the Press-Schechter and excursion-set formalisms that predict the halo mass function and merger tree branching probabilities.
   </description>
   <default>sphericalCollapseClsnlssMttrCsmlgclCnstnt</default>
   <destructor>
    <modules>
     <name>Events_Hooks</name>
     <only>calculationResetEvent, openMPThreadBindingAllLevels</only>
    </modules>
    <code>
     if (calculationResetEvent%isAttached(self,criticalOverdensityCalculationReset)) call calculationResetEvent%detach(self,criticalOverdensityCalculationReset)
     return
    </code>
   </destructor>
   <method name="value" >
    <description>
    Return the linear theory critical overdensity :math:`\delta_\mathrm{c}` for gravitational collapse at the specified cosmic time and optional halo mass, accepting either a cosmic time or expansion factor to identify the epoch.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision          , intent(in   ), optional :: time      , expansionFactor</argument>
    <argument>logical                   , intent(in   ), optional :: collapsing                 </argument>
    <argument>double precision          , intent(in   ), optional :: mass                       </argument>
    <argument>type            (treeNode), intent(inout), optional :: node                       </argument>
   </method>
   <method name="timeOfCollapse" >
    <description>
    Returns the time of collapse for a perturbation of linear theory overdensity ``criticalOverdensity``.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>double precision          , intent(in   )                   :: criticalOverdensity</argument>
    <argument>double precision          , intent(in   ), optional         :: mass               </argument>
    <argument>type            (treeNode), intent(inout), optional, target :: node               </argument>
    <function>criticalOverdensityTimeOfCollapse</function>
   </method>
   <method name="collapsingMass" >
    <description>
    Return the mass :math:`M_*(t)` of halos just collapsing at the given cosmic time (or expansion factor), i.e. the mass at which :math:`\sigma(M_*,t) = \delta_\mathrm{c}(t)`.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Root_Finder Error</modules>
    <argument>double precision          , intent(in   ), optional         :: time      , expansionFactor</argument>
    <argument>logical                   , intent(in   ), optional         :: collapsing                 </argument>
    <argument>type            (treeNode), intent(inout), optional, target :: node                       </argument>
    <code>
     double precision            , parameter :: massGuess        =1.0d+13, toleranceAbsolute=0.0d+00, &amp;
          &amp;                                 toleranceRelative=1.0d-06, massTiny         =1.0d-30
     type            (rootFinder), save      :: finder
     logical                     , save      :: finderInitialized=.false.
     !$omp threadprivate(finder,finderInitialized)
     integer                                                    :: status
     double precision                                           :: collapseTime
     call self%cosmologyFunctions_%epochValidate(time,expansionFactor,collapsing,timeOut=collapseTime)
     if (.not.finderInitialized) then
        finder=rootFinder(                                                             &amp;
             &amp;        rootFunction                 =collapsingMassRoot           , &amp;
             &amp;        toleranceAbsolute            =toleranceAbsolute            , &amp;
             &amp;        toleranceRelative            =toleranceRelative            , &amp;
             &amp;        rangeExpandUpward            =2.0d0                        , &amp;
             &amp;        rangeExpandDownward          =0.5d0                        , &amp;
             &amp;        rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive, &amp;
             &amp;        rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative, &amp;
             &amp;        rangeDownwardLimit           =massTiny                     , &amp;
             &amp;        rangeExpandType              =rangeExpandMultiplicative      &amp;
             &amp;       )
        finderInitialized=.true.
     end if
     ! If the critical overdensity is non-positive (as can occur if a large-scale environmental overdensity is included in it)
     ! then σ(M) &gt; δ_c on all mass scales - all masses have collapsed, and there is no root to find.
     if (self%value(time=collapseTime,mass=massGuess,node=node) &lt;= 0.0d0) then
        criticalOverdensityCollapsingMass=huge(0.0d0)
        return
     end if
     globalSelf                           => self
     self      %time                      =  collapseTime
     self      %nodePresent               =  present(node)
     if (self%nodePresent) self%node      =>         node
     criticalOverdensityCollapsingMass=finder%find(rootGuess=massGuess,status=status)
     if (status == errorStatusOutOfRange) criticalOverdensityCollapsingMass=0.0d0
     return
    </code>
   </method>
   <method name="gradientTime" >
    <description>
    Return the derivative with respect to time of the linear theory critical overdensity for collapse at the given cosmic time.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision          , intent(in   ), optional :: time      , expansionFactor</argument>
    <argument>logical                   , intent(in   ), optional :: collapsing                 </argument>
    <argument>double precision          , intent(in   ), optional :: mass                       </argument>
    <argument>type            (treeNode), intent(inout), optional :: node                       </argument>
   </method>
   <method name="gradientMass" >
    <description>
    Return the derivative with respect to mass of the linear theory critical overdensity for collapse at the given cosmic time.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision          , intent(in   ), optional :: time      , expansionFactor</argument>
    <argument>logical                   , intent(in   ), optional :: collapsing                 </argument>
    <argument>double precision          , intent(in   ), optional :: mass                       </argument>
    <argument>type            (treeNode), intent(inout), optional :: node                       </argument>
   </method>
   <method name="isMassDependent" >
    <description>
    Return true if the critical overdensity :math:`\delta_\mathrm{c}` depends on halo mass (as in ellipsoidal collapse models), signaling that the mass argument must be supplied and cached values are mass-specific.
    </description>
    <type>logical</type>
    <pass>yes</pass>
   </method>
   <method name="isNodeDependent" >
    <description>
    Return true if the critical overdensity is dependent on the ``node`` object (not just the ``node%hostTree`` object).
    </description>
    <type>logical</type>
    <pass>yes</pass>
   </method>
   <method name="isTreeDependent" >
    <description>
    Return true if the critical overdensity is dependent on the ``node%hostTree`` object.
    </description>
    <type>logical</type>
    <pass>yes</pass>
   </method>
   <data>integer         (kind_int8                    )                            :: lastUniqueID                =  -1_kind_int8, lastTreeID                 =-1_kind_int8</data>
   <data>double precision                                                           :: countTimeCollapsePerUnit    =   1.0d4                                                </data>
   <data>double precision                                                           :: criticalOverdensityTarget                  , mass                                    </data>
   <data>double precision                                                           :: time                                       , timeNow                    =-huge(0.0d0)</data>
   <data>double precision                                                           :: timeOfCollapsePrevious      =  -huge(0.0d0), criticalOverdensityPrevious=-huge(0.0d0)</data>
   <data>double precision                                                           :: massPrevious                =  -huge(0.0d0)                                          </data>
   <data>type            (table1DLinearLinear          )                            :: collapseThreshold                                                                    </data>
   <data>double precision                                                           :: collapseThresholdMinimum                   , collapseThresholdMaximum                </data>
   <data>logical                                                                    :: collapseThresholdInitialized=.false.                                                 </data>
   <data>logical                                        , allocatable, dimension(:) :: collapseThresholdEvaluated                                                           </data>
   <data>double precision                                                           :: collapseThresholdTimePresent               , collapseThresholdOverdensityPresent     </data>
   <data>integer         (kind_int8                    )                            :: collapseThresholdTreeID     =  -1_kind_int8                                          </data>
   <data>type            (treeNode                     ), pointer                   :: node                                                                                 </data>
   <data>logical                                                                    :: massPresent                                , nodePresent                             </data>
   <data>logical                                                                    :: treePresent                                                                          </data>
   <data>logical                                                                    :: dependenciesInitialized     =  .false.     , isMassDependent_                        </data>
   <data>logical                                                                    :: isNodeDependent_                           , isTreeDependent_                        </data>
   <data>class           (cosmologyFunctionsClass      ), pointer                   :: cosmologyFunctions_         => null()                                                </data>
   <data>class           (linearGrowthClass            ), pointer                   :: linearGrowth_               => null()                                                </data>
   <data>class           (cosmologicalMassVarianceClass), pointer                   :: cosmologicalMassVariance_   => null()                                                </data>
   <data>type            (rootFinder                   ), allocatable               :: finderTimeOfCollapse                                                                 </data>
   <data>
    <scope>module</scope>
    <threadprivate>yes</threadprivate>
    <content>class(criticalOverdensityClass), pointer :: globalSelf => null()</content>
   </data>
   <autoHook>
    <modules>
     <name>Events_Hooks</name>
     <only>calculationResetEvent, openMPThreadBindingAllLevels</only>
    </modules>
    <code>
     call calculationResetEvent%attach(self,criticalOverdensityCalculationReset,openMPThreadBindingAllLevels,label='criticalOverdensity')
     return
    </code>
   </autoHook>
  </functionClass>
  !!]

  !![
  <functionClass docformat="rst">
   <name>haloEnvironment</name>
   <descriptiveName>Halo Environment</descriptiveName>
   <description>
   Class providing models of the large-scale environment of dark matter halos---the linear and non-linear overdensity of the surrounding density field on a characteristic smoothing scale (typically several Mpc). Environmental overdensity modulates halo formation rates (assembly bias), the critical overdensity for collapse, and the :term:`IGM` photo-ionization background. Implementations provide the overdensity PDF/CDF, its value for individual nodes, and the radius and mean mass of the environmental region, ranging from a uniform (field) environment to constrained local density models.
   </description>
   <default>uniform</default>
   <method name="overdensityLinear" >
    <description>
    Return the linear (pre-collapse) large-scale environmental overdensity for the given ``node``, optionally evaluated at the present day rather than at the node's cosmic time. If a ``time`` (or ``expansionFactor``) is given, the overdensity is evaluated at that epoch instead of the node's cosmic time. The ``node`` may be omitted only for environments which are neither node- nor tree-dependent.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>type            (treeNode), intent(inout), optional :: node                       </argument>
    <argument>logical                   , intent(in   ), optional :: presentDay                 </argument>
    <argument>double precision          , intent(in   ), optional :: time      , expansionFactor</argument>
   </method>
   <method name="overdensityLinearGradientTime" >
    <description>
    Return the gradient with time of the environmental linear overdensity for the given ``node``. If a ``time`` (or ``expansionFactor``) is given, the gradient is evaluated at that epoch instead of the node's cosmic time. The ``node`` may be omitted only for environments which are neither node- nor tree-dependent.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>type            (treeNode), intent(inout), optional :: node                 </argument>
    <argument>double precision          , intent(in   ), optional :: time, expansionFactor</argument>
   </method>
   <method name="overdensityNonLinear" >
    <description>
    Return the non-linear (post-collapse) large-scale environmental overdensity for the given ``node``, accounting for gravitational non-linear evolution of the surrounding density field.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>type(treeNode), intent(inout) :: node</argument>
   </method>
   <method name="environmentRadius" >
    <description>
    Return the radius (in Mpc) of the spherical region over which the large-scale density is averaged to define the halo environment.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
   </method>
   <method name="environmentMass" >
    <description>
    Return the mean mass (in :math:`\mathrm{M}_\odot`) enclosed within the environmental smoothing region, equal to the background matter density times the volume of the sphere of radius ``environmentRadius``.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
   </method>  
   <method name="overdensityLinearMinimum" >
    <description>
    Return the minimum linear overdensity for which the environmental overdensity :term:`PDF` is non-zero.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <code>
      !$GLC attributes unused :: self
      haloEnvironmentOverdensityLinearMinimum=-huge(0.0d0)
    </code>
   </method>
   <method name="overdensityLinearMaximum" >
    <description>
    Return the maximum linear overdensity for which the environmental overdensity :term:`PDF` is non-zero.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <code>
      !$GLC attributes unused :: self
      haloEnvironmentOverdensityLinearMaximum=+huge(0.0d0)
    </code>
   </method>
   <method name="pdf" >
    <description>
    Return the :term:`PDF` of the environmental overdensity for the given overdensity.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: overdensity</argument>
   </method>
   <method name="cdf" >
    <description>
    Return the :term:`CDF` of the environmental overdensity for the given overdensity.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: overdensity</argument>
   </method>
   <method name="overdensityLinearSet" >
    <description>
    Set the linear environmental overdensity for the given ``node``, allowing external code (e.g., constrained realization samplers) to assign a specific large-scale density to the node's host region.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <argument>type            (treeNode), intent(inout) :: node</argument>
    <argument>double precision          , intent(in   ) :: overdensity</argument>
   </method>
   <method name="overdensityIsSettable" >
    <description>
    Return true if the environmental overdensity can be set externally via ``overdensityLinearSet``, allowing the caller to determine at runtime whether the environment model supports direct assignment.
    </description>
    <type>logical</type>
    <pass>yes</pass>
    <code>
      !$GLC attributes unused :: self
      haloEnvironmentOverdensityIsSettable=.true.
    </code>
   </method>
   <method name="volumeFractionOccupied" >
    <description>
    Return the fraction of the volume occupied by the regions described by this environment.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <code>
      !$GLC attributes unused :: self
      haloEnvironmentVolumeFractionOccupied=1.0d0
    </code>
   </method>
   <method name="isNodeDependent" >
    <description>
    Return true if the environment is node dependent (but false if the only dependency on the node is via its host tree).
    </description>
    <type>logical</type>
    <pass>yes</pass>
    <code>
      !$GLC attributes unused :: self
      haloEnvironmentIsNodeDependent=.true.
    </code>
   </method>
   <method name="isTreeDependent" >
    <description>
    Return true if the environmental overdensity depends on the host merger tree (i.e., on ``node%hostTree``), as opposed to depending only on the individual node or being completely node-independent.
    </description>
    <type>logical</type>
    <pass>yes</pass>
    <code>
      !$GLC attributes unused :: self
      haloEnvironmentIsTreeDependent=.true.
    </code>
   </method>
  </functionClass>
  !!]

  !![
  <functionClass docformat="rst">
   <name>cosmologicalMassVariance</name>
   <descriptiveName>Mass Variance of Cosmological Density Field</descriptiveName>
   <description>
   Class providing the rms mass variance :math:`\sigma(M,t)` of the cosmological density field---the standard deviation of the linear density contrast when smoothed on the scale enclosing mass :math:`M` at cosmic time :math:`t`. The variance is the fundamental ingredient of the Press-Schechter and excursion-set formalisms: the halo mass function, merger tree branching rates, and bias all depend on :math:`\sigma(M)` and its logarithmic gradient :math:`\mathrm{d}\ln\sigma/\mathrm{d}\ln M`. Implementations typically filter the linear matter power spectrum through a window function (e.g. top-hat in real space) and integrate over wavenumber, with normalization set by that of the power spectrum (see :galacticus-class:`powerSpectrumNormalizer`).
   </description>
   <default>filteredPower</default>
   <method name="sigma8" >
    <description>
    Return :math:`\sigma_8`, the rms linear density fluctuation at the present day smoothed with a top-hat filter of radius :math:`8\,h^{-1}\,\mathrm{Mpc}`, as computed from the (normalized) power spectrum.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
   </method>
   <method name="rootVariance" >
    <description>
    Return :math:`\sigma(M,t)`, the rms linear density contrast smoothed on the scale enclosing mass :math:`M` at cosmic time :math:`t`, computed from the filtered linear matter power spectrum and used as the fundamental input to excursion-set and Press-Schechter halo statistics.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: mass, time</argument>
   </method>
   <method name="rootVarianceLogarithmicGradient" >
    <description>
    Return the logarithmic gradient of the root-variance of the cosmological density field with respect to mass.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: mass, time</argument>
   </method>
   <method name="rootVarianceLogarithmicGradientTime" >
    <description>
    Return the logarithmic gradient of the root-variance of the cosmological density field with respect to time.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: mass, time</argument>
   </method>
   <method name="rootVarianceAndLogarithmicGradient" >
    <description>
    Return the value and logarithmic gradient with respect to mass of the root-variance of the cosmological density field.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: mass        , time</argument>
    <argument>double precision, intent(  out) :: rootVariance, rootVarianceLogarithmicGradient</argument>
   </method>
   <method name="mass" >
    <description>
    Return the mass corresponding to the given ``rootVariance`` of the cosmological density field.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: rootVariance, time</argument>
   </method>
   <method name="growthIsMassDependent" >
    <description>
    Return true if the growth of :math:`\sigma(M,t)` with cosmic time is mass-dependent (e.g. in warm or fuzzy dark matter models where the transfer function suppresses power on small scales), requiring the variance to be recomputed at each mass when the epoch changes.
    </description>
    <type>logical</type>
    <pass>yes</pass>
   </method>
  </functionClass>
  !!]

contains

  double precision function criticalOverdensityTimeOfCollapse(self,criticalOverdensity,mass,node,status)
    !!{RST
    Returns the time of collapse for a perturbation of linear theory overdensity ``criticalOverdensity``.
    !!}
    use :: Cosmology_Functions, only : timeToleranceRelativeBigCrunch
    use :: Root_Finder        , only : rangeExpandMultiplicative     , rangeExpandSignExpectNegative, rangeExpandSignExpectPositive
    use :: Error              , only : Error_Report                  , errorStatusSuccess           , errorStatusOutOfRange
    use :: Numerical_Ranges   , only : Range_Pinned                  , rangeLattice                 , gridSchemePerUnit
    implicit none
    class           (criticalOverdensityClass), intent(inout)              , target :: self
    double precision                          , intent(in   )                       :: criticalOverdensity
    double precision                          , intent(in   ), optional             :: mass
    type            (treeNode                ), intent(inout), optional    , target :: node
    integer                                   , intent(  out), optional             :: status
    double precision                          , parameter                           :: toleranceRelative                =1.0d-12   , toleranceAbsolute       =0.0d0, &
         &                                                                             fractionTimeCollapseGrowthMinimum=1.0d-03
    logical                                   , allocatable  , dimension(:)         :: isComputed                                  , isEvaluated
    double precision                                                                :: timeBigCrunch                               , timeGuess                     , &
         &                                                                             collapseThresholdMinimum                    , collapseThresholdMaximum      , &
         &                                                                             collapseTimeUpperLimit                      , timeUpperLimit                , &
         &                                                                             overdensityPresent
    type            (rangeLattice            )                                      :: lattice
    logical                                                                         :: updateResult                                , useTable                      , &
         &                                                                             extendTable
    integer                                                                         :: i                                           , j                             , &
         &                                                                             iPreserved                                  , countThresholds

    ! Assume a successful calculation by default.
    if (present(status)) status=errorStatusSuccess    
    ! Determine dependencies.
    if (.not.self%dependenciesInitialized) then
       self%isMassDependent_       =self%isMassDependent() .or. self%cosmologicalMassVariance_%growthIsMassDependent()
       self%isNodeDependent_       =self%isNodeDependent()
       self%isTreeDependent_       =self%isTreeDependent()
       self%dependenciesInitialized=.true.
    end if
    ! Determine which arguments are present and not ignorable.
    self%massPresent=present(mass).and.self%isMassDependent_
    self%nodePresent=present(node).and.self%isNodeDependent_
    self%treePresent=present(node).and.self%isTreeDependent_
    ! Determine if the memoized value must be updated.
    updateResult=.false.
    if (criticalOverdensity /= self%criticalOverdensityPrevious) updateResult=.true.
    if (self%massPresent) then
       if (mass                              /= self%massPrevious) updateResult=.true.
    else
       if (-huge(0.0d0)                      /= self%massPrevious) updateResult=.true.
    end if
    if (self%nodePresent) then
       if (node                  %uniqueID() /= self%lastUniqueID) updateResult=.true.
    else
       if (-1_kind_int8                      /= self%lastUniqueID) updateResult=.true.
    end if
    if (self%treePresent) then
       if (node%hostTree%nodeBase%uniqueID() /= self%lastTreeID  ) updateResult=.true.
    else
       if (-1_kind_int8                      /= self%lastTreeID  ) updateResult=.true.
    end if
     ! Recompute memoized value if necessary.
    if (updateResult) then
       if (self%massPresent) then
          self%massPrevious=mass
       else
          self%massPrevious=-huge(0.0d0)
       end if
       if (self%nodePresent) then
          self%lastUniqueID=node         %uniqueID()
       else
          self%lastUniqueID=-1_kind_int8
       end if
       if (self%treePresent) then
          self%lastTreeID  =node%hostTree%nodeBase%uniqueID()
       else
          self%lastTreeID  =-1_kind_int8
       end if
       self%criticalOverdensityPrevious=criticalOverdensity
       if (self%timeNow < 0.0d0) self%timeNow=self%cosmologyFunctions_%cosmicTime(1.0d0)
       timeBigCrunch=self%cosmologyFunctions_%timeBigCrunch()
       if (timeBigCrunch < 0.0d0) then
          timeBigCrunch=huge(0.0d0)
       else
          timeBigCrunch=timeBigCrunch*(1.0d0-timeToleranceRelativeBigCrunch)
          ! Check for critical overdensity for collapse exceeding that at the Big Crunch.
          if     (                                                                                           &
               &   +criticalOverdensity                                                                      &
               &  <=                                                                                         &
               &   +self                          %value       (time=     timeBigCrunch,mass=mass,node=node) &
               &   *self%cosmologicalMassVariance_%rootVariance(time=self%timeNow      ,mass=mass          ) &
               &   /self%cosmologicalMassVariance_%rootVariance(time=     timeBigCrunch,mass=mass          ) &
               & ) then
             ! Return a collapse time close to the Big Crunch in this case (and memoize it, as the memo keys have already been
             ! updated).
             self%timeOfCollapsePrevious      =timeBigCrunch
             criticalOverdensityTimeOfCollapse=timeBigCrunch
             return
          end if
       end if
       if (.not.allocated(self%finderTimeOfCollapse)) then
          allocate(self%finderTimeOfCollapse)
          self%finderTimeOfCollapse=rootFinder(rootFunction=collapseTimeRoot,toleranceAbsolute=toleranceAbsolute,toleranceRelative=toleranceRelative)
          call self%finderTimeOfCollapse%rangeExpand(                                                             &
               &                                     rangeExpandUpward            =2.0d0                        , &
               &                                     rangeExpandDownward          =0.5d0                        , &
               &                                     rangeExpandDownwardSignExpect=rangeExpandSignExpectNegative, &
               &                                     rangeExpandUpwardSignExpect  =rangeExpandSignExpectPositive, &
               &                                     rangeUpwardLimit             =timeBigCrunch                , &
               &                                     rangeExpandType              =rangeExpandMultiplicative      &
               &                                    )
       end if
       globalSelf => self
       if     (                   &
            &   self%massPresent  &
            & ) self%mass =  mass
       if     (                   &
            &   self%nodePresent  &
            &  .or.               &
            &   self%treePresent  &
            & ) self%node => node
       if (self%massPresent) then
          self%criticalOverdensityTarget=criticalOverdensity/self%cosmologicalMassVariance_%rootVariance(mass,self%timeNow)
       else
          self%criticalOverdensityTarget=criticalOverdensity
       end if
       if (.not.self%massPresent.and..not.self%nodePresent) then
          ! There is no dependency on mass, or the node. If there is dependency on the tree, then, if the tree differs from the
          ! tree for which the table was built we must destroy the previously made table, as our tree has changed. The table is
          ! valid only for the tree (or for the tree-independent case, with ID -1) for which it was built.
          if (self%collapseThresholdInitialized .and. self%lastTreeID /= self%collapseThresholdTreeID) then
             self%collapseThresholdInitialized=.false.
             call self%collapseThreshold%destroy()
             if (allocated(self%collapseThresholdEvaluated)) deallocate(self%collapseThresholdEvaluated)
          end if
          self%collapseThresholdTreeID=self%lastTreeID
          ! Neither the mass or the node are provided, so we can use a simple tabulation of collapse thresholds for rapid
          ! inversion. Note that we do not tabulate (by more than two lattice steps) lower than the requested threshold as in some
          ! cosmologies (e.g. with dark energy or a cosmological constant) this can require tabulating to extremely large cosmic
          ! times.
          !
          ! The tabulation is made on an absolute lattice in critical overdensity, with points at integer multiples of
          ! 1/`countTimeCollapsePerUnit`. Each point is found by a root find seeded by a guess which depends only on the
          ! critical overdensity at that point. The collapse time at each point is therefore independent of the range of the
          ! table, and of the order in which it was extended, so that the time returned for a given critical overdensity does
          ! not depend on the history of earlier requests.
          !
          ! Points are evaluated only when first needed for an interpolation. A tree-dependent table is rebuilt for each tree,
          ! and spans the full range of thresholds reached in building that tree, while only a small fraction of its points (a
          ! few thousand out of ~10⁵ for typical trees) are ever used. As the collapse time at each point does not depend on when
          ! (or whether) other points were evaluated, the interpolated results are unchanged by this.
          ! First confirm that the collapse time count is valid.
          if (self%countTimeCollapsePerUnit <= 0.0d0) call Error_Report('`countTimeCollapsePerUnit` > 0 is required'//{introspection:location})
          if (self%countTimeCollapsePerUnit /= dble(nint(self%countTimeCollapsePerUnit))) call Error_Report('`countTimeCollapsePerUnit` must be an integer'//{introspection:location})
          ! Now extend the table if needed.
          useTable   = .true.
          extendTable= .not.self%collapseThresholdInitialized              &
               &      .or.                                                 &
               &       criticalOverdensity < self%collapseThresholdMinimum &
               &      .or.                                                 &
               &       criticalOverdensity > self%collapseThresholdMaximum
          if (extendTable) then
             ! Find the range to be spanned, and check that it does not require an excessive number of points. The check is made
             ! before the lattice is constructed, as an extreme request would overflow the integer lattice indices.
             if (self%collapseThresholdInitialized) then
                collapseThresholdMinimum=min(      criticalOverdensity,self%collapseThresholdMinimum)
                collapseThresholdMaximum=max(2.0d0*criticalOverdensity,self%collapseThresholdMaximum)
             else
                collapseThresholdMinimum=      criticalOverdensity
                collapseThresholdMaximum=2.0d0*criticalOverdensity
             end if
             call collapseThresholdCountValidate(self%countTimeCollapsePerUnit*(collapseThresholdMaximum-collapseThresholdMinimum)+2.0d0,collapseThresholdMinimum,collapseThresholdMaximum)
             ! Pin the requested range onto the lattice, retaining any range already tabulated (through the union with the current
             ! lattice). A margin of one lattice step is applied, as the pinning (which tolerates round-off in the lattice
             ! coordinate) could otherwise place the lower bound fractionally above a requested threshold lying just below a lattice
             ! point. The margin is applied to the requested range only (not to the range already tabulated) so that the table does
             ! not grow by a further lattice step at its far end on each extension.
             lattice=Range_Pinned(                                                                &
                  &                              [criticalOverdensity,2.0d0*criticalOverdensity], &
                  &                              nint(self%countTimeCollapsePerUnit)            , &
                  &                              gridSchemePerUnit                              , &
                  &               marginOffset  =1.0d0/self%countTimeCollapsePerUnit            , &
                  &               anchorEvery   =1                                              , &
                  &               latticeCurrent=self%collapseThreshold%lattice                   &
                  &              )
             ! If the table is to be made, or extended to lower thresholds, check that its lowest threshold (the latest to collapse)
             ! can be reached. In some cosmologies (e.g. those with a cosmological constant) there is a limit to how much the linear
             ! growth factor can increase - and therefore some thresholds will never be reached, and the root finder would otherwise
             ! extend its search to arbitrarily late times. As the lowest threshold lies below the requested one (by the margin
             ! applied above), if it can not be reached but the requested one can, the requested one is solved for directly, without
             ! extending the table.
             if (.not.self%collapseThresholdInitialized .or. lattice%minimum() < self%collapseThresholdMinimum) then
                if (.not.collapseReachable(lattice%minimum(),timeUpperLimit)) then
                   if (collapseReachable(criticalOverdensity,timeUpperLimit)) then
                      useTable=.false.
                   else
                      ! No solution for the collapse time exists. (The memoized collapse time is reset, so that a later call with
                      ! the same arguments does not return a stale value.)
                      self%criticalOverdensityPrevious=-huge(0.0d0)
                      if (present(status)) then
                         criticalOverdensityTimeOfCollapse=-huge(0.0d0)
                         status                           =errorStatusOutOfRange
                         return
                      else
                         call Error_Report('unable to bracket collapse time - this can happen in cosmologies with a upper bound to the linear growth (e.g. cosmological constant models)'//{introspection:location})
                      end if
                   end if
                end if
             end if
          end if
          if (useTable .and. extendTable) then
             call self%collapseThreshold%extend(lattice,isComputed)
             self%collapseThresholdMinimum=lattice%minimum()
             self%collapseThresholdMaximum=lattice%maximum()
             ! Carry the record of which points have been evaluated over to the extended table. The points preserved by the
             ! extension form a contiguous block, in the same order as in the previous table.
             allocate(isEvaluated(lattice%count))
             isEvaluated=.false.
             if (allocated(self%collapseThresholdEvaluated)) then
                if (count(isComputed) /= size(self%collapseThresholdEvaluated)) call Error_Report('evaluated points do not match the previous table'//{introspection:location})
                iPreserved=findloc(isComputed,.true.,dim=1)
                isEvaluated(iPreserved:iPreserved+size(self%collapseThresholdEvaluated)-1)=self%collapseThresholdEvaluated
             end if
             call move_alloc(isEvaluated,self%collapseThresholdEvaluated)
             ! Find the critical overdensity, δ_c(t)/D(t), collapsing at the present epoch. This is used to construct the initial
             ! guess for the collapse time at each point. With a target of zero the root function returns minus this quantity.
             self%collapseThresholdTimePresent       =+self%cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0)
             self%criticalOverdensityTarget          =+0.0d0
             self%collapseThresholdOverdensityPresent=-collapseTimeRoot(self%collapseThresholdTimePresent)
             self%criticalOverdensityTarget          =+criticalOverdensity
             self%collapseThresholdInitialized       =.true.
          end if
          if (useTable) then
             ! Locate the interval of the table, [x_i,x_{i+1}), which contains the requested threshold - the interval used by the
             ! interpolation below - and evaluate the collapse times at its ends if these have not been evaluated already.
             countThresholds=self%collapseThreshold%size()
             i              =max(min(int((criticalOverdensity-self%collapseThreshold%x(1))*self%countTimeCollapsePerUnit)+1,countThresholds-1),1)
             do while (i < countThresholds-1 .and. criticalOverdensity >= self%collapseThreshold%x(i+1))
                i=i+1
             end do
             do while (i > 1                 .and. criticalOverdensity <  self%collapseThreshold%x(i  ))
                i=i-1
             end do
             do j=i,i+1
                if (self%collapseThresholdEvaluated(j)) cycle
                self%criticalOverdensityTarget=self%collapseThreshold%x(j)
                ! Construct an initial guess for the collapse time which depends only on the critical overdensity at this point,
                ! using the scaling, t ∝ [δ_c(t)/D(t)]^{-3/2}, of a matter-dominated universe. This scaling is meaningful only if
                ! both overdensities are positive - they need not be (e.g. for a critical overdensity in an overdense environment,
                ! which can be negative at the present epoch), in which case the present epoch is used as the guess.
                if (self%collapseThresholdOverdensityPresent > 0.0d0 .and. self%criticalOverdensityTarget > 0.0d0) then
                   timeGuess=+self%collapseThresholdTimePresent          &
                        &    *(                                          &
                        &      +self%collapseThresholdOverdensityPresent &
                        &      /self%criticalOverdensityTarget           &
                        &     )**1.5d0
                else
                   timeGuess=+self%collapseThresholdTimePresent
                end if
                if (timeGuess >= timeBigCrunch) timeGuess=self%collapseThresholdTimePresent
                call self%collapseThreshold%populate(self%finderTimeOfCollapse%find(rootGuess=timeGuess),j)
                self%collapseThresholdEvaluated(j)=.true.
             end do
             self%criticalOverdensityTarget=criticalOverdensity
             self%timeOfCollapsePrevious   =self%collapseThreshold%interpolate(criticalOverdensity)
          else
             ! Solve directly for the requested threshold, with an initial guess constructed as for the tabulated points above, and
             ! limited to the upper bound found when checking that the threshold can be reached.
             self%criticalOverdensityTarget=+0.0d0
             overdensityPresent            =-collapseTimeRoot(self%timeNow)
             self%criticalOverdensityTarget=+criticalOverdensity
             if (overdensityPresent > 0.0d0 .and. self%criticalOverdensityTarget > 0.0d0) then
                timeGuess=+self%timeNow                     &
                     &    *(                                &
                     &      +overdensityPresent             &
                     &      /self%criticalOverdensityTarget &
                     &     )**1.5d0
             else
                timeGuess=+self%timeNow
             end if
             timeGuess=min(timeGuess,timeUpperLimit)
             if (timeGuess >= timeBigCrunch) timeGuess=self%timeNow
             self%timeOfCollapsePrevious=self%finderTimeOfCollapse%find(rootGuess=timeGuess)
          end if
       else
          ! Check that we can find an upper bound to the collapse time. In some cosmologies (e.g. those with a cosmological
          ! constant) there is a limit to how much the linear growth factor can increase - and therefore some critical
          ! overdensities will never be reached.
          timeUpperLimit        =+self%cosmologyFunctions_%cosmicTime               (expansionFactor=1.0d0         )
          collapseTimeUpperLimit=+self                    %criticalOverdensityTarget                                 &
               &                 -                         collapseTimeRoot         (                timeUpperLimit)
          ! Construct an initial guess for the collapse time which depends only on the critical overdensity (and mass, and node)
          ! for which the collapse time is sought, using the scaling, t ∝ [δ_c(t)/D(t)]^{-3/2}, of a matter-dominated universe,
          ! normalized to the critical overdensity collapsing at the present epoch. The guess must not depend on the history of
          ! earlier requests (e.g. by being the previous collapse time found), as the root found depends (to within the
          ! tolerance) upon the guess, so that the collapse time returned would then depend on that history. As in the tabulated
          ! case above, the scaling is used only if both overdensities are positive, with the present epoch used as the guess
          ! otherwise.
          if (collapseTimeUpperLimit > 0.0d0 .and. self%criticalOverdensityTarget > 0.0d0) then
             timeGuess=+timeUpperLimit                     &
                  &    *(                                  &
                  &      +collapseTimeUpperLimit           &
                  &      /self%criticalOverdensityTarget   &
                  &     )**1.5d0
          else
             timeGuess=+timeUpperLimit
          end if
          ! The target is passed as an expression (i.e. a copy), as collapseReachable() assigns it to
          ! self%criticalOverdensityTarget.
          if (.not.collapseReachable((self%criticalOverdensityTarget),timeUpperLimit)) then
             ! No solution for the collapse time exists. (The memoized collapse time is reset, so that a later call with the same
             ! arguments does not return a stale value.)
             self%criticalOverdensityPrevious=-huge(0.0d0)
             if (present(status)) then
                criticalOverdensityTimeOfCollapse=-huge(0.0d0)
                status                           =errorStatusOutOfRange
                return
             else
                call Error_Report('unable to bracket collapse time - this can happen in cosmologies with a upper bound to the linear growth (e.g. cosmological constant models)'//{introspection:location})
             end if
          end if
          ! Limit the guess to the upper bound found above (beyond which the root can not lie).
          timeGuess                  =min(timeGuess,timeUpperLimit)
          if (timeGuess >= timeBigCrunch) timeGuess=self%cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0)
          self%timeOfCollapsePrevious=self%finderTimeOfCollapse%find(rootGuess=timeGuess)
       end if
    end if
    ! Return the memoized value.
    criticalOverdensityTimeOfCollapse=self%timeOfCollapsePrevious
    return

  contains

    logical function collapseReachable(target,timeUpper)
      !!{RST
      Return true if a perturbation of the given ``target`` linear theory overdensity (extrapolated to the present epoch) collapses
      at some finite time (before any Big Crunch). Starting from the present epoch, the time is doubled until the perturbation
      has collapsed, or until doubling the time no longer appreciably reduces the overdensity required for collapse (in which case
      the linear growth factor is bounded, and the perturbation never collapses). If the perturbation collapses, ``timeUpper`` is
      returned as an upper bound to its time of collapse. Sets the target overdensity used by the root function.
      !!}
      implicit none
      double precision, intent(in   ) :: target
      double precision, intent(  out) :: timeUpper
      double precision                :: thresholdUpper, thresholdPrevious

      collapseReachable             =  .true.
      self%criticalOverdensityTarget=   target
      timeUpper                     =  min(self%timeNow,timeBigCrunch)
      thresholdUpper                =  +target                     &
           &                           -collapseTimeRoot(timeUpper)
      do while (collapseTimeRoot(timeUpper) < 0.0d0)
         if (timeUpper >= timeBigCrunch) then
            ! The perturbation does not collapse before the Big Crunch.
            collapseReachable=.false.
            exit
         end if
         timeUpper        =min(2.0d0*timeUpper,timeBigCrunch)
         thresholdPrevious=+thresholdUpper
         thresholdUpper   =+target                      &
              &            -collapseTimeRoot(timeUpper)
         ! Check if the collapsing density has decreased by some minimal amount as we doubled the time of collapse.
         if     (                                                                                        &
              &   thresholdPrevious-thresholdUpper < fractionTimeCollapseGrowthMinimum*thresholdPrevious &
              &  .and.                                                                                   &
              &   collapseTimeRoot(timeUpper)      < 0.0d0                                               &
              & ) then
            ! It did not, suggesting that there is no solution for the collapse time.
            collapseReachable=.false.
            exit
         end if
      end do
      return
    end function collapseReachable

  end function criticalOverdensityTimeOfCollapse

  double precision function collapseTimeRoot(time)
    !!{RST
    Function used in root finding for the collapse time at a given critical overdensity. We have some target linear theory overdensity, :math:`\delta_0`, extrapolated to the present epoch, :math:`t_0`, and want to know at what epoch is would collapse. In a pure dark matter universe, in which modes on all scales grow at the same rate (i.e. the growth factor :math:`D(k,t)` is independent of wavenumber :math:`k`) we would simply have :math:`\delta(t) = \delta_0 D(t)`, and so would solve for :math:`\delta_\mathrm{c}(t)/D(t) = \delta_0`. We want to generalize this to cases where the growth factor is scale dependent. In these cases we actually want to consider the growth rate for a region of fixed mass. Since modes of a range of different wavenumber contribute to the growth of such a region, we write :math:`\delta(t) = \delta_0 \sigma(M,t) / \sigma(M,t_0)`, and therefore solve for :math:`\delta_\mathrm{c}(t) \sigma(M,t_0) / \sigma(M,t) = \delta_0`. If no mass argument was provided then we revert to assuming that :math:`D(t,k)` is independent of wavenumber and simply solve for :math:`\delta_\mathrm{c}(t)/D(t) = \delta_0`.
    !!}
    implicit none
    double precision, intent(in   ) :: time

    if (globalSelf%massPresent) then
       if (globalSelf%nodePresent .or. globalSelf%treePresent) then
          ! As below, a tree-dependent (but node-independent) critical overdensity requires the node as a route to its tree.
          collapseTimeRoot=globalSelf%criticalOverdensityTarget-globalSelf                          %value       (time=time,mass=globalSelf%mass,node=globalSelf%node) &
               &                                               /globalSelf%cosmologicalMassVariance_%rootVariance(time=time,mass=globalSelf%mass                     )
       else
          collapseTimeRoot=globalSelf%criticalOverdensityTarget-globalSelf                          %value       (time=time,mass=globalSelf%mass                     ) &
               &                                               /globalSelf%cosmologicalMassVariance_%rootVariance(time=time,mass=globalSelf%mass                     )
       end if
    else
       if (globalSelf%nodePresent .or. globalSelf%treePresent) then
          ! A tree-dependent (but node-independent) critical overdensity still requires the node (as a route to its tree). The
          ! node is assigned only if it is node- or tree-dependent, so must not be passed otherwise.
          collapseTimeRoot=globalSelf%criticalOverdensityTarget-globalSelf                          %value       (time=time                     ,node=globalSelf%node) &
               &                                               /globalSelf%linearGrowth_            %value       (time=time                                          )
       else
          collapseTimeRoot=globalSelf%criticalOverdensityTarget-globalSelf                          %value       (time=time                                          ) &
               &                                               /globalSelf%linearGrowth_            %value       (time=time                                          )
       end if
    end if
    return
  end function collapseTimeRoot

  double precision function collapsingMassRoot(mass)
    !!{RST
    Function used in root finding for the collapsing mass at a given time.
    !!}
    implicit none
    double precision, intent(in   ) :: mass

    if (globalSelf%nodePresent) then
       collapsingMassRoot=globalSelf%cosmologicalMassVariance_%rootVariance(mass,globalSelf%time)-globalSelf%value(time=globalSelf%time,mass=mass,node=globalSelf%node)
    else
       collapsingMassRoot=globalSelf%cosmologicalMassVariance_%rootVariance(mass,globalSelf%time)-globalSelf%value(time=globalSelf%time,mass=mass                     )
    end if
    return
  end function collapsingMassRoot

  subroutine criticalOverdensityCalculationReset(self,node,uniqueID)
    !!{RST
    Reset the critical overdensity calculation.
    !!}
    use :: Kind_Numbers, only : kind_int8
    implicit none
    class(  criticalOverdensityClass), intent(inout) :: self
    type   (treeNode                ), intent(inout) :: node
    integer(kind_int8               ), intent(in   ) :: uniqueID
    !$GLC attributes unused :: node, uniqueID

    ! Invalidate the memoized time of collapse. The value -2 matches neither a valid ID nor the value (-1) used when no node or
    ! tree is present. The tabulated collapse thresholds are left in place, as they are keyed on their own tree ID.
    self%lastUniqueID=-2_kind_int8
    self%lastTreeID  =-2_kind_int8
    return
  end subroutine criticalOverdensityCalculationReset


  subroutine collapseThresholdCountValidate(countThresholds,collapseThresholdMinimum,collapseThresholdMaximum)
    !!{RST
    Report an attempt to tabulate collapse times at more than the largest permitted number of points. The table is built at a
    fixed resolution in critical overdensity and extended to span whatever threshold is requested, so a request far outside of
    the physically-reasonable range drives an unbounded allocation. The count is passed as a floating point number, and checked
    before it is converted to an integer, as that conversion would itself overflow for such a request.
    !!}
    use :: Display            , only : displayGreen  , displayReset
    use :: Error              , only : Error_Report
    use :: ISO_Varying_String , only : varying_string, assignment(=), operator(//)
    implicit none
    double precision                , intent(in   ) :: countThresholds     , collapseThresholdMinimum, &
         &                                             collapseThresholdMaximum
    ! The largest tabulation which will be attempted.
    double precision                , parameter     :: countThresholdsMaximum=1.0d9
    type            (varying_string)                :: message
    character       (len=24        )                :: labelCount          , labelMinimum            , &
         &                                             labelMaximum

    if (countThresholds <= countThresholdsMaximum) return
    write (labelCount  ,'(e12.6)') countThresholds
    write (labelMinimum,'(e12.6)') collapseThresholdMinimum
    write (labelMaximum,'(e12.6)') collapseThresholdMaximum
    message='tabulating collapse thresholds over δ_c = ['//trim(adjustl(labelMinimum))//':'//trim(adjustl(labelMaximum))//'] would require '//trim(adjustl(labelCount))//' points'//char(10)// &
         &  displayGreen()//'   HELP:'//displayReset()//' either a critical overdensity far above the usual value (≈1.7) has been requested, or [countTimeCollapsePerUnit] is very large'//char(10)// &
         &                  '          - an extreme critical overdensity normally indicates a problem in the parameters of whatever requested it, for example those controlling merger tree branching'
    call Error_Report(message//{introspection:location})
    return
  end subroutine collapseThresholdCountValidate

end module Cosmological_Density_Field
