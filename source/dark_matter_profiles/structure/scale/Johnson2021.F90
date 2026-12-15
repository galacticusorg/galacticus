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
  Implements a dark matter profile scale radius class using the energy-based model of :cite:t:`johnson_random_2021`.
  !!}

  use :: Cosmology_Functions               , only : cosmologyFunctionsClass
  use :: Cosmological_Density_Field        , only : cosmologicalMassVarianceClass , criticalOverdensityClass
  use :: Dark_Matter_Halo_Scales           , only : darkMatterHaloScaleClass
  use :: Dark_Matter_Profiles_DMO          , only : darkMatterProfileDMOClass
  use :: Galacticus_Nodes                  , only : nodeComponentDarkMatterProfile
  use :: Virial_Orbits                     , only : virialOrbitClass
  use :: Merger_Trees_Build_Mass_Resolution, only : mergerTreeMassResolutionClass
  use :: Kind_Numbers                      , only : kind_int8

  type :: branch
     !!{RST
     Type used to store radius offsets along a branch.
     !!}
     private
     integer         (kind_int8)                            :: uniqueID
     double precision           , allocatable, dimension(:) :: radiusOffsetLogarithmic
  end type branch

  !![
  <darkMatterProfileScaleRadius name="darkMatterProfileScaleRadiusJohnson2021" docformat="rst">
    <description>
    A dark matter profile scale radius class that computes scale radii based on the energy conservation approach of :cite:t:`johnson_random_2021`, with some modifications and improvements.

    Specifically, for "well-resolved" halos (see below for discussion of this point), the concentration is found by computing the total energy of the halo as the sum over the energies (internal and orbital) of its progenitor halos. The halo is assumed to have virialized at this energy, and the scale radius is then solved for such that the energy of the assumed density profile (e.g. :term:`NFW`) is equal to the computed energy of the halo.

    In detail, the energy, :math:`E_\mathrm{int}`, of a node is assumed to be given by:

    .. math::

       E_\mathrm{int} = E_{\mathrm{int}, 0} + \sum_{i=1}^N \left( E_{\mathrm{int}, i} +  E_{\mathrm{orb}, i,0} \right) (1 + \mu)^{-\alpha} (1+b) \nu^\beta w_i 10^{\sigma \mathcal{N}(0,1)},

    where :math:`E_{\mathrm{int}, 0}` is the internal energy of the primary progenitor halo, :math:`E_{\mathrm{int}, i}` is the internal energy of the :math:`i^\mathrm{th}` non-primary progenitor halo, :math:`E_{\mathrm{orb}, i,0}` is the orbital energy of the :math:`i^\mathrm{th}` non-primary progenitor halo about the primary progenitor halo, :math:`\mu = M_i/M_0` is the mass ratio of the :math:`i^\mathrm{th}` non-primary progenitor and the primary progenitor ratio, :math:`\nu` is the peak height parameter for the primary progenitor halo, :math:`w_i` is the subsampling weight of the :math:`i^\mathrm{th}` non-primary progenitor, :math:`\mathcal{N}(0,1)` is a standard normal deviate, :math:`\alpha=`\ ``[massExponent]``, :math:`\beta=`\ ``[peakHeightExponent]``, :math:`b=`\ ``[energyBoost]``, and :math:`\sigma=`\ ``[scatterExcess]``.

    To account for the contribution to the energy from unresolved accretion, we proceed as follows. First, the unresolved mass is determined by subtracting the mass of all progenitors from the halo mass:

    .. math::

       M_{\mathrm unres} = M - \sum_{i=0}^N M_i.

    This mass will be accreted in halos spanning a range of masses below the mass scale :math:`M_\mathrm{u} =
    \min(M_\mathrm{res},M_\mathrm{unres})`, where :math:`M_\mathrm{res}` is the mass resolution of the merger tree: no unresolved
    halo can be more massive than either the resolution limit or the total unresolved mass. We assume the mass function of these
    unresolved halos follows a power-law, :math:`n(M) \propto M^\delta`, with :math:`\delta = -1.9`. We further assume that the
    mean orbit energy of an unresolved halo is simply proportional to :math:`M` (i.e. the distribution of orbital parameters is
    independent of mass), and that the internal energy of an unresolved halo scales as :math:`E_\mathrm{int} \propto
    M^{5/3+\epsilon}` where the :math:`5/3` exponent is the expected scaling for halos assuming a self-similar structure, and
    :math:`\epsilon = -0.02` accounts for the non-self-similarity (e.g. that concentration is a function of mass) and was
    estimated for typical CDM halos.

    The mean energy (orbital or internal) per unit mass of unresolved halos is then found by averaging these scalings over the
    mass function. Dividing these by the energy of an unresolved halo of mass :math:`M_\mathrm{u}` then gives a correction factor
    that can be applied to the energy computed for halos of mass :math:`M_\mathrm{u}` to account for the spectrum of unresolved
    halo masses. That is, for an energy that scales as :math:`x^p` where :math:`x = M/M_0`, :math:`M_0` is the mass of the primary
    progenitor, and :math:`x_\mathrm{unres} = M_\mathrm{u}/M_0`, the correction factor is:

    .. math::

       c_p = \frac{1}{x_\mathrm{unres}^{p-1} (1+x_\mathrm{unres})^{-\alpha}} \frac{\int_0^{x_\mathrm{unres}} n(x) x^p (1+x)^{-\alpha} \mathrm{d}x}{\int_0^{x_\mathrm{unres}} n(x) x \mathrm{d}x}.

    This evaluates to:

    .. math::

       c_p = \frac{2+\delta}{1+\delta+p} (1+x_\mathrm{unres})^\alpha\, _2\mathrm{F}_1({1+\delta+p,\alpha},{2+\delta+p},-x_\mathrm{unres}).

    We further compute correction factors to account for the fact that this unresolved mass is accreted over some interval of time, during which mean halo properties (e.g. virial density) will evolve. For internal energies we have :math:`E_\mathrm{int} \propto M^2/r \propto M^{5/3}\rho^{1/3} \propto M^{5/3}/a(t)` (as the virial radius :math:`r \propto (M/\rho)^{1/3}`, and the virial density :math:`\rho \propto a^{-3}`), where :math:`a(t)` is the expansion factor. If the current halo exists at time :math:`t`, and the primary progenitor at time :math:`t_0`, we therefore compute a correction factor to the midpoint of this interval,

    .. math::

       f_\mathrm{int} = \frac{1}{2} \left( 1 + \frac{a(t_0)}{a(t)} \right),

    where the second term in the parentheses is the ratio of the internal energy of a halo of fixed mass at :math:`t` and :math:`t_0`. For orbital energy we expect a scaling :math:`E_\mathrm{orb} \propto M M_\mathrm{host}/r_\mathrm{host} \propto M M_\mathrm{host}^{2/3}\rho^{1/3} \propto M M_\mathrm{host}^{2/3}/a(t)` where :math:`M_\mathrm{host}` and :math:`r_\mathrm{host}` are the virial mass and radius of the host (current) halo, respectively. Computing a correction factor to the midpoint of the time interval we find,

    .. math::

       f_\mathrm{orb} = \frac{1}{2} \left( 1 + \frac{a(t_0)}{a(t)} \left[\frac{M}{M_0}\right]^{2/3} \right).

    We next estimate the mean and root-variance, :math:`\bar{E}_\mathrm{unres}` and :math:`\sigma_\mathrm{unres}`, respectively,
    of the energy of a halo of mass :math:`M_\mathrm{u}` via a Monte Carlo approach. We generate :math:`N_\mathrm{MC}=`\
    ``[countSampleEnergyUnresolved]`` such halos, each with scale radii set using the fall-back
    :galacticus-class:`darkMatterProfileScaleRadiusClass` object (``[darkMatterProfileScaleRadius]``) with an added scatter of
    :math:`\sigma^\prime=`\ ``[scatter]`` dex, and a randomly selected orbit. For each such halo, the energy is computed as

    .. math::

       E_\mathrm{unres} = u M_\mathrm{unres} (\epsilon_\mathrm{orb} c_\mathrm{orb} f_\mathrm{orb} + \epsilon_\mathrm{int} c_\mathrm{int} f_\mathrm{int}) (1+x_\mathrm{unres})^{-\alpha} (1+b) \nu^\beta,

    where :math:`u =`\ ``[unresolvedEnergy]``, and :math:`\epsilon_\mathrm{orb}` and :math:`\epsilon_\mathrm{int}` are the orbital
    and internal energies per unit mass of the sampled halo of mass :math:`M_\mathrm{u}`. The factor
    :math:`(1+x_\mathrm{unres})^{-\alpha}` is the same mass-ratio factor as is applied to resolved progenitors (the correction
    factors, :math:`c_p`, include the compensating factor :math:`(1+x_\mathrm{unres})^\alpha`).

    To estimate the deviation from the mean unresolved energy we again consider the contributions from a spectrum of unresolved halo masses. For simplicity we here ignore the internal energies (which are typically small relative to the orbital energy assuming that the unresolved halo masses are small compared to that of the primary progenitor. With the mass function of unresolved halos normalized such that it contains the unresolved mass, :math:`n(x) = (2+\delta) x^\delta` with :math:`x=M/M_\mathrm{unres}`, the mean energy of unresolved halos is then

    .. math::

       \epsilon = \bar{E}_\mathrm{unres} (2+\delta) \int_0^1 x^{1+\delta} \mathrm{d}x = \bar{E}_\mathrm{unres},

    while the variance in this energy is

    .. math::

       \sigma^2_\epsilon = \sigma^2_\mathrm{unres} (2+\delta) \int_0^1 x^{2+\delta} \mathrm{d}x = \frac{2+\delta}{3+\delta} \sigma^2_\mathrm{unres}.

    The fractional variance is then

    .. math::

       \frac{\sigma^2_\epsilon}{\epsilon^2} =\frac{2+\delta}{3+\delta} \left(\frac{\sigma_\mathrm{unres}}{\bar{E}_\mathrm{unres}}\right)^2.

    We therefore add to the energy of the halo an unresolved contribution of

    .. math::

       \bar{E}_\mathrm{unres} \exp\left( \left[ \frac{2+\delta}{3+\delta} \left(\frac{\sigma_\mathrm{unres}}{\bar{E}_\mathrm{unres}}\right)^2 + (\sigma_e \log_\mathrm{e}10)^2 \right]^{1/2} \mathcal{N}(0,1) \right).

    where :math:`\sigma_\mathrm{e}=`\ ``[scatterExcess]`` accounts for scatter missed by this model.

    The scale radius which corresponds to this energy is then solved for. If the total energy is found to be positive the model
    has failed (no bound profile corresponds to a positive energy), and the scale radius of the primary progenitor is used
    unchanged. The number of nodes for which this occurs, as a fraction of those to which the energy model was applied, is
    reported at the end of the run by ``Johnson2021_Statistics``. The counts are totals over the whole run, and are never reset:
    in a task which evaluates many models within one process (such as ``posteriorSample`` with ``galaxyPopulation`` likelihoods)
    the report is a single total over all of them, and in an MPI run each process reports its own counts. The rate of such
    failures is a function of both mass resolution and power spectrum, so it should be monitored when calibrating this model: it
    is a bias in precisely the regime of interest.

    For halos with mass less than :math:`f_\mathrm{res} M_\mathrm{res}`, where :math:`f_\mathrm{res}=`\ ``[factorMassResolution]``
    and :math:`M_\mathrm{res}` is the mass resolution of the merger tree, and for any halo which has no progenitors (a leaf node),
    the scale radius is instead computed using an alternative method\ [#]_. In these cases, the entire extent of the branch for
    which this criterion applies is first determined. Each halo in this sub-branch is first assigned a scale radius from a
    fall-back :galacticus-class:`darkMatterProfileScaleRadiusClass` object (``[darkMatterProfileScaleRadius]``) which should be
    configured to return a *scatter-free* scale radius for halos of given mass and redshift\ [#]_ Then, a correlated set of
    random, log-normal deviates are applied to the scale radii of these nodes. That is, the scale radius of the
    :math:`i^\mathrm{th}` node in such a sub-branch will be :math:`r_\mathrm{s} = \bar{r}_{\mathrm{s}, i} 10^{x_i}` where
    :math:`x_i` is a normally-distributed random variate with mean zero and dispersion :math:`\sigma^\prime=`\ ``[scatter]``. The
    deviates :math:`x_i` are assumed to be correlated with correlation matrix:

    .. math::

       C_{i,j} = \exp\left( -\gamma \left| \log_{10} \frac{M_i}{M_j} \right|^\mu \right),

    where\ [#]_ :math:`\gamma =`\ ``[correlationRateDecay]``, :math:`\mu =`\ ``[correlationExponent]`` and :math:`M_i` is the mass of the :math:`i^\mathrm{th}` halo in the sub-branch. This results in a scale radius along the sub-branch with the correct mean and scatter, but correlated over mass increment scales in a way that matches the predictions of this algorithm.

    .. [#] For leaf nodes, there are no progenitors for which to apply the above energy calculation, and for halos sufficiently close to the mass resolution the energy calculation may not be reliable due to the poorly-resolved formation history of the node.
    .. [#] As scatter will be added directly by the present class.
    .. [#] These values were found by fitting to results from this class.
    </description>
    <stateStorable>
     <!-- Not stored: branches, indexForestBranches - radius offsets cached for sub-branches of the forest currently being processed. -->
     <exclude variables="branches, indexForestBranches"/>
    </stateStorable>
  </darkMatterProfileScaleRadius>
  !!]
  type, extends(darkMatterProfileScaleRadiusClass) :: darkMatterProfileScaleRadiusJohnson2021
     !!{RST
     A dark matter profile scale radius class that assigns dark matter profile scale radii using the energy-based model of :cite:t:`johnson_random_2021`.
     !!}
     private
     class           (cosmologyFunctionsClass          ), pointer                   :: cosmologyFunctions_           => null()
     class           (criticalOverdensityClass         ), pointer                   :: criticalOverdensity_          => null()
     class           (cosmologicalMassVarianceClass    ), pointer                   :: cosmologicalMassVariance_     => null()
     class           (darkMatterProfileScaleRadiusClass), pointer                   :: darkMatterProfileScaleRadius_ => null()
     class           (darkMatterHaloScaleClass         ), pointer                   :: darkMatterHaloScale_          => null()
     class           (darkMatterProfileDMOClass        ), pointer                   :: darkMatterProfileDMO_         => null()
     class           (virialOrbitClass                 ), pointer                   :: virialOrbit_                  => null()
     class           (mergerTreeMassResolutionClass    ), pointer                   :: mergerTreeMassResolution_     => null()
     type            (branch                           ), allocatable, dimension(:) :: branches
     integer         (kind_int8                        )                            :: indexForestBranches           =  -huge(0_kind_int8)
     double precision                                                               :: massExponent                                       , energyBoost                 , &
          &                                                                            unresolvedEnergy                                   , factorMassResolution        , &
          &                                                                            scatter                                            , scatterExcess               , &
          &                                                                            peakHeightExponent                                 , correlationRateDecay        , &
          &                                                                            correlationExponent                                , massFunctionSlopeLogarithmic
     integer                                                                        :: countSampleEnergyUnresolved
     logical                                                                        :: mainBranchOnly                                     , applySubsamplingWeights     , &
          &                                                                            acceptUnboundOrbits                                , includeUnresolvedVariance
   contains
     final     ::           darkMatterProfileScaleJohnson2021Destructor
     procedure :: radius => darkMatterProfileScaleJohnson2021Radius
  end type darkMatterProfileScaleRadiusJohnson2021
  
  interface darkMatterProfileScaleRadiusJohnson2021
     !!{RST
     Constructors for the :galacticus-class:`darkMatterProfileScaleRadiusJohnson2021` dark matter halo profile scale radius class.
     !!}
     module procedure darkMatterProfileScaleJohnson2021ConstructorParameters
     module procedure darkMatterProfileScaleJohnson2021ConstructorInternal
  end interface darkMatterProfileScaleRadiusJohnson2021

  ! Sub-module-scope variables used in root finding.
  double precision                                                   :: energyTotal
  class           (darkMatterProfileScaleRadiusJohnson2021), pointer :: self_
  class           (nodeComponentDarkMatterProfile         ), pointer :: darkMatterProfile_
  type            (treeNode                               ), pointer :: node_
  !$omp threadprivate(energyTotal,self_,node_,darkMatterProfile_)

contains
  
  function darkMatterProfileScaleJohnson2021ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`darkMatterProfileScaleRadiusJohnson2021` dark matter halo profile scale radius class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type            (darkMatterProfileScaleRadiusJohnson2021)                :: self
    type            (inputParameters                        ), intent(inout) :: parameters
    class           (cosmologyFunctionsClass                ), pointer       :: cosmologyFunctions_
    class           (criticalOverdensityClass               ), pointer       :: criticalOverdensity_
    class           (cosmologicalMassVarianceClass          ), pointer       :: cosmologicalMassVariance_
    class           (darkMatterProfileScaleRadiusClass      ), pointer       :: darkMatterProfileScaleRadius_
    class           (darkMatterHaloScaleClass               ), pointer       :: darkMatterHaloScale_
    class           (darkMatterProfileDMOClass              ), pointer       :: darkMatterProfileDMO_
    class           (virialOrbitClass                       ), pointer       :: virialOrbit_
    class           (mergerTreeMassResolutionClass          ), pointer       :: mergerTreeMassResolution_
    double precision                                                         :: massExponent                 , energyBoost                 , &
         &                                                                      unresolvedEnergy             , factorMassResolution        , &
         &                                                                      scatter                      , scatterExcess               , &
         &                                                                      peakHeightExponent           , correlationRateDecay        , &
         &                                                                      correlationExponent          , massFunctionSlopeLogarithmic
    integer                                                                  :: countSampleEnergyUnresolved
    logical                                                                  :: mainBranchOnly               , applySubsamplingWeights     , &
         &                                                                      acceptUnboundOrbits          , includeUnresolvedVariance
    
    !![
    <inputParameter docformat="rst">
      <name>energyBoost</name>
      <defaultValue>0.797d0</defaultValue>
      <defaultSource>
      Best-fit value from the Galacticus halo spin and concentration constraint (https://github.com/galacticusorg/galacticus/wiki/Constraints:-Halo-spins-and-concentrations). This is a recalibration for the modified form of the model implemented here: for their original form :cite:t:`johnson_random_2021` found b=0.673.
      </defaultSource>
      <source>parameters</source>
      <description>
      A multiplicative boost factor, :math:`(1+b)`, applied to the energy (internal plus orbital) of each non-primary progenitor,
      and of unresolved accretion, in the :cite:p:`johnson_random_2021` scale radius model, calibrated to match the energy budget
      of merging halos in N-body simulations.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massExponent</name>
      <defaultValue>2.168d0</defaultValue>
      <defaultSource>
      Best-fit value from the Galacticus halo spin and concentration constraint (https://github.com/galacticusorg/galacticus/wiki/Constraints:-Halo-spins-and-concentrations). This is a recalibration for the modified form of the model implemented here: for their original form :cite:t:`johnson_random_2021` found :math:`\gamma=1.518`.
      </defaultSource>
      <source>parameters</source>
      <description>
      The exponent, :math:`\alpha`, of the factor :math:`(1+\mu)^{-\alpha}`, where :math:`\mu` is the mass ratio, which multiplies
      the energy (internal plus orbital) of each non-primary progenitor, and of unresolved accretion.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>peakHeightExponent</name>
      <defaultValue>0.0d0</defaultValue>
      <source>parameters</source>
      <description>
      The exponent of the peak height :math:`\nu` (a dimensionless measure of halo rarity relative to the mass function) in the
      factor multiplying the energy (internal plus orbital) of each non-primary progenitor, and of unresolved accretion, in the
      :cite:p:`johnson_random_2021` scale radius model; controls the dependence of scale radius on halo formation epoch.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>unresolvedEnergy</name>
      <defaultValue>0.550d0</defaultValue>
      <defaultSource>
      :cite:p:`johnson_random_2021`
      </defaultSource>
      <source>parameters</source>
      <description>
      Factor multiplying the estimate of the energy (internal plus orbital) of unresolved accretion. A value of zero ignores the
      energy of unresolved accretion.
      </description>
      <minimum>0.0</minimum>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>factorMassResolution</name>
      <defaultValue>1.0d2</defaultValue>
      <source>parameters</source>
      <description>
      The :cite:t:`johnson_random_2021` model is applied only for halos with mass greater than :math:`f M_\mathrm{res}` where :math:`f=`\ ``[factorMassResolution]``. Below this mass the fall-back method is used, with correlated scatter along the branch.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>scatter</name>
      <defaultValue>0.16d0</defaultValue>
      <source>parameters</source>
      <description>
      The scatter in scale radius (in dex) to be applied to halos that are too low mass for the :cite:t:`johnson_random_2021` model to be applied.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>scatterExcess</name>
      <defaultValue>0.116d0</defaultValue>
      <source>parameters</source>
      <description>
      The additional scatter radius (in dex) to be applied to the energies of merging halos to account for the fact that the :cite:t:`johnson_random_2021` underpredicts the scatter in concentrations.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>correlationRateDecay</name>
      <defaultValue>3.8361d0</defaultValue>
      <source>parameters</source>
      <description>
      The decay rate for the exponential correlation model for scale radii.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>correlationExponent</name>
      <defaultValue>1.6198d0</defaultValue>
      <source>parameters</source>
      <description>
      The exponent for the exponential correlation model for scale radii.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massFunctionSlopeLogarithmic</name>
      <defaultValue>-1.9d0</defaultValue>
      <source>parameters</source>
      <description>
      The logarithmic slope, :math:`\delta`, of the sub-resolution halo mass function, :math:`n(M) \propto M^\delta`, used when averaging the energy of unresolved accretion over the mass function.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>countSampleEnergyUnresolved</name>
      <defaultValue>100</defaultValue>
      <source>parameters</source>
      <description>
      The number of samples to use in Monte Carlo estimates of the mean and scatter in the energy of unresolved halos.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>mainBranchOnly</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      If true, the :cite:t:`johnson_random_2021` algorithm is applied to the main branch only, with other branches using the fall-back method.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>applySubsamplingWeights</name>
      <defaultValue>.true.</defaultValue>
      <source>parameters</source>
      <description>
      If true, account for halo subsampling weights when computing population-averaged quantities in the :cite:p:`johnson_random_2021` model, necessary when the merger tree was constructed using subsampled halo catalogs.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>acceptUnboundOrbits</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      If true, allow unbound orbits when sampling orbits for unresolved halos.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>includeUnresolvedVariance</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      If true, account for the variance in the energy of unresolved halos.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyFunctions"           name="cosmologyFunctions_"           source="parameters"/>
    <objectBuilder class="criticalOverdensity"          name="criticalOverdensity_"          source="parameters"/>
    <objectBuilder class="cosmologicalMassVariance"     name="cosmologicalMassVariance_"     source="parameters"/>
    <objectBuilder class="darkMatterProfileScaleRadius" name="darkMatterProfileScaleRadius_" source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"          name="darkMatterHaloScale_"          source="parameters"/>
    <objectBuilder class="virialOrbit"                  name="virialOrbit_"                  source="parameters"/>
    <objectBuilder class="mergerTreeMassResolution"     name="mergerTreeMassResolution_"     source="parameters"/>
    <objectBuilder class="darkMatterProfileDMO"         name="darkMatterProfileDMO_"         source="parameters"/>
    !!]
    self=darkMatterProfileScaleRadiusJohnson2021(massExponent,peakHeightExponent,energyBoost,unresolvedEnergy,factorMassResolution,scatter,scatterExcess,correlationRateDecay,correlationExponent,massFunctionSlopeLogarithmic,countSampleEnergyUnresolved,mainBranchOnly,applySubsamplingWeights,acceptUnboundOrbits,includeUnresolvedVariance,cosmologyFunctions_,darkMatterProfileScaleRadius_,darkMatterHaloScale_,darkMatterProfileDMO_,virialOrbit_,mergerTreeMassResolution_,criticalOverdensity_,cosmologicalMassVariance_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"          />
    <objectDestructor name="criticalOverdensity_"         />
    <objectDestructor name="cosmologicalMassVariance_"    />
    <objectDestructor name="darkMatterProfileScaleRadius_"/>
    <objectDestructor name="darkMatterHaloScale_"         />
    <objectDestructor name="virialOrbit_"                 />
    <objectDestructor name="mergerTreeMassResolution_"    />
    <objectDestructor name="darkMatterProfileDMO_"        />
    !!]
    return
  end function darkMatterProfileScaleJohnson2021ConstructorParameters

  function darkMatterProfileScaleJohnson2021ConstructorInternal(massExponent,peakHeightExponent,energyBoost,unresolvedEnergy,factorMassResolution,scatter,scatterExcess,correlationRateDecay,correlationExponent,massFunctionSlopeLogarithmic,countSampleEnergyUnresolved,mainBranchOnly,applySubsamplingWeights,acceptUnboundOrbits,includeUnresolvedVariance,cosmologyFunctions_,darkMatterProfileScaleRadius_,darkMatterHaloScale_,darkMatterProfileDMO_,virialOrbit_,mergerTreeMassResolution_,criticalOverdensity_,cosmologicalMassVariance_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`darkMatterProfileScaleRadiusJohnson2021` dark matter halo profile scale radius class.
    !!}
    use :: Johnson2021_Statistics, only : johnson2021EnergyModelInitialized
    implicit none
    type            (darkMatterProfileScaleRadiusJohnson2021)                        :: self
    class           (cosmologyFunctionsClass                ), intent(in   ), target :: cosmologyFunctions_
    class           (criticalOverdensityClass               ), intent(in   ), target :: criticalOverdensity_
    class           (cosmologicalMassVarianceClass          ), intent(in   ), target :: cosmologicalMassVariance_
    class           (darkMatterProfileScaleRadiusClass      ), intent(in   ), target :: darkMatterProfileScaleRadius_
    class           (darkMatterHaloScaleClass               ), intent(in   ), target :: darkMatterHaloScale_
    class           (virialOrbitClass                       ), intent(in   ), target :: virialOrbit_
    class           (mergerTreeMassResolutionClass          ), intent(in   ), target :: mergerTreeMassResolution_
    class           (darkMatterProfileDMOClass              ), intent(in   ), target :: darkMatterProfileDMO_
    double precision                                         , intent(in   )         :: massExponent                 , energyBoost                 , &
         &                                                                              unresolvedEnergy             , factorMassResolution        , &
         &                                                                              scatter                      , scatterExcess               , &
         &                                                                              peakHeightExponent           , correlationRateDecay        , &
         &                                                                              correlationExponent          , massFunctionSlopeLogarithmic
    integer                                                  , intent(in   )         :: countSampleEnergyUnresolved
    logical                                                  , intent(in   )         :: mainBranchOnly               , applySubsamplingWeights     , &
         &                                                                              acceptUnboundOrbits          , includeUnresolvedVariance
    !![
    <constructorAssign variables="massExponent, peakHeightExponent, energyBoost, unresolvedEnergy, factorMassResolution, scatter, scatterExcess, correlationRateDecay, correlationExponent, massFunctionSlopeLogarithmic, countSampleEnergyUnresolved, mainBranchOnly, applySubsamplingWeights, acceptUnboundOrbits, includeUnresolvedVariance, *cosmologyFunctions_, *darkMatterProfileScaleRadius_, *darkMatterHaloScale_, *darkMatterProfileDMO_, *virialOrbit_, *mergerTreeMassResolution_, *criticalOverdensity_, *cosmologicalMassVariance_"/>
    !!]

    johnson2021EnergyModelInitialized=.true.
    return
  end function darkMatterProfileScaleJohnson2021ConstructorInternal

  subroutine darkMatterProfileScaleJohnson2021Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`darkMatterProfileScaleRadiusJohnson2021` dark matter halo profile scale radius class.
    !!}
    implicit none
    type(darkMatterProfileScaleRadiusJohnson2021), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyFunctions_"          />
    <objectDestructor name="self%criticalOverdensity_"         />
    <objectDestructor name="self%cosmologicalMassVariance_"    />
    <objectDestructor name="self%darkMatterProfileScaleRadius_"/>
    <objectDestructor name="self%darkMatterHaloScale_"         />
    <objectDestructor name="self%virialOrbit_"                 />
    <objectDestructor name="self%mergerTreeMassResolution_"    />
    <objectDestructor name="self%darkMatterProfileDMO_"        />
    !!]
    return
  end subroutine darkMatterProfileScaleJohnson2021Destructor

  double precision function darkMatterProfileScaleJohnson2021Radius(self,node) result(radiusScale)
    !!{RST
    Initialize dark matter profile scale radii.
    !!}
    use :: Calculations_Resets             , only : Calculations_Reset
    use :: Johnson2021_Statistics          , only : johnson2021EnergyModelApplied , johnson2021EnergyModelFailed
    use :: Galacticus_Nodes                , only : nodeComponentBasic            , nodeComponentDarkMatterProfile, nodeComponentSatellite
    use :: Root_Finder                     , only : rootFinder                    , rangeExpandMultiplicative     , rangeExpandSignExpectPositive, rangeExpandSignExpectNegative
    use :: Kepler_Orbits                   , only : keplerOrbit
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    use :: Hypergeometric_Functions        , only : Hypergeometric_2F1
    use :: Mass_Distributions              , only : massDistributionClass
    use :: Linear_Algebra                  , only : matrix                        , assignment(=)
    implicit none
    class           (darkMatterProfileScaleRadiusJohnson2021), intent(inout) , target      :: self
    type            (treeNode                               ), intent(inout) , target      :: node
    type            (treeNode                               )                , pointer     :: nodeChild                                       , nodeSibling                      , &
         &                                                                                    nodeUnresolved                                  , nodeSiblingLast                  , &
         &                                                                                    nodeBranchTip
    class           (nodeComponentBasic                     )                , pointer     :: basicChild                                      , basicSibling                     , &
         &                                                                                    basic                                           , basicUnresolved
    class           (nodeComponentDarkMatterProfile         )                , pointer     :: darkMatterProfile                               , darkMatterProfileSibling         , &
         &                                                                                    darkMatterProfileChild                          , darkMatterProfileUnresolved
    class           (nodeComponentSatellite                 )                , pointer     :: satelliteSibling                                , satelliteUnresolved
    class           (massDistributionClass                  )                , pointer     :: massDistribution_
    type            (branch                                 ), dimension(:  ), allocatable :: branchesTemporary
    double precision                                         , dimension(:  ), allocatable :: massLogarithmic                                 , deviates
    double precision                                         , dimension(:,:), allocatable :: covarianceNodes                                 , cholesky
    logical                                                  , dimension(:  ), allocatable :: independent
    double precision                                                         , parameter   :: energyInternalFormFactorSlopeLogarithmic=-0.02d0
    double precision                                                         , parameter   :: scatterFractionalMaximum                =+5.00d0
    logical                                                                                :: independentMass
    integer                                                                                :: iBranch                                         , countBranches
    integer         (kind_int8                              )                              :: indexForest
    integer         (c_size_t                               )                              :: countNodes                                      , indexAlongBranch                 , &
         &                                                                                    countNodesUniqueMasses
    integer         (kind_int8                              )                              :: indexBranch                                     , i                                , &
         &                                                                                    j                                               , ii                               , &
         &                                                                                    jj
    double precision                                                                       :: energyOrbital                                   , massRatio                        , &
         &                                                                                    radiusScaleChild                                , radiusScaleOriginal              , &
         &                                                                                    massUnresolved                                  , radiusVirial                     , &
         &                                                                                    radiusScaleUnresolved                           , massResolution                   , &
         &                                                                                    energyOrbitalSubresolutionFactor                , energyInternalSubresolutionFactor, &
         &                                                                                    energyMean                                      , energyScatter                    , &
         &                                                                                    factorGrowthOrbital                             , factorGrowthInternal             , &
         &                                                                                    energySample                                    , peakHeight                       , &
         &                                                                                    energyVariance                                  , weightSubsampling
    type            (rootFinder                             ), save                        :: finder
    logical                                                  , save                        :: finderConstructed                       =.false.
    !$omp threadprivate(finder,finderConstructed)
    type            (keplerOrbit                            )                              :: orbit
    type            (matrix                                 )                              :: cholesky_
        
    ! Get the resolution of the tree.
    massResolution=self%mergerTreeMassResolution_%resolution(node%hostTree)
    ! Build a root finder to find scale radii.
    if (.not.finderConstructed) then 
       finder           =rootFinder(                                                             &
            &                       rootFunction                 =radiusScaleRoot              , &
            &                       toleranceAbsolute            =1.0d-6                       , &
            &                       toleranceRelative            =1.0d-3                       , &
            &                       rangeExpandDownward          =0.5d+0                       , &
            &                       rangeExpandUpward            =2.0d+0                       , &
            &                       rangeExpandType              =rangeExpandMultiplicative    , &
            &                       rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive, &
            &                       rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative  &
            &                      )
       finderConstructed=.true.
    end if
    ! Create the dark matter profile component.
    darkMatterProfile => node%darkMatterProfile(autoCreate=.true.)
    ! If this node has no children, is below the mass at which we apply our energy model, or is not on the main branch and our
    ! method is being applied to the main branch only, set its dark matter profile scale radius using the fallback method plus
    ! correlated scatter along the branch.
    basic => node%basic()
    if     (                                                         &
         &   .not.associated(node%firstChild)                        &
         &  .or.                                                     &
         &   basic%mass() < self%factorMassResolution*massResolution &
         &  .or.                                                     &
         &   (                                                       &
         &          self%mainBranchOnly                              &
         &    .and.                                                  &
         &     .not.node%isOnMainBranch()                            &
         &   )                                                       &
         & ) then
       ! Find the unique ID identifying this branch (which we take to be the unique ID of the node at the branch tip), and also
       ! the position of this node along the branch.
       indexAlongBranch =  1_c_size_t
       nodeChild        => node
       do while (associated(nodeChild%firstChild))
          indexAlongBranch =  indexAlongBranch           +1_c_size_t
          nodeChild        => nodeChild       %firstChild
       end do
       nodeBranchTip => nodeChild
       indexBranch   =  nodeBranchTip%uniqueID()
       ! Walk up the branch to find its extent.
       countNodes =  indexAlongBranch-1_c_size_t
       nodeChild  => node
       do while (associated(nodeChild))
          ! The conditions are tested in separate statements, as Fortran does not guarantee short-circuit evaluation of logical
          ! operators.
          basicChild => nodeChild%basic()
          if     (                                                                     &
               &         basicChild%mass() >= self%factorMassResolution*massResolution &
               &  .and.                                                                &
               &   .not.(self%mainBranchOnly .and. .not.node%isOnMainBranch())         &
               & ) exit
          countNodes=countNodes+1_c_size_t
          if (nodeChild%isPrimaryProgenitor()) then
             nodeChild => nodeChild%parent
          else
             nodeChild => null()
          end if
       end do
       if (countNodes <= 1_c_size_t) then
          ! With only a single node we can do simple sampling.
          radiusScale=self%darkMatterProfileScaleRadius_%radius(node)*10.0d0**(self%scatter*node%hostTree%randomNumberGenerator_%standardNormalSample())
       else
          ! Radius offsets are cached only for sub-branches of the forest currently being processed. Offsets for a sub-branch are
          ! normally discarded once its final node has been processed, but that node may never be passed to this function (for
          ! example, if the scale radius is not recomputed for every node). Discard any offsets remaining from earlier forests so
          ! that they do not accumulate.
          if (associated(node%hostTree%firstTree)) then
             indexForest=node%hostTree%firstTree%index
          else
             indexForest=node%hostTree          %index
          end if
          if (indexForest /= self%indexForestBranches) then
             if (allocated(self%branches)) deallocate(self%branches)
             self%indexForestBranches=indexForest
          end if
          if (.not.allocated(self%branches)) allocate(self%branches(0))
          ! Check if we have already computed radius offsets for this branch.
          iBranch=0
          do i=1,size(self%branches)
             if (self%branches(i)%uniqueID == indexBranch) then
                iBranch=int(i)
                exit
             end if
          end do
          if (iBranch == 0) then
             ! We have not - compute offsets for the entire branch now. Begin by construct the covariance matrix.
             allocate(massLogarithmic(countNodes))
             allocate(independent    (countNodes))
             countNodesUniqueMasses =  0_c_size_t
             nodeChild              => nodeBranchTip
             do i=1,countNodes
                basicChild         =>       nodeChild %basic ()
                massLogarithmic(i) =  log10(basicChild%mass  ())
                nodeChild          =>       nodeChild %parent
                ! Tested in separate statements, as Fortran does not guarantee short-circuit evaluation of logical operators.
                if (i == 1) then
                   independentMass=.true.
                else
                   independentMass=massLogarithmic(i) > massLogarithmic(i-1)
                end if
                independent    (i) =  independentMass
                if (independent(i)) countNodesUniqueMasses=+countNodesUniqueMasses &
                     &                                     +1_c_size_t
             end do
             allocate(deviates       (countNodesUniqueMasses                       ))
             allocate(covarianceNodes(countNodesUniqueMasses,countNodesUniqueMasses))
             allocate(cholesky       (countNodesUniqueMasses,countNodesUniqueMasses))
             ii=0_c_size_t
             do i=1,countNodes
                if (.not.independent(i)) cycle
                ii          =ii+1_c_size_t
                jj          =  +0_c_size_t
                deviates(ii)=node%hostTree%randomNumberGenerator_%standardNormalSample()
                do j=1,countNodes
                   if (.not.independent(j)) cycle
                   jj=jj+1_c_size_t
                   covarianceNodes(ii,jj)=+self%scatter**2                     &
                        &                 *exp(                                &
                        &                      -self%correlationRateDecay      &
                        &                      *abs(                           &
                        &                           +massLogarithmic(i)        &
                        &                           -massLogarithmic(j)        &
                        &                          )**self%correlationExponent &
                        &                     )
                end do
             end do
             ! Create a new branch to store this set of offsets.
             countBranches=size(self%branches)
             call move_alloc(self%branches,branchesTemporary)
             allocate(self%branches(countBranches+1))
             do i=1,countBranches
                self%branches(i)%uniqueID=branchesTemporary(i)%uniqueID
                call move_alloc(branchesTemporary(i)%radiusOffsetLogarithmic,self%branches(i)%radiusOffsetLogarithmic)
             end do
             deallocate(branchesTemporary)
             iBranch                         =countBranches+1
             self%branches(iBranch)%uniqueID =indexBranch
             allocate(self%branches(iBranch)%radiusOffsetLogarithmic(countNodes))
             ! Generate random deviates for scale radii.
             cholesky_                      =covarianceNodes
             call cholesky_%choleskyDecomposition()
             cholesky                       =cholesky_
             self%branches(iBranch)%radiusOffsetLogarithmic=0.0d0
             ii                                            =0_c_size_t
             do i=1,countNodes
                if (independent(i)) ii=ii+1_c_size_t
                jj=0_c_size_t
                do j=1,i
                   if (.not.independent(j)) cycle
                   jj=jj+1_c_size_t
                   self%branches(iBranch)%radiusOffsetLogarithmic(i)=+self%branches(iBranch)%radiusOffsetLogarithmic(i    ) &
                        &                                            +cholesky                                     (ii,jj) &
                        &                                            *deviates                                     (   jj)
                end do
             end do
          end if
          ! Set the radius for this node.
          radiusScale=self%darkMatterProfileScaleRadius_%radius(node)*10.0d0**self%branches(iBranch)%radiusOffsetLogarithmic(indexAlongBranch)
          ! Remove the branch if we have reached the end of it.
          if (indexAlongBranch == countNodes) then
             countBranches=size(self%branches)
             call move_alloc(self%branches,branchesTemporary)
             allocate(self%branches(countBranches-1))
             j=0
             do i=1,countBranches
                if (i == iBranch) cycle
                j=j+1
                self%branches(j)%uniqueID=branchesTemporary(i)%uniqueID
                call move_alloc(branchesTemporary(i)%radiusOffsetLogarithmic,self%branches(j)%radiusOffsetLogarithmic)
             end do
             deallocate(branchesTemporary)
          end if
       end if
    else
       ! Use the energy model to compute the scale radius for this node.
       basic                   =>  node                                            %basic            (                                                            )
       nodeChild               =>  node                                            %firstChild
       darkMatterProfileChild  =>  nodeChild                                       %darkMatterProfile(                                                            )
       basicChild              =>  nodeChild                                       %basic            (                                                            )
       radiusScaleChild        =   darkMatterProfileChild                          %scale            (                                                            )
       massUnresolved          =  +basic                                           %mass             (                                                            ) &
            &                     -basicChild                                      %mass             (                                                            )
       peakHeight              =  +self                  %criticalOverdensity_     %value            (time=basicChild%time(),mass=basicChild%mass(),node=nodeChild) &
            &                     /self                  %cosmologicalMassVariance_%rootVariance     (time=basicChild%time(),mass=basicChild%mass()               )
       ! Iterate over progenitors and sum their energies.
       nodeSibling       =>                                                       nodeChild
       massDistribution_ => self             %darkMatterProfileDMO_ %get         (nodeSibling                   )
       radiusVirial      =  self             %darkMatterHaloScale_  %radiusVirial(nodeSibling                   )
       energyTotal       =  massDistribution_%energy                             (radiusVirial,massDistribution_)
       !![
       <objectDestructor name="massDistribution_"/>
       !!]
       do while (associated(nodeSibling%sibling))
          nodeSibling              =>  nodeSibling       %sibling
          basicSibling             =>  nodeSibling       %basic                             (                              )
          darkMatterProfileSibling =>  nodeSibling       %darkMatterProfile                 (                              )
          satelliteSibling         =>  nodeSibling       %satellite                         (autoCreate=.true.             )
          massDistribution_        =>  self              %darkMatterProfileDMO_%get         (nodeSibling                   )
          radiusVirial             =   self              %darkMatterHaloScale_ %radiusVirial(nodeSibling                   )
          orbit                    =   satelliteSibling  %virialOrbit                       (                              )
          if (self%applySubsamplingWeights) then
             weightSubsampling     =   nodeSibling       %subsamplingWeight                 (                              )
          else
             weightSubsampling     =  +1.0d0
          end if
          massRatio                =  +basicSibling      %mass                              (                              ) &
               &                      /basicChild        %mass                              (                              )
          energyOrbital            =  +orbit             %energy                            (                              ) &
               &                      *basicSibling      %mass                              (                              ) &
               &                      /(                                                                                     &
               &                        +1.0d0                                                                               &
               &                        +massRatio                                                                           &
               &                       )**self%massExponent
          massUnresolved           =  +massUnresolved                                                                        &
               &                      -basicSibling      %mass                              (                              ) &
               &                      *weightSubsampling
          ! Add orbital and energy of this sibling.
          energyTotal              = +energyTotal                                                                            &
               &                     +(                                                                                      &
               &                       +energyOrbital                                                                        &
               &                       +massDistribution_%energy                            (radiusVirial,massDistribution_) &
               &                       /(                                                                                    &
               &                         +1.0d0                                                                              &
               &                         +massRatio                                                                          &
               &                        )**self%massExponent                                                                 &
               &                      )                                                                                      &
               &                     *(                                                                                      &
               &                       +1.0d0                                                                                &
               &                       +self%energyBoost                                                                     &
               &                      )                                                                                      &
               &                     *peakHeight**self%peakHeightExponent                                                    &
               &                     *weightSubsampling                                                                      &
               &                     *10.0d0**(                                                                              &
               &                               +self         %scatterExcess                                                  &
               &                               *node%hostTree%randomNumberGenerator_%standardNormalSample()                  &
               &                              )
          !![
	  <objectDestructor name="massDistribution_"/>
          !!]
       end do
       ! Account for unresolved accretion. In extended Press-Schechter trees the mass along a branch never decreases, so
       ! the unresolved (smooth) mass accreted between a node and its primary progenitor is normally non-negative.
       ! However, when branch subsampling is used the subsampling weights entering the unresolved-mass sum can, through
       ! random fluctuations, yield a small negative value. Such cases are simply dropped by the positivity check below.
       ! We assume that unresolved halos are accreted with the mean orbital energy of
       ! the virial orbital parameter distribution, plus an internal energy corresponding to that of a halo with mass
       ! equal to the total unresolved mass scaled by some correction factor (to account for the fact that the unresolved
       ! accretion will not in fact be in a single halo).
       if (massUnresolved > 0.0d0) then
          ! Construct a halo at the resolution limit.
          nodeUnresolved          => treeNode         ()
          nodeUnresolved%hostTree => node    %hostTree
          nodeUnresolved%parent   => node
          ! Find the last sibling in the children of our node. This allows us to attach our unresolved node into the tree
          ! structure temporarily.
          nodeSiblingLast => node%firstChild
          do while (associated(nodeSiblingLast%sibling))
             nodeSiblingLast => nodeSiblingLast%sibling
          end do
          nodeSiblingLast%sibling => nodeUnresolved
          ! Set fixed properties of our unresolved node.
          basicUnresolved             => nodeUnresolved%basic            (autoCreate=.true.)
          darkMatterProfileUnresolved => nodeUnresolved%darkMatterProfile(autoCreate=.true.)
          call basicUnresolved%massSet            (min(massResolution   ,massUnresolved))
          call basicUnresolved%timeSet            (    basicChild%time()                )
          call basicUnresolved%timeLastIsolatedSet(    basicChild%time()                )
          ! Compute a correction factor to the orbital energy which takes into account the mass dependence of the 1/(1+m/M)ᵅ term
          ! that is applied to the orbital energy. Averaging this over a power-law mass function gives the result below.
          massRatio                       =+basicUnresolved%mass() &
               &                           /basicChild     %mass()
          energyOrbitalSubresolutionFactor=+(1.0d0+massRatio)**self%massExponent                                            &
               &                           *Hypergeometric_2F1(                                                             &
               &                                               [2.0d0+self%massFunctionSlopeLogarithmic,self%massExponent], &
               &                                               [3.0d0+self%massFunctionSlopeLogarithmic                  ], &
               &                                               -massRatio                                                   &
               &                                              )
          ! Compute a correction factor to the internal energy which takes into account the mass dependence of the 1/(1+m/M)ᵅ
          ! term that is applied to the orbital energy. Averaging this over a power-law mass function gives the result
          ! below.
          energyInternalSubresolutionFactor=+(1.0d0+massRatio)**self%massExponent                                                                                                 &
               &                            *(2.0d0+self%massFunctionSlopeLogarithmic                                                     )                                       &
               &                            /(1.0d0+self%massFunctionSlopeLogarithmic+5.0d0/3.0d0+energyInternalFormFactorSlopeLogarithmic)                                       &
               &                            *Hypergeometric_2F1(                                                                                                                  &
               &                                                [1.0d0+self%massFunctionSlopeLogarithmic+5.0d0/3.0d0+energyInternalFormFactorSlopeLogarithmic,self%massExponent], &
               &                                                [2.0d0+self%massFunctionSlopeLogarithmic+5.0d0/3.0d0+energyInternalFormFactorSlopeLogarithmic                  ], &
               &                                                -massRatio                                                                                                        &
               &                                               )
          ! Compute factors that account for the finite interval of time over which unresolved growth occurs.
          factorGrowthInternal=+0.5d0                                                                                                                                &
               &               *(                                                                                                                                    &
               &                 +1.0d0                                                                                                                              &
               &                 +1.0d0                                                                                                                              &
               &                 /(self%cosmologyFunctions_%expansionFactor(basic%time())/self%cosmologyFunctions_%expansionFactor(basicChild%time()))               &
               &               )
          factorGrowthOrbital =+0.5d0                                                                                                                                &
               &               *(                                                                                                                                    &
               &                 +1.0d0                                                                                                                              &
               &                 +(                                         basic%mass() /                                         basicChild%mass() )**(2.0d0/3.d0) &
               &                 /(self%cosmologyFunctions_%expansionFactor(basic%time())/self%cosmologyFunctions_%expansionFactor(basicChild%time()))               &
               &               )
          ! Get the virial radius of our unresolved node.
          radiusVirial=self%darkMatterHaloScale_%radiusVirial(nodeUnresolved)
          ! Monte Carlo sample orbits and internal structures for our unresolved halo. Use these to estimate the mean and scatter
          ! in the energy contributed by this halo.
          energyMean   =0.0d0
          energyScatter=0.0d0
          do j=1,self%countSampleEnergyUnresolved
             call Calculations_Reset(nodeUnresolved)
             ! Set internal structure of the unresolved halo.
             radiusScaleUnresolved=+          self         %darkMatterProfileScaleRadius_%radius              (nodeUnresolved) &
                  &                *10.0d0**(                                                                                  &
                  &                          +self                                       %scatter                              &
                  &                          *node%hostTree%randomNumberGenerator_       %standardNormalSample(              ) &
                  &                         )
             call darkMatterProfileUnresolved%scaleSet(radiusScaleUnresolved)
             massDistribution_ => self%darkMatterProfileDMO_%get(nodeUnresolved)
             ! Get an orbit for the unresolved halo.
             call nodeUnresolved%satelliteDestroy()
             satelliteUnresolved => nodeUnresolved     %satellite  (autoCreate=.true.)
             orbit               =  satelliteUnresolved%virialOrbit(                 )
             if (.not.orbit%isDefined()) orbit=self%virialOrbit_%orbit(nodeUnresolved,node%firstChild,self%acceptUnboundOrbits)
             ! Determine the orbital and internal energies.
             energySample=+massUnresolved                                                                                                                           &
                  &       *self%unresolvedEnergy                                                                                                                    &
                  &       *(                                                                                                                                        &
                  &         +orbit            %energy(                              )                       *energyOrbitalSubresolutionFactor *factorGrowthOrbital  &
                  &         +massDistribution_%energy(radiusVirial,massDistribution_)/basicUnresolved%mass()*energyInternalSubresolutionFactor*factorGrowthInternal &
                  &        )                                                                                                                                        &
                  &       /(                                                                                                                                        &
                  &         +1.0d0                                                                                                                                  &
                  &         +massRatio                                                                                                                              &
                  &        )**self%massExponent                                                                                                                     &
                  &       *(                                                                                                                                        &
                  &         +1.0d0                                                                                                                                  &
                  &         +self%energyBoost                                                                                                                       &
                  &        )                                                                                                                                        &
                  &       *peakHeight**self%peakHeightExponent
             !![
	     <objectDestructor name="massDistribution_"/>
	     !!]
             ! Accumulate to the mean and scatter in energy.
             energyMean   =+energyMean   +energySample
             energyScatter=+energyScatter+energySample**2
          end do
          ! Destroy the unresolved node and decouple it from the merger tree.
          call nodeUnresolved%destroy()
          deallocate(nodeUnresolved)
          nodeSiblingLast%sibling => null()
          ! Evaluate the mean and scatter in energy.
          energyMean    =+energyMean   /dble(self%countSampleEnergyUnresolved)
          energyVariance=+energyScatter/dble(self%countSampleEnergyUnresolved)-energyMean**2
          if (energyVariance > 0.0d0 .and. self%includeUnresolvedVariance) then
             energyScatter=sqrt(energyVariance)
          else
             energyScatter=0.0d0
          end if
          ! Accumulate the energy of unresolved halos to the total, including random scatter. The mean energy is zero only if
          ! the energy of unresolved accretion is ignored ([unresolvedEnergy]=0), in which case there is nothing to add - and
          ! the fractional scatter, below, would be undefined.
          if (energyMean /= 0.0d0)                                                                        &
               & energyTotal=+energyTotal                                                                 &
               &             +energyMean                                                                  &
               &             *exp(                                                                        &
               &                  +node%hostTree%randomNumberGenerator_%standardNormalSample()            &
               &                  *sqrt(                                                                  &
               &                        +(min(energyScatter/abs(energyMean),scatterFractionalMaximum))**2 &
               &                        *(2.0d0+self%massFunctionSlopeLogarithmic)                        &
               &                        /(3.0d0+self%massFunctionSlopeLogarithmic)                        &
               &                        +(self%scatterExcess*log(10.0d0))**2                              &
               &                       )                                                                  &
               &                 )
       end if
       ! Accumulate the count of nodes to which the energy model was applied (reported by `Johnson2021_Statistics`).
       !$omp atomic update
       johnson2021EnergyModelApplied   =   johnson2021EnergyModelApplied &
            &                             +1_c_size_t
       ! Check for positive energy.
       if (energyTotal >= 0.0d0) then
          ! Energy is positive - the model has failed - simply assume no change in the scale radius. Count the failure: the rate
          ! at which it occurs depends on both resolution and power spectrum, so it is a bias which would otherwise be silent in
          ! exactly the regime in which this model is calibrated.
          !$omp atomic update
          johnson2021EnergyModelFailed =   johnson2021EnergyModelFailed &
               &                          +1_c_size_t
          radiusScale                  =   radiusScaleChild
       else
          ! Convert energy back to scale radius.
          self_                        =>  self
          node_                        =>  node
          darkMatterProfile_           =>  darkMatterProfile
          radiusScaleOriginal          =   darkMatterProfile%scale(                          )
          radiusScale                  =   finder           %find (rootGuess=radiusScaleChild)
          ! Restore the scale radius mutated by the root finder.
          call darkMatterProfile%scaleSet(radiusScaleOriginal)
       end if
       call Calculations_Reset(node)
    end if
    return
  end function darkMatterProfileScaleJohnson2021Radius

  double precision function radiusScaleRoot(radiusScale)
    !!{RST
    Function used in root-finding to compute the scale radius of a dark matter profile as a given energy.
    !!}
    use :: Calculations_Resets, only : Calculations_Reset
    use :: Mass_Distributions , only : massDistributionClass
    implicit none
    double precision                       , intent(in   ) :: radiusScale
    class           (massDistributionClass), pointer       :: massDistribution_
    
    call darkMatterProfile_%scaleSet(radiusScale)
    call Calculations_Reset(node_)
    massDistribution_ =>  self_%darkMatterProfileDMO_%get        (                                        node_                   )
    radiusScaleRoot   =   +                           energyTotal                                                                   &
         &                -     massDistribution_    %energy     (self_%darkMatterHaloScale_%radiusVirial(node_),massDistribution_)
    !![
    <objectDestructor name="massDistribution_"/>
    !!]
    return
  end function radiusScaleRoot
