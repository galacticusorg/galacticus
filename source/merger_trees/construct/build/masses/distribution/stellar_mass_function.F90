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
  Implementation of a merger tree halo mass function sampling class optimized to minimize variance in the model stellar mass function.
  !!}

  use :: Conditional_Mass_Functions, only : conditionalMassFunction, conditionalMassFunctionClass
  use :: Halo_Mass_Functions       , only : haloMassFunction       , haloMassFunctionClass
  use :: Meta_Tree_Compute_Times   , only : metaTreeProcessingTime , metaTreeProcessingTimeClass

  !![
  <mergerTreeBuildMassDistribution name="mergerTreeBuildMassDistributionStellarMassFunction" docformat="rst">
   <description>
   A merger tree build mass distribution class designed to minimize variance in the model stellar mass function.

   Suppose we want to fit parameters of the Galacticus model to some dataset. The basic approach is to generate large numbers of model realizations for different parameter values and see which ones best match the data. Galacticus models involve simulating individual merger trees and then adding together their galaxies to produce some overall function. The question we want to answer is, given some finite amount of computing time, what is the optimal distribution of halo masses to run when comparing to a given dataset. For example, is it better to run a volume limited sample (as one would get from an N-body simulation) or is it better to use, say, equal numbers of halos per logarithmic interval of halo mass? The following section describes how to solve this optimization problem in the specific case of fitting to the stellar mass function.

   First, some definitions:

   :math:`n(M) \d \ln M`
      is the dark matter halo mass function, i.e. the number of halos in the range :math:`M` to :math:`M+M\d\ln M` per unit volume;

   :math:`\gamma(M) \d \ln M`
      is the number of trees that we will simulate in the range :math:`M` to :math:`M+M\d \ln M`;

   :math:`\alpha(M_\star)`
      is the error on the observed stellar mass function at mass :math:`M_\star`;

   :math:`P(N|M_\star,M;\delta \ln M_\star)`
      is the conditional stellar mass distribution function of galaxies of stellar mass :math:`M_\star` in a bin of width :math:`\delta \ln M_\star` per halo of mass :math:`M`;

   :math:`t(M)`
      is the CPU time it takes to simulate a tree of mass :math:`M`. This is taken from the ``[metaTreeProcessingTime]`` class,
      which must therefore be one that provides estimates of the processing time (in practice, the ``file`` class). The default
      (``null``) class provides no estimates, and its use with this class results in an error.

   To clarify, :math:`P(N|M_\star,M;\delta \ln M_\star;\delta \ln M_\star)` is the probability\ [#]_ to find :math:`N` galaxies of mass between :math:`M_\star` in a bin of width :math:`\delta \ln M_\star` in a halo of mass :math:`M`. The usual conditional stellar mass function is simply the first moment of this distribution:

   .. math::
      :label: eq-cSMFdefinition

      \phi(M_\star;M) \delta \ln M_\star = \sum_{N=0}^\infty N P(N|M_\star,M;\delta \ln M_\star)

   The model estimate of the stellar mass function :math:`\Phi(M_\star)` (defined per unit :math:`\ln M_\star`) is

   .. math::

      \Phi(M_\star) = \int_0^\infty \phi(M_\star;M) {n(M) \over \gamma(M)} \gamma(M) \d \ln M,

   where the :math:`n(M)/\gamma(M)` term is the weight assigned to each tree realization---and therefore the weight assigned to each model galaxy when summing over a model realization to construct the stellar mass function.

   When computing a model likelihood, we must employ some statistic which defines how likely the model is given the data. Typically, for stellar mass functions we have an estimate of the variance in the data, :math:`\alpha^2(M_\star)`, as a function of stellar mass (full covariance matrices are typically not provided but, ideally would be, and can be easily incorporated into this method). In that case, we can define a likelihood

   .. math::

      \ln \mathcal{L} = - {1 \over 2} \sum_i {[\phi_{\mathrm{obs},i} - \phi_i]^2 \over \alpha_i^2 + \sigma_i^2}

   where the sum is taken over all data points, :math:`i`, and :math:`\sigma_i^2` is the variance in the model estimate and is given by

   .. math::

      \sigma^2(M_\star) = \langle [\phi(M_\star) - \bar{\phi}(M_\star)]^2 \rangle,

   where :math:`\phi(M_\star)` is the realization from a single model and :math:`\bar{\phi}(M_\star)` is the model expectation from an infinite number of merger tree realizations and the average is taken over all possible model realizations. Since the contributions from each merger tree are independent,

   .. math::

      \sigma^2(M_\star) = \sum_i \zeta_i^2(M_\star;M)

   where :math:`\zeta_i^2(M_\star;M)` is the variance in the contribution to the stellar mass function from tree :math:`i`. This in turn is given by

   .. math::

      \zeta^2(M_\star;M) = \psi^2(M_\star;M) \left[{n(M) \over \gamma(M)}\right]^2,

   where :math:`\psi^2(M_\star;M)` is the variance in the conditional stellar mass function. In the continuum limit this becomes

   .. math::

      \sigma^2(M_\star) = \int_0^\infty \psi^2(M_\star;M) \left[{n(M) \over \gamma(M)}\right]^2 \gamma(M) \d \ln M.

   Model variance artificially increases the likelihood of a given model. We would therefore like to minimize the increase in the likelihood due to the model variance:

   .. math::

      \Delta 2 \ln \mathcal{L} = \sum_i {[\phi_{\mathrm{obs},i} - \phi_i]^2 \over \alpha_i^2} - {[\phi_{\mathrm{obs},i} -
      \phi_i]^2 \over \alpha_i^2 + \sigma_i^2}

   Of course, we don't know the model prediction, :math:`\phi_i`, in advance\ [#]_. However, if we assume that a model exists which is a good fit to the data then we would expect that :math:`[\phi_{\mathrm{obs},i} - \phi_i]^2 \approx \alpha_i^2` on average. In that case, the increase in likelihood due to the model is minimized by minimizing the function\ [#]_

   .. math::

      F[\gamma(M)] = \sum_i {\alpha_i^2 \over \alpha_i^2 + \sigma_i^2}.

   If the bins all have the same :math:`\delta \ln M_\star` we can turn the sum into an integral

   .. math::

      F[\gamma(M)] = \int_0^\infty {\alpha(M_\star)^2 \over \alpha(M_\star)^2 + \sigma(M_\star)^2} \d \ln M_\star.

   Obviously, the answer is to make :math:`\gamma(M)=\infty`, in which case :math:`F[\gamma(M)]=0`. However, we have finite computing resources. The total time to run our calculation is

   .. math::

      \tau = \int_0^\infty t(M) \gamma(M) \d \ln M.

   We therefore want to minimize :math:`F[\gamma(M)]` while keeping :math:`\tau` equal to some finite value. We can do this using a Lagrange multiplier and minimizing the function

   .. math::

      F[\gamma(M)] = \int_0^\infty {\alpha(M_\star)^2 \over \alpha(M_\star)^2 + \sigma(M_\star)^2} \d \ln M_\star +
      \int_0^\infty \lambda \gamma(M) t(M) \d \ln M.

   Finding the functional derivative and setting it equal to zero gives:

   .. math::

      \gamma(M) = \sqrt{{\xi(M) \over \lambda t(M)}},

   in the limit where\ [#]_ :math:`\sigma(M_\star) \ll \alpha(M_\star)`, and where

   .. math::

      \xi(M) = n^2(M) \int_{-\infty}^\infty {\psi^2(M_\star;M) \over \alpha^2(M_\star)} \d \ln M_\star.

   The values of :math:`\lambda` and :math:`\delta \ln M_\star`, and the normalization of :math:`t(M)` are unimportant here since we merely want to find the optimal shape of the :math:`\gamma(M)` function---we can then scale it up or down to use the available time.

   Figure :numref:`{number} &lt;fig-optimalSamplingStellarMassFunction&gt;` shows the function :math:`\gamma(M)` obtained by adopting a model conditional stellar mass function which is a sum of central and satellite terms. Specifically, we use the model of :cite:t:`leauthaud_new_2011` which is constrained to match observations from the COSMOS survey. In their model\ [#]_:

   .. math::

      \langle N_\mathrm{c}(M_\star|M)\rangle \equiv \int_{M_\star}^\infty \phi_\mathrm{c}(M_\star^\prime) \d \ln M_\star^\prime =
      {1 \over 2} \left[ 1 - \hbox{erf}\left( {\log_{10}M_\star - \log_{10} f_\mathrm{SHMR}(M) \over \sqrt{2}\sigma_{\log
      M_\star}} \right) \right].

   Here, the function :math:`f_\mathrm{SHMR}(M)` is the solution of

   .. math::

      \log_{10}M = \log_{10}M_1 + \beta \log_{10}\left({M_\star \over M_{\star,0}}\right) + {(M_\star/M_{\star,0})^\delta \over 1
      + (M_\star/M_{\star,0})^{-\gamma}} - {1/2}.

   For satellites,

   .. math::

      \langle N_\mathrm{s}(M_\star|M)\rangle \equiv \int_{M_\star}^\infty \phi_\mathrm{s}(M_\star^\prime) \d \ln M_\star^\prime =
      \langle N_\mathrm{c}(M_\star|M)\rangle \left({f^{-1}_\mathrm{SHMR}(M_\star) \over
      M_\mathrm{sat}}\right)^{\alpha_\mathrm{sat}} \exp\left(- {M_\mathrm{cut} \over f^{-1}_\mathrm{SHMR}(M_\star)} \right),

   where

   .. math::

      {M_\mathrm{sat} \over 10^{12} \mathrm{M}_\odot} = B_\mathrm{sat} \left({f^{-1}_\mathrm{SHMR}(M_\star) \over 10^{12}
      \mathrm{M}_\odot}\right)^{\beta_\mathrm{sat}},

   and

   .. math::

      {M_\mathrm{cut} \over 10^{12} \mathrm{M}_\odot} = B_\mathrm{cut} \left({f^{-1}_\mathrm{SHMR}(M_\star) \over 10^{12}
      \mathrm{M}_\odot}\right)^{\beta_\mathrm{cut}}.

   We use the best fit parameters from the ``SIG_MOD1`` method of :cite:t:`leauthaud_new_2011` for their :math:`z_1` sample, but apply a shift of :math:`-0.2` dex in masses to bring the fit into line with the :math:`z=0.07` mass function of :cite:t:`li_distribution_2009`. The resulting parameter values are shown in Table :numref:`{number} &lt;tb-z0SMFFitParameters&gt;`.

   .. list-table:: Parameters of the conditional stellar mass function fit.
      :name: tb-z0SMFFitParameters
      :header-rows: 1

      * - Parameter
        - Value
      * - :math:`\alpha_\mathrm{sat}`
        - 1.0
      * - :math:`\log_{10} M_1`
        - 12.120
      * - :math:`\log_{10} M_{\star,0}`
        - 10.516
      * - :math:`\beta`
        - 0.430
      * - :math:`\delta`
        - 0.5666
      * - :math:`\gamma`
        - 1.53
      * - :math:`\sigma_{\log M_\star}`
        - 0.206
      * - :math:`B_\mathrm{cut}`
        - 0.744
      * - :math:`B_\mathrm{sat}`
        - 8.00
      * - :math:`\beta_\mathrm{cut}`
        - :math:`-`\ 0.13
      * - :math:`\beta_\mathrm{sat}`
        - 0.859

   We assume that :math:`P_\mathrm{s}(N|M_\star,M;\delta \ln M_\star)` is a Poisson distribution while :math:`P_\mathrm{c}(N|M_\star,M;\delta \ln M_\star)` has a Bernoulli distribution, with each distribution's free parameter fixed by the constraint of eqn. (:eq:`eq-cSMFdefinition`), and the assumed forms for :math:`\phi_\mathrm{c}` and :math:`\phi_\mathrm{s}`.

   The errors in the :cite:t:`li_distribution_2009` observed stellar mass function are well fit by (see Fig. :numref:`{number} &lt;fig-stellarMassFunctionErrors&gt;`):

   .. math::
      :label: eq-stellarMassFunctionErrorsFit

      \alpha(M_\star) = 10^{-3} \left({M_\star\over 4.5\times 10^{10}\mathrm{M}_\odot}\right)^{-0.3} \exp\left(-{M_\star\over 4.5\times
      10^{10}\mathrm{M}_\odot}\right) + 10^{-7},

   and the tree processing time in Galacticus can be described by:

   .. math::

      \log_{10} t(M) = \sum_{i=0}^2 C_i [ \log_{10} M ]^i

   with :math:`C_0=-0.73`, :math:`C_1=-0.20` and :math:`C_2=0.035`.

   The resulting optimal sampling density curve is shown in Fig. :numref:`{number} &lt;fig-optimalSamplingStellarMassFunction&gt;` and is compared to weighting by the halo mass function (i.e. the result of sampling halos at random from a representative volume). Optimal sampling gives less weight to low mass halos (since a sufficient accuracy can be obtained without the need to run many tens of thousands of such halos) and to high mass halos which are computationally expensive.

   .. figure:: ../plots/stellarMassFunctionErrors_z01.pdf
      :name: fig-stellarMassFunctionErrors

      Errors on the :cite:t:`li_distribution_2009` stellar mass function (points) and the fitting function (line) given by eqn. (:eq:`eq-stellarMassFunctionErrorsFit`).

   .. figure:: ../plots/optimalSamplingStellarMassFunction.pdf
      :name: fig-optimalSamplingStellarMassFunction

      Optimal weighting (yellow line) compared with weighting by the dark matter halo mass function (i.e. sampling halos at random from a representative volume; blue line). Sampling densities have been normalized to unit compute time.

   .. [#] To put it another way, :math:`P(N|M_\star,M;\delta \ln M_\star)` is closely related to the commonly used Halo Occupation Distribution.
   .. [#] Below, we will adopt a simple empirical model for :math:`\phi(M_\star)`. However, it should not be used here since we will in actuality be computing the likelihood from the model itself.
   .. [#] This can be seen intuitively: we are simply requiring that the variance in the model prediction is small compared the the variance in the data.
   .. [#] This is the limit in which we would like our results to be.
   .. [#] This integral form of the conditional stellar mass function is convenient here since it allows for easy calculation of the number of galaxies expected in the finite-width bins of the observed stellar mass function.
   </description>
  </mergerTreeBuildMassDistribution>
  !!]
  type, extends(mergerTreeBuildMassDistributionClass) :: mergerTreeBuildMassDistributionStellarMassFunction
     !!{RST
     Implementation of merger tree halo mass function sampling class optimized to minimize variance in the model stellar mass function.
     !!}
     private
     class           (haloMassFunctionClass       ), pointer :: haloMassFunction_        => null()
     class           (conditionalMassFunctionClass), pointer :: conditionalMassFunction_ => null()
     class           (metaTreeProcessingTimeClass ), pointer :: metaTreeProcessingTime_  => null()
     double precision                                        :: alpha                             , beta               , &
          &                                                     constant                          , binWidthLogarithmic, &
          &                                                     massMinimum                       , massMaximum        , &
          &                                                     massCharacteristic                , normalization
   contains
     final     ::           stellarMassFunctionDestructor
     procedure :: sample => stellarMassFunctionSample
  end type mergerTreeBuildMassDistributionStellarMassFunction

  interface mergerTreeBuildMassDistributionStellarMassFunction
     !!{RST
     Constructors for the :galacticus-class:`mergerTreeBuildMassDistributionStellarMassFunction` merger tree halo mass function sampling class.
     !!}
     module procedure stellarMassFunctionConstructorParameters
     module procedure stellarMassFunctionConstructorInternal
  end interface mergerTreeBuildMassDistributionStellarMassFunction

contains

  function stellarMassFunctionConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`mergerTreeBuildMassDistributionStellarMassFunction` merger tree halo mass function sampling class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (mergerTreeBuildMassDistributionStellarMassFunction)                :: self
    type            (inputParameters                             ), intent(inout) :: parameters
    class           (haloMassFunctionClass                       ), pointer       :: haloMassFunction_
    class           (conditionalMassFunctionClass                ), pointer       :: conditionalMassFunction_
    class           (metaTreeProcessingTimeClass                 ), pointer       :: metaTreeProcessingTime_
    double precision                                                              :: alpha                   , beta               , &
         &                                                                           constant                , binWidthLogarithmic, &
         &                                                                           massMinimum             , massMaximum        , &
         &                                                                           massCharacteristic      , normalization

    !![
    <inputParameter docformat="rst">
      <name>normalization</name>
      <description>
      The value :math:`\phi_0` in a Schechter function, :math:`\sigma(M) = \phi_0 (M/M_\star)^\alpha \exp(-[M/M_\star]^\beta)`, describing the errors on the stellar mass function to be assumed when computing the optimal sampling density function for tree masses.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>alpha</name>
      <description>
      The value :math:`\alpha` in a Schechter function describing the errors on the stellar mass function to be assumed when computing the optimal sampling density function for tree masses.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>beta</name>
      <description>
      The value :math:`\beta` in a Schechter function describing the errors on the stellar mass function to be assumed when computing the optimal sampling density function for tree masses.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massCharacteristic</name>
      <description>
      The value :math:`M_\star` in a Schechter function describing the errors on the stellar mass function to be assumed when computing the optimal sampling density function for tree masses.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>constant</name>
      <description>
      The constant error contribution to the stellar mass function to be assumed when computing the optimal sampling density function for tree masses.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>binWidthLogarithmic</name>
      <description>
      The width of bins, in :math:`\log_{10}` of stellar mass, in the stellar mass function to be assumed when computing the
      optimal sampling density function for tree masses.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massMinimum</name>
      <description>
      The minimum stellar mass to consider when computing the optimal sampling density function for tree masses.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massMaximum</name>
      <description>
      The maximum stellar mass to consider when computing the optimal sampling density function for tree masses.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="haloMassFunction"        name="haloMassFunction_"        source="parameters" withholds="differential:node"/>
    <objectBuilder class="conditionalMassFunction" name="conditionalMassFunction_" source="parameters"                              />
    <objectBuilder class="metaTreeProcessingTime"  name="metaTreeProcessingTime_"  source="parameters"                              />
    !!]
    self=mergerTreeBuildMassDistributionStellarMassFunction(alpha,beta,constant,binWidthLogarithmic,massMinimum,massMaximum,massCharacteristic,normalization,haloMassFunction_,conditionalMassFunction_,metaTreeProcessingTime_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="haloMassFunction_"       />
    <objectDestructor name="conditionalMassFunction_"/>
    <objectDestructor name="metaTreeProcessingTime_" />
    !!]
    return
  end function stellarMassFunctionConstructorParameters

  function stellarMassFunctionConstructorInternal(alpha,beta,constant,binWidthLogarithmic,massMinimum,massMaximum,massCharacteristic,normalization,haloMassFunction_,conditionalMassFunction_,metaTreeProcessingTime_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`mergerTreeBuildMassDistributionStellarMassFunction` merger tree halo mass function sampling class.
    !!}
   implicit none
    type            (mergerTreeBuildMassDistributionStellarMassFunction)                        :: self
    class           (haloMassFunctionClass                       ), intent(in   ), target :: haloMassFunction_
    class           (conditionalMassFunctionClass                ), intent(in   ), target :: conditionalMassFunction_
    class           (metaTreeProcessingTimeClass                 ), intent(in   ), target :: metaTreeProcessingTime_
    double precision                                              , intent(in   )         :: alpha                   , beta               , &
         &                                                                                   constant                , binWidthLogarithmic, &
         &                                                                                   massMinimum             , massMaximum        , &
         &                                                                                   massCharacteristic      , normalization
    !![
    <constructorAssign variables="alpha, beta, constant, binWidthLogarithmic, massMinimum, massMaximum, massCharacteristic, normalization, *haloMassFunction_, *conditionalMassFunction_, *metaTreeProcessingTime_"/>
    !!]

    return
  end function stellarMassFunctionConstructorInternal

  subroutine stellarMassFunctionDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`mergerTreeBuildMassDistributionStellarMassFunction` merger tree halo mass function sampling class.
    !!}
    implicit none
    type(mergerTreeBuildMassDistributionStellarMassFunction), intent(inout) :: self

    !![
    <objectDestructor name="self%haloMassFunction_"       />
    <objectDestructor name="self%conditionalMassFunction_"/>
    <objectDestructor name="self%metaTreeProcessingTime_" />
    !!]
    return
  end subroutine stellarMassFunctionDestructor

  double precision function stellarMassFunctionSample(self,mass,time,massMinimum,massMaximum)
    !!{RST
    Computes the halo mass function sampling rate optimized to minimize errors in the stellar mass function.
    !!}
    use :: Display              , only : displayGreen, displayReset
    use :: Error                , only : Error_Report
    use :: Numerical_Integration, only : integrator
    implicit none
    class           (mergerTreeBuildMassDistributionStellarMassFunction), intent(inout) :: self
    double precision                                                    , intent(in   ) :: mass                               , massMaximum                 , &
         &                                                                                 massMinimum                        , time
    double precision                                                    , parameter     :: toleranceAbsolute           =1.0d-3, toleranceRelative    =1.0d-2
    double precision                                                                    :: haloMassFunctionDifferential       , logStellarMassMaximum       , &
         &                                                                                 logStellarMassMinimum              , treeComputeTime             , &
         &                                                                                 xi                                 , xiIntegral                  , &
         &                                                                                 massHalo
    type            (integrator                                        )                :: integrator_
    !$GLC attributes unused :: massMinimum, massMaximum

    ! Get the halo mass function, defined per logarithmic interval in halo mass.
    haloMassFunctionDifferential=+                                         mass  &
         &                       *self%haloMassFunction_%differential(time,mass)
    ! Compute the integral that appears in the "xi" function.
    massHalo             =mass
    logStellarMassMinimum=log10(self%massMinimum)
    logStellarMassMaximum=log10(self%massMaximum)
    integrator_          =integrator           (xiIntegrand          ,toleranceAbsolute=toleranceAbsolute    ,toleranceRelative=toleranceRelative)
    xiIntegral           =integrator_%integrate(logStellarMassMinimum,                  logStellarMassMaximum                                    )
    ! Compute the "xi" function.
    xi              =+haloMassFunctionDifferential**2 &
         &           *xiIntegral
    ! Get the time taken to compute a tree of this mass.
    treeComputeTime =self%metaTreeProcessingTime_%time(mass)
    ! A non-positive time means that no estimate is available (e.g. from the default "null" class), in which case the optimal
    ! weighting is undefined.
    if (treeComputeTime <= 0.0d0)                                                                                     &
         & call Error_Report(                                                                                         &
         &                   'no estimate of the tree processing time is available, but the "stellarMassFunction" '// &
         &                   'tree mass distribution requires one'                                                 // &
         &                   char(10)//displayGreen()//'HELP:'//displayReset()                                     // &
         &                   ' set [metaTreeProcessingTime] to a class which provides estimates (e.g. "file")'     // &
         &                   {introspection:location}                                                                 &
         &                  )
    ! Compute the optimal weighting for trees of this mass.
    stellarMassFunctionSample=sqrt(xi/treeComputeTime)
    return

  contains

    double precision function xiIntegrand(logStellarMass)
      !!{RST
      The integrand appearing in the :math:`\xi` function.
      !!}
      implicit none
      double precision, intent(in   ) :: logStellarMass
      double precision                :: conditionalMassFunctionVariance , stellarMass       , &
           &                             stellarMassFunctionObservedError, stellarMassMaximum, &
           &                             stellarMassMinimum

      ! Compute the stellar mass and range corresponding to data bins.
      stellarMass       =10.0d0** logStellarMass
      stellarMassMinimum=10.0d0**(logStellarMass-0.5d0*self%binWidthLogarithmic)
      stellarMassMaximum=10.0d0**(logStellarMass+0.5d0*self%binWidthLogarithmic)
      ! Compute the variance in the model conditional stellar mass function.
      conditionalMassFunctionVariance =+self%conditionalMassFunction_%massFunctionVariance(massHalo,stellarMassMinimum,stellarMassMaximum)
      ! Compute the error in the observed stellar mass. We use a simple Schechter function (plus minimum error) fit.
      stellarMassFunctionObservedError=+self%normalization                                      &
           &                           *exp(-(stellarMass/self%massCharacteristic)**self%beta ) &
           &                           *     (stellarMass/self%massCharacteristic)**self%alpha  &
           &                           +self%constant

      ! Compute the integrand for the xi function integral.
      xiIntegrand=conditionalMassFunctionVariance/stellarMassFunctionObservedError**2
      return
    end function xiIntegrand

  end function stellarMassFunctionSample
