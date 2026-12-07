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
  Implements an adiabatically-contracted spherical mass distribution.
  !!}

  use :: Math_Exponentiation, only : fastExponentiator
  use :: Root_Finder        , only : rootFinder

  public :: sphericalAdiabaticGnedin2004Initializor
  
  ! Number of previous radius solutions to store.
  !![
  <scoping>
   <module variables="sphericalAdiabaticGnedin2004StoreCount"/>
  </scoping>
  !!]
  integer, parameter :: sphericalAdiabaticGnedin2004StoreCount=10
  
  !![
  <massDistribution name="massDistributionSphericalAdiabaticGnedin2004" docformat="rst">
   <description>
   A dark matter profile class which applies adiabatic contraction to the halo as it responds to the presence of baryons. Adiabatic contraction follows the algorithm of :cite:t:`gnedin_response_2004`. The parameters :math:`A` and :math:`\omega` of that model are specified via input parameters ``A`` and ``omega`` respectively.

   Given the final radius, :math:`r_\mathrm{f}`, the corresponding initial radius, :math:`r_\mathrm{i}`, is found by solving:

   .. math::
      :label: eq-adiabaticContractionGnedinSolution

      f_\mathrm{i} M_\mathrm{total,0}(\bar{r}_\mathrm{i}) r_\mathrm{i} = f_\mathrm{f} M_\mathrm{total,0}(\bar{r}_\mathrm{i})
      r_\mathrm{f} + V^2_\mathrm{b}(\bar{r}_\mathrm{f}) \bar{r}_\mathrm{f} r_\mathrm{f}/ \mathrm{G},

   where :math:`M_\mathrm{total,0}(r)` is the initial total matter profile, :math:`V_\mathrm{b}(r)` is the baryonic contribution
   to the rotation curve, :math:`f_\mathrm{i}`, is the fraction of mass within the virial radius compared to the node mass\ [#]_,
   :math:`f_\mathrm{f}=(\Omega_\mathrm{M}-\Omega_\mathrm{b})/\Omega_\mathrm{M}+M_\mathrm{satellite, baryonic}/M_\mathrm{total}`,
   :math:`M_\mathrm{satellite, baryonic}` is the baryonic mass in any satellite halos (limited as described below),
   :math:`M_\mathrm{total}` is the node mass, and

   .. math::
      :label: eq-adiabaticContractionGnedinPowerLaw

      {\bar{r} \over r_0} = A \left({r \over r_0}\right)^\omega,

   where the pivot radius :math:`r_0` is set to :math:`f_0 r_\mathrm{vir}` where :math:`f_0=`\ ``[radiusFractionalPivot]``, and :math:`r_\mathrm{vir}` is the virial radius. The original :cite:t:`gnedin_response_2004` assumed :math:`f_0=1`, but the revised model of :cite:t:`gnedin_halo_2011` found that :math:`f_0=0.03` lead to an improved model (less scatter in the best fit values of :math:`(A,\omega)` when comparing to N-body simulations).

   Note that we explicitly assume that the initial, uncontracted total density profile has the same shape as the initial dark matter density profile, that contraction of the halo occurs with no shell crossing, and that satellite halos trace the dark matter profile of their host halo.  The derivative, :math:`\mathrm{d} r_\mathrm{i}/\mathrm{d}r_\mathrm{f}\equiv r^\prime_\mathrm{i}` is found by taking the derivative of eqn. (:eq:`eq-adiabaticContractionGnedinSolution`) to give:

   .. math::

      &amp;  f_\mathrm{i} M_\mathrm{total,0}(\bar{r}_\mathrm{i}) r^\prime_\mathrm{i} + f_\mathrm{i} 4 \pi
      \bar{r}_\mathrm{i}^2 \rho_\mathrm{total,0}(\bar{r}_\mathrm{i}) {\mathrm{d} \bar{r}_\mathrm{i}\over\mathrm{d} r_\mathrm{i}}
      r_\mathrm{i} r^\prime_\mathrm{i} \nonumber \\
      &amp; = f_\mathrm{f} M_\mathrm{total,0}(\bar{r}_\mathrm{i}) + f_\mathrm{f} 4 \pi \bar{r}_\mathrm{i}^2
      \rho_\mathrm{total,0}(\bar{r}_\mathrm{i}) {\mathrm{d} \bar{r}_\mathrm{i}\over\mathrm{d} r_\mathrm{i}} r_\mathrm{f}
      r^\prime_\mathrm{i} \nonumber \\
      &amp; + V^2_\mathrm{b}(\bar{r}_\mathrm{f}) \bar{r}_\mathrm{f} / \mathrm{G} + V^2_\mathrm{b}(\bar{r}_\mathrm{f})
      {\mathrm{d}\bar{r}_\mathrm{f}\over \mathrm{d} r_\mathrm{f}} r_\mathrm{f}/ \mathrm{G} +
      {\mathrm{d}V^2_\mathrm{b}\over\mathrm{d} \bar{r}_\mathrm{f}}(\bar{r}_\mathrm{f}) {\mathrm{d}\bar{r}_\mathrm{f}\over
      \mathrm{d} r_\mathrm{f}} \bar{r}_\mathrm{f} r_\mathrm{f}/ \mathrm{G},

   where

   .. math::

      {\mathrm{d}\bar{r} \over \mathrm{d} r} = A \omega \left({r \over r_0}\right)^{\omega-1},

   and which can then be solved numerically for :math:`r^\prime_\mathrm{i}`.

   Because eqn. (:eq:`eq-adiabaticContractionGnedinSolution`) conserves :math:`M(\bar{r}) r` rather than :math:`M(r)`, the
   solution does not, in general, give :math:`r_\mathrm{i}=r_\mathrm{f}` at the virial radius: this would require the baryonic
   mass enclosed within :math:`\bar{r}(r_\mathrm{vir})` to be exactly the fraction :math:`f_\mathrm{i}-f_\mathrm{f}` of the
   initial mass enclosed there. Instead, eqn. (:eq:`eq-adiabaticContractionGnedinSolution`) is solved out to the matching radius,
   :math:`r_\mathrm{m}`, defined by :math:`\bar{r}(r_\mathrm{m})=r_\mathrm{vir}`, i.e.

   .. math::

      r_\mathrm{m} = r_0 \left({r_\mathrm{vir} \over A r_0}\right)^{1/\omega},

   and :math:`r_\mathrm{i}=r_\mathrm{f}` is assumed beyond that radius. At :math:`r_\mathrm{i}=r_\mathrm{f}=r_\mathrm{m}` both the
   initial and final mean radii equal :math:`r_\mathrm{vir}`, so eqn. (:eq:`eq-adiabaticContractionGnedinSolution`) is satisfied
   exactly provided that :math:`(f_\mathrm{i}-f_\mathrm{f}) M_\mathrm{total,0}(r_\mathrm{vir}) = V^2_\mathrm{b}(r_\mathrm{vir})
   r_\mathrm{vir}/\mathrm{G}`. The initial mass fraction, :math:`f_\mathrm{i}`, is therefore computed using
   :math:`V^2_\mathrm{b}(r_\mathrm{vir}) r_\mathrm{vir}/\mathrm{G}` as the baryonic mass of the halo (for spherical components
   this is the baryonic mass within the virial radius; for non-spherical components, such as disks, it differs). Specifically,
   :math:`f_\mathrm{i}=f_\mathrm{f}+M_\mathrm{b}/M_\mathrm{total}`, where :math:`M_\mathrm{b}=V^2_\mathrm{b}(r_\mathrm{vir})
   r_\mathrm{vir}/\mathrm{G}` is limited to lie between zero and :math:`(\Omega_\mathrm{b}/\Omega_\mathrm{M}) M_\mathrm{total}`.
   The baryonic mass of each satellite halo is limited to be non-negative, and their total,
   :math:`M_\mathrm{satellite, baryonic}`, to at most :math:`(\Omega_\mathrm{b}/\Omega_\mathrm{M}) M_\mathrm{total}-M_\mathrm{b}`,
   so that :math:`f_\mathrm{i} \le 1`. The mapping between initial and final radii, and therefore the enclosed mass, is then
   continuous at :math:`r_\mathrm{m}`. (Its derivative, and so the density, may be discontinuous there.)

   If the halo's own effective baryonic mass exceeds the universal fraction of its mass, i.e. :math:`V^2_\mathrm{b}(r_\mathrm{vir})
   r_\mathrm{vir}/\mathrm{G} > (\Omega_\mathrm{b}/\Omega_\mathrm{M}) M_\mathrm{total}`, the condition above can not be met with
   :math:`f_\mathrm{i} \le 1`. The solution of eqn. (:eq:`eq-adiabaticContractionGnedinSolution`) then reaches
   :math:`r_\mathrm{i}=r_\mathrm{m}` at some final radius less than :math:`r_\mathrm{m}`, and :math:`r_\mathrm{i}=r_\mathrm{m}` is
   assumed between that radius and :math:`r_\mathrm{m}`, so that the enclosed mass is constant there. The density in that range is
   still computed from the derivative, :math:`r^\prime_\mathrm{i}`, given above, and so is not consistent with the (constant)
   enclosed mass. (A density of zero would be consistent, but a shell of zero density within the halo causes other calculations,
   such as the numerical solution of the Jeans equation, to fail.)

   The contraction is applied to the initial dark matter profile, :math:`(1-\Omega_\mathrm{b}/\Omega_\mathrm{M})
   M_\mathrm{total,0}(r)`. Only the density and enclosed mass are computed for the contracted profile. Other properties (e.g. the
   gravitational potential) are either found numerically from these, or (if ``[nonAnalyticSolver]=fallThrough``) are taken from the
   initial dark matter profile, i.e. ignoring contraction.

   .. [#] In Galacticus the "node mass" refers to the total mass of the node, assuming it has the universal complement of
      baryons. Since some halos may contain less than the complete complement of baryons it is possible that
      :math:`f_\mathrm{i}&lt;1`. (Conversely, :math:`f_\mathrm{i}` is limited to not exceed 1, as described above.)
   </description>
  </massDistribution>
  !!]
  type, extends(massDistributionSphericalDecorator) :: massDistributionSphericalAdiabaticGnedin2004
     !!{RST
     An adiabatically-contracted spherical mass distribution.
     !!}
     private
     class           (massDistributionClass                  ), pointer                                                  :: massDistributionBaryonic      => null()
     class           (massDistributionSpherical              ), pointer                                                  :: massDistributionInitial_      => null()
     ! Parameters of the adiabatic contraction algorithm.
     double precision                                                                                                    :: A                                      , omega                               , &
          &                                                                                                                 radiusFractionalPivot
     ! Stored solutions for reuse.
     integer                                                                                                             :: radiusPreviousIndex                    , radiusPreviousIndexMaximum
     double precision                                         , dimension(sphericalAdiabaticGnedin2004StoreCount)        :: radiusPrevious                         , radiusInitialPrevious
     ! Quantities used in solving the initial radius root function.
     double precision                                                                                                    :: baryonicFinalTerm                      , baryonicFinalTermDerivative         , &
          &                                                                                                                 darkMatterDistributedFraction          , massFractionInitial                 , &
          &                                                                                                                 radiusFinal                            , radiusFinalMean                     , &
          &                                                                                                                 darkMatterFraction                     , radiusVirial                        , &
          &                                                                                                                 toleranceRelative                      , radiusMatch
     ! Call-back function and arguments used for as-needed initialization of the baryonic component.
     logical                                                                                                              :: initialized
     procedure       (sphericalAdiabaticGnedin2004Initializor), pointer                                          , nopass :: initializationFunction
     class           (*                                      ), pointer                                                   :: initializationSelf           => null(), initializationArgument      => null()
   contains
     !![
     <methods docformat="rst">
       <method description="Set baryonic components in the mass distribution."                        method="setBaryonicComponent"       />
       <method description="Compute factors needed for solving adiabatic contraction."                method="computeFactors"             />
       <method description="Compute the orbit-averaged radius for dark matter."                       method="radiusOrbitalMean"          />
       <method description="Compute the derivative of the orbit-averaged radius for dark matter."     method="radiusOrbitalMeanDerivative"/>
       <method description="Compute the initial radius in the dark matter profile."                   method="radiusInitial"              />
       <method description="Compute the derivative of the initial radius in the dark matter profile." method="radiusInitialDerivative"    />
     </methods>
     !!]
     final     ::                                sphericalAdiabaticGnedin2004Destructor
     procedure :: setBaryonicComponent        => sphericalAdiabaticGnedin2004SetBaryonicComponent
     procedure :: density                     => sphericalAdiabaticGnedin2004Density
     procedure :: massEnclosedBySphere        => sphericalAdiabaticGnedin2004MassEnclosedBySphere
     procedure :: radiusInitial               => sphericalAdiabaticGnedin2004RadiusInitial
     procedure :: radiusInitialDerivative     => sphericalAdiabaticGnedin2004RadiusInitialDerivative
     procedure :: computeFactors              => sphericalAdiabaticGnedin2004ComputeFactors
     procedure :: radiusOrbitalMean           => sphericalAdiabaticGnedin2004RadiusOrbitalMean
     procedure :: radiusOrbitalMeanDerivative => sphericalAdiabaticGnedin2004RadiusOrbitalMeanDerivative
  end type massDistributionSphericalAdiabaticGnedin2004

  interface massDistributionSphericalAdiabaticGnedin2004
     !!{RST
     Constructors for the :galacticus-class:`massDistributionSphericalAdiabaticGnedin2004` mass distribution class.
     !!}
     module procedure sphericalAdiabaticGnedin2004ConstructorParameters
     module procedure sphericalAdiabaticGnedin2004ConstructorInternal
  end interface massDistributionSphericalAdiabaticGnedin2004
    
  ! Module-scope quantities used in solving the initial radius root function. The root finder is shared by all instances (on each
  ! thread), rather than being constructed for each instance, as instances are created and destroyed frequently. This is safe as
  ! the root function relies on the single "self_" pointer, so solutions for different instances can not be nested in any case.
  double precision                                              , parameter   :: toleranceAbsolute                 =0.0d0
  class           (massDistributionSphericalAdiabaticGnedin2004), pointer     :: self_
  type            (rootFinder                                  ), allocatable :: sphericalAdiabaticGnedin2004Finder
  !$omp threadprivate(self_,sphericalAdiabaticGnedin2004Finder)

  ! Module-scope shared fast exponentiator.
  type            (fastExponentiator                           ), allocatable :: radiusExponentiator
  double precision                                                            :: omegaPrevious                     =-huge(0.0d0)
  !$omp threadprivate(radiusExponentiator,omegaPrevious)

  abstract interface 
     subroutine sphericalAdiabaticGnedin2004Initializor(initializationSelf,initializationArgument,massDistributionBaryonic,darkMatterDistributedFraction,massFractionInitial)
       !!{RST
       Interface for call-back functions for as-needed initialization of the baryonic component.
       !!}
       import massDistributionClass
       class           (*                    ), intent(inout), target  :: initializationSelf           , initializationArgument
       class           (massDistributionClass), intent(  out), pointer :: massDistributionBaryonic
       double precision                       , intent(  out)          :: darkMatterDistributedFraction, massFractionInitial
     end subroutine sphericalAdiabaticGnedin2004Initializor
  end interface

contains

  function sphericalAdiabaticGnedin2004ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`massDistributionSphericalAdiabaticGnedin2004` mass distribution class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters          , only : inputParameters
    use :: Galactic_Structure_Options, only : enumerationComponentTypeEncode, enumerationMassTypeEncode
    implicit none
    type            (massDistributionSphericalAdiabaticGnedin2004)                :: self
    type            (inputParameters                             ), intent(inout) :: parameters
    class           (massDistributionClass                       ), pointer       :: massDistribution_                        , massDistributionBaryonic
    procedure       (sphericalAdiabaticGnedin2004Initializor     ), pointer       :: initializationFunction
    class           (*                                           ), pointer       :: initializationSelf                       , initializationArgument
    double precision                                                              :: A                                        , omega                   , &
         &                                                                           radiusFractionalPivot                    , toleranceRelative       , &
         &                                                                           radiusVirial                             , darkMatterFraction      , &
         &                                                                           darkMatterDistributedFraction            , massFractionInitial
    type            (varying_string                              )                :: componentType                            , massType                , &
         &                                                                           nonAnalyticSolver
    logical                                                                       :: chandrasekharIntegralSuppressExtendedMass

    !![
    <inputParameter docformat="rst">
      <name>A</name>
      <defaultSource>
      (:cite:author:`gustafsson_baryonic_2006` :cite:year:`gustafsson_baryonic_2006`; from their Fig. 9, strong feedback case)
      </defaultSource>
      <defaultValue>0.80d0</defaultValue>
      <description>
      The parameter :math:`A` appearing in the :cite:t:`gnedin_response_2004` adiabatic contraction algorithm.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>omega</name>
      <defaultSource>
      (:cite:author:`gustafsson_baryonic_2006` :cite:year:`gustafsson_baryonic_2006`; from their Fig. 9, strong feedback case)
      </defaultSource>
      <defaultValue>0.77d0</defaultValue>
      <description>
      The parameter :math:`\omega` appearing in the :cite:t:`gnedin_response_2004` adiabatic contraction algorithm.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>radiusFractionalPivot</name>
      <defaultSource>
      :cite:p:`gnedin_response_2004`
      </defaultSource>
      <defaultValue>1.0d0</defaultValue>
      <description>
      The pivot radius (in units of the virial radius), :math:`r_0`, appearing in equation (:eq:`eq-adiabaticContractionGnedinPowerLaw`).
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>radiusVirial</name>
      <description>
      The virial radius, :math:`r_\mathrm{v}`, appearing in equation (:eq:`eq-adiabaticContractionGnedinPowerLaw`).
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>darkMatterFraction</name>
      <description>
      The universal cosmic dark matter fraction :math:`\Omega_\mathrm{DM}/\Omega_\mathrm{M}`, used to define the initial dark matter fraction in the halo before adiabatic contraction.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>darkMatterDistributedFraction</name>
      <description>
      The fraction of matter assumed to be distributed as the dark matter.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massFractionInitial</name>
      <description>
      The fraction of matter assumed to be initially distributed as the dark matter.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelative</name>
      <defaultValue>1.0d-2</defaultValue>
      <source>parameters</source>
      <description>
      The relative tolerance to use in solving for the initial radius in the adiabatically-contracted dark matter profile.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>nonAnalyticSolver</name>
      <defaultValue>var_str('fallThrough')</defaultValue>
      <source>parameters</source>
      <description>
      Selects how solutions are computed when no analytic solution is available. If set to "``fallThrough``" then the solution
      ignoring adiabatic contraction (i.e. that of the initial dark matter profile) is used, while if set to "``numerical``" then
      numerical solvers are used to find solutions.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>componentType</name>
      <defaultValue>var_str('unknown')</defaultValue>
      <description>
      The component type that this mass distribution represents.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massType</name>
      <defaultValue>var_str('unknown')</defaultValue>
      <description>
      The mass type that this mass distribution represents.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>chandrasekharIntegralSuppressExtendedMass</name>
      <defaultValue>.true.</defaultValue>
      <source>parameters</source>
      <description>
      If true, the Chandrasekhar integral (used to compute dynamical friction) is suppressed by a factor
      :math:`\min(1,M_\mathrm{sat}(&lt;r)/M_\mathrm{sat})`, where :math:`M_\mathrm{sat}(&lt;r)` is the mass of the perturbing
      subhalo within a distance :math:`r` (its distance from the center of the host) of its own center, to account for the finite
      extent of the subhalo. If false, no such suppression is applied.
      </description>
    </inputParameter>
    <objectBuilder class="massDistribution" name="massDistribution_"                                                 source="parameters"/>
    <objectBuilder class="massDistribution" name="massDistributionBaryonic" parameterName="massDistributionBaryonic" source="parameters"/>
    !!]
    select type (massDistribution_)
    class is (massDistributionSpherical)
       initializationFunction => null()
       initializationSelf     => null()
       initializationArgument => null()
       self=massDistributionSphericalAdiabaticGnedin2004(A,omega,radiusVirial,radiusFractionalPivot,darkMatterFraction,darkMatterDistributedFraction,massFractionInitial,toleranceRelative,enumerationNonAnalyticSolversEncode(char(nonAnalyticSolver),includesPrefix=.false.),massDistribution_,massDistributionBaryonic,initializationFunction,initializationSelf,initializationArgument,enumerationComponentTypeEncode(componentType,includesPrefix=.false.),enumerationMassTypeEncode(massType,includesPrefix=.false.),chandrasekharIntegralSuppressExtendedMass)
    class default
       call Error_Report('a spherically-symmetric mass distribution is required'//{introspection:location})
    end select
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="massDistribution_"       />
    <objectDestructor name="massDistributionBaryonic"/>
    !!]
    return
  end function sphericalAdiabaticGnedin2004ConstructorParameters
  
  function sphericalAdiabaticGnedin2004ConstructorInternal(A,omega,radiusVirial,radiusFractionalPivot,darkMatterFraction,darkMatterDistributedFraction,massFractionInitial,toleranceRelative,nonAnalyticSolver,massDistribution_,massDistributionBaryonic,initializationFunction,initializationSelf,initializationArgument,componentType,massType,chandrasekharIntegralSuppressExtendedMass) result(self)
    !!{RST
    Constructor for the :galacticus-class:`massDistributionSphericalAdiabaticGnedin2004` mass distribution class.
    !!}
    implicit none
    type            (massDistributionSphericalAdiabaticGnedin2004)                          :: self
    double precision                                              , intent(in   )           :: A                                        , omega                        , &
         &                                                                                     radiusVirial                             , radiusFractionalPivot        , &
         &                                                                                     darkMatterFraction                       , darkMatterDistributedFraction, &
         &                                                                                     massFractionInitial                      , toleranceRelative
    class           (massDistributionSpherical                   ), intent(in   ), target   :: massDistribution_
    class           (massDistributionClass                       ), intent(in   ), pointer  :: massDistributionBaryonic
    type            (enumerationNonAnalyticSolversType           ), intent(in   )           :: nonAnalyticSolver
    procedure       (sphericalAdiabaticGnedin2004Initializor     ), intent(in   ), pointer  :: initializationFunction
    class           (*                                           ), intent(in   ), pointer  :: initializationSelf                       , initializationArgument
    type            (enumerationComponentTypeType                ), intent(in   ), optional :: componentType
    type            (enumerationMassTypeType                     ), intent(in   ), optional :: massType
    logical                                                       , intent(in   ), optional :: chandrasekharIntegralSuppressExtendedMass
    class           (massDistributionSpherical                   ), pointer                 :: massDistributionDarkMatter_
    class           (kinematicsDistributionClass                 ), pointer                 :: kinematicsDistributionInitial_
    type            (kinematicsDistributionSphericalScaler       ), pointer                 :: kinematicsDistributionDarkMatter_
    !![
    <constructorAssign variables="A, omega, radiusVirial, radiusFractionalPivot, darkMatterFraction, darkMatterDistributedFraction, massFractionInitial, toleranceRelative, nonAnalyticSolver, chandrasekharIntegralSuppressExtendedMass, *massDistributionBaryonic, */initializationFunction, */initializationSelf, */initializationArgument, componentType, massType"/>
    !!]

    ! Validate.
    if (.not.enumerationNonAnalyticSolversIsValid(nonAnalyticSolver)) call Error_Report('invalid non-analytic solver type'//{introspection:location})
    ! The given mass distribution is the initial, uncontracted profile of all matter. Retain it for use in solving for the
    ! contraction. The decorated mass distribution is the initial, uncontracted profile of the dark matter, i.e. that of all matter
    ! scaled by the dark matter fraction. This is the profile to which the contraction is applied, and is the profile used by any
    ! methods which fall through to the undecorated solution (in which contraction is ignored).
    self%massDistributionInitial_ => massDistribution_
    !![
    <referenceCountIncrement object="self%massDistributionInitial_"/>
    !!]
    allocate(massDistributionSphericalScaler :: massDistributionDarkMatter_)
    select type (massDistributionDarkMatter_)
    type is (massDistributionSphericalScaler)
       !![
       <referenceConstruct object="massDistributionDarkMatter_">
        <constructor>
         massDistributionSphericalScaler(                                                                                    &amp;
          &amp;                         factorScalingLength                      =1.0d0                                    , &amp;
          &amp;                         factorScalingMass                        =darkMatterFraction                       , &amp;
          &amp;                         massDistribution_                        =massDistribution_                        , &amp;
          &amp;                         chandrasekharIntegralSuppressExtendedMass=chandrasekharIntegralSuppressExtendedMass  &amp;
          &amp;                        )
        </constructor>
       </referenceConstruct>
       !!]
       kinematicsDistributionInitial_ => self%massDistributionInitial_%kinematicsDistribution()
       if (associated(kinematicsDistributionInitial_)) then
          allocate(kinematicsDistributionDarkMatter_)
          !![
          <referenceConstruct object="kinematicsDistributionDarkMatter_">
           <constructor>
            kinematicsDistributionSphericalScaler(                                                       &amp;
             &amp;                               factorScalingLength    =1.0d0                         , &amp;
             &amp;                               factorScalingMass      =darkMatterFraction            , &amp;
             &amp;                               kinematicsDistribution_=kinematicsDistributionInitial_  &amp;
             &amp;                              )
           </constructor>
          </referenceConstruct>
          !!]
          call massDistributionDarkMatter_%setKinematicsDistribution(kinematicsDistributionDarkMatter_)
          !![
          <objectDestructor name="kinematicsDistributionDarkMatter_"/>
          <objectDestructor name="kinematicsDistributionInitial_"   />
          !!]
       end if
       self%massDistribution_ => massDistributionDarkMatter_
    end select
    ! Find the matching radius, beyond which the initial and final radii are equal. This is the radius whose orbit-averaged radius
    ! equals the virial radius.
    self%radiusMatch  =+radiusFractionalPivot                    &
         &             *radiusVirial                             &
         &             /(A*radiusFractionalPivot)**(1.0d0/omega)
    self%dimensionless=self%massDistributionInitial_%isDimensionless()
    ! Initialize state.
    self%radiusPreviousIndex       = 0
    self%radiusPreviousIndexMaximum= 0
    self%radiusPrevious            =-1.0d0
    self%initialized               =.not.associated(initializationFunction)
    return
  end function sphericalAdiabaticGnedin2004ConstructorInternal

  subroutine sphericalAdiabaticGnedin2004Destructor(self)
    !!{RST
    Destructor for the abstract :galacticus-class:`massDistributionSphericalAdiabaticGnedin2004` mass distribution class.
    !!}
    implicit none
    type(massDistributionSphericalAdiabaticGnedin2004), intent(inout) :: self
    
    !![
    <objectDestructor name="self%massDistribution_"       />
    <objectDestructor name="self%massDistributionInitial_"/>
    <objectDestructor name="self%massDistributionBaryonic"/>
    !!]
    return
  end subroutine sphericalAdiabaticGnedin2004Destructor

  subroutine sphericalAdiabaticGnedin2004SetBaryonicComponent(self)
    !!{RST
    Set the baryonic component properties in an adiabatically-contracted spherical mass distribution.
    !!}
    implicit none
    class           (massDistributionSphericalAdiabaticGnedin2004), intent(inout) :: self
    class           (massDistributionClass                       ), pointer       :: massDistributionBaryonic
    double precision                                                              :: darkMatterDistributedFraction, massFractionInitial

    if (.not.self%initialized) then
    call self%initializationFunction(self%initializationSelf,self%initializationArgument,massDistributionBaryonic,darkMatterDistributedFraction,massFractionInitial)
    self%massDistributionBaryonic      => massDistributionBaryonic
    self%darkMatterDistributedFraction =  darkMatterDistributedFraction
    self%massFractionInitial           =  massFractionInitial
    self%initialized                   =  .true.
    end if
    return
  end subroutine sphericalAdiabaticGnedin2004SetBaryonicComponent
  
  double precision function sphericalAdiabaticGnedin2004Density(self,coordinates) result(density)
    !!{RST
    Return the density at the specified ``coordinates`` in an adiabatically-contracted spherical mass distribution.
    !!}
    use :: Coordinates, only : coordinateSpherical, assignment(=)
    implicit none
    class           (massDistributionSphericalAdiabaticGnedin2004), intent(inout) :: self
    class           (coordinate                                  ), intent(in   ) :: coordinates
    type            (coordinateSpherical                         )                :: coordinatesInitial
    double precision                                                              :: radiusInitial     , radiusInitialDerivative, &
         &                                                                           densityInitial

    ! Note that the decorated mass distribution is the initial dark matter profile, so includes the dark matter fraction.
    radiusInitial     =self                  %radiusInitial(coordinates       %rSpherical())
    coordinatesInitial=[radiusInitial,0.0d0,0.0d0]
    densityInitial    =self%massDistribution_%density      (coordinatesInitial             )
    if (coordinates%rSpherical() == radiusInitial) then
       density=+densityInitial
    else
       radiusInitialDerivative=+self%radiusInitialDerivative(coordinates%rSpherical())
       density                =+densityInitial                &
            &                  *(                             &
            &                    +            radiusInitial   &
            &                    /coordinates%rSpherical   () &
            &                   )**2                          &
            &                  *radiusInitialDerivative
    end if
    return
  end function sphericalAdiabaticGnedin2004Density

  double precision function sphericalAdiabaticGnedin2004MassEnclosedBySphere(self,radius) result(mass)
    !!{RST
    Computes the mass enclosed within a sphere of given ``radius`` for adiabatically-contracted mass distributions.
    !!}
    implicit none
    class           (massDistributionSphericalAdiabaticGnedin2004), intent(inout), target :: self
    double precision                                              , intent(in   )         :: radius
    
    ! Note that the decorated mass distribution is the initial dark matter profile, so includes the dark matter fraction.
    mass=+self%massDistribution_%massEnclosedBySphere(self%radiusInitial(radius))
    return
  end function sphericalAdiabaticGnedin2004MassEnclosedBySphere

  double precision function sphericalAdiabaticGnedin2004RadiusInitial(self,radius)
    !!{RST
    Compute the initial radius in the dark matter halo using the adiabatic contraction algorithm of :cite:t:`gnedin_response_2004`.
    !!}
    use :: Root_Finder, only : rangeExpandMultiplicative, rangeExpandSignExpectNegative, rangeExpandSignExpectPositive, rootFinder
    implicit none
    class           (massDistributionSphericalAdiabaticGnedin2004), intent(inout) :: self
    double precision                                              , intent(in   ) :: radius
    integer                                                                       :: i               , j           , &
         &                                                                           iMod
    double precision                                                              :: radiusUpperBound, massEnclosed

    call self%setBaryonicComponent()
    ! Handle non-positive radii.
    if (radius <= 0.0d0) then
       sphericalAdiabaticGnedin2004RadiusInitial=0.0d0
       return
    end if
    ! Check for a previously computed solution.
    if (self%radiusPreviousIndexMaximum > 0 .and. any(self%radiusPrevious(1:self%radiusPreviousIndexMaximum) == radius)) then
       sphericalAdiabaticGnedin2004RadiusInitial=0.0d0
       do i=1,self%radiusPreviousIndexMaximum
          if (self%radiusPrevious(i) == radius) then
             sphericalAdiabaticGnedin2004RadiusInitial=self%radiusInitialPrevious(i)
             exit
          end if
       end do
       return
    end if
    ! Return radius unchanged if larger than the matching radius.
    if (radius >= self%radiusMatch) then
       sphericalAdiabaticGnedin2004RadiusInitial=radius
       return
    end if
    ! Compute the various factors needed by this calculation.
    call self%computeFactors(radius,computeGradientFactors=.false.)
    !! Note that even if no baryons are present at this radius we can not assume that the initial radius is unchanged because it
    !! is possible that the initial fraction of baryons and the fraction of mass distributed as the dark matter are not equal, fᵢ
    !! ≠ fᵪ.
    ! Check that solution is within bounds. The initial radius can not exceed the matching radius, as beyond that radius the initial
    ! and final radii are equal. If the mass budget is consistent the solution at the matching radius is exactly the matching radius,
    ! so this limit is reached only through small inconsistencies (e.g. numerical noise, or a dark matter profile whose mass within the
    ! virial radius differs slightly from the node mass), or if the effective baryonic mass of the halo exceeds the baryonic fraction
    ! of its mass (in which case the mass budget can not be made consistent - see the class description). Note that the derivative of
    ! the initial radius (and so the density) is not modified in this case, and so is not consistent with the enclosed mass (which is
    ! constant where the initial radius is limited).
    if (sphericalAdiabaticGnedin2004Solver(self%radiusMatch) < 0.0d0) then
       sphericalAdiabaticGnedin2004RadiusInitial=self%radiusMatch
       return
    end if
    j=-1
    if (self%radiusPreviousIndexMaximum > 0) then
       ! No exact match exists, look for approximate matches.
       do i=1,self%radiusPreviousIndexMaximum
          iMod=modulo(self%radiusPreviousIndex-i,sphericalAdiabaticGnedin2004StoreCount)+1
          if (abs(radius-self%radiusPrevious(iMod))/self%radiusPrevious(iMod) < self%toleranceRelative) then
             j=iMod
             exit
          end if
       end do
    end if
    ! Construct the root finder if necessary, and set the tolerance for this instance.
    if (.not.allocated(sphericalAdiabaticGnedin2004Finder)) then
       allocate(sphericalAdiabaticGnedin2004Finder)
       sphericalAdiabaticGnedin2004Finder=rootFinder(                                                      &
            &                                        rootFunction     =sphericalAdiabaticGnedin2004Solver, &
            &                                        toleranceAbsolute=toleranceAbsolute                 , &
            &                                        toleranceRelative=self%toleranceRelative              &
            &                                       )
    end if
    call sphericalAdiabaticGnedin2004Finder%tolerance(toleranceAbsolute=toleranceAbsolute,toleranceRelative=self%toleranceRelative)
    ! Find the solution for initial radius.
    if (j == -1) then
       ! No previous solution to use as an initial guess. Instead, we make an estimate of the initial radius under the
       ! assumption that the mass of dark matter (in the initial profile) enclosed within the mean initial radius is the
       ! same as enclosed within the mean final radius. Since the initial and final radii are typically not too
       ! different, and since the mean radius is a weak (ѡ<1) function of the radius this is a useful
       ! approximation. Furthermore, since it will underestimate the actual mass within the initial mean radius it gives
       ! an overestimate of the initial radius. This means that we have a bracketing of the initial radius which we can
       ! use in the solver.
       massEnclosed=+self%massDistributionInitial_%massEnclosedBySphere(self%radiusOrbitalMean(self%radiusFinal))
       if (massEnclosed > 0.0d0) then
          radiusUpperBound=+(                                    &
               &             +self%baryonicFinalTerm             &
               &             /     massEnclosed                  &
               &             +self%darkMatterDistributedFraction &
               &             *self%radiusFinal                   &
               &            )                                    &
               &           /  self%massFractionInitial
          if (radiusUpperBound < radius) radiusUpperBound=radius
       else
          radiusUpperBound=radius
       end if
       call sphericalAdiabaticGnedin2004Finder%rangeExpand(                                                             &
            &                                              rangeExpandUpward            =1.1d0                        , &
            &                                              rangeExpandDownward          =0.9d0                        , &
            &                                              rangeExpandUpwardSignExpect  =rangeExpandSignExpectPositive, &
            &                                              rangeExpandDownwardSignExpect=rangeExpandSignExpectNegative, &
            &                                              rangeExpandType              =rangeExpandMultiplicative      &
            &                                             )
       sphericalAdiabaticGnedin2004RadiusInitial=sphericalAdiabaticGnedin2004Finder%find(rootRange=[radius,radiusUpperBound])
    else
       ! Use previous solution as an initial guess.
       call sphericalAdiabaticGnedin2004Finder%rangeExpand(                                                                        &
            &                                              rangeExpandDownward          =1.0d0/sqrt(1.0d0+self%toleranceRelative), &
            &                                              rangeExpandUpward            =1.0d0*sqrt(1.0d0+self%toleranceRelative), &
            &                                              rangeExpandDownwardSignExpect=rangeExpandSignExpectNegative           , &
            &                                              rangeExpandUpwardSignExpect  =rangeExpandSignExpectPositive           , &
            &                                              rangeExpandType              =rangeExpandMultiplicative                 &
            &                                             )
       sphericalAdiabaticGnedin2004RadiusInitial=sphericalAdiabaticGnedin2004Finder%find(                                                                             &
            &                                                                            rootRange=[                                                                  &
            &                                                                                       self%radiusInitialPrevious(j)/sqrt(1.0d0+self%toleranceRelative), &
            &                                                                                       self%radiusInitialPrevious(j)*sqrt(1.0d0+self%toleranceRelative)  &
            &                                                                                      ]                                                                  &
            &                                                                           )
    end if
    ! Store this solution.
    self%radiusPreviousIndex                                 =modulo(self%radiusPreviousIndex         ,sphericalAdiabaticGnedin2004StoreCount)+1
    self%radiusPreviousIndexMaximum                          =min   (self%radiusPreviousIndexMaximum+1,sphericalAdiabaticGnedin2004StoreCount)
    self%radiusPrevious            (self%radiusPreviousIndex)=radius
    self%radiusInitialPrevious     (self%radiusPreviousIndex)=sphericalAdiabaticGnedin2004RadiusInitial
    return
  end function sphericalAdiabaticGnedin2004RadiusInitial

  double precision function sphericalAdiabaticGnedin2004RadiusInitialDerivative(self,radius) result(radiusInitialDerivative)
    !!{RST
    Compute the derivative of the initial radius in the dark matter halo using the adiabatic contraction algorithm of :cite:t:`gnedin_response_2004`.
    !!}
    use :: Display                 , only : displayMessage     , displayIndent, displayUnindent
    use :: Error                   , only : Error_Report
    use :: Numerical_Constants_Math, only : Pi
    use :: Coordinates             , only : coordinateSpherical, assignment(=)
    implicit none
    class           (massDistributionSphericalAdiabaticGnedin2004), intent(inout) :: self
    double precision                                              , intent(in   ) :: radius
    type            (varying_string                              ), save          :: message
    !$omp threadprivate(message)
    character       (len=12                                      )                :: label
    double precision                                                              :: radiusInitial                  , radiusInitialMean            , &
         &                                                                           massDarkMatterInitial          , densityDarkMatterInitial     , &
         &                                                                           radiusInitialMeanSelfDerivative, radiusFinalMeanSelfDerivative, &
         &                                                                           numerator                      , denominator
    type            (coordinateSpherical                         )                :: coordinatesInitialMean
    
    call self%setBaryonicComponent()
    ! Compute the various factors needed by this calculation.
    call self%computeFactors(radius,computeGradientFactors=.true.)
    ! Return unit derivative if radius is larger than the matching radius.
    if (radius >= self%radiusMatch) then
       radiusInitialDerivative=1.0d0
       return
    end if
    ! Validate.
    if (radius <= 0.0d0) call Error_Report('non-positive radius'//{introspection:location})
    ! Compute initial radius, and derivatives of initial and final mean radii.
    radiusInitial                  =self                  %radiusInitial              (radius                )
    radiusInitialMeanSelfDerivative=self                  %radiusOrbitalMeanDerivative(radiusInitial         )
    radiusFinalMeanSelfDerivative  =self                  %radiusOrbitalMeanDerivative(radius                )
    ! Find the initial mean orbital radius.
    radiusInitialMean              =self                  %radiusOrbitalMean          (radiusInitial         )
    coordinatesInitialMean         =[radiusInitialMean,0.0d0,0.0d0]
    ! Get the initial mass (of all matter, assumed to be distributed as the dark matter) inside the initial mean radius.
    massDarkMatterInitial          =self%massDistributionInitial_%massEnclosedBySphere(radiusInitialMean     )
    ! Get the initial density (of all matter, assumed to be distributed as the dark matter) at the initial mean radius.
    densityDarkMatterInitial       =self%massDistributionInitial_%density             (coordinatesInitialMean)
    ! Find the solution for the derivative of the initial radius.
    numerator                      =+(                                                      &
         &                            +massDarkMatterInitial                                &
         &                            *self%darkMatterDistributedFraction                   &
         &                            +self%baryonicFinalTerm                               &
         &                            *(                                                    &
         &                              +1.0d0                        /     radius          &
         &                              +radiusFinalMeanSelfDerivative/self%radiusFinalMean &
         &                             )                                                    &
         &                            +self%baryonicFinalTermDerivative                     &
         &                           )
    denominator                    =+(                                                      &
         &                            +massDarkMatterInitial*self%massFractionInitial       &
         &                            +(                                                    &
         &                              +self%massFractionInitial          *radiusInitial   &
         &                              -self%darkMatterDistributedFraction*radius          &
         &                             )                                                    &
         &                            *4.0d0                                                &
         &                            *Pi                                                   &
         &                            *radiusInitialMean**2                                 &
         &                            *densityDarkMatterInitial                             &
         &                            *radiusInitialMeanSelfDerivative                      &
         &                           )
    if (exponent(numerator)-exponent(denominator) > maxExponent(0.0d0)) then
       call displayIndent  ('Radius derivative calculation')
       write (label,'(e12.6)')      radius
       message='r_final                       = '//label//' Mpc'
       call displayMessage (message)
       write (label,'(e12.6)')      radiusInitial
       message='r_initial                     = '//label//' Mpc'
       call displayMessage (message)
       write (label,'(e12.6)') self%radiusFinalMean
       message='⟨r_final⟩                     = '//label//' Mpc'
       call displayMessage (message)
       write (label,'(e12.6)')      radiusInitialMean
       message='⟨r_initial⟩                   = '//label//' Mpc'
       call displayMessage (message)
       write (label,'(e12.6)')      radiusInitialMeanSelfDerivative
       message='d⟨r_initial⟩/dr_initial       = '//label
       call displayMessage (message)
       write (label,'(e12.6)')      radiusFinalMeanSelfDerivative
       message='d⟨r_final⟩/dr_final           = '//label
       call displayMessage (message)
       write (label,'(e12.6)')      massDarkMatterInitial
       message='M_dark,initial                = '//label//' M☉'
       call displayMessage (message)
       write (label,'(e12.6)') self%baryonicFinalTerm
       message='V²_b r_final ⟨r_final⟩/G      = '//label//' M☉ Mpc'
       call displayMessage (message)
       write (label,'(e12.6)') self%baryonicFinalTermDerivative
       message='dV²_b/dr r_final ⟨r_final⟩/G  = '//label//' M☉'
       call displayMessage (message)
       call displayUnindent(''     )
       call Error_Report('Overflow in initial radius derivative calculation'//{introspection:location})
    end if
    radiusInitialDerivative=+numerator   &
         &                  /denominator
    return
  end function sphericalAdiabaticGnedin2004RadiusInitialDerivative

  subroutine sphericalAdiabaticGnedin2004ComputeFactors(self,radius,computeGradientFactors)
    !!{RST
    Compute various factors needed when solving for the initial radius in the dark matter halo using the adiabatic contraction algorithm of :cite:t:`gnedin_response_2004`.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class           (massDistributionSphericalAdiabaticGnedin2004), intent(inout), target  :: self
    double precision                                              , intent(in   )          :: radius
    logical                                                       , intent(in   )          :: computeGradientFactors
    double precision                                                                       :: velocityCircularSquaredGradient, velocityCircularSquared

    ! Set module-scope pointer to self.
    self_ => self
    ! Store the final radius and its orbit-averaged mean.
    self%radiusFinal    =                       radius
    self%radiusFinalMean=self%radiusOrbitalMean(radius)
    ! Compute the baryonic contribution to the rotation curve.
    velocityCircularSquared=self%massDistributionBaryonic%rotationCurve(self%radiusFinalMean)**2
    self%baryonicFinalTerm=velocityCircularSquared*self%radiusFinalMean*self%radiusFinal/gravitationalConstant_internal
    ! Compute the baryonic contribution to the rotation curve.
    if (computeGradientFactors) then
       velocityCircularSquaredGradient =+self%massDistributionBaryonic%rotationCurveGradient(self%radiusFinalMean)
       self%baryonicFinalTermDerivative=+     velocityCircularSquaredGradient                                      &
            &                           *self%radiusOrbitalMeanDerivative(self%radiusFinal)                        &
            &                           *self%radiusFinalMean                                                      &
            &                           *self%radiusFinal                                                          &
            &                           /     gravitationalConstant_internal
    end if
    return
  end subroutine sphericalAdiabaticGnedin2004ComputeFactors

  double precision function sphericalAdiabaticGnedin2004RadiusOrbitalMean(self,radius)
    !!{RST
    Returns the orbit averaged radius for dark matter corresponding the given ``radius`` using the model of :cite:t:`gnedin_response_2004`.
    !!}
    implicit none
    class           (massDistributionSphericalAdiabaticGnedin2004), intent(inout) :: self
    double precision                                              , intent(in   ) :: radius

    if (self%omega /= omegaPrevious) then
       if (allocated(radiusExponentiator)) deallocate(radiusExponentiator)
       allocate(radiusExponentiator)
       radiusExponentiator=fastExponentiator(1.0d-3,1.0d0,self%omega,1.0d4,.false.)
       omegaPrevious      =                               self%omega
    end if
    sphericalAdiabaticGnedin2004RadiusOrbitalMean=+self               %A                                                 &
         &                                        *self               %radiusFractionalPivot                             &
         &                                        *self               %radiusVirial                                      &
         &                                        *radiusExponentiator%exponentiate         (                            &
         &                                                                                   +     radius                &
         &                                                                                   /self%radiusFractionalPivot &
         &                                                                                   /self%radiusVirial          &
         &                                                                                  )
    return
  end function sphericalAdiabaticGnedin2004RadiusOrbitalMean

  double precision function sphericalAdiabaticGnedin2004RadiusOrbitalMeanDerivative(self,radius)
    !!{RST
    Returns the derivative of the orbit averaged radius for dark matter corresponding the given ``radius`` using the model of :cite:t:`gnedin_response_2004`.
    !!}
    implicit none
    class           (massDistributionSphericalAdiabaticGnedin2004), intent(inout) :: self
    double precision                                              , intent(in   ) :: radius

    sphericalAdiabaticGnedin2004RadiusOrbitalMeanDerivative=+self%A                       &
         &                                                  *self%omega                   &
         &                                                  *(                            &
         &                                                    +     radius                &
         &                                                    /self%radiusFractionalPivot &
         &                                                    /self%radiusVirial          &
         &                                                   )**(self%omega-1.0d0)
    return
  end function sphericalAdiabaticGnedin2004RadiusOrbitalMeanDerivative

  double precision function sphericalAdiabaticGnedin2004Solver(radiusInitial)
    !!{RST
    Root function used in finding the initial radius in the dark matter halo when solving for adiabatic contraction.
    !!}
    implicit none
    double precision, intent(in   ) :: radiusInitial
    double precision                :: massDarkMatterInitial, radiusInitialMean

    ! Find the initial mean orbital radius.
    radiusInitialMean    =self_                         %radiusOrbitalMean   (radiusInitial    )
    ! Get the initial mass (of all matter, assumed to be distributed as the dark matter) inside the initial mean radius.
    massDarkMatterInitial=self_%massDistributionInitial_%massEnclosedBySphere(radiusInitialMean)
    ! Compute the root function.
    sphericalAdiabaticGnedin2004Solver=+massDarkMatterInitial                                      &
         &                             *(                                                          &
         &                               +self_%massFractionInitial*                 radiusInitial &
         &                               -self_%darkMatterDistributedFraction *self_%radiusFinal   &
         &                              )                                                          &
         &                             -self_%baryonicFinalTerm
    return
  end function sphericalAdiabaticGnedin2004Solver
