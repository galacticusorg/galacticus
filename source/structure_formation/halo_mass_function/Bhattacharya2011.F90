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
  Implements a :cite:t:`bhattacharya_mass_2011` dark matter halo mass function class.
  !!}

  use :: Cosmological_Density_Field, only : cosmologicalMassVarianceClass, criticalOverdensityClass
  use :: Cosmology_Functions       , only : cosmologyFunctionsClass

  !![
  <haloMassFunction name="haloMassFunctionBhattacharya2011" docformat="rst">
   <description>
   The dark matter halo mass function is computed using the redshift-dependent fitting function of
   :cite:t:`bhattacharya_mass_2011`, calibrated against N-body simulations, generalized to allow the shape of its exponential
   cut-off to vary:

   .. math::

      \frac{\mathrm{d}n}{\mathrm{d}M} = \frac{\bar{\rho}_\mathrm{m}}{M^2} \left| \frac{\mathrm{d}\ln\sigma}{\mathrm{d}\ln M} \right| \bar{A} \sqrt{\frac{2}{\pi}} \left( 1 + \nu^{\prime -\bar{p}} \right) \nu^{\prime \bar{q}/2} \exp\left( -\frac{\bar{c}}{2} \nu^{\prime \bar{b}} \right),

   where :math:`\nu^\prime = \bar{a} (\delta_\mathrm{c}/\sigma)^2`, :math:`\delta_\mathrm{c}` is the critical overdensity for
   collapse, :math:`\sigma` is the root-variance of the mass field on mass scale :math:`M`, and :math:`\bar{\rho}_\mathrm{m}` is
   the mean density of matter. The shape parameters :math:`\bar{a}`, :math:`\bar{b}`, :math:`\bar{c}`, :math:`\bar{p}`,
   :math:`\bar{q}`, and normalization :math:`\bar{A}` of the fit can each be specified via input parameters. The parameters
   :math:`\bar{b}` and :math:`\bar{c}` are a generalization made in Galacticus - the fit of :cite:t:`bhattacharya_mass_2011`
   corresponds to :math:`\bar{b}=\bar{c}=1`, their default values.

   Two of those parameters evolve with redshift in :cite:t:`bhattacharya_mass_2011`:

   .. math::

      \bar{A}(z) = \bar{A}_0 (1+z)^{\alpha_\mathrm{A}}, \,\,\, \bar{a}(z) = \bar{a}_0 (1+z)^{\alpha_\mathrm{a}},

   where :math:`\bar{A}_0=`\ ``[normalization]`` and :math:`\bar{a}_0=`\ ``[a]`` are the values at :math:`z=0`, and the exponents :math:`\alpha_\mathrm{A}=`\ ``[exponentRedshiftNormalization]`` and :math:`\alpha_\mathrm{a}=`\ ``[exponentRedshiftA]`` default to the values of that paper. Set both exponents to zero to recover a fit with no redshift dependence - as is appropriate when the other parameters have been calibrated under that assumption.
   </description>
  </haloMassFunction>
  !!]
  type, extends(haloMassFunctionClass) :: haloMassFunctionBhattacharya2011
     !!{RST
     A halo mass function class using the fitting function of :cite:t:`bhattacharya_mass_2011`.
     !!}
     private
     class           (cosmologicalMassVarianceClass), pointer :: cosmologicalMassVariance_      => null()
     class           (criticalOverdensityClass     ), pointer :: criticalOverdensity_           => null()
     class           (cosmologyFunctionsClass      ), pointer :: cosmologyFunctions_            => null()
     double precision                                         :: a_                                      , p_, &
          &                                                      normalization_                          , q_, &
          &                                                      b_                                      , c_, &
          &                                                      exponentRedshiftA_                          , &
          &                                                      exponentRedshiftNormalization_
   contains
     !![
     <methods docformat="rst">
       <method description="Return the parameter :math:`\bar{a}` in the :cite:t:`bhattacharya_mass_2011` halo mass function fit."                                          method="a"            />
       <method description="Return the exponent :math:`\bar{b}` of the exponential cut-off in the generalized :cite:t:`bhattacharya_mass_2011` halo mass function fit."    method="b"            />
       <method description="Return the coefficient :math:`\bar{c}` of the exponential cut-off in the generalized :cite:t:`bhattacharya_mass_2011` halo mass function fit." method="c"            />
       <method description="Return the parameter :math:`\bar{p}` in the :cite:t:`bhattacharya_mass_2011` halo mass function fit."                                          method="p"            />
       <method description="Return the parameter :math:`\bar{q}` in the :cite:t:`bhattacharya_mass_2011` halo mass function fit."                                          method="q"            />
       <method description="Return the parameter :math:`\bar{A}` in the :cite:t:`bhattacharya_mass_2011` halo mass function fit."                                          method="normalization"/>
     </methods>
     !!]
     final     ::                                   bhattacharya2011Destructor
     procedure :: differential                   => bhattacharya2011Differential
     procedure :: isCriticalOverdensityDependent => bhattacharya2011IsCriticalOverdensityDependent
     procedure :: a                              => bhattacharya2011A
     procedure :: b                              => bhattacharya2011B
     procedure :: c                              => bhattacharya2011C
     procedure :: p                              => bhattacharya2011P
     procedure :: q                              => bhattacharya2011Q
     procedure :: normalization                  => bhattacharya2011Normalization
  end type haloMassFunctionBhattacharya2011

  interface haloMassFunctionBhattacharya2011
     !!{RST
     Constructors for the :galacticus-class:`haloMassFunctionBhattacharya2011` halo mass function class.
     !!}
     module procedure bhattacharya2011ConstructorParameters
     module procedure bhattacharya2011ConstructorInternal
  end interface haloMassFunctionBhattacharya2011

contains

  function bhattacharya2011ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`haloMassFunctionBhattacharya2011` halo mass function class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (haloMassFunctionBhattacharya2011)                :: self
    type            (inputParameters                 ), intent(inout) :: parameters
    class           (cosmologyParametersClass        ), pointer       :: cosmologyParameters_
    class           (cosmologicalMassVarianceClass   ), pointer       :: cosmologicalMassVariance_
    class           (criticalOverdensityClass        ), pointer       :: criticalOverdensity_
    class           (cosmologyFunctionsClass         ), pointer       :: cosmologyFunctions_
    double precision                                                  :: a                        , p                            , &
         &                                                               normalization            , q                            , &
         &                                                               b                        , c                            , &
         &                                                               exponentRedshiftA        , exponentRedshiftNormalization

    ! Check and read parameters.
    !![
    <objectBuilder class="cosmologyParameters"      name="cosmologyParameters_"      source="parameters"/>
    <objectBuilder class="cosmologicalMassVariance" name="cosmologicalMassVariance_" source="parameters"/>
    <objectBuilder class="criticalOverdensity"      name="criticalOverdensity_"      source="parameters"/>
    <objectBuilder class="cosmologyFunctions"       name="cosmologyFunctions_"       source="parameters"/>
    <inputParameter docformat="rst">
      <name>a</name>
      <source>parameters</source>
      <defaultValue>0.788d0</defaultValue>
      <defaultSource>
      :cite:p:`comparat_accurate_2017`
      </defaultSource>
      <description>
      The parameter :math:`\bar{a}` in the :cite:t:`bhattacharya_mass_2011` halo mass function fit.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>b</name>
      <source>parameters</source>
      <defaultValue>1.000d0</defaultValue>
      <description>
      The exponent :math:`\bar{b}` of :math:`\nu^\prime` in the exponential cut-off, :math:`\exp(-\bar{c}\nu^{\prime \bar{b}}/2)`,
      of the generalized :cite:t:`bhattacharya_mass_2011` halo mass function fit. This parameter is not part of the
      :cite:t:`bhattacharya_mass_2011` fit, which corresponds to :math:`\bar{b}=1`.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>c</name>
      <source>parameters</source>
      <defaultValue>1.000d0</defaultValue>
      <description>
      The coefficient :math:`\bar{c}` in the exponential cut-off, :math:`\exp(-\bar{c}\nu^{\prime \bar{b}}/2)`, of the generalized
      :cite:t:`bhattacharya_mass_2011` halo mass function fit. This parameter is not part of the :cite:t:`bhattacharya_mass_2011`
      fit, which corresponds to :math:`\bar{c}=1`.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>p</name>
      <source>parameters</source>
      <defaultValue>0.807d0</defaultValue>
      <defaultSource>
      :cite:p:`comparat_accurate_2017`
      </defaultSource>
      <description>
      The parameter :math:`\bar{p}` in the :cite:t:`bhattacharya_mass_2011` halo mass function fit.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>q</name>
      <source>parameters</source>
      <defaultValue>1.795d0</defaultValue>
      <defaultSource>
      :cite:p:`comparat_accurate_2017`
      </defaultSource>
      <description>
      The parameter :math:`\bar{q}` in the :cite:t:`bhattacharya_mass_2011` halo mass function fit.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>normalization</name>
      <source>parameters</source>
      <defaultValue>0.333d0</defaultValue>
      <defaultSource>
      :cite:p:`comparat_accurate_2017`
      </defaultSource>
      <description>
      The normalization parameter :math:`\bar{A}` in the :cite:t:`bhattacharya_mass_2011` halo mass function fit.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>exponentRedshiftA</name>
      <source>parameters</source>
      <defaultValue>-0.01d0</defaultValue>
      <defaultSource>
      :cite:p:`bhattacharya_mass_2011`
      </defaultSource>
      <description>
      The exponent :math:`\alpha_\mathrm{a}` of :math:`(1+z)` in the redshift dependence of the parameter :math:`\bar{a}` of the :cite:t:`bhattacharya_mass_2011` halo mass function fit. Set to zero for no redshift dependence.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>exponentRedshiftNormalization</name>
      <source>parameters</source>
      <defaultValue>-0.11d0</defaultValue>
      <defaultSource>
      :cite:p:`bhattacharya_mass_2011`
      </defaultSource>
      <description>
      The exponent :math:`\alpha_\mathrm{A}` of :math:`(1+z)` in the redshift dependence of the normalization :math:`\bar{A}` of the :cite:t:`bhattacharya_mass_2011` halo mass function fit. Set to zero for no redshift dependence.
      </description>
    </inputParameter>
    !!]
    self=haloMassFunctionBhattacharya2011(cosmologyParameters_,cosmologicalMassVariance_,criticalOverdensity_,cosmologyFunctions_,a,b,c,p,q,normalization,exponentRedshiftA,exponentRedshiftNormalization)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_"     />
    <objectDestructor name="cosmologicalMassVariance_"/>
    <objectDestructor name="criticalOverdensity_"     />
    <objectDestructor name="cosmologyFunctions_"      />
    !!]
    return
  end function bhattacharya2011ConstructorParameters

  function bhattacharya2011ConstructorInternal(cosmologyParameters_,cosmologicalMassVariance_,criticalOverdensity_,cosmologyFunctions_,a,b,c,p,q,normalization,exponentRedshiftA,exponentRedshiftNormalization) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`haloMassFunctionBhattacharya2011` halo mass function class.
    !!}
    implicit none
    type            (haloMassFunctionBhattacharya2011)                        :: self
    class           (cosmologyParametersClass        ), target, intent(in   ) :: cosmologyParameters_
    class           (cosmologicalMassVarianceClass   ), target, intent(in   ) :: cosmologicalMassVariance_
    class           (criticalOverdensityClass        ), target, intent(in   ) :: criticalOverdensity_
    class           (cosmologyFunctionsClass         ), target, intent(in   ) :: cosmologyFunctions_
    double precision                                          , intent(in   ) :: a                        , p                            , &
         &                                                                       normalization            , q                            , &
         &                                                                       b                        , c                            , &
         &                                                                       exponentRedshiftA        , exponentRedshiftNormalization
    !![
    <constructorAssign variables="*cosmologyParameters_, *cosmologicalMassVariance_, *criticalOverdensity_, *cosmologyFunctions_"/>
    !!]

    self%                            a_=a
    self%                            b_=b
    self%                            c_=c
    self%                            p_=p
    self%                            q_=q
    self%                normalization_=normalization
    self%            exponentRedshiftA_=exponentRedshiftA
    self%exponentRedshiftNormalization_=exponentRedshiftNormalization
    return
  end function bhattacharya2011ConstructorInternal

  subroutine bhattacharya2011Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`haloMassFunctionBhattacharya2011` halo mass function class.
    !!}
    implicit none
    type(haloMassFunctionBhattacharya2011), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyParameters_"     />
    <objectDestructor name="self%cosmologicalMassVariance_"/>
    <objectDestructor name="self%criticalOverdensity_"     />
    <objectDestructor name="self%cosmologyFunctions_"      />
    !!]
    return
  end subroutine bhattacharya2011Destructor

  double precision function bhattacharya2011Differential(self,time,mass,node)
    !!{RST
    Return the differential halo mass function at the given time and mass.
    !!}
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    class           (haloMassFunctionBhattacharya2011), intent(inout), target   :: self
    double precision                                  , intent(in   )           :: time                                    , mass
    type            (treeNode                        ), intent(inout), optional :: node
    double precision                                  , parameter               :: rootVarianceTiny               =1.0d-100
    double precision                                  , parameter               :: exponentArgumentMaximum        =750.0d0
    double precision                                                            :: alpha                                   , nu          , &
         &                                                                         nuPrime                                 , rootVariance, &
         &                                                                         rootVarianceLogarithmicGradient         , b           , &
         &                                                                         c

    ! Set a default value.
    bhattacharya2011Differential=0.0d0
    ! Determine the mass variance. If zero, return zero mass function.
    call self%cosmologicalMassVariance_%rootVarianceAndLogarithmicGradient(mass,time,rootVariance,rootVarianceLogarithmicGradient)
    if (rootVariance <= rootVarianceTiny) return
    ! Compute the mass function.
    nu                     =+(                                                                &
         &                    +self%criticalOverdensity_%value(time=time,mass=mass,node=node) &
         &                    /rootVariance                                                   &
         &                   )**2
    if (nu           <=    0.0d0) return
    nuPrime                =+self%a(time,mass)                                                &
         &                  *nu
    ! The exponential cut-off, exp(-½ c̄ ν′ᵇ̄), is zero to double precision if its argument exceeds `exponentArgumentMaximum`, in
    ! which case the mass function is zero. The test is made on the logarithm of the argument so that ν′ᵇ̄ can not overflow. (If
    ! c̄ ≤ 0 there is no cut-off.) For the b̄=c̄=1 of Bhattacharya et al. (2011) this returns zero for ν′ > 1500.
    b                      =+self%b(time,mass)
    c                      =+self%c(time,mass)
    if (c > 0.0d0) then
       if (log(0.5d0*c)+b*log(nuPrime) > log(exponentArgumentMaximum)) return
    end if
    alpha                  =+abs(rootVarianceLogarithmicGradient)
    bhattacharya2011Differential=+self%cosmologyParameters_%OmegaMatter    () &
         &                       *self%cosmologyParameters_%densityCritical() &
         &                       /mass**2                                     &
         &                       *alpha                                       &
         &                       *sqrt(                                       &
         &                             +2.0d0                                 &
         &                             *nuPrime**self%q(time,mass)            &
         &                             /Pi                                    &
         &                            )                                       &
         &                       *self%normalization(time,mass)               &
         &                       *(                                           &
         &                         +1.0d0                                     &
         &                         +1.0d0                                     &
         &                         /nuPrime**self%p(time,mass)                &
         &                       )                                            &
         &                       *exp(                                        &
         &                            -0.5d0                                  &
         &                            *c                                      &
         &                            *nuPrime**b                             &
         &                       )
    return
  end function bhattacharya2011Differential

  logical function bhattacharya2011IsCriticalOverdensityDependent(self)
    !!{RST
    Return true as the :cite:t:`bhattacharya_mass_2011` halo mass function is built on an :math:`f(\nu)`
    multiplicity that consumes the (possibly mass-dependent) critical overdensity for collapse.
    !!}
    implicit none
    class(haloMassFunctionBhattacharya2011), intent(inout) :: self
    !$GLC attributes unused :: self

    bhattacharya2011IsCriticalOverdensityDependent=.true.
    return
  end function bhattacharya2011IsCriticalOverdensityDependent

  double precision function bhattacharya2011A(self,time,mass)
    !!{RST
    Return the parameter :math:`\bar{a}` in the ``bhattacharya2011`` halo mass function at the given time and mass.
    !!}
    implicit none
    class           (haloMassFunctionBhattacharya2011), intent(inout) :: self
    double precision                                  , intent(in   ) :: time, mass
    !$GLC attributes unused :: mass

    bhattacharya2011A=+self%a_                                                                    &
         &            *self%cosmologyFunctions_%expansionFactor(time)**(-self%exponentRedshiftA_)
    return
  end function bhattacharya2011A

  double precision function bhattacharya2011B(self,time,mass)
    !!{RST
    Return the exponent :math:`\bar{b}` of the exponential cut-off in the ``bhattacharya2011`` halo mass function at the given time and mass.
    !!}
    implicit none
    class           (haloMassFunctionBhattacharya2011), intent(inout) :: self
    double precision                                  , intent(in   ) :: time, mass
    !$GLC attributes unused :: time, mass

    bhattacharya2011B=self%b_
    return
  end function bhattacharya2011B

  double precision function bhattacharya2011C(self,time,mass)
    !!{RST
    Return the coefficient :math:`\bar{c}` of the exponential cut-off in the ``bhattacharya2011`` halo mass function at the given time and mass.
    !!}
    implicit none
    class           (haloMassFunctionBhattacharya2011), intent(inout) :: self
    double precision                                  , intent(in   ) :: time, mass
    !$GLC attributes unused :: time, mass

    bhattacharya2011C=self%c_
    return
  end function bhattacharya2011C

  double precision function bhattacharya2011P(self,time,mass)
    !!{RST
    Return the parameter :math:`\bar{p}` in the ``bhattacharya2011`` halo mass function at the given time and mass.
    !!}
    implicit none
    class           (haloMassFunctionBhattacharya2011), intent(inout) :: self
    double precision                                  , intent(in   ) :: time , mass
    !$GLC attributes unused :: time, mass

    bhattacharya2011P=self%p_
    return
  end function bhattacharya2011P

  double precision function bhattacharya2011Q(self,time,mass)
    !!{RST
    Return the parameter :math:`\bar{q}` in the ``bhattacharya2011`` halo mass function at the given time and mass.
    !!}
    implicit none
    class           (haloMassFunctionBhattacharya2011), intent(inout) :: self
    double precision                                  , intent(in   ) :: time , mass
    !$GLC attributes unused :: time, mass

    bhattacharya2011Q=self%q_
    return
  end function bhattacharya2011Q

  double precision function bhattacharya2011Normalization(self,time,mass)
    !!{RST
    Return the normalization, :math:`\bar{A}`, in the ``bhattacharya2011`` halo mass function at the given time and mass.
    !!}
    implicit none
    class           (haloMassFunctionBhattacharya2011), intent(inout) :: self
    double precision                                  , intent(in   ) :: time, mass
    !$GLC attributes unused :: mass

    bhattacharya2011Normalization=+self%normalization_                                                                    &
         &                        *self%cosmologyFunctions_%expansionFactor(time)**(-self%exponentRedshiftNormalization_)
    return
  end function bhattacharya2011Normalization

