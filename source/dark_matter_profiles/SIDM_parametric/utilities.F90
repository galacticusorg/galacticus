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

!+    Contributions to this file made by: Niusha Ahvazi, Claude.

!!{RST
Contains a module that implements the fitting functions of the parametric self-interacting dark matter model of :cite:t:`yang_parametric_2024`: the gravothermal evolution timescale and the maps between cold dark matter (NFW) and self-interacting dark matter halo properties.
!!}

module SIDM_Parametric_Model
  !!{RST
  Implements the fitting functions of the parametric self-interacting dark matter model of :cite:t:`yang_parametric_2024`.
  !!}
  implicit none
  private
  public :: timescaleCollapse      , velocityMaximumRateTau, radiusMaximumRateTau, radiusMaximumNFW, velocityMaximumNFW, &
       &    radiusScaleNFW         , densityScaleNFW       , densityScale        , radiusScale     , radiusCore        , &
       &    radiusMaximumToScaleNFW                        , densityScaleFactorNFW, timescaleCollapseRatioDissipative

  ! Constants related to NFW profiles.
  !! The ratio of the radius of the peak of the rotation curve to the scale radius.
  double precision, parameter :: radiusMaximumToScaleNFW=2.1625815870646120d0
  !! The factor, f, appearing in the expression:
  !    ρₛ = (Vₘₐₓ/f rₛ)^2 / G
  !  and which is equal to:
  !    f = √{4π(log(2)-½)} Vₛ/Vₘₐₓ
  double precision, parameter :: densityScaleFactorNFW  =1.6483500453640068d0

contains

  double precision function timescaleCollapse(darkMatterParticle_,C,velocityMaximum,radiusVelocityMaximum,velocityMaximumSIDM,coolingCurveSIDM_)
    !!{RST
    Evaluate the gravothermal evolution timescale :math:`t_\mathrm{c}` following eqn. (2.2) of :cite:t:`yang_parametric_2024`, given the self-interacting dark matter particle ``darkMatterParticle_``, the dimensionless model parameter ``C``, the maximum circular velocity ``velocityMaximum`` and its radius ``radiusVelocityMaximum``, and the SIDM maximum circular velocity ``velocityMaximumSIDM``. If the cooling curve ``coolingCurveSIDM_`` of dissipative self-interactions is given, the timescale is multiplied by the ratio, :math:`\xi`, of dissipative to purely elastic collapse times (see ``timescaleCollapseRatioDissipative``).
    !!}
    use :: Numerical_Constants_Math        , only : Pi
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal, megaParsec                                 , massSolar, MpcPerKmPerSToGyr
    use :: Numerical_Constants_Prefixes    , only : centi                         , milli
    use :: Error                           , only : Error_Report
    use :: Dark_Matter_Particles           , only : darkMatterParticleClass       , darkMatterParticleSelfInteractingDarkMatter
    use :: Cooling_Curves_SIDM             , only : coolingCurveSIDMClass
    implicit none
    class           (darkMatterParticleClass), intent(inout)           :: darkMatterParticle_
    double precision                         , intent(in   )           :: C                             , velocityMaximum    , &
         &                                                                radiusVelocityMaximum         , velocityMaximumSIDM
    class           (coolingCurveSIDMClass  ), intent(inout), optional :: coolingCurveSIDM_
    ! Numerical coefficient in the gravothermal timescale (Yang et al. 2024; JCAP; 2; 32; eqn. 2.2).
    double precision                         , parameter               :: timescaleNormalization=150.0d0
    double precision                                                   :: crossSectionEffective_        , radiusEffective    , &
         &                                                                densityEffective              , crossSectionEffectiveCGS

    select type (darkMatterParticle_)
    class is (darkMatterParticleSelfInteractingDarkMatter)
       ! Get the effective cross section (in units of cm²/g) and convert to units of Mpc²/M☉.
       crossSectionEffectiveCGS=+darkMatterParticle_%crossSectionEffective(velocityMaximumSIDM)
       crossSectionEffective_  =+crossSectionEffectiveCGS   &
            &                   *(centi     **2/milli    ) &
            &                   /(megaParsec**2/massSolar)
    class default
       crossSectionEffectiveCGS=+0.0d0
       crossSectionEffective_  =+0.0d0
       call Error_Report('unexpected class'//{introspection:location})
    end select
    radiusEffective  =+radiusVelocityMaximum   &
         &            /radiusMaximumToScaleNFW
    densityEffective = densityScaleNFW(radiusEffective,velocityMaximum)
    timescaleCollapse=+timescaleNormalization                &
         &            /C                                     &
         &            /crossSectionEffective_                &
         &            /densityEffective                      &
         &            /radiusEffective                       &
         &            /sqrt(                                 &
         &                   +4.0d0                          &
         &                   *Pi                             &
         &                   *gravitationalConstant_internal &
         &                   *densityEffective               &
         &                  )                                &
         &            *MpcPerKmPerSToGyr
    ! Apply the acceleration of collapse due to dissipative self-interactions.
    if (present(coolingCurveSIDM_))                                                                      &
         & timescaleCollapse=+timescaleCollapse                                                          &
         &                   *timescaleCollapseRatioDissipative(coolingCurveSIDM_,C,crossSectionEffectiveCGS,velocityMaximum)
    return
  end function timescaleCollapse

  double precision function timescaleCollapseRatioDissipative(coolingCurveSIDM_,beta,crossSectionElastic,velocityMaximum) result(ratio)
    !!{RST
    Evaluate the ratio, :math:`\xi=t_\mathrm{coll,diss}/t_\mathrm{coll}`, of the gravothermal core collapse time with weakly
    dissipative self-interactions to that with purely elastic self-interactions, using the effective model of
    :cite:t:`roy_cooling_2026`, given the cooling curve ``coolingCurveSIDM_``, the dimensionless thermal conductivity
    calibration constant ``beta``, the elastic cross section per unit mass ``crossSectionElastic`` (in units of
    cm\ :math:`^2` g\ :math:`^{-1}`), and the maximum circular velocity ``velocityMaximum`` (in units of km s\ :math:`^{-1}`)
    of the corresponding NFW halo. The ratio of the dissipation rate to the luminosity in the self-similar core is (eqn. 34
    of :cite:t:`roy_cooling_2026`)

    .. math::

       \eta_\mathrm{c}(v_\mathrm{c}) = \frac{8}{9 a \sqrt{\pi} A_\mathrm{L}} \frac{\sigma_{m,\mathrm{diss}}}{\beta \sigma_m} g\!\left(\frac{v_\mathrm{c}}{v_\mathrm{loss}}\right),

    and the collapse time ratio (eqns. 35 and 36 of :cite:t:`roy_cooling_2026`) is

    .. math::

       \xi = \frac{3\gamma-2}{\gamma-2} \left[1+\eta_\mathrm{c}(v_\mathrm{c}(0))\right]^{-p} \int_1^\infty \frac{\tilde{v}_\mathrm{c}^{-4(\gamma-1)/(\gamma-2)}}{1+\eta_\mathrm{c}(\tilde{v}_\mathrm{c} v_\mathrm{c}(0))} \mathrm{d}\tilde{v}_\mathrm{c},

    where :math:`v_\mathrm{c}(0)=0.645 V_\mathrm{max}` is the core velocity dispersion at the end of the initial coring phase,
    :math:`\gamma=2.2`, :math:`A_\mathrm{L}=2.32\times 10^{-3}`, :math:`p=0.28`, and :math:`a=2.27` (Table II and Section IV
    of :cite:t:`roy_cooling_2026`). Since :math:`(3\gamma-2)/(\gamma-2)=n-1` where :math:`n=4(\gamma-1)/(\gamma-2)`, the
    substitution :math:`u=\tilde{v}_\mathrm{c}^{1-n}` turns the integral into an average over :math:`u\in(0,1]`, and the further
    substitution :math:`u=t^3` makes the integrand smooth enough to be evaluated accurately by Gauss-Legendre quadrature:

    .. math::

       \xi = \left[1+\eta_\mathrm{c}(v_\mathrm{c}(0))\right]^{-p} \int_0^1 \frac{3 t^2 \, \mathrm{d}t}{1+\eta_\mathrm{c}(t^{-3/(n-1)} v_\mathrm{c}(0))}.

    With no dissipation :math:`\xi=1` exactly. The model is valid in the weakly dissipative regime,
    :math:`\sigma_{m,\mathrm{diss}} \lesssim \beta \sigma_m`.
    !!}
    use :: Cooling_Curves_SIDM                , only : coolingCurveSIDMClass
    use :: Error                              , only : Error_Report
    use :: Numerical_Constants_Math           , only : Pi
    use :: Numerical_Quadrature_Gauss_Legendre, only : gaussLegendreRule
    implicit none
    class           (coolingCurveSIDMClass), intent(inout)               :: coolingCurveSIDM_
    double precision                       , intent(in   )               :: beta                             , crossSectionElastic            , &
         &                                                                  velocityMaximum
    ! Calibrated parameters of the effective model (Roy & Nadler 2026; arXiv:2612.15647; Table II and Section IV).
    double precision                       , parameter                   :: indexSelfSimilar        =2.200d+0, normalizationLuminosity =2.32d-3, &
         &                                                                  exponentScattering      =0.280d+0, coefficientConductivity =2.27d+0, &
         &                                                                  ratioVelocityCoreInitial=0.645d+0
    ! Order of the Gauss-Legendre quadrature (accurate to about 10⁻⁷ relative over the weakly dissipative regime).
    integer                                , parameter                   :: orderQuadrature         =16
    double precision                       , allocatable  , dimension(:) :: abscissae                        , weights
    double precision                                                     :: crossSectionDissipative          , velocityCoreInitial            , &
         &                                                                  normalizationEta                 , exponentVelocity               , &
         &                                                                  velocityLoss                     , velocityCoreScaled             , &
         &                                                                  integral
    integer                                                              :: i

    ! With no dissipation the collapse time is unchanged.
    crossSectionDissipative=coolingCurveSIDM_%crossSectionDissipative()
    if (crossSectionDissipative <= 0.0d0) then
       ratio=1.0d0
       return
    end if
    if (crossSectionElastic <= 0.0d0) call Error_Report('dissipative self-interactions require a non-zero elastic cross section'//{introspection:location})
    ! Normalization of the dissipation-to-luminosity ratio, η_c = normalizationEta g(v_c/v_loss).
    normalizationEta   =+8.0d0                   &
         &              /9.0d0                   &
         &              /coefficientConductivity &
         &              /sqrt(Pi)                &
         &              /normalizationLuminosity &
         &              *crossSectionDissipative &
         &              /beta                    &
         &              /crossSectionElastic
    velocityLoss       =+coolingCurveSIDM_%velocityLoss()
    velocityCoreInitial=+ratioVelocityCoreInitial        &
         &              *velocityMaximum
    ! Exponent such that the core velocity, in units of its initial value, is t^exponentVelocity.
    exponentVelocity   =-3.0d0                           &
         &              *(      indexSelfSimilar-2.0d0) &
         &              /(3.0d0*indexSelfSimilar-2.0d0)
    call gaussLegendreRule(orderQuadrature,abscissae,weights)
    integral=0.0d0
    do i=1,orderQuadrature
       velocityCoreScaled=+abscissae(i)**exponentVelocity                                &
            &             *velocityCoreInitial                                           &
            &             /velocityLoss
       integral          =+integral                                                      &
            &             +weights  (i)                                                  &
            &             *3.0d0                                                         &
            &             *abscissae(i)**2                                               &
            &             /(                                                             &
            &               +1.0d0                                                       &
            &               +normalizationEta                                            &
            &               *coolingCurveSIDM_%functionShape(velocityCoreScaled)         &
            &              )
    end do
    ratio=+integral                                                                      &
         & /(                                                                            &
         &   +1.0d0                                                                      &
         &   +normalizationEta                                                           &
         &   *coolingCurveSIDM_%functionShape(velocityCoreInitial/velocityLoss)          &
         &  )**exponentScattering
    return
  end function timescaleCollapseRatioDissipative

  double precision function velocityMaximumRateTau(tau,velocityMaximum)
    !!{RST
    Return the derivative :math:`\mathrm{d}V_\mathrm{max}/\mathrm{d}\tau` of the SIDM maximum circular velocity with respect to the dimensionless gravothermal time :math:`\tau`, scaled by the CDM maximum circular velocity ``velocityMaximum``, using the polynomial fit of :cite:t:`yang_parametric_2024`. The result is zero for :math:`\tau>1` (the core-collapsed regime).
    !!}
    implicit none
    double precision, intent(in   ) :: tau, velocityMaximum

    if (tau > 1.0d0) then
       velocityMaximumRateTau=+   0.000000000000000d0
    else if (tau <= 1.0d0) then
       ! This is the derivative with respect to τ of equation 2.4 of Yang et al. 2024; JCAP; 2; 32. The exact values (more precise
       ! than those in the published paper) were taken from Daneng Yang's code.
       velocityMaximumRateTau=+velocityMaximum               &
            &                 *(+ 0.177749020000000d0        &
            &                   -13.195824689999998d0*tau**2 &
            &                   +66.620926760000000d0*tau**3 &
            &                   -94.337060499999990d0*tau**4 &
            &                   +63.537661110000000d0*tau**6 &
            &                   -21.925108889999997d0*tau**8 &
            &                 )
    end if
    return
  end function velocityMaximumRateTau

  double precision function radiusMaximumRateTau(tau,radiusMaximum)
    !!{RST
    Return the derivative :math:`\mathrm{d}R_\mathrm{max}/\mathrm{d}\tau` of the SIDM maximum-circular-velocity radius with respect to the dimensionless gravothermal time :math:`\tau`, scaled by the CDM radius ``radiusMaximum``, using the polynomial fit of :cite:t:`yang_parametric_2024`. The result is zero for :math:`\tau>1` (the core-collapsed regime).
    !!}
    implicit none
    double precision, intent(in   ) :: tau, radiusMaximum

    if (tau > 1.0d0) then
      radiusMaximumRateTau=+0.0d0
    else
       ! This is the derivative with respect to τ of equation 2.4 of Yang et al. 2024; JCAP; 2; 32. The exact values (more precise
       ! than those in the published paper) were taken from Daneng Yang's code.
       radiusMaximumRateTau=+radiusMaximum         &
            &               *(                     &
            &                 +0.00762288d0        &
            &                 -1.43996392d0*tau    &
            &                 +1.01282643d0*tau**2 &
            &                 -0.55015288d0*tau**3 &
            &                )
    end if
    return
  end function radiusMaximumRateTau

  double precision function radiusMaximumNFW(radiusMaximumSIDM,tau)
    !!{RST
    Map an SIDM maximum-circular-velocity radius ``radiusMaximumSIDM`` back to the equivalent CDM (NFW) value by inverting the :math:`R_\mathrm{max}(\tau)` evolution fit of :cite:t:`yang_parametric_2024`. ``tau`` is clamped to the range :math:`[0,1]`.
    !!}
    implicit none
    double precision, intent(in) :: radiusMaximumSIDM, tau
    double precision             :: tau_

    ! This is equation 2.4 of Yang et al. 2024; JCAP; 2; 32.
    tau_            =min(max(tau,0.0d0),1.0d0)
    radiusMaximumNFW=+radiusMaximumSIDM    &
         &           /(                    &
         &             +1.000000d0         &
         &             +0.007623d0*tau_    &
         &             -0.720000d0*tau_**2 &
         &             +0.337600d0*tau_**3 &
         &             -0.137500d0*tau_**4 &
         &            )
    return
  end function radiusMaximumNFW

  double precision function velocityMaximumNFW(velocityMaximumSIDM, tau)
    !!{RST
    Map an SIDM maximum circular velocity ``velocityMaximumSIDM`` back to the equivalent CDM (NFW) value by inverting the :math:`V_\mathrm{max}(\tau)` evolution fit of :cite:t:`yang_parametric_2024`. ``tau`` is clamped to the range :math:`[0,1]`.
    !!}
    implicit none
    double precision, intent(in) :: velocityMaximumSIDM, tau
    double precision             :: tau_

    ! This is equation 2.4 of Yang et al. 2024; JCAP; 2; 32.
    tau_              =min(max(tau,0.0d0),1.0d0)
    velocityMaximumNFW=+velocityMaximumSIDM &
         &             /(                   &
         &               +1.0000d0          &
         &               +0.1777d0*tau_     &
         &               -4.3990d0*tau_**3  &
         &               +16.660d0*tau_**4  &
         &               -18.870d0*tau_**5  &
         &               +9.0770d0*tau_**7  &
         &               -2.4360d0*tau_**9  &
         &              )
    return
  end function velocityMaximumNFW

  double precision function radiusScaleNFW(radiusMaximum)
    !!{RST
    Return the NFW scale radius corresponding to a maximum-circular-velocity radius ``radiusMaximum``, using the standard NFW relation :math:`r_\mathrm{s} \approx R_\mathrm{max}/2.163`.
    !!}
    implicit none
    double precision, intent(in) :: radiusMaximum

    radiusScaleNFW=+radiusMaximum           &
         &         /radiusMaximumToScaleNFW
    return
  end function radiusScaleNFW

  double precision function densityScaleNFW(radiusScale_,velocityMaximum)
    !!{RST
    Return the NFW characteristic density corresponding to a given scale radius ``radiusScale_`` and maximum circular velocity ``velocityMaximum``.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    double precision, intent(in) :: radiusScale_, velocityMaximum

    densityScaleNFW=+(                              &
         &            +velocityMaximum              &
         &            /densityScaleFactorNFW        &
         &            /radiusScale_                 &
         &           )**2                           &
         &          /gravitationalConstant_internal
    return
  end function densityScaleNFW

  double precision function densityScale(densityScaleInitial,tau)
    !!{RST
    Return the SIDM parametric-profile characteristic density as a function of the dimensionless gravothermal time :math:`\tau`, normalized to the initial NFW characteristic density ``densityScaleInitial``, using the fit of :cite:t:`yang_parametric_2024`. ``tau`` is clamped to the range :math:`[0,1]`.
    !!}
    implicit none
    double precision, intent(in) :: densityScaleInitial, tau
    double precision             :: tau_

    ! This is equation 2.3 of Yang et al. 2024; JCAP; 2; 32.
    tau_        =min(max(tau,0.0d0),1.0d0)
    densityScale=+densityScaleInitial &
         &       *(                   &
         &         +2.033d0           &
         &         +0.7381d0*tau_     &
         &         +7.2640d0*tau_**5  &
         &         -12.730d0*tau_**7  &
         &         +9.9150d0*tau_**9  &
         &         +(1.0d0-2.033d0)   &
         &         *log(tau_+0.001d0) &
         &         /log(    +0.001d0) &
         &        )
    return
  end function densityScale

  double precision function radiusScale(radiusScaleInitial,tau)
    !!{RST
    Return the SIDM parametric-profile scale radius as a function of the dimensionless gravothermal time :math:`\tau`, normalized to the initial NFW scale radius ``radiusScaleInitial``, using the fit of :cite:t:`yang_parametric_2024`. ``tau`` is clamped to the range :math:`[0,1]`.
    !!}
    implicit none
    double precision, intent(in) :: radiusScaleInitial, tau
    double precision             :: tau_

    ! This is equation 2.3 of Yang et al. 2024; JCAP; 2; 32.
    tau_       =min(max(tau,0.0d0),1.0d0)
    radiusScale=+radiusScaleInitial  &
         &      *(                   &
         &        +0.7178d0          &
         &        -0.1026d0*tau_     &
         &        +0.2474d0*tau_**2  &
         &        -0.4079d0*tau_**3  &
         &        +(1.0d0-0.7178d0)  &
         &        *log(tau_+0.001d0) &
         &        /log(    +0.001d0) &
         &       )
    return
  end function radiusScale

  double precision function radiusCore(radiusScaleInitial,tau)
    !!{RST
    Return the SIDM parametric-profile core radius as a function of the dimensionless gravothermal time :math:`\tau`, normalized to the initial NFW scale radius ``radiusScaleInitial``, using the fit of :cite:t:`yang_parametric_2024`. ``tau`` is clamped to the range :math:`[0,1]`.
    !!}
    implicit none
    double precision, intent(in) :: radiusScaleInitial, tau
    double precision             :: tau_

    ! This is equation 2.3 of Yang et al. 2024; JCAP; 2; 32.
    tau_      =min(max(tau,0.0d0),1.0d0)
    radiusCore=+radiusScaleInitial       &
         &     *(                        &
         &       +2.5550d0*sqrt(tau_)    &
         &       -3.6320d0*    tau_      &
         &       +2.1310d0*    tau_  **2 &
         &       -1.4150d0*    tau_  **3 &
         &       +0.4683d0*    tau_  **4 &
         &      )
    return
  end function radiusCore

end module SIDM_Parametric_Model
