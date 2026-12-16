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

!+    Contributions to this file made by: Claude.

!!{RST
Tests of the parametric self-interacting dark matter model fitting functions of :cite:t:`yang_parametric_2024` (the
``SIDM_Parametric_Model`` module): the :math:`V_\mathrm{max}`/:math:`R_\mathrm{max}` maps between SIDM and CDM (NFW) halos and
their :math:`\tau`-derivatives, the characteristic-density/scale-radius/core-radius profile fits, the NFW scale relations, and the
gravothermal evolution timescale, and the ratio of dissipative to elastic core collapse times of
:cite:t:`roy_cooling_2026`. Reference values are evaluated directly from the published polynomial coefficients; the gravothermal
timescale (whose absolute value depends on several physical-unit conversions) is checked via its scalings. Reference values of the
collapse time ratio were computed independently by adaptive quadrature (``scipy.integrate.quad``) of eqn. (35) of
:cite:t:`roy_cooling_2026` in its original form, with eqns. (34) and (36) and the calibrated parameters of their Table II.
!!}

program Tests_SIDM_Parametric_Maps
  use :: Cooling_Curves_SIDM  , only : coolingCurveSIDMNull , coolingCurveSIDMFixedEnergyLoss        , coolingCurveSIDMDarkFermion
  use :: Dark_Matter_Particles, only : darkMatterParticleCDM, darkMatterParticleSIDMVelocityDependent
  use :: Display              , only : displayVerbositySet  , verbosityLevelStandard
  use :: SIDM_Parametric_Model, only : velocityMaximumNFW   , radiusMaximumNFW                       , velocityMaximumRateTau           , radiusMaximumRateTau, &
       &                               densityScale         , radiusScale                            , radiusCore                       , radiusScaleNFW      , &
       &                               densityScaleNFW      , timescaleCollapse                      , timescaleCollapseRatioDissipative
  use :: Unit_Tests           , only : Assert               , Unit_Tests_Begin_Group                 , Unit_Tests_End_Group             , Unit_Tests_Finish
  implicit none
  type            (darkMatterParticleCDM                  ) :: darkMatterParticleCDM_
  type            (darkMatterParticleSIDMVelocityDependent) :: particle
  type            (coolingCurveSIDMNull                   ) :: coolingCurveNull
  type            (coolingCurveSIDMFixedEnergyLoss        ) :: coolingCurveFixedEnergyLoss
  type            (coolingCurveSIDMDarkFermion            ) :: coolingCurveDarkFermion
  double precision                                          :: timescaleC1                , timescaleC2         , &
       &                                                       densityV1                  , densityV2           , &
       &                                                       densityR2                  , timescaleDissipative

  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("SIDM parametric-model fitting functions")

  ! Inverse Vmax/Rmax maps (SIDM -> CDM), eqn. 2.4 of Yang et al. (2024).
  call Assert("velocityMaximumNFW(100,0.3)",velocityMaximumNFW(100.0d0,0.3d0),9.7507123889d+01,relTol=1.0d-6)
  call Assert("velocityMaximumNFW(100,0.7)",velocityMaximumNFW(100.0d0,0.7d0),9.1462296916d+01,relTol=1.0d-6)
  call Assert("radiusMaximumNFW  ( 10,0.3)",radiusMaximumNFW  ( 10.0d0,0.3d0),1.0576544915d+01,relTol=1.0d-6)
  call Assert("radiusMaximumNFW  ( 10,0.7)",radiusMaximumNFW  ( 10.0d0,0.7d0),1.3599537017d+01,relTol=1.0d-6)
  ! Derivatives dVmax/dτ and dRmax/dτ, eqn. 2.4.
  call Assert("velocityMaximumRateTau(0.3,100)",velocityMaximumRateTau(0.3d0,100.0d0),+6.9640078925d+00,relTol=1.0d-6)
  call Assert("velocityMaximumRateTau(0.7,100)",velocityMaximumRateTau(0.7d0,100.0d0),+1.2364796992d+01,relTol=1.0d-6)
  call Assert("radiusMaximumRateTau  (0.3, 10)",radiusMaximumRateTau  (0.3d0, 10.0d0),-3.4806604506d+00,relTol=1.0d-6)
  call Assert("radiusMaximumRateTau  (0.7, 10)",radiusMaximumRateTau  (0.7d0, 10.0d0),-6.9276935114d+00,relTol=1.0d-6)
  ! Profile-parameter fits rho_s, r_s, r_c, eqn. 2.3.
  call Assert("densityScale(1e7 ,0.3)",densityScale(1.0d7 ,0.3d0),2.0899456893d+07,relTol=1.0d-6)
  call Assert("densityScale(1e7 ,0.7)",densityScale(1.0d7 ,0.7d0),3.0691418253d+07,relTol=1.0d-6)
  call Assert("radiusScale (0.01,0.3)",radiusScale (0.01d0,0.3d0),7.4732221165d-03,relTol=1.0d-6)
  call Assert("radiusScale (0.01,0.7)",radiusScale (0.01d0,0.7d0),6.4180909178d-03,relTol=1.0d-6)
  call Assert("radiusCore  (0.01,0.3)",radiusCore  (0.01d0,0.3d0),4.6720936443d-03,relTol=1.0d-6)
  call Assert("radiusCore  (0.01,0.7)",radiusCore  (0.01d0,0.7d0),2.6655019779d-03,relTol=1.0d-6)
  ! NFW scale radius relation.
  call Assert("radiusScaleNFW(0.02)",radiusScaleNFW(0.02d0),9.2482059958d-03,relTol=1.0d-6)
  ! τ=0 (CDM) limit: the maps are the identity and the core radius vanishes.
  call Assert("velocityMaximumNFW τ=0 is the identity",velocityMaximumNFW(100.0d0,0.0d0),100.0d0,relTol=1.0d-9)
  call Assert("radiusMaximumNFW τ=0 is the identity"  ,radiusMaximumNFW  ( 10.0d0,0.0d0), 10.0d0,relTol=1.0d-9)
  call Assert("densityScale τ=0 is the identity"      ,densityScale      (1.0d7  ,0.0d0),1.0d7  ,relTol=1.0d-6)
  call Assert("radiusScale τ=0 is the identity"       ,radiusScale       (0.01d0 ,0.0d0),0.01d0 ,relTol=1.0d-6)
  call Assert("radiusCore τ=0 vanishes"               ,radiusCore        (0.01d0 ,0.0d0),0.0d0  ,absTol=1.0d-9)
  ! τ>1 (core-collapsed) limit: the velocity and radius derivatives vanish.
  call Assert("velocityMaximumRateTau τ>1 vanishes",velocityMaximumRateTau(1.5d0,100.0d0),0.0d0,absTol=1.0d-12)
  call Assert("radiusMaximumRateTau τ>1 vanishes"  ,radiusMaximumRateTau  (1.5d0, 10.0d0),0.0d0,absTol=1.0d-12)
  ! τ is clamped to [0,1]: evaluating beyond 1 returns the τ=1 result.
  call Assert("velocityMaximumNFW τ is clamped to [0,1]",velocityMaximumNFW(100.0d0,1.5d0),velocityMaximumNFW(100.0d0,1.0d0),relTol=1.0d-12)
  ! Characteristic density densityScaleNFW: proportional to Vmax^2 and to 1/Rs^2.
  densityV1=densityScaleNFW(0.01d0, 50.0d0)
  densityV2=densityScaleNFW(0.01d0,100.0d0)
  call Assert("densityScaleNFW proportional to Vmax²",densityV2/densityV1,4.00d0,relTol=1.0d-9)
  densityR2=densityScaleNFW(0.02d0, 50.0d0)
  call Assert("densityScaleNFW proportional to 1/Rₛ²",densityR2/densityV1,0.25d0,relTol=1.0d-9)
  ! Gravothermal timescale timescaleCollapse: build a velocity-dependent particle and check that t_c is inversely proportional to the
  ! calibration constant C (the absolute value depends on physical-unit conversions and is exercised end-to-end elsewhere).
  darkMatterParticleCDM_=darkMatterParticleCDM                  (                                                                                      )
  particle              =darkMatterParticleSIDMVelocityDependent(velocityCharacteristic=50.0d0,sigma0=10.0d0,darkMatterParticle_=darkMatterParticleCDM_)
  timescaleC1=timescaleCollapse(particle,0.75d0,80.0d0,0.02d0,80.0d0)
  timescaleC2=timescaleCollapse(particle,1.50d0,80.0d0,0.02d0,80.0d0)
  call Assert("timescaleCollapse proportional to 1/C",timescaleC1/timescaleC2,2.0d0,relTol=1.0d-6)
  ! Ratio of dissipative to elastic collapse times, eqns. 34-36 of Roy & Nadler (2026). All cases use β=0.75 and σₘ=10 cm²/g, and
  ! an NFW halo with Vmax=100 km/s, so that vc(0)=64.5 km/s.
  coolingCurveNull=coolingCurveSIDMNull()
  call Assert("collapse time ratio without dissipation is unity",timescaleCollapseRatioDissipative(coolingCurveNull,0.75d0,10.0d0,100.0d0),1.0d0,absTol=0.0d0)
  ! Fixed energy loss model: σ_diss/(βσₘ)=0.1 with vc(0)/v_loss=1.5; σ_diss/(βσₘ)=0.5 with vc(0)/v_loss=1 (near the edge of the
  ! weakly dissipative regime, the strongest acceleration); and σ_diss/(βσₘ)=0.01 with vc(0)/v_loss=6.45 (weak acceleration).
  coolingCurveFixedEnergyLoss=coolingCurveSIDMFixedEnergyLoss(crossSectionDissipative=0.750d0,velocityLoss=43.0d0)
  call Assert("collapse time ratio: fixed energy loss, σ_diss/βσₘ=0.10, vc(0)/v_loss=1.50",timescaleCollapseRatioDissipative(coolingCurveFixedEnergyLoss,0.75d0,10.0d0,100.0d0),1.3841842404d-01,relTol=1.0d-6)
  coolingCurveFixedEnergyLoss=coolingCurveSIDMFixedEnergyLoss(crossSectionDissipative=3.750d0,velocityLoss=64.5d0)
  call Assert("collapse time ratio: fixed energy loss, σ_diss/βσₘ=0.50, vc(0)/v_loss=1.00",timescaleCollapseRatioDissipative(coolingCurveFixedEnergyLoss,0.75d0,10.0d0,100.0d0),1.0678536591d-02,relTol=1.0d-6)
  coolingCurveFixedEnergyLoss=coolingCurveSIDMFixedEnergyLoss(crossSectionDissipative=0.075d0,velocityLoss=10.0d0)
  call Assert("collapse time ratio: fixed energy loss, σ_diss/βσₘ=0.01, vc(0)/v_loss=6.45",timescaleCollapseRatioDissipative(coolingCurveFixedEnergyLoss,0.75d0,10.0d0,100.0d0),9.7319861943d-01,relTol=1.0d-6)
  ! Dark fermion model: σ_diss/(βσₘ)=0.01 with vc(0)/v_loss=1.29; and σ_diss/(βσₘ)=0.1 with vc(0)/v_loss=1000, for which g→1 and
  ! the ratio approaches its analytic limit [1+8σ_diss/(9a√π A_L βσₘ)]^-(1+p).
  coolingCurveDarkFermion=coolingCurveSIDMDarkFermion(crossSectionDissipative=0.075d0,velocityLoss=50.0d0)
  call Assert("collapse time ratio: dark fermion, σ_diss/βσₘ=0.01, vc(0)/v_loss=1.29",timescaleCollapseRatioDissipative(coolingCurveDarkFermion,0.75d0,10.0d0,100.0d0),5.7430531716d-01,relTol=1.0d-6)
  coolingCurveDarkFermion=coolingCurveSIDMDarkFermion(crossSectionDissipative=0.750d0,velocityLoss=0.0645d0)
  call Assert("collapse time ratio: dark fermion, σ_diss/βσₘ=0.10, vc(0)/v_loss=1000",timescaleCollapseRatioDissipative(coolingCurveDarkFermion,0.75d0,10.0d0,100.0d0),4.9167632364d-02,relTol=1.0d-6)
  call Assert("collapse time ratio: dark fermion high-velocity limit",timescaleCollapseRatioDissipative(coolingCurveDarkFermion,0.75d0,10.0d0,100.0d0),4.9167578969d-02,relTol=1.0d-5)
  ! The gravothermal timescale is unchanged by a null cooling curve, and is multiplied by the collapse time ratio (evaluated at the
  ! effective cross section at the SIDM Vmax, and with β=C) otherwise.
  call Assert("timescaleCollapse unchanged by null cooling curve",timescaleCollapse(particle,0.75d0,80.0d0,0.02d0,80.0d0,coolingCurveNull),timescaleC1,relTol=0.0d0)
  timescaleDissipative=timescaleCollapse(particle,0.75d0,80.0d0,0.02d0,80.0d0,coolingCurveFixedEnergyLoss)
  call Assert("timescaleCollapse scaled by collapse time ratio",timescaleDissipative/timescaleC1,timescaleCollapseRatioDissipative(coolingCurveFixedEnergyLoss,0.75d0,particle%crossSectionEffective(80.0d0),80.0d0),relTol=1.0d-12)
  ! End unit tests.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Tests_SIDM_Parametric_Maps
