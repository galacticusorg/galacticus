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
Contains a program to test the cosmology functions classes: the determinism of their tabulations, and their rates of change in
the collapsing phase of a closed universe.
!!}

program Test_Cosmology_Functions
  !!{RST
  Tests that the tabulations built by the cosmology functions classes are independent of the sequence of epochs at which they
  happen to be asked for values.

  Each class tabulates expansion factor against cosmic time - and, for the matter plus cosmological constant class, comoving
  distance against cosmic time - extending the tabulation whenever a request falls outside it. With the abscissae pinned to an
  absolute lattice the tabulation reached after a given set of requests depends only on which lattice points those requests
  span, and not on the order in which they arrived. That is asserted here by presenting the same set of epochs to two objects
  in opposite orders and requiring the results to agree *exactly*.

  Each value is recorded as soon as it is requested, so that values recorded before the tabulation is extended (to earlier or
  later epochs) are compared with values recorded after. The expansion factor is integrated from an initial condition imposed
  at a fixed anchor epoch, and extending the tabulation never changes a value already computed, so the two must agree. (When
  the initial condition was instead imposed at the earliest tabulated epoch, extending the tabulation to earlier epochs rebuilt
  it, changing every value slightly - see issue #1780.)

  The rates of change of the Hubble parameter and of the matter density parameter are also checked against analytic solutions
  in a closed, matter-only universe, in both its expanding and collapsing phases, with the epoch specified both by expansion
  factor (and phase) and by time. The rate of change of the Hubble parameter depends only on :math:`H^2`, and so is the same in
  both phases, while that of the matter density parameter changes sign.
  !!}
  use :: Cosmology_Functions , only : cosmologyFunctionsMatterLambda, cosmologyFunctionsMatterDarkEnergy
  use :: Cosmology_Parameters    , only : cosmologyParametersSimple     , hubbleUnitsStandard               , hubbleUnitsTime
  use :: Display                 , only : displayVerbositySet           , verbosityLevelStandard
  use :: Numerical_Constants_Math, only : Pi
  use :: Unit_Tests              , only : Assert                        , Unit_Tests_Begin_Group            , Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  ! Epochs at which each tabulation is queried, in gigayears. They span several decades, so that every tabulation must be
  ! extended repeatedly, and they are deliberately not points of the lattice. The expansion factor tabulations begin life
  ! spanning roughly 5×10⁻⁸ to 20 Gyr, so the epochs presented to them must reach beyond that at *both* ends or no extension is
  ! provoked at all - the matter plus dark energy case initially did not, and so passed even against the unpinned tabulation. The
  ! comoving distance tabulation ends at the present day, so the epochs presented to it stop below the present day age of this
  ! cosmology (13.5 Gyr).
  double precision                                    , dimension(7), parameter :: timesExpansion      =[3.1d-9,3.7d-3,4.10d-2,0.83d0,2.9d0,9.1d0,47.0d0]
  double precision                                    , dimension(7), parameter :: timesDistance       =[3.7d-3,4.1d-2,0.83d+0,2.90d0,5.3d0,9.1d0,13.0d0]
  ! Expansion factor at which rates of change are checked in the closed universe (whose maximum expansion factor is 10/9).
  double precision                                                , parameter   :: expansionFactorClosed=0.5d0
  type            (cosmologyParametersSimple         )                          :: cosmologyParameters_, cosmologyParametersClosed_
  type            (cosmologyFunctionsMatterLambda    )                          :: lambdaAscending_    , lambdaDescending_         , &
       &                                                                           lambdaClosed_
  type            (cosmologyFunctionsMatterDarkEnergy)                          :: darkEnergyAscending_, darkEnergyDescending_     , &
       &                                                                           darkEnergyClosed_
  double precision                                    , dimension(7)            :: resultAscending     , resultDescending
  integer                                                                       :: i

  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Cosmology functions: tabulation determinism")
  !![
  <referenceConstruct object="cosmologyParameters_" >
   <constructor>
    cosmologyParametersSimple         (                                                  &amp;
     &amp;                             OmegaMatter                = 0.30d0             , &amp;
     &amp;                             OmegaBaryon                = 0.00d0             , &amp;
     &amp;                             OmegaDarkEnergy            = 0.70d0             , &amp;
     &amp;                             temperatureCMB             = 2.78d0             , &amp;
     &amp;                             HubbleConstant             =70.00d0               &amp;
     &amp;                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="lambdaAscending_"     >
   <constructor>
    cosmologyFunctionsMatterLambda    (                                                  &amp;
     &amp;                             cosmologyParameters_       =cosmologyParameters_  &amp;
     &amp;                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="lambdaDescending_"    >
   <constructor>
    cosmologyFunctionsMatterLambda    (                                                  &amp;
     &amp;                             cosmologyParameters_       =cosmologyParameters_  &amp;
     &amp;                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkEnergyAscending_" >
   <constructor>
    cosmologyFunctionsMatterDarkEnergy(                                                  &amp;
     &amp;                             cosmologyParameters_       =cosmologyParameters_, &amp;
     &amp;                             darkEnergyEquationOfStateW0=-0.80d0             , &amp;
     &amp;                             darkEnergyEquationOfStateW1= 0.00d0               &amp;
     &amp;                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkEnergyDescending_">
   <constructor>
    cosmologyFunctionsMatterDarkEnergy(                                                  &amp;
     &amp;                             cosmologyParameters_       =cosmologyParameters_, &amp;
     &amp;                             darkEnergyEquationOfStateW0=-0.80d0             , &amp;
     &amp;                             darkEnergyEquationOfStateW1= 0.00d0               &amp;
     &amp;                            )
   </constructor>
  </referenceConstruct>
  !!]

  ! Expansion factor vs. time, matter plus cosmological constant.
  do i=1,size(timesExpansion)
     resultAscending (i)=lambdaAscending_ %expansionFactor(timesExpansion(                       i))
     resultDescending(i)=lambdaDescending_%expansionFactor(timesExpansion(size(timesExpansion)+1-i))
  end do
  call Assert("matter + cosmological constant: expansion factor is independent of the order in which epochs are requested",resultAscending,reverse(resultDescending),absTol=0.0d0)

  ! Cosmic time vs. expansion factor - the inverse of the same tabulation.
  do i=1,size(timesDistance)
     resultAscending (i)=lambdaAscending_ %cosmicTime(lambdaAscending_ %expansionFactor(timesDistance(                      i)))
     resultDescending(i)=lambdaDescending_%cosmicTime(lambdaDescending_%expansionFactor(timesDistance(size(timesDistance)+1-i)))
  end do
  call Assert("matter + cosmological constant: cosmic time is independent of the order in which epochs are requested"     ,resultAscending,reverse(resultDescending),absTol=0.0d0)

  ! Comoving distance vs. time.
  do i=1,size(timesDistance)
     resultAscending (i)=lambdaAscending_ %distanceComoving(timesDistance(                      i))
     resultDescending(i)=lambdaDescending_%distanceComoving(timesDistance(size(timesDistance)+1-i))
  end do
  call Assert("matter + cosmological constant: comoving distance is independent of the order in which epochs are requested",resultAscending,reverse(resultDescending),absTol=0.0d0)

  ! Expansion factor vs. time, matter plus dark energy.
  do i=1,size(timesExpansion)
     resultAscending (i)=darkEnergyAscending_ %expansionFactor(timesExpansion(                       i))
     resultDescending(i)=darkEnergyDescending_%expansionFactor(timesExpansion(size(timesExpansion)+1-i))
  end do
  call Assert("matter + dark energy: expansion factor is independent of the order in which epochs are requested"           ,resultAscending,reverse(resultDescending),absTol=0.0d0)
  call Unit_Tests_End_Group()

  ! Rates of change in the collapsing phase of a closed, matter-only universe.
  call Unit_Tests_Begin_Group("Cosmology functions: rates of change in a collapsing universe")
  !![
  <referenceConstruct object="cosmologyParametersClosed_">
   <constructor>
    cosmologyParametersSimple         (                                                        &amp;
     &amp;                             OmegaMatter                =10.00d0                   , &amp;
     &amp;                             OmegaBaryon                = 0.00d0                   , &amp;
     &amp;                             OmegaDarkEnergy            = 0.00d0                   , &amp;
     &amp;                             temperatureCMB             = 2.78d0                   , &amp;
     &amp;                             HubbleConstant             =70.00d0                     &amp;
     &amp;                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="lambdaClosed_"             >
   <constructor>
    cosmologyFunctionsMatterLambda    (                                                        &amp;
     &amp;                             cosmologyParameters_       =cosmologyParametersClosed_  &amp;
     &amp;                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkEnergyClosed_"         >
   <constructor>
    cosmologyFunctionsMatterDarkEnergy(                                                        &amp;
     &amp;                             cosmologyParameters_       =cosmologyParametersClosed_, &amp;
     &amp;                             darkEnergyEquationOfStateW0=-1.00d0                   , &amp;
     &amp;                             darkEnergyEquationOfStateW1= 0.00d0                     &amp;
     &amp;                            )
   </constructor>
  </referenceConstruct>
  !!]
  call checkCollapsingRates("matter + cosmological constant",lambdaClosed_    )
  call checkCollapsingRates("matter + dark energy"          ,darkEnergyClosed_)

  ! End unit tests.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()

contains

  subroutine checkCollapsingRates(label,cosmologyFunctions_)
    !!{RST
    Check the rates of change of the Hubble parameter and the matter density parameter in the closed universe against their
    analytic solutions. For a matter-only universe with :math:`\Omega_\mathrm{k}=1-\Omega_\mathrm{m,0}`,
    :math:`\dot{H}=\frac{1}{2}H_0^2(-3\Omega_\mathrm{m,0}a^{-3}-2\Omega_\mathrm{k}a^{-2})` in both phases,
    :math:`\Omega_\mathrm{m}(a)=\Omega_\mathrm{m,0}/(\Omega_\mathrm{m,0}+\Omega_\mathrm{k}a)`, and
    :math:`\dot{\Omega}_\mathrm{m}=a H \mathrm{d}\Omega_\mathrm{m}/\mathrm{d}a`, with :math:`H<0` in the collapsing phase. The
    time of maximum expansion is :math:`(5/27)\pi/H_0` for :math:`\Omega_\mathrm{m,0}=10`.
    !!}
    use :: Cosmology_Functions, only : cosmologyFunctionsClass
    implicit none
    character       (len=*                  ), intent(in   ) :: label
    class           (cosmologyFunctionsClass), intent(inout) :: cosmologyFunctions_
    double precision                                         :: timeTurnaround , timeCollapsing, &
         &                                                      expansionFactor

    timeTurnaround =+(5.0d0/27.0d0)*Pi/cosmologyParametersClosed_%HubbleConstant(hubbleUnitsTime)
    ! Rates of change in the collapsing phase, specified by time. The expansion factor at that time is found by the class itself,
    ! so the analytic solutions are evaluated at that expansion factor. These are checked first because the matter plus dark
    ! energy class learns that the universe collapses only once its tabulation has been extended past the time of maximum
    ! expansion, and until then refuses an epoch specified as being in the collapsing phase.
    timeCollapsing =+2.0d0*timeTurnaround-cosmologyFunctions_%cosmicTime(expansionFactorClosed)
    expansionFactor=cosmologyFunctions_%expansionFactor(timeCollapsing)
    call Assert(                                                                                                                                   &
         &      label//": dH/dt in collapsing phase [by time]"                                                                                   , &
         &      cosmologyFunctions_%hubbleParameterRateOfChange(time=timeCollapsing)                                                             , &
         &      hubbleParameterRateOfChangeAnalytic(expansionFactor      )                                                                       , &
         &      relTol=1.0d-6                                                                                                                      &
         &     )
    call Assert(                                                                                                                                   &
         &      label//": dOmega_m/dt in collapsing phase [by time]"                                                                             , &
         &      cosmologyFunctions_%omegaMatterRateOfChange    (time=timeCollapsing)                                                             , &
         &      omegaMatterRateOfChangeAnalytic    (expansionFactor      ,-1.0d0)                                                                , &
         &      relTol=1.0d-6                                                                                                                      &
         &     )
    ! Rates of change of the Hubble parameter, specified by expansion factor and phase.
    call Assert(                                                                                                                                   &
         &      label//": dH/dt in expanding phase [by expansion factor]"                                                                        , &
         &      cosmologyFunctions_%hubbleParameterRateOfChange(expansionFactor=expansionFactorClosed,collapsingPhase=.false.)                   , &
         &      hubbleParameterRateOfChangeAnalytic(expansionFactorClosed)                                                                       , &
         &      relTol=1.0d-6                                                                                                                      &
         &     )
    call Assert(                                                                                                                                   &
         &      label//": dH/dt in collapsing phase [by expansion factor]"                                                                       , &
         &      cosmologyFunctions_%hubbleParameterRateOfChange(expansionFactor=expansionFactorClosed,collapsingPhase=.true. )                   , &
         &      hubbleParameterRateOfChangeAnalytic(expansionFactorClosed)                                                                       , &
         &      relTol=1.0d-6                                                                                                                      &
         &     )
    ! Rate of change of the matter density parameter, specified by expansion factor and phase.
    call Assert(                                                                                                                                   &
         &      label//": dOmega_m/dt in expanding phase [by expansion factor]"                                                                  , &
         &      cosmologyFunctions_%omegaMatterRateOfChange    (expansionFactor=expansionFactorClosed,collapsingPhase=.false.)                   , &
         &      omegaMatterRateOfChangeAnalytic    (expansionFactorClosed,+1.0d0)                                                                , &
         &      relTol=1.0d-6                                                                                                                      &
         &     )
    call Assert(                                                                                                                                   &
         &      label//": dOmega_m/dt in collapsing phase [by expansion factor]"                                                                 , &
         &      cosmologyFunctions_%omegaMatterRateOfChange    (expansionFactor=expansionFactorClosed,collapsingPhase=.true. )                   , &
         &      omegaMatterRateOfChangeAnalytic    (expansionFactorClosed,-1.0d0)                                                                , &
         &      relTol=1.0d-6                                                                                                                      &
         &     )
    return
  end subroutine checkCollapsingRates

  double precision function hubbleParameterRateOfChangeAnalytic(expansionFactor)
    !!{RST
    Return the analytic rate of change of the Hubble parameter (in km/s/Mpc/Gyr) in the closed, matter-only universe.
    !!}
    implicit none
    double precision, intent(in   ) :: expansionFactor

    hubbleParameterRateOfChangeAnalytic=+0.5d0                                                                                  &
         &                              *cosmologyParametersClosed_%HubbleConstant(hubbleUnitsStandard)                         &
         &                              *cosmologyParametersClosed_%HubbleConstant(hubbleUnitsTime    )                         &
         &                              *(                                                                                      &
         &                                -3.0d0*cosmologyParametersClosed_%OmegaMatter   ()/expansionFactor**3                 &
         &                                -2.0d0*cosmologyParametersClosed_%OmegaCurvature()/expansionFactor**2                 &
         &                               )
    return
  end function hubbleParameterRateOfChangeAnalytic

  double precision function omegaMatterRateOfChangeAnalytic(expansionFactor,signHubble)
    !!{RST
    Return the analytic rate of change of the matter density parameter (in Gyr\ :sup:`-1`) in the closed, matter-only universe.
    The sign of the Hubble parameter, ``signHubble``, is negative in the collapsing phase.
    !!}
    implicit none
    double precision, intent(in   ) :: expansionFactor, signHubble
    double precision                :: omegaMatter    , omegaCurvature, &
         &                             hubbleParameter

    omegaMatter                    =+cosmologyParametersClosed_%OmegaMatter   ()
    omegaCurvature                 =+cosmologyParametersClosed_%OmegaCurvature()
    hubbleParameter                =+signHubble                                                         &
         &                          *cosmologyParametersClosed_%HubbleConstant(hubbleUnitsTime)         &
         &                          *sqrt(omegaMatter/expansionFactor**3+omegaCurvature/expansionFactor**2)
    omegaMatterRateOfChangeAnalytic=-omegaMatter                                                        &
         &                          *omegaCurvature                                                     &
         &                          /(omegaMatter+omegaCurvature*expansionFactor)**2                    &
         &                          *expansionFactor                                                    &
         &                          *hubbleParameter
    return
  end function omegaMatterRateOfChangeAnalytic

  function reverse(values)
    !!{RST
    Return ``values`` in reverse order.
    !!}
    implicit none
    double precision, intent(in   ), dimension(           :) :: values
    double precision               , dimension(size(values)) :: reverse
    integer                                                  :: i

    do i=1,size(values)
       reverse(i)=values(size(values)-i+1)
    end do
    return
  end function reverse

end program Test_Cosmology_Functions
