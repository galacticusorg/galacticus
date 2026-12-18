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
Contains a program which tests heated mass distributions in which the innermost shells are unbound by heating.
!!}

program Test_Dark_Matter_Profiles_Heated_Unbound_Center
  !!{RST
  Tests the :galacticus-class:`massDistributionSphericalHeated` class for a cored profile, a :math:`\beta=2/3` profile with
  central density :math:`\rho_0`, which is tidally heated. For first order heating alone, :math:`\epsilon = Q r^2`, while the
  binding energy per unit mass near the center is :math:`\mathrm{G}M(r)/2r \approx (2\pi/3) \mathrm{G} \rho_0 r^2`, and
  :math:`\mathrm{G}M(r)/2r^3` decreases outward. So, for :math:`Q > (2\pi/3) \mathrm{G} \rho_0` every shell is unbound and the
  profile is destroyed - the enclosed mass and density must be zero at all radii - while for smaller :math:`Q` every shell is
  bound. With a second order term, :math:`\epsilon_2 \propto \sigma_\mathrm{r}(r) r`, the heating exceeds the binding energy at
  small radii (where :math:`\sigma_\mathrm{r}` tends to a constant), so that the innermost shells are unbound, while shells
  further out remain bound. The enclosed mass must then be that of the outermost initial radius which maps to the final radius,
  if any shell inside the final radius remains bound, and zero otherwise.

  Wherever the profile is not destroyed, the initial radius must satisfy the energy relation of the class, and the enclosed mass
  must be that of the unheated profile within the initial radius.
  !!}
  use :: Coordinates                     , only : coordinateSpherical           , assignment(=)
  use :: Display                         , only : displayVerbositySet           , verbosityLevelStandard
  use :: Error                           , only : Error_Handler_Register
  use :: Events_Hooks                    , only : eventsHooksInitialize
  use :: IO_HDF5                         , only : ioHDF5AccessInitialize
  use :: Mass_Distributions              , only : massDistributionBetaProfile   , massDistributionHeatingTidal, massDistributionSphericalHeated, kinematicsDistributionCollisionless, &
       &                                          nonAnalyticSolversNumerical
  use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
  use :: Numerical_Constants_Math        , only : Pi
  use :: Unit_Tests                      , only : Assert                        , Unit_Tests_Begin_Group      , Unit_Tests_End_Group           , Unit_Tests_Finish
  implicit none
  ! The core radius [Mpc] and central density [M☉/Mpc³] of the profile.
  double precision                                     , parameter :: radiusCore              =1.0d-3, densityCentral           =1.0d16
  ! The radius, as a fraction of the core radius, at which the second order term equals the net binding energy (to leading order
  ! at small radii), and the first order heating as a fraction of the critical value for which the center is unbound.
  double precision                                     , parameter :: radiusUnboundFractional =3.0d-2, fractionHeating          =0.1d00
  ! Tolerance on the energy relation, relative to the binding energy of the shell.
  double precision                                     , parameter :: toleranceEnergy         =1.0d-4
  type            (massDistributionBetaProfile        ), pointer   :: massDistributionCored_
  type            (kinematicsDistributionCollisionless), pointer   :: kinematicsDistribution_
  type            (massDistributionHeatingTidal       ), pointer   :: massDistributionHeating_
  type            (massDistributionSphericalHeated    ), pointer   :: massDistributionHeated_
  type            (coordinateSpherical                )            :: coordinates
  double precision                                                 :: heatingCritical                , velocityDispersionCentral       , &
       &                                                              coefficientSecondOrder

  call displayVerbositySet   (verbosityLevelStandard)
  call Error_Handler_Register(                      )
  call eventsHooksInitialize (                      )
  call ioHDF5AccessInitialize(                      )
  call Unit_Tests_Begin_Group("Heated profiles with an unbound center")
  ! Construct the unheated, cored profile.
  allocate(massDistributionCored_ )
  allocate(kinematicsDistribution_)
  !![
  <referenceConstruct object="massDistributionCored_"  constructor="massDistributionBetaProfile(beta=2.0d0/3.0d0,densityNormalization=densityCentral,radiusCore=radiusCore)"/>
  <referenceConstruct object="kinematicsDistribution_" constructor="kinematicsDistributionCollisionless()"                                                                  />
  !!]
  call massDistributionCored_%setKinematicsDistribution(kinematicsDistribution_)
  ! The critical first order heating above which the center is unbound.
  heatingCritical=+2.0d0                          &
       &          *Pi                             &
       &          /3.0d0                          &
       &          *gravitationalConstant_internal &
       &          *densityCentral
  ! First order heating only, with all shells unbound.
  call Unit_Tests_Begin_Group("First order heating, all shells unbound")
  call heatedConstruct(2.0d0*heatingCritical,0.0d0)
  call checkDestroyed(radiusCore*[1.0d-1,1.0d0,1.0d1])
  call heatedDestroy()
  call Unit_Tests_End_Group()
  ! First order heating only, with all shells bound.
  call Unit_Tests_Begin_Group("First order heating, all shells bound")
  call heatedConstruct(0.5d0*heatingCritical,0.0d0)
  call checkBound(radiusCore*[1.0d-1,1.0d0,1.0d1])
  call heatedDestroy()
  call Unit_Tests_End_Group()
  ! Second order heating, with the innermost shells unbound. The coefficient of the second order term is chosen such that, to
  ! leading order at small radii, the heating exceeds the binding energy inside a fraction radiusUnboundFractional of the core
  ! radius.
  call Unit_Tests_Begin_Group("Second order heating, innermost shells unbound")
  coordinates              =[1.0d-3*radiusUnboundFractional*radiusCore,0.0d0,0.0d0]
  velocityDispersionCentral=kinematicsDistribution_%velocityDispersion1D(coordinates,massDistributionCored_,massDistributionCored_)
  coefficientSecondOrder   =+radiusUnboundFractional               &
       &                    *radiusCore                            &
       &                    *(1.0d0-fractionHeating)               &
       &                    *heatingCritical                       &
       &                    /sqrt(2.0d0)                           &
       &                    /velocityDispersionCentral             &
       &                    /sqrt(fractionHeating*heatingCritical)
  call heatedConstruct(fractionHeating*heatingCritical,coefficientSecondOrder)
  call checkDestroyed(radiusCore*[1.0d-2*radiusUnboundFractional,1.0d-1*radiusUnboundFractional])
  call checkBound    (radiusCore*[1.0d+0                        ,1.0d+1                        ])
  call checkPotential(radiusCore*1.0d1,radiusCore*1.0d-2*radiusUnboundFractional)
  call heatedDestroy()
  call Unit_Tests_End_Group()
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  !![
  <objectDestructor name="kinematicsDistribution_"/>
  <objectDestructor name="massDistributionCored_" />
  !!]

contains

  subroutine heatedConstruct(heatingNormalized,coefficientSecondOrder0)
    !!{RST
    Construct the heated profile for the given heating.
    !!}
    implicit none
    double precision, intent(in   ) :: heatingNormalized, coefficientSecondOrder0

    allocate(massDistributionHeating_)
    allocate(massDistributionHeated_ )
    !![
    <referenceConstruct object="massDistributionHeating_" constructor="massDistributionHeatingTidal(heatingNormalized,coefficientSecondOrder0,0.0d0,0.0d0,0.0d0)"                                                          />
    <referenceConstruct object="massDistributionHeated_"  constructor="massDistributionSphericalHeated(nonAnalyticSolversNumerical,.false.,.false.,.false.,1.0d-12,1.0d-3,massDistributionCored_,massDistributionHeating_)"/>
    !!]
    return
  end subroutine heatedConstruct

  subroutine heatedDestroy()
    !!{RST
    Destroy the heated profile.
    !!}
    implicit none

    !![
    <objectDestructor name="massDistributionHeated_" />
    <objectDestructor name="massDistributionHeating_"/>
    !!]
    return
  end subroutine heatedDestroy

  subroutine checkDestroyed(radii)
    !!{RST
    Check that the heated profile is destroyed within each of the given ``radii``.
    !!}
    implicit none
    double precision                     , dimension(:), intent(in   ) :: radii
    integer                                                            :: i
    character       (len=64             )                              :: label
    type            (coordinateSpherical)                              :: coordinates

    do i=1,size(radii)
       write (label,'(a,es8.2,a)') 'r/r_c = ',radii(i)/radiusCore,': '
       coordinates=[radii(i),0.0d0,0.0d0]
       call Assert(trim(label)//' enclosed mass is zero',massDistributionHeated_%massEnclosedBySphere(radii(i)   ),0.0d0)
       call Assert(trim(label)//' density is zero'      ,massDistributionHeated_%density             (coordinates),0.0d0)
    end do
    return
  end subroutine checkDestroyed

  subroutine checkPotential(radiusOuter,radiusInner)
    !!{RST
    Check that the potential of the heated profile can be found at radii stepping inward (in quarter octaves) from
    ``radiusOuter``, outside the region in which the profile is destroyed, to ``radiusInner``, inside it. At some step the
    tabulation of the potential is extended inward from a radius just inside the destroyed region whose tabulation extends outside
    it, so that it includes intervals lying wholly inside that region (for which both limits of the integral over initial radius
    are zero).
    !!}
    implicit none
    double precision                     , intent(in   ) :: radiusOuter, radiusInner
    double precision                                     :: radius     , potential
    logical                                              :: finite
    type            (coordinateSpherical)                :: coordinates

    finite=.true.
    radius=radiusOuter
    do while (radius > radiusInner)
       coordinates=[radius,0.0d0,0.0d0]
       potential  =massDistributionHeated_%potential(coordinates)
       finite     =finite .and. abs(potential) <= huge(0.0d0)
       radius     =radius/2.0d0**0.25d0
    end do
    call Assert('potential is finite at radii stepping into the destroyed region',finite,.true.)
    return
  end subroutine checkPotential

  subroutine checkBound(radii)
    !!{RST
    Check that, within each of the given ``radii``, the initial radius of the heated profile satisfies the energy relation, and
    the enclosed mass is that of the unheated profile within the initial radius.
    !!}
    implicit none
    double precision        , dimension(:), intent(in   ) :: radii
    integer                                               :: i
    character       (len=64)                              :: label
    double precision                                      :: radiusInitial, massInitial, &
         &                                                   energyBinding, energy
    
    do i=1,size(radii)
       write (label,'(a,es8.2,a)') 'r/r_c = ',radii(i)/radiusCore,': '
       radiusInitial=massDistributionHeated_%radiusInitial(radii(i))
       call Assert(trim(label)//' initial radius is inside final radius',[radiusInitial > 0.0d0,radiusInitial < radii(i)],[.true.,.true.])
       if (radiusInitial <= 0.0d0) cycle
       massInitial  =+massDistributionCored_%massEnclosedBySphere(radiusInitial)
       energyBinding=+0.5d0                          &
            &        *gravitationalConstant_internal &
            &        *massInitial                    &
            &        /radiusInitial
       energy       =+massDistributionHeating_%specificEnergy(radiusInitial,massDistributionCored_) &
            &        +0.5d0                                                                         &
            &        *gravitationalConstant_internal                                                &
            &        *massInitial                                                                   &
            &        /radii(i)                                                                      &
            &        -energyBinding
       call Assert(trim(label)//' energy relation',energy/energyBinding                                  ,0.0d0      ,absTol=toleranceEnergy)
       call Assert(trim(label)//' enclosed mass'  ,massDistributionHeated_%massEnclosedBySphere(radii(i)),massInitial,relTol=1.0d-6         )
    end do
    return
  end subroutine checkBound

end program Test_Dark_Matter_Profiles_Heated_Unbound_Center
