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
Implements a dark matter halo mass function class which modifies another mass function by convolving with a mass-dependent error.
!!}

  use :: Statistics_NBody_Halo_Mass_Errors, only : nbodyHaloMassError, nbodyHaloMassErrorClass

  !![
  <haloMassFunction name="haloMassFunctionErrorConvolved" docformat="rst">
   <description>
   The halo mass function is computed by convolving another halo mass function with a mass dependent error. Specifically, the
   observed mass function is :math:`n_\mathrm{obs}(M) = \int n(M^\prime) P(M|M^\prime) \mathrm{d}M^\prime`, where
   :math:`n(M^\prime)` is the other mass function, and :math:`P(M|M^\prime)` is a Gaussian distribution in the observed mass,
   :math:`M`, with mean equal to the true mass, :math:`M^\prime`, and width :math:`\sigma(M^\prime) = f(M^\prime) M^\prime`, where
   the fractional error, :math:`f(M^\prime)`, is computed using the given ``nbodyHaloMassError`` object (and limited to
   ``[errorFractionalMaximum]``).
   </description>
   <forwards object="massFunctionIntrinsic"/>
  </haloMassFunction>
  !!]
  type, extends(haloMassFunctionClass) :: haloMassFunctionErrorConvolved
     !!{RST
     A halo mass function class convolves another halo mass function with a mass dependent error.
     !!}
     private
     logical                                            :: tolerateIntegrationFailure
     double precision                                   :: errorFractionalMaximum              , toleranceRelative
     class           (haloMassFunctionClass  ), pointer :: massFunctionIntrinsic      => null()
     class           (nbodyHaloMassErrorClass), pointer :: nbodyHaloMassError_        => null()
   contains
     final     ::                                   errorConvolvedDestructor
     procedure :: differential                   => errorConvolvedDifferential
     procedure :: isCriticalOverdensityDependent => errorConvolvedIsCriticalOverdensityDependent
  end type haloMassFunctionErrorConvolved

  interface haloMassFunctionErrorConvolved
     !!{RST
     Constructors for the :galacticus-class:`haloMassFunctionErrorConvolved` halo mass function class.
     !!}
     module procedure errorConvolvedConstructorParameters
     module procedure errorConvolvedConstructorInternal
  end interface haloMassFunctionErrorConvolved

  ! Mass error scale used in convolution integral.
  class           (haloMassFunctionClass), pointer :: massFunctionIntrinsic
  double precision                                 :: massError            , time_, &
       &                                              mass_
  !$omp threadprivate(massError,time_,mass_, massFunctionIntrinsic)

contains

  function errorConvolvedConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`haloMassFunctionErrorConvolved` halo mass function class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (haloMassFunctionErrorConvolved)                :: self
    type            (inputParameters               ), intent(inout) :: parameters
    class           (haloMassFunctionClass         ), pointer       :: massFunctionIntrinsic
    class           (cosmologyParametersClass      ), pointer       :: cosmologyParameters_
    class           (nbodyHaloMassErrorClass       ), pointer       :: nbodyHaloMassError_
    double precision                                                :: errorFractionalMaximum    , toleranceRelative
    logical                                                         :: tolerateIntegrationFailure

    ! Check and read parameters.
    !![
    <inputParameter docformat="rst">
      <name>errorFractionalMaximum</name>
      <source>parameters</source>
      <description>
      Maximum allowed fractional error in halo mass.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelative</name>
      <source>parameters</source>
      <defaultValue>1.0d-6</defaultValue>
      <description>
      The relative tolerance used in the integrals which convolve the intrinsic halo mass function with the error distribution, and
      which normalize that convolution.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>tolerateIntegrationFailure</name>
      <source>parameters</source>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, tolerate failures in integration.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_"  source="parameters"/>
    <objectBuilder class="nbodyHaloMassError"  name="nbodyHaloMassError_"   source="parameters"/>
    <objectBuilder class="haloMassFunction"    name="massFunctionIntrinsic" source="parameters"/>
    !!]
    self=haloMassFunctionErrorConvolved(massFunctionIntrinsic,cosmologyParameters_,nbodyHaloMassError_,errorFractionalMaximum,toleranceRelative,tolerateIntegrationFailure)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_" />
    <objectDestructor name="nbodyHaloMassError_"  />
    <objectDestructor name="massFunctionIntrinsic"/>
    !!]
    return
  end function errorConvolvedConstructorParameters

  function errorConvolvedConstructorInternal(massFunctionIntrinsic,cosmologyParameters_,nbodyHaloMassError_,errorFractionalMaximum,toleranceRelative,tolerateIntegrationFailure) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`haloMassFunctionErrorConvolved` halo mass function class.
    !!}
    implicit none
    type            (haloMassFunctionErrorConvolved)                        :: self
    class           (haloMassFunctionClass         ), target, intent(in   ) :: massFunctionIntrinsic
    class           (cosmologyParametersClass      ), target, intent(in   ) :: cosmologyParameters_
    class           (nbodyHaloMassErrorClass       ), target, intent(in   ) :: nbodyHaloMassError_
    double precision                                        , intent(in   ) :: errorFractionalMaximum, toleranceRelative
    logical                                                 , intent(in   ) :: tolerateIntegrationFailure
    !![
    <constructorAssign variables="*massFunctionIntrinsic, *cosmologyParameters_, *nbodyHaloMassError_, errorFractionalMaximum, toleranceRelative, tolerateIntegrationFailure"/>
    !!]

    return
  end function errorConvolvedConstructorInternal

  subroutine errorConvolvedDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`haloMassFunctionErrorConvolved` halo mass function class.
    !!}
    implicit none
    type(haloMassFunctionErrorConvolved), intent(inout) :: self

    !![
    <objectDestructor name="self%massFunctionIntrinsic" />
    <objectDestructor name="self%cosmologyParameters_"  />
    <objectDestructor name="self%nbodyHaloMassError_"   />
    !!]
    return
  end subroutine errorConvolvedDestructor

  double precision function errorConvolvedDifferential(self,time,mass,node)
    !!{RST
    Return the differential halo mass function at the given time and mass.
    !!}
    use :: Galacticus_Nodes     , only : nodeComponentBasic, treeNode
    use :: Numerical_Integration, only : integrator
    use :: Error                , only : Error_Report
    implicit none
    class           (haloMassFunctionErrorConvolved), intent(inout), target   :: self
    double precision                                , intent(in   )           :: time                     , mass
    type            (treeNode                      ), intent(inout), optional :: node
    double precision                                , parameter               :: rangeIntegralSigma=5.0d+0, factorMassLow             =1.0d-3, &
         &                                                                       factorMassHigh    =1.0d+2, errorFractionalStepMinimum=1.0d-3
    type            (treeNode                      ), pointer                 :: nodeWork
    class           (nodeComponentBasic            ), pointer                 :: basic
    double precision                                                          :: massLow                  , massHigh                         , &
         &                                                                       errorFractional_
    type            (integrator                    )                          :: integrator_
    integer                                                                   :: status

    ! Create a work node.
    nodeWork => treeNode      (                 )
    basic    => nodeWork%basic(autoCreate=.true.)
    ! Set the properties of the work node.
    call basic%timeSet(time)
    ! If there is no error at this mass scale, return the intrinsic mass function. (The kernel would be a δ-function here. For
    ! all current error models a zero error at one mass implies a zero error at all masses, so no convolution is needed.)
    if (errorFractional(mass) <= 0.0d0) then
       errorConvolvedDifferential=self%massFunctionIntrinsic%differential(time,mass,node=node)
       call nodeWork%destroy()
       deallocate(nodeWork)
       return
    end if
    ! The observed mass function is the forward model:
    !
    !   n_obs(M) = ∫ n(M′) P(M|M′) dM′,
    !
    ! where n(M′) is the intrinsic mass function, and P(M|M′) is a Gaussian in the observed mass, M, of width σ(M′) = f(M′) M′
    ! set by the fractional error, f, at the true mass, M′. P(M|M′) is normalized over M, so no further normalization is needed
    ! (and none must be applied: integrating P(M|M′) over M′ does not give unity when σ depends on M′). Find the range of true
    ! mass that contributes, |M′-M| < 5σ(M′), by stepping outward from M′ = M. Since f may vary with mass, there may be no
    ! upper bound (if f ≥ 1/5 at all larger masses), so the range is limited to [10⁻³M,10²M] - the steeply falling intrinsic mass
    ! function makes contributions from larger true masses negligible.
    massLow=mass
    do while (massLow > factorMassLow*mass)
       errorFractional_=errorFractional(massLow)
       if (mass-massLow > rangeIntegralSigma*errorFractional_*massLow) exit
       massLow =max(massLow /(1.0d0+max(errorFractional_,errorFractionalStepMinimum)),factorMassLow *mass)
    end do
    massHigh=mass
    do while (massHigh < factorMassHigh*mass)
       errorFractional_=errorFractional(massHigh)
       if (massHigh-mass > rangeIntegralSigma*errorFractional_*massHigh) exit
       massHigh=min(massHigh*(1.0d0+max(errorFractional_,errorFractionalStepMinimum)),factorMassHigh*mass)
    end do
    ! Perform the convolution integral.
    massFunctionIntrinsic      => self%massFunctionIntrinsic
    time_                      =  time
    mass_                      =  mass
    integrator_                =  integrator           (                                             &
         &                                                                errorConvolvedConvolution, &
         &                                              toleranceAbsolute=1.0d-100                 , &
         &                                              toleranceRelative=self%toleranceRelative     &
         &                                             )
    errorConvolvedDifferential =  integrator_%integrate(                                             &
         &                                              massLow                                    , &
         &                                              massHigh                                   , &
         &                                              status                                       &
         &                                             )
    if (status /= errorStatusSuccess .and. .not.self%tolerateIntegrationFailure) &
         & call Error_Report('integration failed'//{introspection:location})
    ! Clean up our work node.
    call nodeWork%destroy()
    deallocate(nodeWork)
    return

  contains

    double precision function errorFractional(massPrime)
      !!{RST
      Return the fractional error on halo mass at the given true mass, limited to the maximum allowed.
      !!}
      implicit none
      double precision, intent(in   ) :: massPrime

      call basic%massSet(massPrime)
      errorFractional=min(                                                       &
           &              self%nbodyHaloMassError_   %errorFractional(nodeWork), &
           &              self%errorFractionalMaximum                            &
           &             )
      return
    end function errorFractional

    double precision function errorConvolvedConvolution(massPrime)
      !!{RST
      Integrand function used in convolving the dark matter halo mass function.
      !!}
      use :: Numerical_Constants_Math, only : Pi
      implicit none
      double precision, intent(in   ) :: massPrime

      ! Get the error at this mass scale.
      massError                =+massPrime                  &
           &                    *errorFractional(massPrime)
      ! Return the convolution integrand: the intrinsic mass function times the normalized probability of the observed mass given
      ! the true mass.
      errorConvolvedConvolution=+massFunctionIntrinsic%differential(time_,massPrime,node=node) &
           &                    *exp(                                                          &
           &                         -0.5d0                                                    &
           &                         *(                                                        &
           &                           +(                                                      &
           &                             +massPrime                                            &
           &                             -mass_                                                &
           &                            )                                                      &
           &                           /massError                                              &
           &                          )**2                                                     &
           &                        )                                                          &
           &                    /sqrt(                                                         &
           &                          +2.0d0                                                   &
           &                          *Pi                                                      &
           &                         )                                                         &
           &                    /massError
      return
    end function errorConvolvedConvolution

  end function errorConvolvedDifferential

  logical function errorConvolvedIsCriticalOverdensityDependent(self)
    !!{RST
    Return whether the differential halo mass function depends on the critical overdensity for
    collapse, by forwarding the query to the wrapped halo mass function.
    !!}
    implicit none
    class(haloMassFunctionErrorConvolved), intent(inout) :: self

    errorConvolvedIsCriticalOverdensityDependent=self%massFunctionIntrinsic%isCriticalOverdensityDependent()
    return
  end function errorConvolvedIsCriticalOverdensityDependent
