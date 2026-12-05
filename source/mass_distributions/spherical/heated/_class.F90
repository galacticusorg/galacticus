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
  Implements a heated spherical mass distribution.
  !!}

  use :: Root_Finder, only : rootFinder

  !![
  <massDistribution name="massDistributionSphericalHeated" docformat="rst">
   <description>
   A mass distribution class in which the distribution starts out with a density profile defined by another ``massDistribution``. This profile is then modified by heating, under the assumption that the energy of a shell of mass before and after heating are related by

   .. math::

      -{ \mathrm{G} M^\prime(r^\prime) \over r^\prime } = -{ \mathrm{G} M(r) \over r } + 2 \epsilon(r),

   where :math:`M(r)` is the mass enclosed within a radius :math:`r`, and :math:`\epsilon(r)` represents the specific heating in the shell initially at radius :math:`r`. Primes indicate values after heating, while unprimed variables indicate quantities prior to heating. With the assumption of no shell crossing, :math:`M^\prime(r^\prime)=M(r)` and this equation can be solved for :math:`r` given :math:`r^\prime` and :math:`\epsilon(r)`.

   If no shell initially inside :math:`r^\prime` remains bound inside it (as can happen in the center of a strongly heated cored
   profile), the profile is treated as destroyed within :math:`r^\prime`: the enclosed mass and density there are zero.

   Not all methods have analytic solutions for this profile. If ``[nonAnalyticSolver]``\ :math:`=`\ ``fallThrough`` then attempts
   to call these methods in heated profiles will simply return the result from the unheated profile, otherwise a numerical
   calculation is performed.
   </description>
  </massDistribution>
  !!]
  type, extends(massDistributionSphericalDecorator) :: massDistributionSphericalHeated
     !!{RST
     Implementation of a heated spherical mass distribution.
     !!}
     private
     class           (massDistributionHeatingClass), pointer :: massDistributionHeating_ => null()
     double precision                                        :: radiusFinalPrevious               , radiusInitialPrevious, &
          &                                                     fractionRadiusFinalSmall
     type            (rootFinder                  )          :: finder
   contains
     !![
     <methods docformat="rst">
       <method method="radiusInitial"          description="Compute the initial radius corresponding to a given final radius in a heated mass distribution."                       />
       <method method="noShellCrossingIsValid" description="Return true if the no-shell crossing assumption is locally valid."                                                     />
       <method method="radiusFinalDerivative"  description="Return the derivative, :math:`\mathrm{d}r^\prime/\mathrm{d}r`, of the final radius with respect to the initial radius."/>
       <method method="reinitialize"           description="Re-point the decorated and heating sub-objects (e.g. when re-used from a pool) and clear stale memoized state."        />
     </methods>
     !!]
     final     ::                             sphericalHeatedDestructor
     procedure :: reinitialize             => sphericalHeatedReinitialize
     procedure :: radiusInitial            => sphericalHeatedRadiusInitial
     procedure :: noShellCrossingIsValid   => sphericalHeatedNoShellCrossingIsValid
     procedure :: radiusFinalDerivative    => sphericalHeatedRadiusFinalDerivative
     procedure :: potentialSolverIntegrand => heatedPotentialSolverIntegrand
     procedure :: potentialSolverRadius    => heatedPotentialSolverRadius
     procedure :: density                  => sphericalHeatedDensity
     procedure :: massEnclosedBySphere     => sphericalHeatedMassEnclosedBySphere
     procedure :: radiusEnclosingMass      => sphericalHeatedRadiusEnclosingMass
     procedure :: useUndecorated           => sphericalHeatedUseUndecorated
  end type massDistributionSphericalHeated

  interface massDistributionSphericalHeated
     !!{RST
     Constructors for the :galacticus-class:`massDistributionSphericalHeated` mass distribution class.
     !!}
     module procedure sphericalHeatedConstructorParameters
     module procedure sphericalHeatedConstructorInternal
  end interface massDistributionSphericalHeated

  ! Global variables used in root solving.
  double precision                                           :: radiusFinal_
  class           (massDistributionSphericalHeated), pointer :: self_
  !$omp threadprivate(radiusFinal_,self_)

contains

  function sphericalHeatedConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`massDistributionSphericalHeated` mass distribution class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters          , only : inputParameters
    use :: Galactic_Structure_Options, only : enumerationComponentTypeEncode, enumerationMassTypeEncode
    implicit none
    type (massDistributionSphericalHeated)                :: self
    type (inputParameters                ), intent(inout) :: parameters
    class(massDistributionClass          ), pointer       :: massDistribution_
    class(massDistributionHeatingClass   ), pointer       :: massDistributionHeating_
    type (varying_string                 )                :: nonAnalyticSolver                     , componentType                            , &
         &                                                   massType
    logical                                               :: tolerateVelocityMaximumFailure        , toleratePotentialIntegrationFailure      , &
         &                                                   tolerateEnclosedMassIntegrationFailure, chandrasekharIntegralSuppressExtendedMass
    double precision                                      :: fractionRadiusFinalSmall              , toleranceRelativePotential
    
    !![
    <inputParameter docformat="rst">
      <name>nonAnalyticSolver</name>
      <defaultValue>var_str('fallThrough')</defaultValue>
      <source>parameters</source>
      <description>
      Selects how solutions are computed when no analytic solution is available. If set to "``fallThrough``" then the solution ignoring heating is used, while if set to "``numerical``" then numerical solvers are used to find solutions.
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
      <name>tolerateVelocityMaximumFailure</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, tolerate failures to find the radius of the peak in the rotation curve.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>tolerateEnclosedMassIntegrationFailure</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      If ``true``, tolerate failures to find the mass enclosed as a function of radius.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleratePotentialIntegrationFailure</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      If ``true``, tolerate failures to compute the potential.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>fractionRadiusFinalSmall</name>
      <defaultValue>1.0d-3</defaultValue>
      <source>parameters</source>
      <description>
      The initial radius is limited to be no smaller than this fraction of the final radius. This can help avoid problems in profiles that are extremely close to being disrupted.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelativePotential</name>
      <defaultValue>1.0d-3</defaultValue>
      <source>parameters</source>
      <description>
      The maximum allowed relative tolerance to use in numerical solutions for the gravitational potential in dark-matter-only density profiles before aborting.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>chandrasekharIntegralSuppressExtendedMass</name>
      <defaultValue>.true.</defaultValue>
      <source>parameters</source>
      <description>
      If true, the Chandrasekhar integral (used to compute dynamical friction) is suppressed by a factor :math:`\min(1,M_\mathrm{sat}(&lt;r)/M_\mathrm{sat})`, where :math:`M_\mathrm{sat}(&lt;r)` is the mass of the perturbing subhalo within a distance :math:`r` (its distance from the center of the host) of its own center, to account for the finite extent of the subhalo. If false, no such suppression is applied.
      </description>
    </inputParameter>
    <objectBuilder class="massDistribution"        name="massDistribution_"        source="parameters"/>
    <objectBuilder class="massDistributionHeating" name="massDistributionHeating_" source="parameters"/>
    !!]
    select type (massDistribution_)
    class is (massDistributionSpherical)
       self=massDistributionSphericalHeated(enumerationNonAnalyticSolversEncode(char(nonAnalyticSolver),includesPrefix=.false.),tolerateVelocityMaximumFailure,tolerateEnclosedMassIntegrationFailure,toleratePotentialIntegrationFailure,fractionRadiusFinalSmall,toleranceRelativePotential,massDistribution_,massDistributionHeating_,enumerationComponentTypeEncode(componentType,includesPrefix=.false.),enumerationMassTypeEncode(massType,includesPrefix=.false.),chandrasekharIntegralSuppressExtendedMass)
    class default
       call Error_Report('a spherically-symmetric mass distribution is required'//{introspection:location})
    end select
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="massDistribution_"       />
    <objectDestructor name="massDistributionHeating_"/>
    !!]
    return
  end function sphericalHeatedConstructorParameters
  
  function sphericalHeatedConstructorInternal(nonAnalyticSolver,tolerateVelocityMaximumFailure,tolerateEnclosedMassIntegrationFailure,toleratePotentialIntegrationFailure,fractionRadiusFinalSmall,toleranceRelativePotential,massDistribution_,massDistributionHeating_,componentType,massType,chandrasekharIntegralSuppressExtendedMass) result(self)
    !!{RST
    Constructor for the :galacticus-class:`massDistributionSphericalHeated` mass distribution class.
    !!}
    implicit none
    type            (massDistributionSphericalHeated  )                          :: self
    class           (massDistributionSpherical        ), intent(in   ), target   :: massDistribution_
    class           (massDistributionHeatingClass     ), intent(in   ), target   :: massDistributionHeating_
    type            (enumerationNonAnalyticSolversType), intent(in   )           :: nonAnalyticSolver
    logical                                            , intent(in   )           :: toleratePotentialIntegrationFailure            , tolerateEnclosedMassIntegrationFailure        , &
         &                                                                          tolerateVelocityMaximumFailure
    type            (enumerationComponentTypeType     ), intent(in   ), optional :: componentType
    type            (enumerationMassTypeType          ), intent(in   ), optional :: massType
    logical                                            , intent(in   ), optional :: chandrasekharIntegralSuppressExtendedMass
    double precision                                   , intent(in   )           :: fractionRadiusFinalSmall                       , toleranceRelativePotential
    double precision                                   , parameter               :: toleranceAbsolute                        =0.0d0, toleranceRelative                     =1.0d-6
    !![
    <constructorAssign variables="nonAnalyticSolver, tolerateVelocityMaximumFailure, toleratePotentialIntegrationFailure, tolerateEnclosedMassIntegrationFailure, chandrasekharIntegralSuppressExtendedMass, fractionRadiusFinalSmall, toleranceRelativePotential, *massDistribution_, *massDistributionHeating_, componentType, massType"/>
    !!]
 
    self%      componentType=self%massDistribution_%componentType
    self%           massType=self%massDistribution_%     massType
    self%radiusFinalPrevious=-huge(0.0d0)
    self%finder             =rootFinder(                                     &
         &                              rootFunction     =radiusInitialRoot, &
         &                              toleranceAbsolute=toleranceAbsolute, &
         &                              toleranceRelative=toleranceRelative  &
         &                             )
    self%dimensionless      =.false.
    return
  end function sphericalHeatedConstructorInternal

  subroutine sphericalHeatedDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`massDistributionSphericalHeated` mass distribution class.
    !!}
    implicit none
    type(massDistributionSphericalHeated), intent(inout) :: self

    !![
    <objectDestructor name="self%massDistribution_"       />
    <objectDestructor name="self%massDistributionHeating_"/>
    !!]
    return
  end subroutine sphericalHeatedDestructor

  subroutine sphericalHeatedReinitialize(self,massDistribution_,massDistributionHeating_)
    !!{RST
    Re-point the decorated distribution and heating sub-objects of a heated spherical mass distribution to those for a new :term:`node`, and clear all stale memoized state. This is used when the object is re-used from a pool: it releases the currently-held sub-objects (returning, e.g., a pooled decorated distribution to its own pool), takes counted references to the new sub-objects, and resets the per-halo cached state so that the re-used object never serves results computed for the previous halo.
    !!}
    implicit none
    class(massDistributionSphericalHeated), intent(inout)         :: self
    class(massDistributionSpherical      ), intent(in   ), target :: massDistribution_
    class(massDistributionHeatingClass   ), intent(in   ), target :: massDistributionHeating_

    ! Release the currently-held sub-objects. For a pooled decorated distribution this drops
    ! its reference count back to one, returning it to its pool; an unpooled heating object is
    ! freed.
    !![
    <objectDestructor name="self%massDistribution_"       />
    <objectDestructor name="self%massDistributionHeating_"/>
    !!]
    ! Re-point to the new sub-objects, taking counted references to each.
    self%massDistribution_        => massDistribution_
    self%massDistributionHeating_ => massDistributionHeating_
    !![
    <referenceCountIncrement object="self%massDistribution_"       />
    <referenceCountIncrement object="self%massDistributionHeating_"/>
    !!]
    ! Inherit component and mass types from the new decorated distribution.
    self%componentType=self%massDistribution_%componentType
    self%     massType=self%massDistribution_%     massType
    ! Clear stale memoized state for the new halo: the heated profile's own radius cache, the
    ! inherited enclosed-mass/potential tabulations, and the attached kinematics distribution's
    ! memoized velocity dispersion.
    self%radiusFinalPrevious=-huge(0.0d0)
    call self%tabulationReset()
    if (associated(self%kinematicsDistribution_)) call self%kinematicsDistribution_%reset()
    return
  end subroutine sphericalHeatedReinitialize

  logical function sphericalHeatedUseUndecorated(self) result(useUndecorated)
    !!{RST
    Determines whether to use the undecorated solution.
    !!}
    implicit none
    class(massDistributionSphericalHeated), intent(inout) :: self

    useUndecorated=self%nonAnalyticSolver == nonAnalyticSolversFallThrough .or. self%massDistributionHeating_%specificEnergyIsEverywhereZero()
    return
  end function sphericalHeatedUseUndecorated
  
  double precision function sphericalHeatedDensity(self,coordinates) result(density)
    !!{RST
    Return the density at the specified ``coordinates`` in a scaled spherical mass distribution.
    !!}
    use :: Coordinates, only : coordinateSpherical, assignment(=)
    implicit none
    class           (massDistributionSphericalHeated), intent(inout) :: self
    class           (coordinate                     ), intent(in   ) :: coordinates
    type            (coordinateSpherical            )                :: coordinatesInitial
    double precision                                                 :: radius            , radiusInitial, &
         &                                                              densityInitial    , massEnclosed , &
         &                                                              jacobianInverse
    
    if (self%massDistributionHeating_%specificEnergyIsEverywhereZero()) then
       ! No heating, the density is unchanged.
       density=+self%massDistribution_%density(coordinates)
       return
    end if
    radius            =coordinates           %rSpherical   (                  )
    radiusInitial     =self                  %radiusInitial(radius            )
    if (radius > 0.0d0 .and. radiusInitial == 0.0d0) then
       ! No solution for the initial radius was found - assume a destroyed profile.
       density=0.0d0
       return
    end if
    coordinatesInitial=[radiusInitial,0.0d0,0.0d0]
    densityInitial    =self%massDistribution_%density      (coordinatesInitial)
    if (radius == 0.0d0 .and. radiusInitial == 0.0d0) then
       ! At zero radius, the density is unchanged.
       density     =+densityInitial
    else if (.not.self%noShellCrossingIsValid(radiusInitial,radius)) then
       ! Shell crossing assumption is broken - simply return the density unchanged.
       density     =+self%massDistribution_%density             (coordinates  )
    else
       massEnclosed=+self%massDistribution_%massEnclosedBySphere(radiusInitial)
       if (massEnclosed > 0.0d0) then
          jacobianInverse=self%radiusFinalDerivative(radiusInitial,radius,densityInitial,massEnclosed)
          if (jacobianInverse > 0.0d0) then
             density=+densityInitial     &
                  &  *(                  &
                  &    +radiusInitial    &
                  &    /radius           &
                  &   )              **2 &
                  &  /jacobianInverse
          else
             ! Shell crossing assumption is broken - simply return the density unchanged.
             density=+self%massDistribution_%density(coordinates)
          end if
       else
          density   =+densityInitial
       end if
    end if
    return
  end function sphericalHeatedDensity

  double precision function sphericalHeatedMassEnclosedBySphere(self,radius) result(mass)
    !!{RST
    Computes the mass enclosed within a sphere of given ``radius`` for a heated mass distributions.
    !!}
    implicit none
    class           (massDistributionSphericalHeated), intent(inout), target :: self
    double precision                                 , intent(in   )         :: radius

    mass=self%massDistribution_%massEnclosedBySphere(self%radiusInitial(radius))
    return
  end function sphericalHeatedMassEnclosedBySphere
  
  double precision function sphericalHeatedRadiusInitial(self,radiusFinal) result(radiusInitial)
    !!{RST
    Find the initial radius corresponding to the given ``radiusFinal`` in the heated mass distribution.
    !!}
    use :: Error      , only : errorStatusOutOfRange    , errorStatusSuccess
    use :: Root_Finder, only : rangeExpandMultiplicative, rangeExpandSignExpectNegative, rangeExpandSignExpectPositive
    implicit none
    class           (massDistributionSphericalHeated), intent(inout), target  :: self
    double precision                                 , intent(in   )          :: radiusFinal
    double precision                                 , parameter              :: epsilonExpand=1.0d-2, radiusTiny=1.0d-30
    double precision                                                          :: factorExpand
    integer                                                                   :: status

    ! If profile is unheated, the initial radius equals the final radius.
    if (self%massDistributionHeating_%specificEnergyIsEverywhereZero()) then
       radiusInitial=radiusFinal
       return
    end if
    ! Zero radius always remains at zero.
    if (radiusFinal <= 0.0d0) then
       radiusInitial=0.0d0
       return
    end if
    ! Find the initial radius in the unheated profile.
    if (radiusFinal /= self%radiusFinalPrevious) then
       self_        => self
       radiusFinal_ =  radiusFinal
       if (self%radiusFinalPrevious <= -huge(0.0d0) .or. radiusFinal < self%radiusInitialPrevious .or. radiusFinal > 10.0d0*self%radiusInitialPrevious) then
          ! No previous solution is available, or the requested final radius is smaller than the previous initial radius, or the
          ! final radius is much larger than the previous initial radius. In this case, our guess for the initial radius is the
          ! final radius, and we expand the range downward to find a solution.
          call self%finder%rangeExpand(                                                             &
               &                       rangeExpandUpward            =1.01d0                       , &
               &                       rangeExpandDownward          =0.50d0                       , &
               &                       rangeExpandDownwardSignExpect=rangeExpandSignExpectNegative, &
               &                       rangeExpandUpwardSignExpect  =rangeExpandSignExpectPositive, &
               &                       rangeExpandType              =rangeExpandMultiplicative    , &
               &                       rangeDownwardLimit           =radiusTiny                   , &
               &                       testLimits                   =.true.                         &
               &                      )
          self%radiusInitialPrevious=self%finder%find(rootGuess=radiusFinal,status=status)
       else
          ! Previous solution exists, and the requested final radius is larger (but not too much larger) than the previous initial
          ! radius. Use the previous initial radius as a guess for the solution, with range expansion in steps determined by the
          ! relative values of the current and previous final radii. If the current final radius is close to the previous final
          ! radius this should give a guess for the initial radius close to the actual solution.
          if (radiusFinal > self%radiusFinalPrevious) then
             factorExpand=     radiusFinal        /self%radiusFinalPrevious
          else
             factorExpand=self%radiusFinalPrevious/     radiusFinal
          end if
          factorExpand=max(factorExpand,1.0d0+epsilonExpand)
          call self%finder%rangeExpand(                                                             &
               &                       rangeExpandUpward            =1.0d0*factorExpand           , &
               &                       rangeExpandDownward          =1.0d0/factorExpand           , &
               &                       rangeExpandDownwardSignExpect=rangeExpandSignExpectNegative, &
               &                       rangeExpandUpwardSignExpect  =rangeExpandSignExpectPositive, &
               &                       rangeExpandType              =rangeExpandMultiplicative    , &
               &                       rangeDownwardLimit           =radiusTiny                   , &
               &                       testLimits                   =.true.                         &
               &                      )
          self%radiusInitialPrevious=self%finder%find(rootGuess=self%radiusInitialPrevious,status=status)
       end if       
       self%radiusFinalPrevious=radiusFinal
       if (status == errorStatusOutOfRange) then
          ! The root function has the wrong sign at the smallest initial radius considered, so the innermost shells are unbound
          ! (as happens, for example, in a cored profile whose center is strongly heated). Shells at larger initial radii (but
          ! still inside the final radius) may nevertheless be bound, so search again, without that test, expanding the range
          ! downward from the final radius until a bound shell is found.
          call self%finder%rangeExpand(                                                             &
               &                       rangeExpandUpward            =1.01d0                       , &
               &                       rangeExpandDownward          =0.50d0                       , &
               &                       rangeExpandDownwardSignExpect=rangeExpandSignExpectNegative, &
               &                       rangeExpandUpwardSignExpect  =rangeExpandSignExpectPositive, &
               &                       rangeExpandType              =rangeExpandMultiplicative    , &
               &                       rangeDownwardLimit           =radiusTiny                   , &
               &                       testLimits                   =.false.                        &
               &                      )
          self%radiusInitialPrevious=self%finder%find(rootGuess=radiusFinal,status=status)
          ! If no bound shell exists inside the final radius then no mass remains within it - the profile has been destroyed
          ! there. An initial radius of zero signals this.
          if (status == errorStatusOutOfRange) then
             self%radiusInitialPrevious=0.0d0
             status                    =errorStatusSuccess
          end if
       end if
       ! If no solution was found for any other reason, fall back to the initial radius being equal to the final radius.
       if (status /= errorStatusSuccess) self%radiusInitialPrevious=radiusFinal
    end if
    radiusInitial=self%radiusInitialPrevious
    return
  end function sphericalHeatedRadiusInitial
  
  double precision function radiusInitialRoot(radiusInitial)
    !!{RST
    Root function used in finding initial radii in heated mass distributions.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    double precision, intent(in   ) :: radiusInitial
    double precision                :: massEnclosed      , energySpecific, &
         &                             radiusFinalInverse

    massEnclosed  =+self_%massDistribution_       %massEnclosedBySphere(radiusInitial                        )
    energySpecific=+self_%massDistributionHeating_%specificEnergy      (radiusInitial,self_%massDistribution_)
    if (radiusInitial < self_%fractionRadiusFinalSmall*radiusFinal_ .and. massEnclosed > 0.0d0) then
       ! The initial radius is a small fraction of the final radius. Check if the assumption of no shell crossing is locally
       ! broken. If the gradient of the heating term is less than that of the gravitational potential term then it is likely that
       ! no root exists. In this case shell crossing is likely to be occurring. Simply return a value of zero, which places the
       ! root at the current radius.
       !
       ! The test is made at the final radius to which this trial shell itself is mapped, and not at the requested final
       ! radius. The test assumes that the energy relation is satisfied, which is true only at the root. Making it with the
       ! requested final radius at a trial radius far from the root can report shell crossing where there is none, and the
       ! zero returned is then accepted as a (spurious) root. This happens, for example, when the requested final radius lies
       ! far beyond the outermost bound shell. A trial shell which is unbound (i.e. which is mapped to infinite radius) is not
       ! tested, as it lies outside of the root.
       radiusFinalInverse=+1.0d0/radiusInitial                                              &
            &             -2.0d0*energySpecific/gravitationalConstant_internal/massEnclosed
       if (radiusFinalInverse > 0.0d0) then
          if (.not.self_%noShellCrossingIsValid(radiusInitial,1.0d0/radiusFinalInverse)) then
             radiusInitialRoot=0.0d0
             return
          end if
       end if
    end if
    radiusInitialRoot=+energySpecific                 &
         &            +0.5d0                          &
         &            *gravitationalConstant_internal &
         &            *massEnclosed                   &
         &            *(                              &
         &              +1.0d0/radiusFinal_           &
         &              -1.0d0/radiusInitial          &
         &             )
    return
  end function radiusInitialRoot

  double precision function sphericalHeatedRadiusFinalDerivative(self,radiusInitial,radiusFinal,densityInitial,massEnclosed) result(radiusFinalDerivative)
    !!{RST
    Return the derivative, :math:`\mathrm{d}r^\prime/\mathrm{d}r`, of the final radius, :math:`r^\prime`, with respect to the initial
    radius, :math:`r`, found by differentiating the energy relation given in the class description. This is the inverse of the
    Jacobian of the mapping from final to initial radii. The density, :math:`\rho(r)`, and enclosed mass, :math:`M(r)`, of the
    unheated distribution at the initial radius are passed in, as callers have already computed them.
    !!}
    use :: Numerical_Constants_Math        , only : Pi
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class           (massDistributionSphericalHeated), intent(inout) :: self
    double precision                                 , intent(in   ) :: radiusInitial , radiusFinal , &
         &                                                              densityInitial, massEnclosed

    radiusFinalDerivative=+(                                                                                               &
         &                  +radiusFinal                                                                                   &
         &                  /radiusInitial                                                                                 &
         &                 )                                                                                           **2 &
         &                +2.0d0                                                                                           &
         &                *radiusFinal                                                                                 **2 &
         &                /gravitationalConstant_internal                                                                  &
         &                /massEnclosed                                                                                    &
         &                *(                                                                                               &
         &                  +self%massDistributionHeating_%specificEnergyGradient(radiusInitial,self%massDistribution_)    &
         &                  -4.0d0                                                                                         &
         &                  *Pi                                                                                            &
         &                  *radiusInitial                                                                             **2 &
         &                  *densityInitial                                                                                &
         &                  *self%massDistributionHeating_%specificEnergy        (radiusInitial,self%massDistribution_)    &
         &                  /massEnclosed                                                                                  &
         &                 )
    return
  end function sphericalHeatedRadiusFinalDerivative

  logical function sphericalHeatedNoShellCrossingIsValid(self,radiusInitial,radiusFinal) result(isValid)
    !!{RST
    Determines if the no shell crossing assumption is valid.
    !!}
    use :: Numerical_Constants_Math        , only : Pi
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    use :: Coordinates                     , only : coordinateSpherical           , assignment(=)
    implicit none
    class           (massDistributionSphericalHeated), intent(inout) :: self
    double precision                                 , intent(in   ) :: radiusInitial     , radiusFinal
    double precision                                                 :: massEnclosed
    type            (coordinateSpherical            )                :: coordinatesInitial

    coordinatesInitial=  [radiusInitial,0.0d0,0.0d0]
    massEnclosed      = +  self%massDistribution_                         %massEnclosedBySphere  (     radiusInitial                       )
    isValid           = +  self                  %massDistributionHeating_%specificEnergyGradient(     radiusInitial,self%massDistribution_) &
         &             >                                                                                                                     &
         &              +0.5d0                                                                                                               &
         &              *gravitationalConstant_internal                                                                                      &
         &              *(                                                                                                                   &
         &                +4.0d0                                                                                                             &
         &                *Pi                                                                                                                &
         &                *radiusInitial**2                                                                                                  &
         &                *self%massDistribution_%density                                        (coordinatesInitial                       ) &
         &                *(                                                                                                                 &
         &                  -1.0d0/radiusFinal                                                                                               &
         &                  +1.0d0/radiusInitial                                                                                             &
         &                 )                                                                                                                 &
         &                -massEnclosed                                                                                                      &
         &                /radiusInitial**2                                                                                                  &
         &               )
    return
  end function sphericalHeatedNoShellCrossingIsValid

  double precision function sphericalHeatedRadiusEnclosingMass(self,mass,massFractional) result(radius)
    !!{RST
    Computes the radius enclosing a given mass or mass fraction for heated spherical mass distributions.
    !!}
    use :: Galactic_Structure_Options      , only : radiusLarge
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class           (massDistributionSphericalHeated), intent(inout), target   :: self
    double precision                                 , intent(in   ), optional :: mass          , massFractional
    double precision                                                           :: radiusInitial
    double precision                                                           :: energySpecific, massEnclosed

    radiusInitial =self%massDistribution_       %radiusEnclosingMass(mass         ,     massFractional   )
    energySpecific=self%massDistributionHeating_%specificEnergy     (radiusInitial,self%massDistribution_)
    if (radiusInitial <= 0.0d0) then
       radius=+radiusLarge
    else       
       ! Find the mass enclosed within the initial radius. Where the enclosed mass was specified directly it is, by definition,
       ! that mass. Where instead a mass fraction was specified the `mass` argument is absent, so the enclosed mass must be
       ! computed from the initial radius.
       if (present(mass)) then
          massEnclosed=     mass
       else
          massEnclosed=self%massDistribution_%massEnclosedBySphere(radiusInitial)
       end if
       radius=+1.0d0                                                              &
            & /(                                                                  &
            &   +1.0d0/radiusInitial                                              &
            &   -2.0d0/gravitationalConstant_internal/massEnclosed*energySpecific &
            &  )
       ! If the radius found is negative, which means the initial shell has expanded to infinity, return the largest radius.
       if (radius < 0.0d0) radius=radiusLarge
    end if
    return
  end function sphericalHeatedRadiusEnclosingMass

  double precision function heatedPotentialSolverIntegrand(self,radius) result(integrand)
    !!{RST
    Integrand for generic dark matter profile Jeans equation. Here we do the integration with respect to the initial radius :math:`r_i`.

    .. math::

       \phi(r) &=& -\int_r^{r^{\mathrm{max}}} \frac{\mathrm{G} M(r)}{r^2} \mathrm{d} r \nonumber \\
       &=& -\int_{r_i}^{r_{i}^{\mathrm{max}}}\frac{\mathrm{G} M(r_i)}{r_i^2}\left(\frac{r_i}{r}\right)^2 \frac{\mathrm{d}r}{\mathrm{d}r_\mathrm{i}}  \mathrm{d} r_i.

    Here :math:`r` can be written as a function of :math:`r_i`

    .. math::

       r=\frac{1}{1/r_i-2\epsilon(r_i)/(\mathrm{G}M(r_i))},

    such that

    .. math::

       \frac{\mathrm{d}r}{\mathrm{d}r_i} = \left(\frac{r}{r_\mathrm{i}}\right)^2 + \frac{2 r^2}{\mathrm{G} M(r_\mathrm{i})} \left( \epsilon^\prime(r_\mathrm{i}) - \frac{4 \pi r_\mathrm{i}^2 \rho_\mathrm{i}(r_\mathrm{i}) \epsilon(r_\mathrm{i})}{M(r_\mathrm{i})} \right).
    !!}
    use :: Coordinates                     , only : coordinateSpherical           , assignment(=)
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class           (massDistributionSphericalHeated), intent(inout) :: self
    double precision                                 , intent(in   ) :: radius
    double precision                                                 :: radiusFinal   , massEnclosed          , &
         &                                                              energySpecific, energySpecificGradient, &
         &                                                              density       , jacobian
    type            (coordinateSpherical            )                :: coordinates

    ! An initial radius of zero corresponds to a final radius within which the profile is destroyed (see radiusInitial()). No mass
    ! remains there, so there is no contribution to the potential (which is constant within that region). Both limits of the
    ! integral over initial radius are zero for an interval lying wholly within that region, and the heating, and the radius
    ! transformation below, can not be evaluated at zero radius.
    if (radius <= 0.0d0) then
       integrand=0.0d0
       return
    end if
    massEnclosed          =+self%massDistribution_       %massEnclosedBySphere  (radius                       )
    energySpecific        =+self%massDistributionHeating_%specificEnergy        (radius,self%massDistribution_)
    energySpecificGradient=+self%massDistributionHeating_%specificEnergyGradient(radius,self%massDistribution_)
    radiusFinal           =+1.0d0                                                              &
         &                 /(                                                                  &
         &                   +1.0d0/radius                                                     &
         &                   -2.0d0*energySpecific/gravitationalConstant_internal/massEnclosed &
         &                  )
    if (radiusFinal > 0.0d0) then
       coordinates        =[radius,0.0d0,0.0d0]
       density            =+self%massDistribution_%density(coordinates)
       jacobian           =+(                                 &
               &             +radiusFinal                     &
               &             /radius                          &
               &            )                             **2 &
               &           +2.0d0                             &
               &           *radiusFinal                   **2 &
               &           /gravitationalConstant_internal    &
               &           /massEnclosed                      &
               &           *(                                 &
               &             +energySpecificGradient          &
               &             -4.0d0                           &
               &             *Pi                              &
               &             *radius                      **2 &
               &             *density                         &
               &             *energySpecific                  &
               &             /massEnclosed                    &
               &            )
       integrand          =-massEnclosed                      &
            &              / radius             **2           &
            &              *(radius/radiusFinal)**2           &
            &              *jacobian
    else
       integrand          =+0.0d0
    end if
    return
  end function heatedPotentialSolverIntegrand

  double precision function heatedPotentialSolverRadius(self,radius)
    !!{RST
    Return the radius variable used in computing the potential that corresponds to a given physical radius. Here we do the integration with respect to the initial radius, so return the initial radius.
    !!}
    implicit none
    class           (massDistributionSphericalHeated), intent(inout) :: self
    double precision                                 , intent(in   ) :: radius

    heatedPotentialSolverRadius=self%radiusInitial(radius)
    return
  end function heatedPotentialSolverRadius
