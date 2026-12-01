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
  Implementation of a composite mass distribution class.
  !!}
  
  !![
  <massDistribution name="massDistributionComposite" docformat="rst">
    <description>
    A mass distribution class formed by superposing multiple component mass distributions (e.g. dark matter halo, disk, bulge, black hole), returning the combined density, potential, and enclosed mass as the sum over all components.
    </description>
    <linkedList type="massDistributionList" variable="massDistributions" next="next" object="massDistribution_" objectType="massDistributionClass"/>
  </massDistribution>
  !!]

  ! Note: the massDistributionList node type is defined in the parent module (_class.F90), alongside
  ! the shared node free-list, so it can be used by the disk/spheroid getters and treeNode builder.

  type, public, extends(massDistributionClass) :: massDistributionComposite
     !!{RST
     A composite mass distribution class.
     !!}
     type   (massDistributionList                   ), pointer :: massDistributions => null()
     type   (enumerationMassDistributionSymmetryType)          :: symmetry_
     logical                                                   :: isSingleComponent          , isCollisionless
   contains
     !![
     <methods docformat="rst">
       <method method="initialize" description="Initialize the mass distribution after construction."   />
       <method method="subset"     description="Return a subset of a composite mass distribution."      />
       <method method="describe"   description="Display a description of a composite mass distribution."/>
     </methods>
     !!]
     final     ::                                            compositeDestructor
     procedure :: initialize                              => compositeInitialize
     procedure :: subset                                  => compositeSubset
     procedure :: describe                                => compositeDescribe
     procedure :: matches                                 => compositeMatches
     procedure :: symmetry                                => compositeSymmetry
     procedure :: assumeMonotonicDecreasingSurfaceDensity => compositeAssumeMonotonicDecreasingSurfaceDensity
     procedure :: isSphericallySymmetric                  => compositeIsSphericallySymmetric
     procedure :: isDimensionless                         => compositeIsDimensionless
     procedure :: massTotal                               => compositeMassTotal
     procedure :: acceleration                            => compositeAcceleration
     procedure :: tidalTensor                             => compositeTidalTensor
     procedure :: density                                 => compositeDensity
     procedure :: surfaceDensity                          => compositeSurfaceDensity
     procedure :: densityGradientRadial                   => compositeDensityGradientRadial
     procedure :: densitySlopeLogarithmicCentral          => compositeDensitySlopeLogarithmicCentral
     procedure :: densityRadialMoment                     => compositeDensityRadialMoment
     procedure :: surfaceDensityRadialMoment              => compositeSurfaceDensityRadialMoment
     procedure :: densitySphericalAverage                 => compositeDensitySphericalAverage
     procedure :: densitySquareIntegral                   => compositeDensitySquareIntegral
     procedure :: potentialIsAnalytic                     => compositePotentialIsAnalytic
     procedure :: potential                               => compositePotential
     procedure :: potentialDifference                     => compositePotentialDifference
     procedure :: energy                                  => compositeEnergy
     procedure :: massEnclosedBySphere                    => compositeMassEnclosedBySphere
     procedure :: massEnclosedByCylinder                  => compositeMassEnclosedByCylinder
     procedure :: radiusEnclosingMass                     => compositeRadiusEnclosingMass
     procedure :: radiusCylindricalEnclosingMass          => compositeRadiusCylindricalEnclosingMass
     procedure :: radiusEnclosingDensity                  => compositeRadiusEnclosingDensity
     procedure :: radiusEnclosingSurfaceDensity           => compositeRadiusEnclosingSurfaceDensity
     procedure :: rotationCurve                           => compositeRotationCurve
     procedure :: rotationCurveGradient                   => compositeRotationCurveGradient
     procedure :: chandrasekharIntegral                   => compositeChandrasekharIntegral
     procedure :: positionSample                          => compositePositionSample
  end type massDistributionComposite

  interface massDistributionComposite
     !!{RST
     Constructors for the :galacticus-class:`massDistributionComposite` mass distribution class.
     !!}
     module procedure compositeConstructorParameters
     module procedure compositeConstructorInternal
  end interface massDistributionComposite

  ! The massDistributionList node free-list and its massDistributionListAcquire/Release helpers live
  ! in the parent module (_class.F90) so they can be shared with the disk/spheroid getters and the
  ! treeNodeMassDistribution builder; they are used below in compositeSubset and compositeDestructor.

contains

  function compositeConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`massDistributionComposite` mass distribution class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type   (massDistributionComposite)                :: self
    type   (inputParameters          ), intent(inout) :: parameters
    type   (massDistributionList     ), pointer       :: massDistribution_
    integer                                           :: i

    massDistribution_ => null()
    do i=1,parameters%copiesCount('massDistribution',zeroIfNotPresent=.true.)
       if (associated(massDistribution_)) then
          allocate(massDistribution_%next)
          massDistribution_ => massDistribution_%next
       else
          allocate(self%massDistributions)
          massDistribution_ => self             %massDistributions
       end if
       !![
       <objectBuilder class="massDistribution" name="massDistribution_%massDistribution_" source="parameters" copy="i" />
       !!]
    end do
    !![
    <inputParametersValidate source="parameters" multiParameters="massDistribution"/>
    !!]
    call self%initialize()
    return
  end function compositeConstructorParameters

  function compositeConstructorInternal(massDistributions) result(self)
    !!{RST
    Internal constructor for "composite" mass distribution class.
    !!}
    type(massDistributionComposite)                         :: self
    type(massDistributionList     ), pointer, intent(in   ) :: massDistributions
    type(massDistributionList     ), pointer                :: massDistribution_

    self             %massDistributions => massDistributions
    massDistribution_                   => massDistributions
    do while (associated(massDistribution_))
       !![
       <referenceCountIncrement owner="massDistribution_" object="massDistribution_"/>
       !!]
       massDistribution_ => massDistribution_%next
    end do
    call self%initialize()
    return
  end function compositeConstructorInternal

  subroutine compositeDestructor(self)
    !!{RST
    Destructor for composite mass distributions.
    !!}
    implicit none
    type(massDistributionComposite), intent(inout) :: self
    type(massDistributionList     ), pointer       :: massDistribution_, massDistributionNext

    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          massDistributionNext => massDistribution_%next
          !![
          <objectDestructor name="massDistribution_%massDistribution_"/>
          !!]
          call massDistributionListRelease(massDistribution_)
          massDistribution_ => massDistributionNext
       end do
    end if
    return
  end subroutine compositeDestructor

  subroutine compositeInitialize(self)
    !!{RST
    Initialize a composite mass distribution.
    !!}
    use :: ISO_Varying_String, only : char
    implicit none
    class           (massDistributionComposite              ), intent(inout) :: self
    type            (massDistributionList                   ), pointer       :: massDistribution_
    type            (enumerationMassDistributionSymmetryType)                :: symmetry_
    logical                                                                  :: firstComponent                     , haveKinematics
    double precision                                                         :: toleranceRelativeVelocityDispersion, toleranceRelativeVelocityDispersionMaximum
    
    ! Begin by assuming the highest degree of symmetry.
    self%symmetry_        =massDistributionSymmetrySpherical
    ! Begin by assuming a single component - unless there are no components at all, in which case the single-component shortcuts,
    ! which pass calls through to the first component, can not be used.
    self%isSingleComponent=associated(self%massDistributions)
    firstComponent        =.true.
    ! Begin by assuming a collisionless distribution.
    self%isCollisionless  =.true.
    haveKinematics        =.true.
    ! Examine each distribution.
    if (associated(self%massDistributions)) then
       massDistribution_                          => self%massDistributions
       toleranceRelativeVelocityDispersion        =  0.0d0
       toleranceRelativeVelocityDispersionMaximum =  0.0d0
       do while (associated(massDistribution_))
          ! Dimensionless mass distributions are not allowed.
          if (massDistribution_%massDistribution_%isDimensionless())                                                                                                                                             &
               & call Error_Report('dimensionless mass distribution (type: '//char(massDistribution_%massDistribution_%objectType())//') can not be part of a composite distribution'//{introspection:location})
          ! Determine the symmetry of the composite distribution.
          symmetry_=massDistribution_%massDistribution_%symmetry()
          select case (symmetry_%ID)
          case (massDistributionSymmetryNone       %ID)
             ! Distribution has no symmetry. Therefore, the composite distribution also has no symmetry.
             self%symmetry_=massDistributionSymmetryNone
          case (massDistributionSymmetryCylindrical%ID)
             ! Distribution has spherical symmetry. If the composite distribution so far is spherically symmetric, we can reduce
             ! the symmetry of the overall system to cylindrical.
             if (self%symmetry_ == massDistributionSymmetrySpherical)  &
                  & self%symmetry_=massDistributionSymmetryCylindrical
          case (massDistributionSymmetrySpherical  %ID)
             ! This is the highest symmetry possible - no need to change anything.
          case default
             call Error_Report('unknown symmetry'//{introspection:location})
          end select
          ! Record if we have multiple components.
          if (firstComponent) then
             firstComponent=.false.
          else
             self%isSingleComponent=.false.
          end if
          ! Check for collisional components.
          if (associated(massDistribution_%massDistribution_%kinematicsDistribution_)) then
             if (massDistribution_%massDistribution_%kinematicsDistribution_%isCollisional()) then
                self%isCollisionless=.false.
             else
                toleranceRelativeVelocityDispersion       =max(toleranceRelativeVelocityDispersion,massDistribution_%massDistribution_%kinematicsDistribution_%toleranceRelativeVelocityDispersion       )
                toleranceRelativeVelocityDispersionMaximum=max(toleranceRelativeVelocityDispersionMaximum,massDistribution_%massDistribution_%kinematicsDistribution_%toleranceRelativeVelocityDispersionMaximum)
             end if
          else
             haveKinematics=.false.
          end if
          ! Move to the next mass distribution.
          massDistribution_ => massDistribution_%next
       end do
       ! Establish a kinematics distribution.
       if (haveKinematics.and.self%isSingleComponent) then
          ! For a single component, simply use the kinematics distribution from that component
          call self%setKinematicsDistribution(self%massDistributions%massDistribution_%kinematicsDistribution_)
       else
          ! Construct a collisionless mass distribution. Note that we build a collisionless distribution here even if some
          ! component is collisional. A better approach might be to find a self-consistent solution for collisional components
          ! assuming hydrostatic equilibrium.
          allocate(kinematicsDistributionCollisionless :: self%kinematicsDistribution_)
          select type (kinematicsDistribution_ => self%kinematicsDistribution_)
          type is (kinematicsDistributionCollisionless)
             !![
             <referenceConstruct owner="self" object="kinematicsDistribution_" nameAssociated="kinematicsDistribution_" constructor="kinematicsDistributionCollisionless(toleranceRelativeVelocityDispersion,toleranceRelativeVelocityDispersionMaximum)"/>
             !!]
          end select
       end if
    end if
    return
  end subroutine compositeInitialize

  function compositeSymmetry(self) result(symmetry)
    !!{RST
    Return the symmetry of a composite mass distribution.
    !!}
    implicit none
    type (enumerationMassDistributionSymmetryType)                :: symmetry
    class(massDistributionComposite              ), intent(inout) :: self

    symmetry=self%symmetry_
    return
  end function compositeSymmetry

  logical function compositeIsSphericallySymmetric(self) result(isSphericallySymmetric)
    !!{RST
    Return true if the distribution is spherically symmetric.
    !!}
    implicit none
    class(massDistributionComposite), intent(inout) :: self

    isSphericallySymmetric=self%symmetry_ == massDistributionSymmetrySpherical
    return
  end function compositeIsSphericallySymmetric

  logical function compositeIsDimensionless(self)
    !!{RST
    Return the dimensionless nature of a composite mass distribution.
    !!}
    implicit none
    class(massDistributionComposite), intent(inout) :: self

    ! Composite distributions are never dimensionless.
    compositeIsDimensionless=.false.
    return
  end function compositeIsDimensionless

  logical function compositeAssumeMonotonicDecreasingSurfaceDensity(self) result(isSphericallySymmetric)
    !!{RST
    Return true if the surface density is monotonically decreasing.
    !!}
    implicit none
    class(massDistributionComposite), intent(inout) :: self
    type (massDistributionList     ), pointer       :: massDistribution_

    isSphericallySymmetric=.true.
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          ! If any of the components does not have a monotonically decreasing surface density, report that the total distribution
          ! also does not. This is overly conservative.
          if (.not.massDistribution_ %massDistribution_%assumeMonotonicDecreasingSurfaceDensity()) then
             isSphericallySymmetric=.false.
             exit
          end if
          massDistribution_ => massDistribution_%next
       end do
    end if
    return
  end function compositeAssumeMonotonicDecreasingSurfaceDensity

  logical function compositeMatches(self,componentType,massType)
    !!{RST
    Return the total mass of a composite mass distribution.
    !!}
    implicit none
    class(massDistributionComposite   ), intent(inout)           :: self
    type (enumerationComponentTypeType), intent(in   ), optional :: componentType
    type (enumerationMassTypeType     ), intent(in   ), optional :: massType
    type (massDistributionList        ), pointer                 :: massDistribution_
    !![
    <optionalArgument name="componentType" defaultsTo="componentTypeAll"/>
    <optionalArgument name="massType"      defaultsTo="massTypeAll"     />
    !!]

    ! Assume no match by default.
    compositeMatches=.false.
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          ! If any component matches, report that as a match.
          if (massDistribution_ %massDistribution_%matches(componentType,massType)) then
             compositeMatches=.true.
             exit
          end if
          massDistribution_ => massDistribution_%next
       end do
    end if
    return
  end function compositeMatches

  subroutine compositeDescribe(self)
    !!{RST
    Display a description of a composite mass distribution.
    !!}
    use :: Display, only : displayMessage, displayIndent, displayUnindent
    implicit none
    class(massDistributionComposite), intent(inout) :: self
    type (massDistributionList     ), pointer       :: massDistribution_
    
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          select type (massDistribution__ => massDistribution_ %massDistribution_)
          class is (massDistributionComposite)
             call displayIndent (massDistribution_%massDistribution_%objectType())
             call massDistribution__%describe()
             call displayUnindent("")
          class default
             call displayMessage(massDistribution_%massDistribution_%objectType())
          end select
          massDistribution_ => massDistribution_%next
       end do
    end if
    return
  end subroutine compositeDescribe
  
  function compositeSubset(self,componentType,massType) result(subset)
    !!{RST
    Return the subset of the composite distribution that matches.
    !!}
    implicit none
    class(massDistributionClass       ), pointer                 :: subset
    class(massDistributionComposite   ), intent(inout)           :: self
    type (enumerationComponentTypeType), intent(in   ), optional :: componentType
    type (enumerationMassTypeType     ), intent(in   ), optional :: massType
    class(massDistributionClass       ), pointer                 :: massDistribution___
    type (massDistributionList        ), pointer                 :: subsetHead         , subsetNext    , &
         &                                                          compositesHead     , compositesNext, &
         &                                                          massDistribution_
    integer                                                      :: countComponents    , countMembers
    logical                                                      :: allWhole
    !![
    <optionalArgument name="componentType" defaultsTo="componentTypeAll"/>
    <optionalArgument name="massType"      defaultsTo="massTypeAll"     />
    !!]

    subset => null()
    if (associated(self%massDistributions)) then
       subsetHead        => null()
       subsetNext        => null()
       compositesHead    => null()
       massDistribution_ => self%massDistributions
       countComponents   =  0
       countMembers      =  0
       allWhole          =  .true.
       do while (associated(massDistribution_))
          countMembers=countMembers+1
          select type (massDistribution__ => massDistribution_ %massDistribution_)
          class is (massDistributionComposite)
             massDistribution___ => massDistribution__%subset(componentType_,massType_)
             if (associated(massDistribution___)) then
                ! A composite member is included "whole" only if its subset returned the member
                ! itself; a partial sub-composite means the result differs from "self".
                if (.not.associated(massDistribution___,massDistribution_%massDistribution_)) allWhole=.false.
                countComponents=countComponents+1
                if (associated(subsetHead)) then
                   subsetNext%next => massDistributionListAcquire()
                   subsetNext      => subsetNext%next
                else
                   subsetHead      => massDistributionListAcquire()
                   subsetNext      => subsetHead
                end if
                subsetNext%massDistribution_ => massDistribution___
                if (associated(compositesHead)) then
                   compositesNext%next => massDistributionListAcquire()
                   compositesNext      => compositesNext%next
                else
                   compositesHead      => massDistributionListAcquire()
                   compositesNext      => compositesHead
                end if
                compositesNext%massDistribution_ => massDistribution___
             else
                ! A composite member matched nothing, so the subset cannot equal "self".
                allWhole=.false.
             end if
          class default
             if (massDistribution__%matches(componentType,massType)) then
                countComponents=countComponents+1
                if (associated(subsetHead)) then
                   subsetNext%next => massDistributionListAcquire()
                   subsetNext => subsetNext%next
                else
                   subsetHead => massDistributionListAcquire()
                   subsetNext => subsetHead
                end if
                subsetNext%massDistribution_ => massDistribution__
             else
                ! A member did not match, so the subset cannot equal "self".
                allWhole=.false.
             end if
          end select
          massDistribution_ => massDistribution_%next
       end do
       if (associated(subsetHead)) then
          if (countComponents == countMembers .and. countMembers > 1 .and. allWhole) then
             ! Every member matched and was included whole, so the subset is identical to "self":
             ! return "self" directly and recycle the temporary list we built, instead of
             ! constructing a duplicate composite.
             do while (associated(subsetHead))
                subsetNext => subsetHead%next
                call massDistributionListRelease(subsetHead)
                subsetHead => subsetNext
             end do
             call compositeSelfAcquire(self,subset)
          else if (countComponents == 1) then
             !![
	     <referenceAcquire target="subset" source="subsetHead%massDistribution_"/>
	     !!]
             call massDistributionListRelease(subsetHead)
          else
             allocate(massDistributionComposite :: subset)
             select type(subset)
             type is (massDistributionComposite)
                !![
		<referenceConstruct object="subset" constructor="massDistributionComposite(subsetHead)"/>
                !!]
             end select
          end if
       end if
       do while (associated(compositesHead))
          compositesNext => compositesHead%next
          !![
	  <objectDestructor name="compositesHead%massDistribution_" nullify="no"/>
	  !!]
          call massDistributionListRelease(compositesHead)
          compositesHead => compositesNext
       end do
    end if
    return
  end function compositeSubset

  subroutine compositeSelfAcquire(self,self_)
    !!{RST
    Return a counted reference to self (used by ``compositeSubset`` when the
    requested subset is identical to the whole composite). A submodule-local equivalent of the
    module-level selfAcquire, declared here so it is linkable from this submodule.
    !!}
    implicit none
    class(massDistributionComposite), intent(inout), target  :: self
    class(massDistributionClass    ),                pointer :: self_

    self_ => self
    call self_%referenceCountIncrement()
    return
  end subroutine compositeSelfAcquire

  double precision function compositeMassTotal(self)
    !!{RST
    Return the total mass of a composite mass distribution.
    !!}
    implicit none
    class(massDistributionComposite), intent(inout) :: self
    type (massDistributionList     ), pointer       :: massDistribution_

    compositeMassTotal=0.0d0
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositeMassTotal =  +compositeMassTotal                               &
               &                +massDistribution_ %massDistribution_%massTotal()
          massDistribution_  =>  massDistribution_ %next
       end do
    end if
    return
  end function compositeMassTotal

  double precision function compositeDensity(self,coordinates)
    !!{RST
    Return the density at the specified ``coordinates`` in a composite mass distribution.
    !!}
    implicit none
    class(massDistributionComposite), intent(inout) :: self
    class(coordinate               ), intent(in   ) :: coordinates
    type (massDistributionList     ), pointer       :: massDistribution_

    compositeDensity=0.0d0
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositeDensity  =  +compositeDensity                                          &
               &               +massDistribution_ %massDistribution_%density(coordinates)          
          massDistribution_ =>  massDistribution_ %next
       end do
    end if
    return
  end function compositeDensity

  double precision function compositeDensitySphericalAverage(self,radius)
    !!{RST
    Return the spherically-averaged density at the specified ``radius`` in a composite mass distribution.
    !!}
    implicit none
    class           (massDistributionComposite), intent(inout) :: self
    double precision                           , intent(in   ) :: radius
    type            (massDistributionList     ), pointer       :: massDistribution_

    compositeDensitySphericalAverage=0.0d0
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositeDensitySphericalAverage  =  +compositeDensitySphericalAverage                                                   &
               &                               +massDistribution_               %massDistribution_%densitySphericalAverage(radius)          
          massDistribution_                 =>  massDistribution_               %next
       end do
    end if
    return
  end function compositeDensitySphericalAverage

  double precision function compositeDensitySquareIntegral(self,radiusMinimum,radiusMaximum,isInfinite)
    !!{RST
    Return the integral of the square of the density within the given radial interval.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (massDistributionComposite), intent(inout)           :: self
    double precision                           , intent(in   ), optional :: radiusMinimum, radiusMaximum
    logical                                    , intent(  out), optional :: isInfinite

    if (self%isSingleComponent) then
       compositeDensitySquareIntegral=self%massDistributions%massDistribution_%densitySquareIntegral(radiusMinimum,radiusMaximum)
    else
       compositeDensitySquareIntegral=0.0d0
       call Error_Report('support for ∫ dr ρ²(r) of multiple components is not implemented'//{introspection:location})
    end if
    return
  end function compositeDensitySquareIntegral

  double precision function compositeSurfaceDensity(self,coordinates)
    !!{RST
    Return the surface density at the specified ``coordinates`` in a composite mass distribution.
    !!}
    use :: Coordinates, only : coordinate
    implicit none
    class(massDistributionComposite), intent(inout) :: self
    class(coordinate               ), intent(in   ) :: coordinates
    type (massDistributionList     ), pointer       :: massDistribution_


    compositeSurfaceDensity=0.0d0
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositeSurfaceDensity  =  +compositeSurfaceDensity                                          &
               &                      +massDistribution_ %massDistribution_%surfaceDensity(coordinates)          
          massDistribution_        =>  massDistribution_ %next
       end do
    end if
    return
  end function compositeSurfaceDensity

  double precision function compositeDensityGradientRadial(self,coordinates,logarithmic)
    !!{RST
    Return the radial density gradient at the specified ``coordinates`` in a composite mass distribution.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (massDistributionComposite), intent(inout), target   :: self
    class           (coordinate               ), intent(in   )           :: coordinates
    logical                                    , intent(in   ), optional :: logarithmic
    type            (massDistributionList     ), pointer                 :: massDistribution_
    double precision                                                     :: density
    !![
    <optionalArgument name="logarithmic" defaultsTo=".false."/>
    !!]
    
    if (self%isSingleComponent) then
       compositeDensityGradientRadial=self%massDistributions%massDistribution_%densityGradientRadial(coordinates,logarithmic)
    else
       compositeDensityGradientRadial=0.0d0
       if (associated(self%massDistributions)) then
          massDistribution_ => self%massDistributions
          do while (associated(massDistribution_))
             compositeDensityGradientRadial  =  +compositeDensityGradientRadial                                                                          &
                  &                             +massDistribution_             %massDistribution_%densityGradientRadial(coordinates,logarithmic=.false.)
             massDistribution_               =>  massDistribution_             %next
          end do
          if (logarithmic_) then
             density=self%density(coordinates)
             if (density <= 0.0d0) then
                if (compositeDensityGradientRadial /= 0.0d0) call Error_Report('non-zero gradient, but zero density'//{introspection:location})
             else
                compositeDensityGradientRadial=+compositeDensityGradientRadial              &
                     &                         *coordinates                   %rSpherical() &
                     &                         /                               density
             end if
          end if
       end if
    end if
    return
  end function compositeDensityGradientRadial

  double precision function compositeDensitySlopeLogarithmicCentral(self) result(slope)
    !!{RST
    Return the central logarithmic slope of the density profile in a composite mass distribution. Since the density of the
    composite is the sum of the densities of its components, the steepest---that is, the most negative---central slope of any
    component determines that of the composite. An unknown slope in any component therefore renders that of the composite
    unknown too, which the minimum gives automatically since the unknown sentinel is the most negative representable value.
    !!}
    implicit none
    class(massDistributionComposite   ), intent(inout) :: self
    type (massDistributionList        ), pointer       :: massDistribution_

    slope=+0.0d0
    if (associated(self%massDistributions)) then
       slope             =  +huge(0.0d0)
       massDistribution_ =>  self%massDistributions
       do while (associated(massDistribution_))
          slope             =  min(                                                                          &
               &                   +                 slope                                                 , &
               &                   +massDistribution_%massDistribution_%densitySlopeLogarithmicCentral()     &
               &                  )
          massDistribution_ =>  massDistribution_%next
       end do
    end if
    return
  end function compositeDensitySlopeLogarithmicCentral

  double precision function compositeDensityRadialMoment(self,moment,radiusMinimum,radiusMaximum,isInfinite)
    !!{RST
    Return the given radial density moment in a composite mass distribution.
    !!}
    implicit none
    class           (massDistributionComposite), intent(inout)           :: self
    double precision                           , intent(in   )           :: moment
    double precision                           , intent(in   ), optional :: radiusMinimum    , radiusMaximum
    logical                                    , intent(  out), optional :: isInfinite
    type            (massDistributionList     ), pointer                 :: massDistribution_

    compositeDensityRadialMoment=0.0d0
    if (present(isInfinite)) isInfinite=.false.
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositeDensityRadialMoment =  +compositeDensityRadialMoment                                                                                      &
               &                          +massDistribution_           %massDistribution_%densityRadialMoment(moment,radiusMinimum,radiusMaximum,isInfinite)
          if (present(isInfinite)) then
             if (isInfinite) return
          end if
          massDistribution_            =>  massDistribution_           %next
       end do
    end if
    return
  end function compositeDensityRadialMoment

  double precision function compositeSurfaceDensityRadialMoment(self,moment,radiusMinimum,radiusMaximum,isInfinite)
    !!{RST
    Return the given radial surface density moment in a composite mass distribution.
    !!}
    implicit none
    class           (massDistributionComposite), intent(inout)           :: self
    double precision                           , intent(in   )           :: moment
    double precision                           , intent(in   ), optional :: radiusMinimum    , radiusMaximum
    logical                                    , intent(  out), optional :: isInfinite
    type            (massDistributionList     ), pointer                 :: massDistribution_

    compositeSurfaceDensityRadialMoment=0.0d0
    if (present(isInfinite)) isInfinite=.false.
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositeSurfaceDensityRadialMoment =  +compositeSurfaceDensityRadialMoment                                                                                             &
               &                                 +massDistribution_                  %massDistribution_%surfaceDensityRadialMoment(moment,radiusMinimum,radiusMaximum,isInfinite)
          if (present(isInfinite)) then
             if (isInfinite) return
          end if
          massDistribution_                   =>  massDistribution_                  %next
       end do
    end if
    return
  end function compositeSurfaceDensityRadialMoment

  double precision function compositeMassEnclosedBySphere(self,radius)
    !!{RST
    Computes the mass enclosed within a sphere in a composite mass distribution.
    !!}
    implicit none
    class           (massDistributionComposite), intent(inout), target   :: self
    double precision                           , intent(in   )           :: radius
    type            (massDistributionList     )               , pointer  :: massDistribution_

    compositeMassEnclosedBySphere=0.0d0
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositeMassEnclosedBySphere =  +compositeMassEnclosedBySphere                                     &
               &                           +massDistribution_ %massDistribution_%massEnclosedBySphere(radius)
          massDistribution_             =>  massDistribution_ %next
       end do
    end if
    return
  end function compositeMassEnclosedBySphere

  double precision function compositeMassEnclosedByCylinder(self,radius) result(mass)
    !!{RST
    Computes the mass enclosed within a cylinder in a composite mass distribution.
    !!}
    implicit none
    class           (massDistributionComposite), intent(inout), target   :: self
    double precision                           , intent(in   )           :: radius
    type            (massDistributionList     )               , pointer  :: massDistribution_

    mass=0.0d0
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          mass              =  +mass                                                               &
               &               +massDistribution_%massDistribution_%massEnclosedByCylinder(radius)
          massDistribution_ =>  massDistribution_%next
       end do
    end if
    return
  end function compositeMassEnclosedByCylinder

  double precision function compositeRadiusEnclosingMass(self,mass,massFractional) result(radius)
    !!{RST
    Computes the radius enclosing a given mass or mass fraction for composite mass distributions.
    !!}    
    implicit none
    class           (massDistributionComposite), intent(inout), target   :: self
    double precision                           , intent(in   ), optional :: mass, massFractional

    if (self%isSingleComponent) then
       radius=self%massDistributions%massDistribution_%radiusEnclosingMass         (mass,massFractional)
    else
       radius=self                                    %radiusEnclosingMassNumerical(mass,massFractional)
    end if
    return
  end function compositeRadiusEnclosingMass

  double precision function compositeRadiusCylindricalEnclosingMass(self,mass,massFractional) result(radius)
    !!{RST
    Computes the cylindrical radius enclosing a given mass or mass fraction for composite mass distributions.
    !!}    
    implicit none
    class           (massDistributionComposite), intent(inout), target   :: self
    double precision                           , intent(in   ), optional :: mass, massFractional

    if (self%isSingleComponent) then
       radius=self%massDistributions%massDistribution_%radiusCylindricalEnclosingMass         (mass,massFractional)
    else
       radius=self                                    %radiusCylindricalEnclosingMassNumerical(mass,massFractional)
    end if
    return
  end function compositeRadiusCylindricalEnclosingMass

  double precision function compositeRadiusEnclosingDensity(self,density,radiusGuess) result(radius)
    !!{RST
    Computes the radius enclosing a given mean density for composite mass distributions.
    !!}    
    implicit none
    class           (massDistributionComposite), intent(inout), target   :: self
    double precision                           , intent(in   )           :: density
    double precision                           , intent(in   ), optional :: radiusGuess

    if (self%isSingleComponent) then
       radius=self%massDistributions%massDistribution_%radiusEnclosingDensity         (density,radiusGuess)
    else
       radius=self                                    %radiusEnclosingDensityNumerical(density,radiusGuess)
    end if
    return
  end function compositeRadiusEnclosingDensity
  
  double precision function compositeRadiusEnclosingSurfaceDensity(self,densitySurface,radiusGuess) result(radius)
    !!{RST
    Computes the radius enclosing a given surface density for composite mass distributions.
    !!}    
    implicit none
    class           (massDistributionComposite), intent(inout), target   :: self
    double precision                           , intent(in   )           :: densitySurface
    double precision                           , intent(in   ), optional :: radiusGuess

    if (self%isSingleComponent) then
       radius=self%massDistributions%massDistribution_%radiusEnclosingSurfaceDensity         (densitySurface,radiusGuess)
    else
       radius=self                                    %radiusEnclosingSurfaceDensityNumerical(densitySurface,radiusGuess)
    end if
    return
  end function compositeRadiusEnclosingSurfaceDensity
  
  double precision function compositeRotationCurve(self,radius)
    !!{RST
    Return the rotation curve for a composite mass distribution.
    !!}
    implicit none
    class           (massDistributionComposite), intent(inout) :: self
    double precision                           , intent(in   ) :: radius
    type            (massDistributionList     ), pointer       :: massDistribution_
    
    compositeRotationCurve=0.0d0
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositeRotationCurve =  +compositeRotationCurve                                        &
               &                    +massDistribution_ %massDistribution_%rotationCurve(radius)**2
          massDistribution_      =>  massDistribution_ %next
       end do
       compositeRotationCurve=sqrt(compositeRotationCurve)
    end if
    return
  end function compositeRotationCurve

  double precision function compositeRotationCurveGradient(self,radius)
    !!{RST
    Return the gradient of the rotation curve for a composite mass distribution.
    !!}
    implicit none
    class           (massDistributionComposite), intent(inout) :: self
    double precision                           , intent(in   ) :: radius
    type            (massDistributionList     ), pointer       :: massDistribution_
    
    compositeRotationCurveGradient=0.0d0
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositeRotationCurveGradient =  +compositeRotationCurveGradient                                                 &
               &                            +massDistribution_             %massDistribution_%rotationCurveGradient(radius)
          massDistribution_              =>  massDistribution_             %next
       end do
    end if
    return
  end function compositeRotationCurveGradient

  function compositeAcceleration(self,coordinates)
    !!{RST
    Computes the gravitational acceleration at ``coordinates`` for a composite mass distribution.
    !!}
    use :: Coordinates, only : coordinateCartesian, assignment(=)
    implicit none
    type            (coordinateCartesian      )                 :: compositeAcceleration
    class           (massDistributionComposite), intent(inout)  :: self
    class           (coordinate               ), intent(in   )  :: coordinates
    type            (massDistributionList     ), pointer        :: massDistribution_
    double precision                           , dimension(3  ) :: accelerationArray    , accelerationComponent

    accelerationArray=[0.0d0,0.0d0,0.0d0]
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          accelerationComponent =   massDistribution_%massDistribution_%acceleration(coordinates)
          accelerationArray     =  +accelerationArray                                             &
               &                   +accelerationComponent
          massDistribution_     =>  massDistribution_%next
       end do
    end if
    compositeAcceleration=accelerationArray
    return
  end function compositeAcceleration

  function compositeTidalTensor(self,coordinates)
    !!{RST
    Computes the gravitational tidal tensor at ``coordinates`` for exponential disk mass distributions.
    !!}
    implicit none
    type (tensorRank2Dimension3Symmetric)                :: compositeTidalTensor
    class(massDistributionComposite     ), intent(inout) :: self
    class(coordinate                    ), intent(in   ) :: coordinates
    type (massDistributionList          ), pointer       :: massDistribution_

    compositeTidalTensor=tensorRank2Dimension3Symmetric()
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositeTidalTensor  =  +compositeTidalTensor                                            &
               &                   +massDistribution_   %massDistribution_%tidalTensor(coordinates)
          massDistribution_     =>  massDistribution_   %next
       end do
    end if
    return
  end function compositeTidalTensor
  
  logical function compositePotentialIsAnalytic(self) result(isAnalytic)
    !!{RST
    Specify whether the potential has an analytic form.
    !!}
    implicit none
    class(massDistributionComposite), intent(inout) :: self

    isAnalytic=.false.
    return
  end function compositePotentialIsAnalytic

  double precision function compositePotential(self,coordinates,status)
    !!{RST
    Return the gravitational potential for a composite mass distribution.
    !!}
    use :: Galactic_Structure_Options, only : structureErrorCodeSuccess
    implicit none
    class(massDistributionComposite        ), intent(inout), target   :: self
    class(coordinate                       ), intent(in   )           :: coordinates
    type (enumerationStructureErrorCodeType), intent(  out), optional :: status
    type (massDistributionList             ), pointer                 :: massDistribution_

    if (present(status)) status=structureErrorCodeSuccess
    compositePotential=0.0d0
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          compositePotential  =  +compositePotential                                                 &
               &                 +massDistribution_ %massDistribution_%potential(coordinates,status)
          if (present(status).and.status /= structureErrorCodeSuccess) return
          massDistribution_   =>  massDistribution_ %next
       end do
    end if
    return
  end function compositePotential

  double precision function compositePotentialDifference(self,coordinates1,coordinates2,status) result(potential)
    !!{RST
    Return the gravitational potential for a composite mass distribution.
    !!}
    use :: Galactic_Structure_Options, only : structureErrorCodeSuccess
    implicit none
    class(massDistributionComposite        ), intent(inout), target   :: self
    class(coordinate                       ), intent(in   )           :: coordinates1     , coordinates2
    type (enumerationStructureErrorCodeType), intent(  out), optional :: status
    type (massDistributionList             ), pointer                 :: massDistribution_

    if (present(status)) status=structureErrorCodeSuccess
    potential=0.0d0
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          potential=+potential                                                                                 &
               &    +massDistribution_%massDistribution_%potentialDifference(coordinates1,coordinates2,status)
          if (present(status).and.status /= structureErrorCodeSuccess) return
          massDistribution_ => massDistribution_%next
       end do
    end if
    return
  end function compositePotentialDifference

  double precision function compositeEnergy(self,radiusOuter,massDistributionEmbedding) result(energy)
    !!{RST
    Compute the energy of the mass distribution.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (massDistributionComposite), intent(inout), target  :: self
    double precision                           , intent(in   )          :: radiusOuter
    class           (massDistributionClass    ), intent(inout), target  :: massDistributionEmbedding
    class           (massDistributionClass    )               , pointer :: self_

    self_ => self
    if (.not.associated(self%massDistributions)) then
       ! An empty distribution has no mass, and so no energy.
       energy=0.0d0
    else if (self%isSingleComponent .and. associated(self_,massDistributionEmbedding)) then
       energy=self%massDistributions%massDistribution_%energy(radiusOuter,self%massDistributions%massDistribution_)
    else
       energy=0.0d0
       call Error_Report('support for energy of multiple components is not implemented'//{introspection:location})
    end if
    return
  end function compositeEnergy
  
  function compositeChandrasekharIntegral(self,massDistributionEmbedding,massDistributionPerturber,massPerturber,coordinates,velocity,logarithmCoulomb,dynamicalFrictionGaseous_,componentsEmbedded)
    !!{RST
    Compute the Chandrasekhar integral at the specified ``coordinates`` in a composite mass distribution. The integral is summed
    over components. If ``componentsEmbedded`` is true, the velocity distribution of each component is computed in the potential
    of ``massDistributionEmbedding``, in which its particles are in equilibrium. Otherwise (the default), each component is
    treated as self-gravitating.
    !!}
    use :: Coordinates, only : coordinateCartesian, assignment(=)
    implicit none
    type            (coordinateCartesian          )                          :: compositeChandrasekharIntegral
    class           (massDistributionComposite    ), intent(inout)           :: self
    class           (massDistributionClass        ), intent(inout)           :: massDistributionEmbedding     , massDistributionPerturber
    double precision                               , intent(in   )           :: massPerturber                 , logarithmCoulomb
    class           (coordinate                   ), intent(in   )           :: coordinates
    type            (coordinateCartesian          ), intent(in   )           :: velocity
    class           (dynamicalFrictionGaseousClass), intent(inout)           :: dynamicalFrictionGaseous_
    logical                                        , intent(in   ), optional :: componentsEmbedded
    type            (massDistributionList         ), pointer                 :: massDistribution_
    double precision                               , dimension(3)            :: integralArray                 , integralComponent
    !![
    <optionalArgument name="componentsEmbedded" defaultsTo=".false."/>
    !!]

    integralArray=[0.0d0,0.0d0,0.0d0]
    if (associated(self%massDistributions)) then
       massDistribution_ => self%massDistributions
       do while (associated(massDistribution_))
          if (componentsEmbedded_) then
             integralComponent=massDistribution_%massDistribution_%chandrasekharIntegral(massDistributionEmbedding                  ,massDistributionPerturber,massPerturber,coordinates,velocity,logarithmCoulomb,dynamicalFrictionGaseous_)
          else
             integralComponent=massDistribution_%massDistribution_%chandrasekharIntegral(massDistribution_        %massDistribution_,massDistributionPerturber,massPerturber,coordinates,velocity,logarithmCoulomb,dynamicalFrictionGaseous_)
          end if
          integralArray     = +integralArray+integralComponent
          massDistribution_ => massDistribution_%next
       end do
    end if
    compositeChandrasekharIntegral=integralArray
    return
  end function compositeChandrasekharIntegral

  function compositePositionSample(self,randomNumberGenerator_)
    !!{RST
    Sample a position from a composite distribution.
    !!}
    use :: Coordinates, only : coordinateCartesian, assignment(=)
    implicit none
    type            (coordinateCartesian       )                :: compositePositionSample
    class           (massDistributionComposite ), intent(inout) :: self
    class           (randomNumberGeneratorClass), intent(inout) :: randomNumberGenerator_
    type            (massDistributionList      ), pointer       :: massDistribution_
    double precision                                            :: massCumulative

    compositePositionSample=[0.0d0,0.0d0,0.0d0]
    if (associated(self%massDistributions)) then
       massCumulative    =  +self                  %massTotal    () &
            &               *randomNumberGenerator_%uniformSample()
       massDistribution_ =>  self%massDistributions
       do while (associated(massDistribution_))
          massCumulative=+                                    massCumulative   &
               &         -massDistribution_%massDistribution_%massTotal     ()
          if (massCumulative <= 0.0d0) then
             compositePositionSample=massDistribution_%massDistribution_%positionSample(randomNumberGenerator_)
             return
          end if
          massDistribution_ => massDistribution_%next
       end do
    end if
    return
  end function compositePositionSample
