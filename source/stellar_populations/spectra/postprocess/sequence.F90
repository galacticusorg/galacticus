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
Implements a stellar population spectra postprocessor class which applies a sequence of other postprocessors.
!!}

  type, public :: postprocessorList
     class(stellarPopulationSpectraPostprocessorClass), pointer :: postprocessor_ => null()
     type (postprocessorList                         ), pointer :: next           => null()
  end type postprocessorList

  !![
  <stellarPopulationSpectraPostprocessor name="stellarPopulationSpectraPostprocessorSequence" docformat="rst">
   <description>
   A stellar population spectra postprocessor class that applies a sequence of other postprocessors in order, computing the total multiplicative correction as the product of all individual postprocessor multipliers, allowing multiple physical effects (e.g., IGM absorption and dust) to be combined.
   </description>
   <linkedList type="postprocessorList" variable="postprocessors" next="next" object="postprocessor_" objectType="stellarPopulationSpectraPostprocessorClass"/>
  </stellarPopulationSpectraPostprocessor>
  !!]
  type, extends(stellarPopulationSpectraPostprocessorClass) :: stellarPopulationSpectraPostprocessorSequence
     !!{RST
     A sequence stellar population spectra postprocessor class.
     !!}
     private
     type(postprocessorList), pointer :: postprocessors => null()
   contains
     final     ::                           sequenceDestructor
     procedure :: multiplier             => sequenceMultiplier
     procedure :: ageRange               => sequenceAgeRange
     procedure :: ageWindowIsSharp       => sequenceAgeWindowIsSharp
     procedure :: isRedshiftDependent    => sequenceIsRedshiftDependent
     procedure :: isAgeDependent         => sequenceIsAgeDependent
     procedure :: isMetallicityDependent => sequenceIsMetallicityDependent
     procedure :: isAlphaToIronDependent => sequenceIsAlphaToIronDependent
     procedure :: isSeparable            => sequenceIsSeparable
     procedure :: multiplierAge          => sequenceMultiplierAge
     procedure :: multiplierRedshift     => sequenceMultiplierRedshift
     procedure :: hiiRegionDustCoupling  => sequenceHIIRegionDustCoupling
  end type stellarPopulationSpectraPostprocessorSequence

  interface stellarPopulationSpectraPostprocessorSequence
     !!{RST
     Constructors for the :galacticus-class:`stellarPopulationSpectraPostprocessorSequence` stellar population spectra postprocessor class.
     !!}
     module procedure sequenceConstructorParameters
     module procedure sequenceConstructorInternal
  end interface stellarPopulationSpectraPostprocessorSequence

contains

  function sequenceConstructorParameters(parameters) result (self)
    !!{RST
    Constructor for the :galacticus-class:`stellarPopulationSpectraPostprocessorSequence` stellar population spectra postprocessor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type   (stellarPopulationSpectraPostprocessorSequence)                :: self
    type   (inputParameters                              ), intent(inout) :: parameters
    type   (postprocessorList                            ), pointer       :: postprocessor_
    integer                                                               :: i

    self     %postprocessors => null()
    postprocessor_           => null()
    do i=1,parameters%copiesCount('stellarPopulationSpectraPostprocessor',zeroIfNotPresent=.true.)
       if (associated(postprocessor_)) then
          allocate(postprocessor_%next)
          postprocessor_ => postprocessor_%next
       else
          allocate(self%postprocessors)
          postprocessor_ => self%postprocessors
       end if
       !![
       <objectBuilder class="stellarPopulationSpectraPostprocessor" name="postprocessor_%postprocessor_" source="parameters" copy="i" />
       !!]
    end do
    !![
    <inputParametersValidate source="parameters" multiParameters="stellarPopulationSpectraPostprocessor"/>
    !!]
    return
  end function sequenceConstructorParameters

  function sequenceConstructorInternal(postprocessors) result (self)
    !!{RST
    Internal constructor for the sequence stellar population spectra postprocessor class.
    !!}
    implicit none
    type(stellarPopulationSpectraPostprocessorSequence)                        :: self
    type(postprocessorList                            ), target, intent(in   ) :: postprocessors
    type(postprocessorList                            ), pointer               :: postprocessor_

    self          %postprocessors => postprocessors
    postprocessor_                => postprocessors
    do while (associated(postprocessor_))
       !![
       <referenceCountIncrement owner="postprocessor_" object="postprocessor_"/>
       !!]
       postprocessor_ => postprocessor_%next
    end do
    return
  end function sequenceConstructorInternal

  subroutine sequenceDestructor(self)
    !!{RST
    Destructor for the sequence stellar population spectra postprocessor class.
    !!}
    implicit none
    type(stellarPopulationSpectraPostprocessorSequence), intent(inout) :: self
    type(postprocessorList                            ), pointer       :: postprocessor_, postprocessorNext

    if (associated(self%postprocessors)) then
       postprocessor_ => self%postprocessors
       do while (associated(postprocessor_))
          postprocessorNext => postprocessor_%next
          !![
          <objectDestructor name="postprocessor_%postprocessor_"/>
          !!]
          deallocate(postprocessor_)
          postprocessor_ => postprocessorNext
       end do
    end if
    return
  end subroutine sequenceDestructor

  double precision function sequenceMultiplier(self,wavelength,age,metallicity,redshift,alphaToIron)
    !!{RST
    Implement an sequence stellar population spectra postprocessor.
    !!}
    implicit none
    class           (stellarPopulationSpectraPostprocessorSequence), intent(inout)           :: self
    double precision                                               , intent(in   )           :: age           , metallicity, &
         &                                                                                      redshift      , wavelength
    double precision                                               , intent(in   ), optional :: alphaToIron
    type            (postprocessorList                            ), pointer                 :: postprocessor_

    sequenceMultiplier =  1.0d0
    postprocessor_     => self%postprocessors
    do while (associated(postprocessor_))
       sequenceMultiplier =  +sequenceMultiplier                                                                                    &
            &                *postprocessor_%postprocessor_%multiplier(wavelength,age,metallicity,redshift,alphaToIron=alphaToIron)
       postprocessor_     =>  postprocessor_%next
    end do
    return
  end function sequenceMultiplier

  logical function sequenceIsRedshiftDependent(self) result(isRedshiftDependent)
    !!{RST
    Return true if the postprocessor is redshift dependent.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorSequence), intent(inout) :: self
    type(postprocessorList                             ), pointer       :: postprocessor_

    isRedshiftDependent =  .false.
    postprocessor_      => self%postprocessors
    do while (associated(postprocessor_))
       if (postprocessor_%postprocessor_%isRedshiftDependent()) then
          isRedshiftDependent=.true.
          return
       end if
       postprocessor_ => postprocessor_%next
    end do
    return
  end function sequenceIsRedshiftDependent

  logical function sequenceIsAgeDependent(self) result(isAgeDependent)
    !!{RST
    Return true if any member of the sequence depends on the age of the stellar population.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorSequence), intent(inout) :: self
    type (postprocessorList                            ), pointer       :: postprocessor_

    isAgeDependent =  .false.
    postprocessor_ => self%postprocessors
    do while (associated(postprocessor_))
       if (postprocessor_%postprocessor_%isAgeDependent()) then
          isAgeDependent=.true.
          return
       end if
       postprocessor_ => postprocessor_%next
    end do
    return
  end function sequenceIsAgeDependent

  logical function sequenceIsMetallicityDependent(self) result(isMetallicityDependent)
    !!{RST
    Return true if any member of the sequence depends on the metallicity of the stellar population.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorSequence), intent(inout) :: self
    type (postprocessorList                            ), pointer       :: postprocessor_

    isMetallicityDependent =  .false.
    postprocessor_         => self%postprocessors
    do while (associated(postprocessor_))
       if (postprocessor_%postprocessor_%isMetallicityDependent()) then
          isMetallicityDependent=.true.
          return
       end if
       postprocessor_ => postprocessor_%next
    end do
    return
  end function sequenceIsMetallicityDependent

  logical function sequenceIsAlphaToIronDependent(self) result(isAlphaToIronDependent)
    !!{RST
    Return true if any member of the sequence depends on the :math:`[\alpha/\mathrm{Fe}]` of the stellar population.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorSequence), intent(inout) :: self
    type (postprocessorList                            ), pointer       :: postprocessor_

    isAlphaToIronDependent =  .false.
    postprocessor_         => self%postprocessors
    do while (associated(postprocessor_))
       if (postprocessor_%postprocessor_%isAlphaToIronDependent()) then
          isAlphaToIronDependent=.true.
          return
       end if
       postprocessor_ => postprocessor_%next
    end do
    return
  end function sequenceIsAlphaToIronDependent

  logical function sequenceIsSeparable(self) result(isSeparable)
    !!{RST
    Return true if every member of the sequence is separable. The multiplier of the sequence is then the product of those of
    its members, each of which is the product of a redshift-independent and an age- and metallicity-independent factor, and so
    is itself such a product---even though the sequence as a whole may depend on age, metallicity, and redshift.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorSequence), intent(inout) :: self
    type (postprocessorList                            ), pointer       :: postprocessor_

    isSeparable    =  .true.
    postprocessor_ => self%postprocessors
    do while (associated(postprocessor_))
       if (.not.postprocessor_%postprocessor_%isSeparable()) then
          isSeparable=.false.
          return
       end if
       postprocessor_ => postprocessor_%next
    end do
    return
  end function sequenceIsSeparable

  double precision function sequenceMultiplierAge(self,wavelength,age,metallicity,alphaToIron) result(multiplier)
    !!{RST
    Return the redshift-independent factor of the multiplier of the sequence, which is the product of those of its members.
    !!}
    implicit none
    class           (stellarPopulationSpectraPostprocessorSequence), intent(inout)           :: self
    double precision                                               , intent(in   )           :: wavelength    , age, &
         &                                                                                      metallicity
    double precision                                               , intent(in   ), optional :: alphaToIron
    type            (postprocessorList                            ), pointer                 :: postprocessor_

    multiplier     =  1.0d0
    postprocessor_ => self%postprocessors
    do while (associated(postprocessor_))
       multiplier     =  +multiplier                                                                                      &
            &            *postprocessor_%postprocessor_%multiplierAge(wavelength,age,metallicity,alphaToIron=alphaToIron)
       postprocessor_ =>  postprocessor_%next
    end do
    return
  end function sequenceMultiplierAge

  double precision function sequenceMultiplierRedshift(self,wavelength,redshift) result(multiplier)
    !!{RST
    Return the age-, metallicity-, and :math:`[\alpha/\mathrm{Fe}]`-independent factor of the multiplier of the sequence, which is
    the product of those of its members.
    !!}
    implicit none
    class           (stellarPopulationSpectraPostprocessorSequence), intent(inout) :: self
    double precision                                               , intent(in   ) :: wavelength    , redshift
    type            (postprocessorList                            ), pointer       :: postprocessor_

    multiplier     =  1.0d0
    postprocessor_ => self%postprocessors
    do while (associated(postprocessor_))
       multiplier     =  +multiplier                                                            &
            &            *postprocessor_%postprocessor_%multiplierRedshift(wavelength,redshift)
       postprocessor_ =>  postprocessor_%next
    end do
    return
  end function sequenceMultiplierRedshift

  subroutine sequenceAgeRange(self,ageMinimum,ageMaximum)
    !!{RST
    Return the range of ages retained by a sequence of postprocessors, which is the *intersection* of the ranges
    retained by its members---the multiplier of a sequence being the product of those of its members, emission
    survives only if it survives every one.

    Because each member's range is a single interval, and the intersection of intervals is an interval, the result can
    never contain a gap. Members whose ranges do not overlap at all intersect to nothing, which is reported as an
    empty range: **on return, ``ageMaximum`` :math:`\le` ``ageMinimum`` means that no age survives the sequence, and
    consumers must test for this** rather than treating the result as a narrow but usable window. Such a sequence
    suppresses all emission at every age, and is almost always a misconfiguration.
    !!}
    implicit none
    class           (stellarPopulationSpectraPostprocessorSequence), intent(inout) :: self
    double precision                                               , intent(  out) :: ageMinimum      , ageMaximum
    type            (postprocessorList                            ), pointer       :: postprocessor_
    double precision                                                               :: ageMinimumMember, ageMaximumMember

    ageMinimum     =  0.0d0
    ageMaximum     =  huge(0.0d0)
    postprocessor_ => self%postprocessors
    do while (associated(postprocessor_))
       call postprocessor_%postprocessor_%ageRange(ageMinimumMember,ageMaximumMember)
       ageMinimum     =  max(ageMinimum,ageMinimumMember)
       ageMaximum     =  min(ageMaximum,ageMaximumMember)
       postprocessor_ => postprocessor_%next
    end do
    ! An empty intersection retains nothing. Report it as a zero-width range rather than an inverted one, so that the
    ! test `ageMaximum <= ageMinimum` identifies the empty case whichever way it arose.
    if (ageMaximum < ageMinimum) ageMaximum=ageMinimum
    return
  end subroutine sequenceAgeRange

  logical function sequenceAgeWindowIsSharp(self) result(ageWindowIsSharp)
    !!{RST
    Return true only if every member of the sequence has a sharp age window.

    Sharpness composes: writing a sharp member's multiplier as :math:`c_i(\lambda,z)` within its window and zero
    outside, the product over members is :math:`\prod_i c_i(\lambda,z)` throughout the intersection---still
    independent of age---and zero outside it, since at least one factor vanishes there. Note that "sharp" means
    independent of age within the window, *not* equal to unity, so members with differing multipliers still compose to
    a sharp window; that is precisely why a wavelength-dependent but age-independent member such as
    :galacticus-class:`stellarPopulationSpectraPostprocessorInoue2014` cancels when two chains differing only in an
    age window are divided.

    The test is sufficient but not necessary, and so is conservative. A tapering member whose taper lies entirely
    outside the intersection contributes only its flat part, and the product is then sharp despite this method
    reporting otherwise---for example
    :galacticus-class:`stellarPopulationSpectraPostprocessorBirthCloudsLacey2016` combined with a
    :galacticus-class:`stellarPopulationSpectraPostprocessorRecent` whose limit is below one birth cloud lifetime.
    Erring this way causes a consumer to decline to split a luminosity it could in fact have split, rather than to
    split one it should not have.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorSequence), intent(inout) :: self
    type (postprocessorList                            ), pointer       :: postprocessor_

    ageWindowIsSharp =  .true.
    postprocessor_   => self%postprocessors
    do while (associated(postprocessor_))
       if (.not.postprocessor_%postprocessor_%ageWindowIsSharp()) then
          ageWindowIsSharp=.false.
          return
       end if
       postprocessor_ => postprocessor_%next
    end do
    return
  end function sequenceAgeWindowIsSharp

  function sequenceHIIRegionDustCoupling(self,timescale,descriptorExtinctionCurve) result(coupling)
    !!{RST
    Return how the members of the sequence account for absorption by dust within HII regions: coupled to birth clouds if any
    member is (with the properties of the first such member), otherwise uncoupled if any member includes such absorption,
    and otherwise not at all.
    !!}
    use :: Dust_Attenuation_Descriptors, only : enumerationHiiRegionDustCouplingType, hiiRegionDustCouplingNone, hiiRegionDustCouplingUncoupled, &
         &                                      hiiRegionDustCouplingCoupled
    use :: ISO_Varying_String          , only : assignment(=)
    implicit none
    type            (enumerationHiiRegionDustCouplingType         )                :: coupling
    class           (stellarPopulationSpectraPostprocessorSequence), intent(inout) :: self
    double precision                                               , intent(  out) :: timescale
    type            (varying_string                               ), intent(  out) :: descriptorExtinctionCurve
    type            (postprocessorList                            ), pointer       :: postprocessor_
    type            (enumerationHiiRegionDustCouplingType         )                :: couplingMember
    double precision                                                               :: timescaleMember
    type            (varying_string                               )                :: descriptorExtinctionCurveMember

    coupling                 =  hiiRegionDustCouplingNone
    timescale                =  0.0d0
    descriptorExtinctionCurve=  ''
    postprocessor_           => self%postprocessors
    do while (associated(postprocessor_))
       couplingMember=postprocessor_%postprocessor_%hiiRegionDustCoupling(timescaleMember,descriptorExtinctionCurveMember)
       if      (couplingMember == hiiRegionDustCouplingCoupled                                              ) then
          coupling                 =couplingMember
          timescale                =timescaleMember
          descriptorExtinctionCurve=descriptorExtinctionCurveMember
          return
       else if (couplingMember == hiiRegionDustCouplingUncoupled .and. coupling == hiiRegionDustCouplingNone) then
          coupling                 =couplingMember
       end if
       postprocessor_ => postprocessor_%next
    end do
    return
  end function sequenceHIIRegionDustCoupling
