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
Implements a decaying dark matter particle class.
!!}

  !![
  <darkMatterParticle name="darkMatterParticleDecayingDarkMatter" docformat="rst">
   <description>
   Provides a decaying dark matter particle candidate in which the parent particle decays to a lighter daughter particle plus radiation. The particle is characterized by its ``[lifetime]`` in Gyr, the ``[massSplitting]`` between parent and daughter, and the ``[velocityKick]`` imparted to the daughter particle upon decay.
   </description>
  </darkMatterParticle>
  !!]
  type, extends(darkMatterParticleClass) :: darkMatterParticleDecayingDarkMatter
     !!{RST
     A decaying dark matter particle class.
     !!}
     private
     class           (darkMatterParticleClass), pointer :: darkMatterParticle_    => null()
     double precision                                   :: lifetime_                       , massSplitting_, &
          &                                                velocityKick_
     ! Record whether the decay was specified by its mass splitting (or by its velocity kick), so that the descriptor gives
     ! only the parameter that was specified.
     logical                                            :: massSplittingSpecified
   contains
     !![
     <methods docformat="rst">
       <method description="Return the lifetime of the dark matter particle." method="lifetime"     />
       <method description="Return the mass splitting of the decay."          method="massSplitting"/>
       <method description="Return the velocity kick imparted by the decay."  method="velocityKick" />
     </methods>
     !!]
     final     ::                  decayingDMDestructor
     procedure :: descriptor    => decayingDMDescriptor
     procedure :: mass          => decayingDMMass
     procedure :: lifetime      => decayingDMLifetime
     procedure :: massSplitting => decayingDMMassSplitting
     procedure :: velocityKick  => decayingDMVelocityKick
  end type darkMatterParticleDecayingDarkMatter

  interface darkMatterParticleDecayingDarkMatter
     !!{RST
     Constructors for the :galacticus-class:`darkMatterParticleDecayingDarkMatter` dark matter particle class.
     !!}
     module procedure decayingDMConstructorParameters
     module procedure decayingDMConstructorInternal
  end interface darkMatterParticleDecayingDarkMatter

contains

  function decayingDMConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`darkMatterParticleDecayingDarkMatter` dark matter particle class which takes a parameter set as input.
    !!}
    use :: Error           , only : Error_Report
    use :: Input_Parameters, only : inputParameters
    implicit none
    type            (darkMatterParticleDecayingDarkMatter)                :: self
    type            (inputParameters                     ), intent(inout) :: parameters
    class           (darkMatterParticleClass             ), pointer       :: darkMatterParticle_
    double precision                                                      :: lifetime           , massSplitting, &
         &                                                                   velocityKick

    !![
    <inputParameter docformat="rst">
      <name>lifetime</name>
      <source>parameters</source>
      <variable>lifetime</variable>
      <description>
      The mean lifetime (in Gyr) of the decaying dark matter particle before it decays into lighter daughter particles, controlling the timescale over which dark matter density is reduced by decay.
      </description>
    </inputParameter>
    !!]
    if      (parameters%isPresent('massSplitting')) then
       if (parameters%isPresent('velocityKick')) call Error_Report('specify [massSplitting] or [velocityKick], not both'//{introspection:location})
       !![
       <inputParameter docformat="rst">
	 <name>massSplitting</name>
	 <source>parameters</source>
	 <description>
	 The fractional mass splitting :math:`\epsilon = \Delta m / m` between the parent and daughter dark matter particles in the decay, used to compute the velocity kick imparted to the daughter particle.
	 </description>
       </inputParameter>
       !!]
    else if (parameters%isPresent('velocityKick' )) then
       !![
       <inputParameter docformat="rst">
	 <name>velocityKick</name>
	 <source>parameters</source>
	 <description>
	 The velocity kick (in km/s) imparted to the daughter dark matter particle when the parent decays, which heats and disrupts the dark matter distribution in halos over time.
	 </description>
       </inputParameter>
       !!]
    else
       call Error_Report('specify one of [massSplitting] and [velocityKick]'//{introspection:location})
    end if
    !![
    <objectBuilder class="darkMatterParticle"  name="darkMatterParticle_"  source="parameters"/>
    <conditionalCall>
      <call>self=darkMatterParticleDecayingDarkMatter(darkMatterParticle_,lifetime{conditions})</call>
      <argument name="massSplitting" value="massSplitting" parameterPresent="parameters"/>
      <argument name="velocityKick"  value="velocityKick"  parameterPresent="parameters"/>
    </conditionalCall>
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterParticle_" />
    !!]
    return
  end function decayingDMConstructorParameters

  function decayingDMConstructorInternal(darkMatterParticle_,lifetime,massSplitting,velocityKick) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`darkMatterParticleDecayingDarkMatter` dark matter particle class.
    !!}
    use :: Error                       , only : Error_Report
    use :: Numerical_Constants_Physical, only : speedLight
    use :: Numerical_Constants_Prefixes, only : kilo
    implicit none
    type            (darkMatterParticleDecayingDarkMatter)                          :: self
    class           (darkMatterParticleClass             ), intent(in   ), target   :: darkMatterParticle_
    double precision                                      , intent(in   )           :: lifetime
    double precision                                      , intent(in   ), optional :: massSplitting      , velocityKick
    !![
    <constructorAssign variables="*darkMatterParticle_"/>
    !!]

    if (.not.lifetime > 0.0d0) call Error_Report('`lifetime` must be positive'//{introspection:location})
    self%lifetime_=lifetime
    if      (present(massSplitting)) then
       if (present(velocityKick)) call Error_Report('specify `massSplitting` or `velocityKick`, not both'//{introspection:location})
       self%massSplittingSpecified=.true.
       self%massSplitting_        =+massSplitting
       self%velocityKick_         =+massSplitting &
            &                      *speedLight    &
            &                      /kilo
    else if (present(velocityKick )) then
       self%massSplittingSpecified=.false.
       self%velocityKick_         =+velocityKick
       self%massSplitting_        =+velocityKick  &
            &                      *kilo          &
            &                      /speedLight
    else
       call Error_Report('specify one of `massSplitting` and `velocityKick`'//{introspection:location})
    end if
    if (.not.(self%massSplitting_ >= 0.0d0 .and. self%massSplitting_ < 1.0d0)) &
         & call Error_Report('`massSplitting` must be in the range [0,1) (equivalently, `velocityKick` must be in the range [0,c))'//{introspection:location})
    return
  end function decayingDMConstructorInternal

  subroutine decayingDMDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`darkMatterParticleDecayingDarkMatter` dark matter particle class.
    !!}
    implicit none
    type(darkMatterParticleDecayingDarkMatter), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterParticle_"/>
    !!]
    return
  end subroutine decayingDMDestructor

  subroutine decayingDMDescriptor(self,descriptor,includeClass,includeFileModificationTimes,parameterName)
    !!{RST
    Return an input parameter list descriptor which could be used to recreate this object. Only the one of ``[massSplitting]``
    and ``[velocityKick]`` which was specified is described, as the constructor accepts only one of them.
    !!}
    use :: Input_Parameters, only : inputParameters, descriptorParameterName
    implicit none
    class    (darkMatterParticleDecayingDarkMatter), intent(inout)           :: self
    type     (inputParameters                     ), intent(inout)           :: descriptor
    logical                                        , intent(in   ), optional :: includeClass  , includeFileModificationTimes
    character(len=*                               ), intent(in   ), optional :: parameterName
    character(len=18                              )                          :: parameterLabel
    type     (inputParameters                     )                          :: parameters

    if (.not.present(includeClass).or.includeClass) call descriptor%addParameter(descriptorParameterName('darkMatterParticle',parameterName),'decayingDarkMatter')
    parameters=descriptor%subparameters(descriptorParameterName('darkMatterParticle',parameterName))
    write (parameterLabel,'(e17.10)') self%lifetime_
    call    parameters%addParameter('lifetime'     ,trim(adjustl(parameterLabel)))
    if (self%massSplittingSpecified) then
       write (parameterLabel,'(e17.10)') self%massSplitting_
       call parameters%addParameter('massSplitting',trim(adjustl(parameterLabel)))
    else
       write (parameterLabel,'(e17.10)') self%velocityKick_
       call parameters%addParameter('velocityKick' ,trim(adjustl(parameterLabel)))
    end if
    call self%darkMatterParticle_%descriptor(parameters,includeClass=.true.,includeFileModificationTimes=includeFileModificationTimes)
    return
  end subroutine decayingDMDescriptor

  double precision function decayingDMMass(self) result(mass)
    !!{RST
    Return the mass, in units of keV, of a decaying dark matter particle.
    !!}
    implicit none
    class(darkMatterParticleDecayingDarkMatter), intent(inout) :: self

    mass=self%darkMatterParticle_%mass()
    return
  end function decayingDMMass

  double precision function decayingDMLifetime(self) result(lifetime)
    !!{RST
    Return the lifetime, in units of Gyr, of a decaying dark matter particle.
    !!}
    implicit none
    class(darkMatterParticleDecayingDarkMatter), intent(inout) :: self

    lifetime=self%lifetime_
    return
  end function decayingDMLifetime

  double precision function decayingDMMassSplitting(self) result(massSplitting)
    !!{RST
    Return the mass splitting of a decaying dark matter particle.
    !!}
    implicit none
    class(darkMatterParticleDecayingDarkMatter), intent(inout) :: self

    massSplitting=self%massSplitting_
    return
  end function decayingDMMassSplitting

  double precision function decayingDMVelocityKick(self) result(velocityKick)
    !!{RST
    Return the velocity kick imparted by a decaying dark matter particle.
    !!}
    implicit none
    class(darkMatterParticleDecayingDarkMatter), intent(inout) :: self

    velocityKick=self%velocityKick_
    return
  end function decayingDMVelocityKick
