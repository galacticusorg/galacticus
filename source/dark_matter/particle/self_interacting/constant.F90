!! Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
!!           2019, 2020, 2021, 2022, 2023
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

!+    Contributions to this file made by: Niusha Ahvazi

!!{RST
Contains a module which implements a self-interacting dark matter particle class.
!!}

  !![
  <darkMatterParticle name="darkMatterParticleSelfInteractingDarkMatterConstant" docformat="rst">
   <description>
   A self-interacting dark matter particle with a constant (velocity-independent) self-interaction cross section per unit mass,
   ``[crossSectionSelfInteraction]`` (in cm\ :math:`^2` g\ :math:`^{-1}`), and isotropic scattering. The total, momentum transfer,
   viscosity, and effective cross sections all return this value. The particle mass is that of the ``darkMatterParticle`` object
   which it wraps.
   </description>
  </darkMatterParticle>
  !!]
  type, extends(darkMatterParticleSelfInteractingDarkMatter) :: darkMatterParticleSelfInteractingDarkMatterConstant
     !!{RST
     A self-interacting dark matter particle class.
     !!}
     private
     class           (darkMatterParticleClass), pointer :: darkMatterParticle_          => null()
     double precision                                   :: crossSectionSelfInteraction_
   contains
     !![
     <methods docformat="rst">
       <method method="crossSectionSelfInteraction"                 description="Return the self-interaction cross section, :math:`\sigma`, of the dark matter particle in units of cm\ :math:`^2` g\ :math:`^{-1}`."                                                    />
       <method method="crossSectionSelfInteractionDifferential"     description="Return the differential self-interaction cross section, :math:`\mathrm{d}\sigma/\mathrm{d}\theta`, of the dark matter particle in units of cm\ :math:`^2` g\ :math:`^{-1}` rad\ :math:`^{-1}`." />
       <method method="crossSectionSelfInteractionMomentumTransfer" description="Return the momentum transfer self-interaction cross section, :math:`\sigma`, of the dark matter particle in units of cm\ :math:`^2` g\ :math:`^{-1}`."                                  />
       <method method="crossSectionSelfInteractionViscosity"        description="Return the viscosity self-interaction cross section, :math:`\sigma`, of the dark matter particle in units of cm\ :math:`^2` g\ :math:`^{-1}`."                                          />
     </methods>
     !!]
     final     ::                                                sidmConstantDestructor
     procedure :: mass                                        => sidmConstantMass
     procedure :: crossSectionSelfInteraction                 => sidmConstantCrossSectionSelfInteraction     
     procedure :: crossSectionSelfInteractionDifferential     => sidmConstantCrossSectionSelfInteractionDifferential
     procedure :: crossSectionSelfInteractionDifferentialCos  => sidmConstantCrossSectionSelfInteractionDifferentialCos
     procedure :: crossSectionSelfInteractionMomentumTransfer => sidmConstantCrossSectionMomentumTransfer
     procedure :: crossSectionSelfInteractionViscosity        => sidmConstantCrossSectionViscosity
     procedure :: crossSectionEffective                       => sidmConstantCrossSectionEffective
  end type darkMatterParticleSelfInteractingDarkMatterConstant

  interface darkMatterParticleSelfInteractingDarkMatterConstant
     !!{RST
     Constructors for the "``selfInteractingDarkMatterConstant``" dark matter particle class.
     !!}
     module procedure sidmConstantConstructorParameters
     module procedure sidmConstantConstructorInternal
  end interface darkMatterParticleSelfInteractingDarkMatterConstant

contains

  function sidmConstantConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the "``selfInteractingDarkMatterConstant``" dark matter particle class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (darkMatterParticleSelfInteractingDarkMatterConstant)                :: self
    type            (inputParameters                                    ), intent(inout) :: parameters
    class           (darkMatterParticleClass                            ), pointer       :: darkMatterParticle_
    double precision                                                                     :: crossSectionSelfInteraction

    !![
    <inputParameter docformat="rst">
      <name>crossSectionSelfInteraction</name>
      <source>parameters</source>
      <description>
      The self-interaction cross section in units of cm\ :math:`^2` g\ :math:`^{-1}`.
      </description>
    </inputParameter>
    <objectBuilder class="darkMatterParticle" name="darkMatterParticle_" source="parameters"/>
    !!]
    self=darkMatterParticleSelfInteractingDarkMatterConstant(crossSectionSelfInteraction,darkMatterParticle_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterParticle_" />
    !!]
    return
  end function sidmConstantConstructorParameters

  function sidmConstantConstructorInternal(crossSectionSelfInteraction,darkMatterParticle_) result(self)
    !!{RST
    Internal constructor for the "``selfInteractingDarkMatterConstant``" dark matter particle class.
    !!}
    implicit none
    type            (darkMatterParticleSelfInteractingDarkMatterConstant)                        :: self
    class           (darkMatterParticleClass                            ), intent(in   ), target :: darkMatterParticle_
    double precision                                                     , intent(in   )         :: crossSectionSelfInteraction
    !![
    <constructorAssign variables="*darkMatterParticle_"/>
    !!]

    self%crossSectionSelfInteraction_=crossSectionSelfInteraction
    return
  end function sidmConstantConstructorInternal

  subroutine sidmConstantDestructor(self)
    !!{RST
    Destructor for the ``selfInteractingDarkMatterConstant`` dark matter particle class.
    !!}
    implicit none
    type(darkMatterParticleSelfInteractingDarkMatterConstant), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterParticle_"/>
    !!]
    return
  end subroutine sidmConstantDestructor

  double precision function sidmConstantMass(self)
    !!{RST
    Return the mass, in units of keV, of a self-interacting dark matter particle.
    !!}
    implicit none
    class(darkMatterParticleSelfInteractingDarkMatterConstant), intent(inout) :: self

    sidmConstantMass=self%darkMatterParticle_%mass()
    return
  end function sidmConstantMass

  double precision function sidmConstantCrossSectionSelfInteraction(self,velocityRelative)
    !!{RST
    Return the self-interaction cross section, in units of cm\ :math:`^2` g\ :math:`^{-1}`, of a self-interacting dark matter particle.
    !!}
    implicit none
    class(darkMatterParticleSelfInteractingDarkMatterConstant), intent(inout) :: self
    double precision                                          , intent(in   ) :: velocityRelative

    sidmConstantCrossSectionSelfInteraction=self%crossSectionSelfInteraction_
    return
  end function sidmConstantCrossSectionSelfInteraction

  double precision function sidmConstantCrossSectionEffective(self,velocityMaximum)
    !!{RST
    Return the effective self-interaction cross section, in units of cm\ :math:`^2` g\ :math:`^{-1}`, of a self-interacting dark matter particle. For this constant cross-section model, this is just the usual cross-section.
    !!}
    implicit none
    class(darkMatterParticleSelfInteractingDarkMatterConstant), intent(inout) :: self
    double precision                                          , intent(in   ) :: velocityMaximum
    !$GLC attributes unused :: velocityMaximum

    sidmConstantCrossSectionEffective=self%crossSectionSelfInteraction_
    return
  end function sidmConstantCrossSectionEffective

  double precision function sidmConstantCrossSectionSelfInteractionDifferential(self,theta,velocityRelative)
    !!{RST
    Return the differential self-interaction cross section, :math:`\mathrm{d}\sigma/\mathrm{d}\theta`, in units of cm\ :math:`^2` g\ :math:`^{-1}` rad\ :math:`^{-1}`, of a self-interacting dark matter particle.
    !!}
    implicit none
    class           (darkMatterParticleSelfInteractingDarkMatterConstant), intent(inout) :: self
    double precision                                                     , intent(in   ) :: velocityRelative
    double precision                                                     , intent(in   ) :: theta

    ! Currently isotropic scattering is assumed.
    sidmConstantCrossSectionSelfInteractionDifferential=+self%crossSectionSelfInteraction(velocityRelative) &
         &                                              *0.5d0                                              &
         &                                              *sin(theta)
    return
  end function sidmConstantCrossSectionSelfInteractionDifferential

  double precision function sidmConstantCrossSectionSelfInteractionDifferentialCos(self,cosTheta,velocityRelative)
    !!{RST
    Return the differential self-interaction cross section, :math:`\mathrm{d}\sigma/\mathrm{d}\cos\theta`, as a function of :math:`\cos\theta`, in units of cm\ :math:`^2` g\ :math:`^{-1}`, of a self-interacting dark matter particle.
    !!}
    implicit none
    class(darkMatterParticleSelfInteractingDarkMatterConstant), intent(inout) :: self
    double precision                                          , intent(in   ) :: velocityRelative, cosTheta

    ! Currently isotropic scattering is assumed.
    sidmConstantCrossSectionSelfInteractionDifferentialCos=+self%crossSectionSelfInteraction_ &
         &                                                 *0.5d0
    return
  end function sidmConstantCrossSectionSelfInteractionDifferentialCos

  double precision function sidmConstantCrossSectionMomentumTransfer(self,velocityRelative)
    !!{RST
    Return the momentum transfer self-interaction cross section, in units of cm\ :math:`^2` g\ :math:`^{-1}`, of a self-interacting dark matter particle.
    !!}
    implicit none
    class(darkMatterParticleSelfInteractingDarkMatterConstant), intent(inout) :: self
    double precision                                          , intent(in   ) :: velocityRelative

    sidmConstantCrossSectionMomentumTransfer=self%crossSectionSelfInteraction_
    return
  end function sidmConstantCrossSectionMomentumTransfer

  double precision function sidmConstantCrossSectionViscosity(self,velocityRelative)
    !!{RST
    Return the viscosity self-interaction cross section, in units of cm\ :math:`^2` g\ :math:`^{-1}`, of a self-interacting dark matter particle.
    !!}
    implicit none
    class(darkMatterParticleSelfInteractingDarkMatterConstant), intent(inout) :: self
    double precision                                          , intent(in   ) :: velocityRelative

    sidmConstantCrossSectionViscosity=self%crossSectionSelfInteraction_
    return
  end function sidmConstantCrossSectionViscosity
