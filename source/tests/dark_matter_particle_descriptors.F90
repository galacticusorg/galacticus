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
Contains a program which tests that dark matter particle objects can be rebuilt from their descriptors.
!!}

program Test_Dark_Matter_Particle_Descriptors
  !!{RST
  Tests that the descriptors of the ``fuzzyDarkMatter`` and ``decayingDarkMatter`` dark matter particle classes describe the
  objects that produced them: the fuzzy dark matter mass is described in the units of its parameter (:math:`10^{-22}` eV), and
  a decaying dark matter particle is described by whichever one of its mass splitting and velocity kick was specified. Each
  object is rebuilt from its descriptor, and must have the same properties and descriptor as the original.
  !!}
  use :: Dark_Matter_Particles, only : darkMatterParticleClass, darkMatterParticleFuzzyDarkMatter, darkMatterParticleDecayingDarkMatter
  use :: Display              , only : displayVerbositySet    , verbosityLevelStandard
  use :: Error                , only : Error_Handler_Register
  use :: Events_Hooks         , only : eventsHooksInitialize
  use :: Input_Parameters     , only : inputParameters
  use :: ISO_Varying_String   , only : var_str                , varying_string                   , char                                , operator(==)
  use :: Unit_Tests           , only : Assert                 , Unit_Tests_Begin_Group           , Unit_Tests_End_Group                , Unit_Tests_Finish
  implicit none
  type            (inputParameters        )          :: parameters         , descriptor             , &
       &                                                descriptorRebuilt  , descriptorParticle
  class           (darkMatterParticleClass), pointer :: darkMatterParticle_, darkMatterParticleRebuilt_
  type            (varying_string         )          :: className
  double precision                                   :: mass
  integer                                            :: i

  call displayVerbositySet(verbosityLevelStandard)
  call Error_Handler_Register()
  call eventsHooksInitialize()
  parameters=inputParameters(var_str('testSuite/parameters/darkMatterParticleDescriptors.xml'))
  call Unit_Tests_Begin_Group("Dark matter particle descriptors")
  do i=1,parameters%copiesCount('darkMatterParticle')
     !![
     <objectBuilder class="darkMatterParticle" name="darkMatterParticle_" source="parameters" copy="i"/>
     !!]
     descriptor=inputParameters()
     call darkMatterParticle_%descriptor(descriptor,includeClass=.true.)
     call descriptor%value('darkMatterParticle',className)
     descriptorParticle=descriptor%subParameters('darkMatterParticle')
     select case (i)
     case (1)
        call Unit_Tests_Begin_Group(char(className))
        ! The mass must be described in units of 10^-22 eV, as given.
        call descriptorParticle%value('mass',mass)
        call Assert('mass described in units of 10^-22 eV',mass,2.0d0,relTol=1.0d-9)
     case (2,3)
        if (i == 2) then
           call Unit_Tests_Begin_Group(char(className)//' (mass splitting)')
        else
           call Unit_Tests_Begin_Group(char(className)//' (velocity kick)' )
        end if
        ! Only the parameter specified may be described, as the constructor accepts only one of them.
        call Assert('mass splitting described only if specified',descriptorParticle%isPresent('massSplitting'),i == 2)
        call Assert('velocity kick described only if specified' ,descriptorParticle%isPresent('velocityKick' ),i == 3)
     end select
     ! Rebuild the object from its descriptor, and check that it is unchanged.
     !![
     <objectBuilder class="darkMatterParticle" name="darkMatterParticleRebuilt_" source="descriptor"/>
     !!]
     call Assert('rebuilt object has the same mass',darkMatterParticleRebuilt_%mass(),darkMatterParticle_%mass(),relTol=1.0d-9)
     select type (darkMatterParticle_)
     class is (darkMatterParticleFuzzyDarkMatter)
        select type (darkMatterParticleRebuilt_)
        class is (darkMatterParticleFuzzyDarkMatter)
           call Assert('rebuilt object has the same density fraction',darkMatterParticleRebuilt_%densityFraction(),darkMatterParticle_%densityFraction(),relTol=1.0d-9)
        class default
           call Assert('rebuilt object is fuzzy dark matter',.false.,.true.)
        end select
     class is (darkMatterParticleDecayingDarkMatter)
        select type (darkMatterParticleRebuilt_)
        class is (darkMatterParticleDecayingDarkMatter)
           call Assert('rebuilt object has the same lifetime'      ,darkMatterParticleRebuilt_%lifetime     (),darkMatterParticle_%lifetime     (),relTol=1.0d-9)
           call Assert('rebuilt object has the same mass splitting',darkMatterParticleRebuilt_%massSplitting(),darkMatterParticle_%massSplitting(),relTol=1.0d-9)
           call Assert('rebuilt object has the same velocity kick' ,darkMatterParticleRebuilt_%velocityKick (),darkMatterParticle_%velocityKick (),relTol=1.0d-9)
        class default
           call Assert('rebuilt object is decaying dark matter',.false.,.true.)
        end select
     end select
     descriptorRebuilt=inputParameters()
     call darkMatterParticleRebuilt_%descriptor(descriptorRebuilt,includeClass=.true.)
     call Assert('rebuilt object has the same descriptor',char(descriptorRebuilt%serializeToString()),char(descriptor%serializeToString()))
     !![
     <objectDestructor name="darkMatterParticleRebuilt_"/>
     <objectDestructor name="darkMatterParticle_"       />
     !!]
     call Unit_Tests_End_Group()
  end do
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish()
end program Test_Dark_Matter_Particle_Descriptors
