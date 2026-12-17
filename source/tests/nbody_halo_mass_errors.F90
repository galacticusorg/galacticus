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
Contains a program which tests N-body halo mass error classes.
!!}

program Test_NBody_Halo_Mass_Errors
  !!{RST
  Tests that the descriptor of the :galacticus-class:`nbodyHaloMassErrorTrenti2010` class records the particle mass with which
  it was constructed, and so that two identically-constructed objects have the same hashed descriptor. Before the fix which
  accompanies this test, the particle mass was never stored, so the descriptor held an uninitialized value.
  !!}
  use :: Cosmology_Functions              , only : cosmologyFunctionsMatterLambda
  use :: Cosmology_Parameters             , only : cosmologyParametersSimple
  use :: Display                          , only : displayVerbositySet           , verbosityLevelStandard
  use :: Events_Hooks                     , only : eventsHooksInitialize
  use :: Input_Parameters                 , only : inputParameters
  use :: ISO_Varying_String               , only : varying_string                , char
  use :: Statistics_NBody_Halo_Mass_Errors, only : nbodyHaloMassErrorTrenti2010
  use :: Unit_Tests                       , only : Assert                        , Unit_Tests_Begin_Group, Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  type            (cosmologyParametersSimple     ), pointer   :: cosmologyParameters_
  type            (cosmologyFunctionsMatterLambda), pointer   :: cosmologyFunctions_
  type            (nbodyHaloMassErrorTrenti2010  ), pointer   :: nbodyHaloMassErrorA_        , nbodyHaloMassErrorB_
  type            (inputParameters               )            :: descriptor                  , descriptorMassError
  type            (varying_string                )            :: hashA                       , hashB
  double precision                                , parameter :: massParticleTarget  =1.234d8
  double precision                                            :: massParticle

  call displayVerbositySet  (verbosityLevelStandard)
  call eventsHooksInitialize(                      )
  call Unit_Tests_Begin_Group("N-body halo mass errors")
  allocate(cosmologyParameters_)
  allocate(cosmologyFunctions_ )
  allocate(nbodyHaloMassErrorA_)
  allocate(nbodyHaloMassErrorB_)
  !![
  <referenceConstruct object="cosmologyParameters_">
   <constructor>
    cosmologyParametersSimple     (                                                  &amp;
     &amp;                         OmegaMatter                = 0.30d0             , &amp;
     &amp;                         OmegaBaryon                = 0.04d0             , &amp;
     &amp;                         OmegaDarkEnergy            = 0.70d0             , &amp;
     &amp;                         temperatureCMB             = 2.78d0             , &amp;
     &amp;                         HubbleConstant             =70.00d0               &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctions_" >
   <constructor>
    cosmologyFunctionsMatterLambda(                                                  &amp;
     &amp;                         cosmologyParameters_       =cosmologyParameters_  &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="nbodyHaloMassErrorA_">
   <constructor>
    nbodyHaloMassErrorTrenti2010  (                                                  &amp;
     &amp;                         massParticle               =massParticleTarget  , &amp;
     &amp;                         correlationNormalization   =0.5d0               , &amp;
     &amp;                         correlationMassExponent    =1.0d0               , &amp;
     &amp;                         correlationRedshiftExponent=1.0d0               , &amp;
     &amp;                         cosmologyFunctions_        =cosmologyFunctions_   &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="nbodyHaloMassErrorB_">
   <constructor>
    nbodyHaloMassErrorTrenti2010  (                                                  &amp;
     &amp;                         massParticle               =massParticleTarget  , &amp;
     &amp;                         correlationNormalization   =0.5d0               , &amp;
     &amp;                         correlationMassExponent    =1.0d0               , &amp;
     &amp;                         correlationRedshiftExponent=1.0d0               , &amp;
     &amp;                         cosmologyFunctions_        =cosmologyFunctions_   &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  !!]
  ! The descriptor must record the particle mass given to the constructor.
  descriptor         =inputParameters()
  call nbodyHaloMassErrorA_%descriptor(descriptor)
  descriptorMassError=descriptor%subParameters('nbodyHaloMassError')
  call descriptorMassError%value('massParticle',massParticle)
  call Assert('Trenti2010: descriptor records the particle mass',massParticle,massParticleTarget,relTol=1.0d-9)
  ! Two identically-constructed objects must have the same hashed descriptor.
  hashA=nbodyHaloMassErrorA_%hashedDescriptor()
  hashB=nbodyHaloMassErrorB_%hashedDescriptor()
  call Assert('Trenti2010: identical objects have identical hashed descriptors',char(hashA),char(hashB))
  !![
  <objectDestructor name="nbodyHaloMassErrorA_"/>
  <objectDestructor name="nbodyHaloMassErrorB_"/>
  <objectDestructor name="cosmologyFunctions_" />
  <objectDestructor name="cosmologyParameters_"/>
  !!]
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish()
end program Test_NBody_Halo_Mass_Errors
