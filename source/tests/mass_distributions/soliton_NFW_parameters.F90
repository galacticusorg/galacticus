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
Contains a program which tests soliton-NFW mass distributions built from parameters.
!!}

program Test_Mass_Distributions_Soliton_NFW_Parameters
  !!{RST
  Tests :galacticus-class:`massDistributionSolitonNFW` and :galacticus-class:`massDistributionSolitonNFWHeated` mass
  distributions built from parameters:

  * a :galacticus-class:`massDistributionSolitonNFW` distribution can be built with its scale radius given either directly or
    by virial radius and concentration (each of these parameters being optional), and both give the same mass profile;
  * when the ``dimensionless`` parameter is not given, neither distribution is dimensionless (as documented), so that their
    gravitational quantities include :math:`\mathrm{G}`;
  * the descriptor of the :galacticus-class:`massDistributionSolitonNFW` distribution records its
    ``toleranceRelativePotential``, and a distribution rebuilt from that descriptor has the same tolerance (as recorded in its
    own descriptor) and mass profile.
  !!}
  use :: Display           , only : displayVerbositySet   , verbosityLevelStandard
  use :: Error             , only : Error_Handler_Register
  use :: Events_Hooks      , only : eventsHooksInitialize
  use :: Input_Parameters  , only : inputParameters
  use :: ISO_Varying_String, only : var_str
  use :: Mass_Distributions, only : massDistributionClass , massDistributionSolitonNFW, massDistributionSolitonNFWHeated
  use :: Unit_Tests        , only : Assert                , Unit_Tests_Begin_Group    , Unit_Tests_End_Group            , Unit_Tests_Finish
  implicit none
  type            (inputParameters      )                          :: parameters                                       , parametersCase          , &
       &                                                              descriptor                                       , descriptorDistribution
  class           (massDistributionClass), pointer                 :: massDistribution_                                , massDistributionRebuilt_, &
       &                                                              massDistributionVirial_
  double precision                       , dimension(3), parameter :: radii                     =[1.0d-4,3.0d-4,1.0d-2]
  double precision                                                 :: toleranceRelativePotential
  integer                                                          :: i

  call displayVerbositySet   (verbosityLevelStandard)
  call Error_Handler_Register(                      )
  call eventsHooksInitialize (                      )
  call Unit_Tests_Begin_Group("Soliton-NFW mass distributions built from parameters")
  parameters=inputParameters(var_str('testSuite/parameters/massDistributionSolitonNFWParameters.xml'))
  ! Soliton-NFW distribution.
  call Unit_Tests_Begin_Group("solitonNFW")
  parametersCase=parameters%subParameters('solitonNFW',requireValue=.false.)
  !![
  <objectBuilder class="massDistribution" name="massDistribution_" source="parametersCase"/>
  !!]
  select type (massDistribution_)
  type is (massDistributionSolitonNFW)
     call Assert('class is solitonNFW',.true. ,.true.)
  class default
     call Assert('class is solitonNFW',.false.,.true.)
  end select
  call Assert('not dimensionless by default',massDistribution_%isDimensionless(),.false.)
  descriptor=inputParameters()
  call massDistribution_%descriptor(descriptor,includeClass=.true.)
  descriptorDistribution=descriptor%subParameters('massDistribution')
  call Assert('descriptor records toleranceRelativePotential',descriptorDistribution%isPresent('toleranceRelativePotential'),.true.)
  if (descriptorDistribution%isPresent('toleranceRelativePotential')) then
     call descriptorDistribution%value('toleranceRelativePotential',toleranceRelativePotential)
     call Assert('descriptor toleranceRelativePotential',toleranceRelativePotential,1.0d-4,relTol=1.0d-9)
  end if
  !![
  <objectBuilder class="massDistribution" name="massDistributionRebuilt_" source="descriptor"/>
  !!]
  descriptor=inputParameters()
  call massDistributionRebuilt_%descriptor(descriptor,includeClass=.true.)
  descriptorDistribution=descriptor%subParameters('massDistribution')
  if (descriptorDistribution%isPresent('toleranceRelativePotential')) then
     call descriptorDistribution%value('toleranceRelativePotential',toleranceRelativePotential)
     call Assert('rebuilt toleranceRelativePotential',toleranceRelativePotential,1.0d-4,relTol=1.0d-9)
  else
     call Assert('rebuilt toleranceRelativePotential',.false.,.true.)
  end if
  do i=1,size(radii)
     call Assert('rebuilt mass profile',massDistributionRebuilt_%massEnclosedBySphere(radii(i)),massDistribution_%massEnclosedBySphere(radii(i)),relTol=1.0d-9)
  end do
  ! The same distribution, with its scale radius given by virial radius and concentration.
  parametersCase=parameters%subParameters('solitonNFWVirial',requireValue=.false.)
  !![
  <objectBuilder class="massDistribution" name="massDistributionVirial_" source="parametersCase"/>
  !!]
  do i=1,size(radii)
     call Assert('mass profile with scale radius from virial radius and concentration',massDistributionVirial_%massEnclosedBySphere(radii(i)),massDistribution_%massEnclosedBySphere(radii(i)),relTol=1.0d-9)
  end do
  !![
  <objectDestructor name="massDistribution_"       />
  <objectDestructor name="massDistributionRebuilt_"/>
  <objectDestructor name="massDistributionVirial_" />
  !!]
  call Unit_Tests_End_Group()
  ! Heated soliton-NFW distribution.
  call Unit_Tests_Begin_Group("solitonNFWHeated")
  parametersCase=parameters%subParameters('solitonNFWHeated',requireValue=.false.)
  !![
  <objectBuilder class="massDistribution" name="massDistribution_" source="parametersCase"/>
  !!]
  select type (massDistribution_)
  type is (massDistributionSolitonNFWHeated)
     call Assert('class is solitonNFWHeated',.true. ,.true.)
  class default
     call Assert('class is solitonNFWHeated',.false.,.true.)
  end select
  call Assert('not dimensionless by default',massDistribution_%isDimensionless(),.false.)
  !![
  <objectDestructor name="massDistribution_"/>
  !!]
  call Unit_Tests_End_Group()
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Test_Mass_Distributions_Soliton_NFW_Parameters
