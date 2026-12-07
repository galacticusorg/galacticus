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
Contains a program which tests the potential difference of decorated mass distributions which fall through to the undecorated
distribution.
!!}

program Test_Mass_Distributions_Decorator_Fall_Through
  !!{RST
  Tests that, in a decorated spherical mass distribution which falls through to the undecorated distribution for quantities which
  have no analytic solution (here a :galacticus-class:`massDistributionSphericalHeated` with ``[nonAnalyticSolver]``\ :math:`=`\
  ``fallThrough``), the potential difference between two points is consistent with the potential at those points. The
  undecorated distribution, a :galacticus-class:`massDistributionCoredNFW`, has no analytic potential. The heated distribution
  computes its own (heated) enclosed mass even when falling through, so a potential difference found by integrating the
  acceleration would be that of the heated distribution, while its potential is that of the undecorated distribution.
  !!}
  use :: Coordinates                     , only : coordinateSpherical                         , assignment(=)
  use :: Display                         , only : displayVerbositySet                         , verbosityLevelStandard
  use :: Error                           , only : Error_Handler_Register
  use :: Events_Hooks                    , only : eventsHooksInitialize
  use :: IO_HDF5                         , only : ioHDF5AccessInitialize
  use :: Mass_Distributions              , only : massDistributionCoredNFW                    , massDistributionHeatingTidal, massDistributionSphericalHeated, nonAnalyticSolversFallThrough, &
       &                                          kinematicsDistributionCollisionlessTabulated
  use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
  use :: Unit_Tests                      , only : Assert                                      , Unit_Tests_Begin_Group      , Unit_Tests_End_Group           , Unit_Tests_Finish
  implicit none
  ! Properties of the undecorated distribution.
  double precision                                 , parameter                 :: radiusVirial             =0.25d0, radiusScale        =0.025d0, &
       &                                                                          massVirial               =1.0d12, radiusCore         =0.010d0
  ! The first order tidal heating, as a fraction of (V_vir/r_vir)², where V_vir is the virial velocity.
  double precision                                 , parameter                 :: fractionHeating          =0.1d00
  ! Pairs of radii, in units of the scale radius, between which the potential difference is tested.
  double precision                                 , parameter, dimension(3,2) :: radiiScaleFree           =reshape([0.3d0,1.0d0,3.0d0,10.0d0,3.0d0,1.0d0],[3,2])
  type            (massDistributionCoredNFW       ), pointer                   :: massDistributionCoredNFW_
  type            (kinematicsDistributionCollisionlessTabulated), pointer      :: kinematicsDistribution_
  type            (massDistributionHeatingTidal   ), pointer                   :: massDistributionHeating_
  type            (massDistributionSphericalHeated), pointer                   :: massDistributionHeated_
  type            (coordinateSpherical            )                            :: coordinates1                    , coordinates2
  double precision                                                             :: heatingNormalized               , potentialDifference        , &
       &                                                                          potentialDifferenceTarget
  integer                                                                      :: i
  character       (len=96                         )                            :: label

  call displayVerbositySet   (verbosityLevelStandard)
  call Error_Handler_Register(                      )
  call eventsHooksInitialize (                      )
  call ioHDF5AccessInitialize(                      )
  call Unit_Tests_Begin_Group("Decorated distributions falling through")
  allocate(massDistributionCoredNFW_)
  allocate(kinematicsDistribution_  )
  allocate(massDistributionHeating_ )
  allocate(massDistributionHeated_  )
  heatingNormalized=+fractionHeating                &
       &            *gravitationalConstant_internal &
       &            *massVirial                     &
       &            /radiusVirial**3
  !![
  <referenceConstruct object="massDistributionCoredNFW_" constructor="massDistributionCoredNFW(mass=massVirial,radiusVirial=radiusVirial,radiusScale=radiusScale,radiusCore=radiusCore,dimensionless=.false.,toleranceRelativePotential=1.0d-3)"/>
  <referenceConstruct object="kinematicsDistribution_"   constructor="kinematicsDistributionCollisionlessTabulated(toleranceRelativeVelocityDispersion=1.0d-3,toleranceRelativeVelocityDispersionMaximum=1.0d-3)"                               />
  <referenceConstruct object="massDistributionHeating_"  constructor="massDistributionHeatingTidal(heatingNormalized,0.0d0,0.0d0,0.0d0,0.0d0)"                                                                                                  />
  <referenceConstruct object="massDistributionHeated_"   constructor="massDistributionSphericalHeated(nonAnalyticSolversFallThrough,.false.,.false.,.false.,1.0d-3,1.0d-3,massDistributionCoredNFW_,massDistributionHeating_)"                  />
  !!]
  call massDistributionCoredNFW_%setKinematicsDistribution(kinematicsDistribution_)
  do i=1,size(radiiScaleFree,dim=1)
     coordinates1             =[radiiScaleFree(i,1)*radiusScale,0.0d0,0.0d0]
     coordinates2             =[radiiScaleFree(i,2)*radiusScale,0.0d0,0.0d0]
     potentialDifference      =+massDistributionHeated_%potentialDifference(coordinates1,coordinates2)
     potentialDifferenceTarget=+massDistributionHeated_%potential          (coordinates1             ) &
          &                    -massDistributionHeated_%potential          (             coordinates2)
     write (label,'(a,f4.1,a,f4.1,a)') 'potential difference between r/r_s = ',radiiScaleFree(i,1),' and ',radiiScaleFree(i,2),' is that of the potential'
     call Assert(trim(label),potentialDifference,potentialDifferenceTarget,relTol=1.0d-3)
  end do
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  !![
  <objectDestructor name="massDistributionHeated_"  />
  <objectDestructor name="massDistributionHeating_" />
  <objectDestructor name="massDistributionCoredNFW_"/>
  <objectDestructor name="kinematicsDistribution_"  />
  !!]
end program Test_Mass_Distributions_Decorator_Fall_Through
