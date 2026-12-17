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

!!{RST
Contains a program which tests the :cite:t:`jiang_fitting_2008` satellite merging timescale.
!!}

!+    Contributions to this file made by: Andrew Benson, Claude.

program Test_Satellite_Merging_Timescale_Jiang2008
  !!{RST
  Tests the :cite:t:`jiang_fitting_2008` satellite merging timescale against a direct evaluation of their equation 8 (the form
  of their fitting formula which includes the dependence on the radius, :math:`r_\mathrm{c}`, of the circular orbit with the same
  energy as the satellite's orbit) for an NFW host. The equivalent circular orbit radius is taken from
  ``Satellite_Orbit_Equivalent_Circular_Orbit_Radius`` (as used by the class), while the orbital circularity is computed from
  the analytic NFW rotation curve at that radius.
  !!}
  use :: Display                         , only : displayVerbositySet                             , verbosityLevelStandard
  use :: Error                           , only : Error_Handler_Register
  use :: Events_Hooks                    , only : eventsHooksInitialize
  use :: Dark_Matter_Halo_Scales         , only : darkMatterHaloScaleClass
  use :: Dark_Matter_Profiles_DMO        , only : darkMatterProfileDMOClass
  use :: Galacticus_Nodes                , only : nodeClassHierarchyFinalize                      , nodeClassHierarchyInitialize     , nodeComponentBasic                 , nodeComponentDarkMatterProfile, &
       &                                          treeNode
  use :: Input_Parameters                , only : inputParameters
  use :: ISO_Varying_String              , only : var_str
  use :: Kepler_Orbits                   , only : keplerOrbit
  use :: Node_Components                 , only : Node_Components_Initialize                      , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal                  , MpcPerKmPerSToGyr
  use :: Satellite_Merging_Timescales    , only : satelliteMergingTimescalesJiang2008
  use :: Satellite_Orbits                , only : Satellite_Orbit_Equivalent_Circular_Orbit_Radius
  use :: Unit_Tests                      , only : Assert                                          , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  ! The host halo, and the parameters of the Jiang et al. (2008) fit (their equation 8).
  double precision                                     , parameter :: massHost                    = 1.0d12, concentrationHost  =10.00d0, &
       &                                                              timeNode                    =13.8d00
  double precision                                     , parameter :: C                           = 0.43d0, a                  = 0.90d0, &
       &                                                              b                           = 0.47d0, d                  = 0.60d0
  ! Orbital configurations, starting at the virial radius: radial and tangential velocities (in units of the virial velocity),
  ! and satellite mass. These span circularities from near-radial to near-circular orbits, and equivalent circular orbit radii
  ! both inside and outside of the virial radius.
  integer                                              , parameter :: countVelocities             =4      , countMasses        =2
  double precision, dimension(countVelocities)         , parameter :: velocityRadialFractional    =[-1.10d0,-0.90d0,-0.60d0,-0.30d0], &
       &                                                              velocityTangentialFractional=[+0.15d0,+0.50d0,+0.80d0,+1.00d0]
  double precision, dimension(countMasses    )         , parameter :: massSatellite               =[1.0d10,1.0d11]
  class           (darkMatterHaloScaleClass           ), pointer   :: darkMatterHaloScale_
  class           (darkMatterProfileDMOClass          ), pointer   :: darkMatterProfileDMO_
  type            (satelliteMergingTimescalesJiang2008)            :: satelliteMergingTimescales_
  type            (treeNode                           ), pointer   :: nodeHost                            , nodeSatellite
  class           (nodeComponentBasic                 ), pointer   :: basicHost                           , basicSatellite
  class           (nodeComponentDarkMatterProfile     ), pointer   :: profileHost
  type            (inputParameters                    )            :: parameters
  type            (keplerOrbit                        )            :: orbit
  character       (len=128                            )            :: message
  integer                                                          :: iVelocity                           , iMass
  double precision                                                 :: radiusVirial                        , velocityVirial             , &
       &                                                              radiusCircular                      , radiusScaleFree            , &
       &                                                              velocityCircular                    , circularity                , &
       &                                                              massRatio                           , timeMergingReference       , &
       &                                                              timeMerging

  call displayVerbositySet              (verbosityLevelStandard)
  call Error_Handler_Register           (                      )
  parameters=inputParameters(var_str('testSuite/parameters/satelliteOrbitRates.xml'))
  call eventsHooksInitialize            (          )
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  call nodeClassHierarchyInitialize     (parameters)
  call Node_Components_Initialize       (parameters)
  call Node_Components_Thread_Initialize(parameters)
  !![
  <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
  <objectBuilder class="darkMatterProfileDMO" name="darkMatterProfileDMO_" source="parameters"/>
  !!]
  satelliteMergingTimescales_=satelliteMergingTimescalesJiang2008(1.0d0,0.0d0,darkMatterHaloScale_,darkMatterProfileDMO_)
  call Unit_Tests_Begin_Group("Jiang et al. (2008) satellite merging timescale")
  do iMass=1,countMasses
     ! Build a fresh host and satellite, with the satellite attached to its host.
     nodeHost       => treeNode                       (                 )
     nodeSatellite  => treeNode                       (                 )
     basicHost      => nodeHost     %basic            (autoCreate=.true.)
     profileHost    => nodeHost     %darkMatterProfile(autoCreate=.true.)
     basicSatellite => nodeSatellite%basic            (autoCreate=.true.)
     nodeHost     %firstSatellite => nodeSatellite
     nodeSatellite%parent         => nodeHost
     call basicHost     %massSet(massHost            )
     call basicHost     %timeSet(timeNode            )
     call basicSatellite%massSet(massSatellite(iMass))
     call basicSatellite%timeSet(timeNode            )
     radiusVirial  =darkMatterHaloScale_%radiusVirial  (nodeHost)
     velocityVirial=darkMatterHaloScale_%velocityVirial(nodeHost)
     call profileHost%scaleSet(radiusVirial/concentrationHost)
     ! The host mass includes the satellite, so the mass ratio excludes it.
     massRatio=massHost/massSatellite(iMass)-1.0d0
     do iVelocity=1,countVelocities
        orbit=keplerOrbit()
        call orbit%massesSet            (massSatellite(iMass),massHost                                              )
        call orbit%radiusSet            (                     radiusVirial                                          )
        call orbit%velocityRadialSet    (                     velocityRadialFractional    (iVelocity)*velocityVirial)
        call orbit%velocityTangentialSet(                     velocityTangentialFractional(iVelocity)*velocityVirial)
        timeMerging=satelliteMergingTimescales_%timeUntilMerging(nodeSatellite,orbit)
        ! Reference evaluation of Jiang et al. (2008) equation 8.
        radiusCircular      =Satellite_Orbit_Equivalent_Circular_Orbit_Radius(nodeHost,orbit,darkMatterHaloScale_,darkMatterProfileDMO_)
        radiusScaleFree     =concentrationHost*radiusCircular/radiusVirial
        velocityCircular    =sqrt(                                                                            &
             &                    +gravitationalConstant_internal                                             &
             &                    *massHost                                                                   &
             &                    *(log(1.0d0+radiusScaleFree  )-radiusScaleFree  /(1.0d0+radiusScaleFree  )) &
             &                    /(log(1.0d0+concentrationHost)-concentrationHost/(1.0d0+concentrationHost)) &
             &                    /radiusCircular                                                             &
             &                   )
        circularity         =orbit%angularMomentum()/radiusCircular/velocityCircular
        timeMergingReference=+(a*circularity**b+d)/2.0d0/C      &
             &               *massRatio/log(1.0d0+massRatio)    &
             &               *sqrt(radiusVirial*radiusCircular) &
             &               /velocityVirial                    &
             &               *MpcPerKmPerSToGyr
        write (message,'(a,i1,a,f4.2,a,f4.2,a,e7.1)') 'velocity ',iVelocity,': ε=',circularity,', r_c/R_vir=',radiusCircular/radiusVirial,', M_sat=',massSatellite(iMass)
        call Assert(trim(message),timeMerging,timeMergingReference,relTol=1.0d-6)
     end do
     ! Detach before destroying, so that the host does not attempt to destroy the satellite a second time.
     nodeHost     %firstSatellite => null()
     nodeSatellite%parent         => null()
     call nodeSatellite%destroy()
     call nodeHost     %destroy()
     deallocate(nodeSatellite)
     deallocate(nodeHost     )
  end do
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()
  !![
  <objectDestructor name="darkMatterHaloScale_" />
  <objectDestructor name="darkMatterProfileDMO_"/>
  !!]
end program Test_Satellite_Merging_Timescale_Jiang2008
