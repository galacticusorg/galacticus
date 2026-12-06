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

program Test_Nbody_Halo_Mass_Errors
  !!{RST
  Tests N-body halo mass error classes.
  !!}
  use :: Cosmology_Parameters    , only : cosmologyParametersSimple
  use :: Cosmology_Functions     , only : cosmologyFunctionsMatterLambda
  use :: Dark_Matter_Halo_Scales , only : darkMatterHaloScaleVirialDensityContrastDefinition
  use :: Virial_Density_Contrast , only : virialDensityContrastFixed                        , fixedDensityTypeMean
  use :: Dark_Matter_Profiles_DMO, only : darkMatterProfileDMOIsothermal
  use :: Display                 , only : displayVerbositySet                               , verbosityLevelStandard
  use :: Events_Hooks            , only : eventsHooksInitialize
  use :: Functions_Global_Utilities, only : Functions_Global_Set
  use :: Galacticus_Nodes        , only : nodeClassHierarchyFinalize                        , nodeClassHierarchyInitialize, nodeComponentBasic                 , treeNode
  use :: ISO_Varying_String      , only : assignment(=)                                     , varying_string
  use :: Input_Parameters        , only : inputParameters
  use :: Node_Components         , only : Node_Components_Initialize                        , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Statistics_NBody_Halo_Mass_Errors, only : nbodyHaloMassErrorSOHaloFinder
  use :: Unit_Tests              , only : Assert                                            , Unit_Tests_Begin_Group     , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  type            (treeNode                                          ), pointer   :: node
  class           (nodeComponentBasic                                ), pointer   :: basic
  type            (cosmologyParametersSimple                         ), pointer   :: cosmologyParameters_
  type            (cosmologyFunctionsMatterLambda                    ), pointer   :: cosmologyFunctions_
  type            (virialDensityContrastFixed                        ), pointer   :: virialDensityContrast_
  type            (darkMatterHaloScaleVirialDensityContrastDefinition), pointer   :: darkMatterHaloScale_
  type            (darkMatterProfileDMOIsothermal                    ), pointer   :: darkMatterProfileDMO_
  type            (nbodyHaloMassErrorSOHaloFinder                    ), pointer   :: nbodyHaloMassError_
  double precision                                                    , parameter :: massHalo      =1.0d12, massParticle =1.0d8, &
       &                                                                             errorConstant =0.014d0
  double precision                                                                :: particleCount        , densityRatio       , &
       &                                                                             errorExpected
  type            (varying_string                                    )            :: parameterFile
  type            (inputParameters                                   )            :: parameters

  call displayVerbositySet(verbosityLevelStandard)
  call Unit_Tests_Begin_Group('N-body halo mass errors')
  parameterFile='testSuite/parameters/darkMatterHaloRadiusEnclosingMass.xml'
  parameters=inputParameters(parameterFile)
  call eventsHooksInitialize()
  call Functions_Global_Set ()
  call nodeClassHierarchyInitialize     (parameters)
  call Node_Components_Initialize       (parameters)
  call Node_Components_Thread_Initialize(parameters)
  allocate(cosmologyParameters_  )
  allocate(cosmologyFunctions_   )
  allocate(virialDensityContrast_)
  allocate(darkMatterHaloScale_  )
  allocate(darkMatterProfileDMO_ )
  allocate(nbodyHaloMassError_   )
  !![
  <referenceConstruct object="cosmologyParameters_"  >
   <constructor>
    cosmologyParametersSimple                         (                                               &amp;
     &amp;                                             OmegaMatter           = 0.3000d0             , &amp;
     &amp;                                             OmegaBaryon           = 0.0450d0             , &amp;
     &amp;                                             OmegaDarkEnergy       = 0.7000d0             , &amp;
     &amp;                                             temperatureCMB        = 2.7800d0             , &amp;
     &amp;                                             HubbleConstant        =70.0000d0               &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctions_"   >
   <constructor>
    cosmologyFunctionsMatterLambda                    (                                               &amp;
     &amp;                                             cosmologyParameters_  =cosmologyParameters_    &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="virialDensityContrast_">
   <constructor>
    virialDensityContrastFixed                        (                                               &amp;
     &amp;                                             densityContrastValue  =200.0d0               , &amp;
     &amp;                                             densityType           =fixedDensityTypeMean  , &amp;
     &amp;                                             turnAroundOverVirialRadius=2.0d0             , &amp;
     &amp;                                             cosmologyParameters_  =cosmologyParameters_  , &amp;
     &amp;                                             cosmologyFunctions_   =cosmologyFunctions_     &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkMatterHaloScale_"  >
   <constructor>
    darkMatterHaloScaleVirialDensityContrastDefinition(                                               &amp;
     &amp;                                             cosmologyParameters_  =cosmologyParameters_  , &amp;
     &amp;                                             cosmologyFunctions_   =cosmologyFunctions_   , &amp;
     &amp;                                             virialDensityContrast_=virialDensityContrast_  &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkMatterProfileDMO_" >
   <constructor>
    darkMatterProfileDMOIsothermal                    (                                               &amp;
     &amp;                                             darkMatterHaloScale_  =darkMatterHaloScale_    &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="nbodyHaloMassError_"   >
   <constructor>
    nbodyHaloMassErrorSOHaloFinder                    (                                               &amp;
     &amp;                                             darkMatterHaloScale_  =darkMatterHaloScale_  , &amp;
     &amp;                                             darkMatterProfileDMO_ =darkMatterProfileDMO_ , &amp;
     &amp;                                             massParticle          =massParticle            &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  !!]
  ! Build a node.
  node  => treeNode      (                 )
  basic => node    %basic(autoCreate=.true.)
  call basic%massSet            (massHalo                                                 )
  call basic%timeSet            (cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0)    )
  call basic%timeLastIsolatedSet(cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0)    )
  ! For a singular isothermal sphere the mean density inside the halo radius is exactly three times the density at that
  ! radius. A Poisson excess, δ, in the mass inside the fixed sphere moves the spherical overdensity radius such that the
  ! measured mass changes by δ r/(r-1), where r=3 is the ratio of mean interior to surface density. The two contributions
  ! add linearly, not in quadrature.
  particleCount=massHalo/massParticle
  densityRatio =3.0d0
  errorExpected=sqrt((densityRatio/(densityRatio-1.0d0)/sqrt(particleCount))**2+errorConstant**2)
  call Assert('spherical overdensity halo finder; singular isothermal sphere',nbodyHaloMassError_%errorFractional(node),errorExpected,relTol=1.0d-6)
  call node%destroy()
  deallocate(node)
  !![
  <objectDestructor name="nbodyHaloMassError_"   />
  <objectDestructor name="darkMatterProfileDMO_" />
  <objectDestructor name="darkMatterHaloScale_"  />
  <objectDestructor name="virialDensityContrast_"/>
  <objectDestructor name="cosmologyFunctions_"   />
  <objectDestructor name="cosmologyParameters_"  />
  !!]
  call Unit_Tests_End_Group               ()
  call Unit_Tests_Finish                  ()
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()
end program Test_Nbody_Halo_Mass_Errors
