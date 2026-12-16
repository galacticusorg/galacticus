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
  Tests N-body halo mass error classes:

  - that the descriptor of the :galacticus-class:`nbodyHaloMassErrorTrenti2010` class records the particle mass with which it
    was constructed, and so that two identically-constructed objects have the same hashed descriptor (before the fix which
    accompanies this test, the particle mass was never stored, so the descriptor held an uninitialized value);
  - that the :galacticus-class:`nbodyHaloMassErrorSOHaloFinder` class adds the error due to the adjustment of the spherical
    overdensity radius linearly to the Poisson error in a fixed sphere, for a singular isothermal sphere (for which the ratio of
    mean interior density to the density at the halo outer radius is exactly 3).
  !!}
  use :: Cosmology_Functions              , only : cosmologyFunctionsMatterLambda
  use :: Cosmology_Parameters             , only : cosmologyParametersSimple
  use :: Dark_Matter_Halo_Scales          , only : darkMatterHaloScaleVirialDensityContrastDefinition
  use :: Dark_Matter_Profiles_DMO         , only : darkMatterProfileDMOIsothermal
  use :: Display                          , only : displayVerbositySet                               , verbosityLevelStandard
  use :: Events_Hooks                     , only : eventsHooksInitialize
  use :: Functions_Global_Utilities       , only : Functions_Global_Set
  use :: Galacticus_Nodes                 , only : nodeClassHierarchyFinalize                        , nodeClassHierarchyInitialize     , nodeComponentBasic                 , treeNode
  use :: Input_Parameters                 , only : inputParameters
  use :: ISO_Varying_String               , only : assignment(=)                                     , char                             , varying_string
  use :: Node_Components                  , only : Node_Components_Initialize                        , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Statistics_NBody_Halo_Mass_Errors, only : nbodyHaloMassErrorSOHaloFinder                    , nbodyHaloMassErrorTrenti2010
  use :: Unit_Tests                       , only : Assert                                            , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  use :: Virial_Density_Contrast          , only : fixedDensityTypeMean                              , virialDensityContrastFixed
  implicit none
  type            (treeNode                                          ), pointer   :: node
  class           (nodeComponentBasic                                ), pointer   :: basic
  type            (cosmologyParametersSimple                         ), pointer   :: cosmologyParameters_
  type            (cosmologyFunctionsMatterLambda                    ), pointer   :: cosmologyFunctions_
  type            (virialDensityContrastFixed                        ), pointer   :: virialDensityContrast_
  type            (darkMatterHaloScaleVirialDensityContrastDefinition), pointer   :: darkMatterHaloScale_
  type            (darkMatterProfileDMOIsothermal                    ), pointer   :: darkMatterProfileDMO_
  type            (nbodyHaloMassErrorTrenti2010                      ), pointer   :: nbodyHaloMassErrorTrenti2010A_        , nbodyHaloMassErrorTrenti2010B_
  type            (nbodyHaloMassErrorSOHaloFinder                    ), pointer   :: nbodyHaloMassErrorSOHaloFinder_
  type            (inputParameters                                   )            :: parameters                            , descriptor                             , &
       &                                                                             descriptorMassError
  type            (varying_string                                    )            :: parameterFile                         , hashA                                  , &
       &                                                                             hashB
  double precision                                                    , parameter :: massParticleTarget            =1.234d8, massHalo                      =1.000d12, &
       &                                                                             massParticle                  =1.000d8, errorFractionalResidual       =0.020d00
  double precision                                                                :: massParticleDescriptor                , particleCount                          , &
       &                                                                             densityRatio                          , errorExpected

  call displayVerbositySet(verbosityLevelStandard)
  call Unit_Tests_Begin_Group('N-body halo mass errors')
  parameterFile='testSuite/parameters/darkMatterHaloRadiusEnclosingMass.xml'
  parameters   =inputParameters(parameterFile)
  call eventsHooksInitialize            (          )
  call Functions_Global_Set             (          )
  call nodeClassHierarchyInitialize     (parameters)
  call Node_Components_Initialize       (parameters)
  call Node_Components_Thread_Initialize(parameters)
  allocate(cosmologyParameters_           )
  allocate(cosmologyFunctions_            )
  allocate(virialDensityContrast_         )
  allocate(darkMatterHaloScale_           )
  allocate(darkMatterProfileDMO_          )
  allocate(nbodyHaloMassErrorTrenti2010A_ )
  allocate(nbodyHaloMassErrorTrenti2010B_ )
  allocate(nbodyHaloMassErrorSOHaloFinder_)
  !![
  <referenceConstruct object="cosmologyParameters_"           >
   <constructor>
    cosmologyParametersSimple                         (                                                     &amp;
     &amp;                                             OmegaMatter                = 0.30d0                , &amp;
     &amp;                                             OmegaBaryon                = 0.04d0                , &amp;
     &amp;                                             OmegaDarkEnergy            = 0.70d0                , &amp;
     &amp;                                             temperatureCMB             = 2.78d0                , &amp;
     &amp;                                             HubbleConstant             =70.00d0                  &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctions_"            >
   <constructor>
    cosmologyFunctionsMatterLambda                    (                                                     &amp;
     &amp;                                             cosmologyParameters_       =cosmologyParameters_     &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="virialDensityContrast_"         >
   <constructor>
    virialDensityContrastFixed                        (                                                     &amp;
     &amp;                                             densityContrastValue       =200.0d0                , &amp;
     &amp;                                             densityType                =fixedDensityTypeMean   , &amp;
     &amp;                                             turnAroundOverVirialRadius =  2.0d0                , &amp;
     &amp;                                             cosmologyParameters_       =cosmologyParameters_   , &amp;
     &amp;                                             cosmologyFunctions_        =cosmologyFunctions_      &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkMatterHaloScale_"           >
   <constructor>
    darkMatterHaloScaleVirialDensityContrastDefinition(                                                     &amp;
     &amp;                                             cosmologyParameters_       =cosmologyParameters_   , &amp;
     &amp;                                             cosmologyFunctions_        =cosmologyFunctions_    , &amp;
     &amp;                                             virialDensityContrast_     =virialDensityContrast_   &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkMatterProfileDMO_"          >
   <constructor>
    darkMatterProfileDMOIsothermal                    (                                                     &amp;
     &amp;                                             darkMatterHaloScale_       =darkMatterHaloScale_     &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="nbodyHaloMassErrorTrenti2010A_" >
   <constructor>
    nbodyHaloMassErrorTrenti2010                      (                                                     &amp;
     &amp;                                             massParticle               =massParticleTarget     , &amp;
     &amp;                                             correlationNormalization   =0.5d0                  , &amp;
     &amp;                                             correlationMassExponent    =1.0d0                  , &amp;
     &amp;                                             correlationRedshiftExponent=1.0d0                  , &amp;
     &amp;                                             cosmologyFunctions_        =cosmologyFunctions_      &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="nbodyHaloMassErrorTrenti2010B_" >
   <constructor>
    nbodyHaloMassErrorTrenti2010                      (                                                     &amp;
     &amp;                                             massParticle               =massParticleTarget     , &amp;
     &amp;                                             correlationNormalization   =0.5d0                  , &amp;
     &amp;                                             correlationMassExponent    =1.0d0                  , &amp;
     &amp;                                             correlationRedshiftExponent=1.0d0                  , &amp;
     &amp;                                             cosmologyFunctions_        =cosmologyFunctions_      &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="nbodyHaloMassErrorSOHaloFinder_">
   <constructor>
    nbodyHaloMassErrorSOHaloFinder                    (                                                     &amp;
     &amp;                                             darkMatterHaloScale_       =darkMatterHaloScale_   , &amp;
     &amp;                                             darkMatterProfileDMO_      =darkMatterProfileDMO_  , &amp;
     &amp;                                             massParticle               =massParticle           , &amp;
     &amp;                                             errorFractionalResidual    =errorFractionalResidual  &amp;
     &amp;                                            )
   </constructor>
  </referenceConstruct>
  !!]
  ! Trenti et al. (2010): the descriptor must record the particle mass given to the constructor.
  descriptor         =inputParameters()
  call nbodyHaloMassErrorTrenti2010A_%descriptor(descriptor)
  descriptorMassError=descriptor%subParameters('nbodyHaloMassError')
  call descriptorMassError%value('massParticle',massParticleDescriptor)
  call Assert('Trenti2010: descriptor records the particle mass',massParticleDescriptor,massParticleTarget,relTol=1.0d-9)
  ! Trenti et al. (2010): two identically-constructed objects must have the same hashed descriptor.
  hashA=nbodyHaloMassErrorTrenti2010A_%hashedDescriptor()
  hashB=nbodyHaloMassErrorTrenti2010B_%hashedDescriptor()
  call Assert('Trenti2010: identical objects have identical hashed descriptors',char(hashA),char(hashB))
  ! Spherical overdensity halo finder: build a node.
  node  => treeNode      (                 )
  basic => node    %basic(autoCreate=.true.)
  call basic%massSet            (massHalo                                              )
  call basic%timeSet            (cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0))
  call basic%timeLastIsolatedSet(cosmologyFunctions_%cosmicTime(expansionFactor=1.0d0))
  ! For a singular isothermal sphere the mean density inside the halo radius is exactly three times the density at that
  ! radius. A Poisson excess, δ, in the mass inside the fixed sphere moves the spherical overdensity radius such that the
  ! measured mass changes by δ r/(r-1), where r=3 is the ratio of mean interior to surface density. The two contributions
  ! add linearly, not in quadrature. The residual error (set to a value other than its default, to check that it is used) is
  ! added in quadrature.
  particleCount=massHalo/massParticle
  densityRatio =3.0d0
  errorExpected=sqrt((densityRatio/(densityRatio-1.0d0)/sqrt(particleCount))**2+errorFractionalResidual**2)
  call Assert('SO halo finder: singular isothermal sphere',nbodyHaloMassErrorSOHaloFinder_%errorFractional(node),errorExpected,relTol=1.0d-6)
  call node%destroy()
  deallocate(node)
  !![
  <objectDestructor name="nbodyHaloMassErrorSOHaloFinder_"/>
  <objectDestructor name="nbodyHaloMassErrorTrenti2010B_" />
  <objectDestructor name="nbodyHaloMassErrorTrenti2010A_" />
  <objectDestructor name="darkMatterProfileDMO_"          />
  <objectDestructor name="darkMatterHaloScale_"           />
  <objectDestructor name="virialDensityContrast_"         />
  <objectDestructor name="cosmologyFunctions_"            />
  <objectDestructor name="cosmologyParameters_"           />
  !!]
  call Unit_Tests_End_Group               ()
  call Unit_Tests_Finish                  ()
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()
end program Test_NBody_Halo_Mass_Errors
