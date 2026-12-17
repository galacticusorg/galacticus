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
Contains a program which tests the implementation of the :cite:t:`gnedin_response_2004` dark matter profile.
!!}

program Test_Dark_Matter_Profiles_Gnedin2004
  !!{RST
  Tests the implementation of the :cite:t:`gnedin_response_2004` dark matter profile.
  !!}
  use :: Calculations_Resets       , only : Calculations_Reset
  use :: Coordinates               , only : coordinateSpherical                                           , assignment(=)
  use :: Cosmology_Parameters      , only : cosmologyParametersSimple
  use :: Cosmology_Functions       , only : cosmologyFunctionsMatterLambda
  use :: Dark_Matter_Halo_Scales   , only : darkMatterHaloScaleVirialDensityContrastDefinition
  use :: Dark_Matter_Profiles_DMO  , only : darkMatterProfileDMONFW
  use :: Dark_Matter_Profiles      , only : darkMatterProfileAdiabaticGnedin2004
  use :: Numerical_Constants_Math  , only : Pi
  use :: Mass_Distributions        , only : nonAnalyticSolversNumerical                                   , massDistributionClass            , massDistributionSphericalAdiabaticGnedin2004, kinematicsDistributionClass
  use :: File_Utilities            , only : Count_Lines_in_File
  use :: Virial_Density_Contrast   , only : virialDensityContrastSphericalCollapseClsnlssMttrCsmlgclCnstnt
  use :: Events_Hooks              , only : eventsHooksInitialize
  use :: Display                   , only : displayVerbositySet                                           , verbosityLevelStandard
  use :: Galacticus_Nodes          , only : nodeClassHierarchyFinalize                                    , nodeClassHierarchyInitialize     , nodeComponentBasic                          , nodeComponentDarkMatterProfile, &
          &                                 treeNode                                                      , nodeComponentSPheroid            , nodeComponentDisk
  use :: Input_Parameters          , only : inputParameters
  use :: Input_Paths               , only : inputPath                                                     , pathTypeExec
  use :: ISO_Varying_String        , only : varying_string                                                , assignment(=)                    , char                                        , var_str                       , &
       &                                    operator(//)
  use :: Node_Components           , only : Node_Components_Initialize                                    , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize         , Node_Components_Uninitialize
  use :: Unit_Tests                , only : Assert                                                        , Unit_Tests_Begin_Group           , Unit_Tests_End_Group                        , Unit_Tests_Finish             , &
       &                                    compareGreaterThan
  implicit none
  type            (treeNode                                                      ), pointer                   :: node                                         , nodeSatellite
  class           (nodeComponentBasic                                            ), pointer                   :: basic
  class           (nodeComponentDarkMatterProfile                                ), pointer                   :: dmProfile
  class           (nodeComponentSpheroid                                         ), pointer                   :: spheroid                                     , spheroidSatellite
  class           (nodeComponentDisk                                             ), pointer                   :: disk
  double precision                                                                , parameter                 :: concentration                        =10.0d0, massVirial                                  =1.0d12, &
       &                                                                                                         fractionBaryons                      =0.15d0, radiusFractionalBaryons                     =0.03d0
  type            (darkMatterProfileDMONFW                                       ), pointer                   :: darkMatterProfileDMONFW_
  type            (darkMatterProfileAdiabaticGnedin2004                          ), pointer                   :: darkMatterProfileAdiabaticGnedin2004_       , darkMatterProfileAdiabaticGnedin2004Precise_
  type            (cosmologyParametersSimple                                     ), pointer                   :: cosmologyParameters_
  type            (cosmologyFunctionsMatterLambda                                ), pointer                   :: cosmologyFunctions_
  type            (darkMatterHaloScaleVirialDensityContrastDefinition            ), pointer                   :: darkMatterHaloScale_
  type            (virialDensityContrastSphericalCollapseClsnlssMttrCsmlgclCnstnt), pointer                   :: virialDensityContrast_
  class           (massDistributionClass                                         ), pointer                   :: massDistribution_
  class           (kinematicsDistributionClass                                   ), pointer                   :: kinematicsDistribution_
  type            (inputParameters                                               )                            :: parameters
  type            (coordinateSpherical                                           )                            :: coordinates
  double precision                                                                , parameter                 :: A                                    =0.85d0, omega                                       =0.80d0, &
       &                                                                                                         radiusFractionalOffset               =1.0d-6, fractionDisk                                =0.05d0, &
       &                                                                                                         fractionBaryonsSuperUniversal        =0.50d0, fractionBaryonsSatellite                    =0.10d0
  double precision                                                                                            :: radiusScale                                  , radiusVirial                                      , &
       &                                                                                                         radiusFractionalFinalContra                  , radiusMatch                                       , &
       &                                                                                                         massInner                                    , massOuter                                         , &
       &                                                                                                         radiusFractionalDisk                         , radiusTest                                        , &
       &                                                                                                         massDerivative                               , density                                           , &
       &                                                                                                         velocityDispersion
  character       (len=3                                                         )                            :: label
  double precision                                                                , allocatable, dimension(:) :: radiusFractionalInitialContra                , radiusFractionalInitial
  integer                                                                                                     :: i                                            , fileUnit                                          , &
       &                                                                                                         countLines                                   , countRadii
  type            (varying_string                                                )                            :: fileName
  
  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Initialize event hooks and global functions.
  call eventsHooksInitialize()
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  ! Initialize node components.
  parameters=inputParameters(var_str('testSuite/parameters/darkMatterProfilesAdiabaticGnedin2004.xml'))
  call nodeClassHierarchyInitialize     (parameters)
  call Node_Components_Initialize       (parameters)
  call Node_Components_Thread_Initialize(parameters)
  ! Build required objects. Use a cosmology with a baryon fraction of 0.15 to match what was assumed in the reference run of the "contra" code.
  allocate(cosmologyParameters_                        )
  allocate(cosmologyFunctions_                         )
  allocate(virialDensityContrast_                      )
  allocate(darkMatterHaloScale_                        )
  allocate(darkMatterProfileDMONFW_                    )
  allocate(darkMatterProfileAdiabaticGnedin2004_       )
  allocate(darkMatterProfileAdiabaticGnedin2004Precise_)
  !![
  <referenceConstruct object="cosmologyParameters_"                 >
   <constructor>
    cosmologyParametersSimple                                     (                                                                            &amp;
     &amp;                                                         OmegaMatter                         = 0.3000d0                            , &amp;
     &amp;                                                         OmegaBaryon                         = 0.3000d0*fractionBaryons            , &amp;
     &amp;                                                         OmegaDarkEnergy                     = 0.7000d0                            , &amp;
     &amp;                                                         temperatureCMB                      = 2.7800d0                            , &amp;
     &amp;                                                         HubbleConstant                      =69.3000d0                              &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctions_"                  >
   <constructor>
    cosmologyFunctionsMatterLambda                                (                                                                            &amp;
     &amp;                                                         cosmologyParameters_                =cosmologyParameters_                   &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="virialDensityContrast_"               >
   <constructor>
    virialDensityContrastSphericalCollapseClsnlssMttrCsmlgclCnstnt(                                                                            &amp;
     &amp;                                                         tableStore                          =.true.                               , &amp;
     &amp;                                                         cosmologyFunctions_                 =cosmologyFunctions_                    &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkMatterHaloScale_"                 >
   <constructor>
    darkMatterHaloScaleVirialDensityContrastDefinition            (                                                                            &amp;
     &amp;                                                         cosmologyParameters_                =cosmologyParameters_                 , &amp;
     &amp;                                                         cosmologyFunctions_                 =cosmologyFunctions_                  , &amp;
     &amp;                                                         virialDensityContrast_              =virialDensityContrast_                 &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkMatterProfileDMONFW_"             >
   <constructor>
    darkMatterProfileDMONFW                                       (                                                                            &amp;
     &amp;                                                         velocityDispersionUseSeriesExpansion=.false.                              , &amp;
     &amp;                                                         darkMatterHaloScale_                =darkMatterHaloScale_                   &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkMatterProfileAdiabaticGnedin2004_">
   <constructor>
     darkMatterProfileAdiabaticGnedin2004                         (                                                                            &amp;
     &amp;                                                         A                                   =A                                    , &amp;
     &amp;                                                         omega                               =omega                                , &amp;
     &amp;                                                         radiusFractionalPivot               =1.00d0                               , &amp;
     &amp;                                                         toleranceRelative                   =1.0d-2                               , &amp;
     &amp;                                                         nonAnalyticSolver                   =nonAnalyticSolversNumerical          , &amp;
     &amp;                                                         cosmologyParameters_                =cosmologyParameters_                 , &amp;
     &amp;                                                         darkMatterHaloScale_                =darkMatterHaloScale_                 , &amp;
     &amp;                                                         darkMatterProfileDMO_               =darkMatterProfileDMONFW_               &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="darkMatterProfileAdiabaticGnedin2004Precise_">
   <constructor>
     darkMatterProfileAdiabaticGnedin2004                         (                                                                            &amp;
     &amp;                                                         A                                   =A                                    , &amp;
     &amp;                                                         omega                               =omega                                , &amp;
     &amp;                                                         radiusFractionalPivot               =1.00d0                               , &amp;
     &amp;                                                         toleranceRelative                   =1.0d-12                              , &amp;
     &amp;                                                         nonAnalyticSolver                   =nonAnalyticSolversNumerical          , &amp;
     &amp;                                                         cosmologyParameters_                =cosmologyParameters_                 , &amp;
     &amp;                                                         darkMatterHaloScale_                =darkMatterHaloScale_                 , &amp;
     &amp;                                                         darkMatterProfileDMO_               =darkMatterProfileDMONFW_               &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  !!]
  ! Create a node.
  node      => treeNode                  (                 )
  ! Create components.
  basic     => node    %basic            (autoCreate=.true.)
  dmProfile => node    %darkMatterProfile(autoCreate=.true.)
  spheroid  => node    %spheroid         (autoCreate=.true.)
  disk      => node    %disk             (autoCreate=.true.)
  ! Set properties.
  call basic%timeSet            (cosmologyFunctions_%cosmicTime(1.0d0))
  call basic%timeLastIsolatedSet(cosmologyFunctions_%cosmicTime(1.0d0))
  call basic%massSet            (                    massVirial       )
  ! Compute scale radius.
  radiusVirial=+darkMatterHaloScale_%radiusVirial(node)
  radiusScale =+radiusVirial &
       &       /concentration
  call dmProfile%scaleSet(radiusScale)
  ! Construct spheroid.
  call spheroid%massStellarSet(fractionBaryons        *massVirial  )
  call spheroid%radiusSet     (radiusFractionalBaryons*radiusVirial)
  ! Get the mass distribution.
  massDistribution_ => darkMatterProfileAdiabaticGnedin2004_%get(node)
  ! Begin unit tests.
  call Unit_Tests_Begin_Group('Gnedin et al. (2004) dark matter profile')
  ! Read data from the reference "contra" file.
  fileName  =inputPath(pathTypeExec)//'testSuite/data/adiabaticContractionContra.txt'
  countLines=Count_Lines_in_File(fileName    )
  countRadii=Count_Lines_in_File(fileName,'#')
  allocate(radiusFractionalInitialContra(countRadii))
  allocate(radiusFractionalInitial      (countRadii))
  open(newunit=fileUnit,file=char(fileName),status='old',form='formatted')
  do i=1,(countLines-countRadii)
     read (fileUnit,*)
  end do
  select type (massDistribution_)
  type is (massDistributionSphericalAdiabaticGnedin2004)
     do i=1,countRadii
        read (fileUnit,*) radiusFractionalInitialContra(i),radiusFractionalFinalContra
        ! Evaluate the initial radius corresponding to this final radius.
        radiusFractionalInitial(i)=+massDistribution_%radiusInitial(radiusFractionalFinalContra*radiusVirial) &
             &                     /                                radiusVirial
     end do
  end select
  close(fileUnit)
  !![
  <objectDestructor name="massDistribution_"/>
  !!]
  ! Use a tolerance of 2% in the assertion, as our solver for the initial radius uses a tolerance of 1%.
  call Assert('initial radii',radiusFractionalInitialContra,radiusFractionalInitial,relTol=2.0d-2)
  ! Test continuity of the adiabatic solution at the boundaries (see https://github.com/galacticusorg/galacticus/issues/1796). The
  ! solution is applied out to the matching radius, rₘ, at which the orbit-averaged radius equals the virial radius. Beyond that
  ! radius the initial and final radii are equal.
  radiusMatch=+radiusVirial     &
       &      /A**(1.0d0/omega)
  massDistribution_ => darkMatterProfileAdiabaticGnedin2004Precise_%get(node)
  select type (massDistribution_)
  type is (massDistributionSphericalAdiabaticGnedin2004)
     ! At the matching radius the initial and final radii must coincide.
     call Assert('initial radius equals final radius at matching radius',massDistribution_%radiusInitial(radiusMatch*(1.0d0-radiusFractionalOffset))/radiusMatch,1.0d0,relTol=1.0d-5)
     ! Enclosed mass must be continuous across the matching radius.
     massInner=massDistribution_%massEnclosedBySphere(radiusMatch *(1.0d0-radiusFractionalOffset))
     massOuter=massDistribution_%massEnclosedBySphere(radiusMatch *(1.0d0+radiusFractionalOffset))
     call Assert('enclosed mass continuous at matching radius',massOuter/massInner,1.0d0,relTol=1.0d-5)
     ! Enclosed mass must be continuous across the virial radius.
     massInner=massDistribution_%massEnclosedBySphere(radiusVirial*(1.0d0-radiusFractionalOffset))
     massOuter=massDistribution_%massEnclosedBySphere(radiusVirial*(1.0d0+radiusFractionalOffset))
     call Assert('enclosed mass continuous at virial radius'  ,massOuter/massInner,1.0d0,relTol=1.0d-5)
     ! The halo is contracted at the virial radius in this model. Previously, the initial radius was capped at the virial radius,
     ! producing a shell just inside the virial radius (spanning approximately 0.996 to 1 virial radii in this model) containing no
     ! dark matter. Check that the halo remains contracted at the virial radius, and that the enclosed mass increases across that
     ! region.
     call Assert('halo contracted at virial radius',massDistribution_%radiusInitial(radiusVirial)/radiusVirial,1.0d0,compare=compareGreaterThan)
     massInner=massDistribution_%massEnclosedBySphere(0.999d0*radiusVirial)
     massOuter=massDistribution_%massEnclosedBySphere(1.00d0*radiusVirial)
     call Assert('enclosed mass increases just inside virial radius',massOuter/massInner,1.0d0,compare=compareGreaterThan)
  end select
  !![
  <objectDestructor name="massDistribution_"/>
  !!]
  ! Test continuity at the matching radius for exponential disks. For a disk the effective mass, V²(r) r / G, differs from the mass
  ! enclosed within a sphere, so these test that the initial mass budget is consistent with the baryonic term used in the
  ! solution. Two disks are tested: one with a scale length of 0.3 virial radii (for which an inconsistent budget leads to a shell
  ! just inside the matching radius containing no dark matter), and one with a scale length of 2 virial radii (for which an
  ! inconsistent budget leads to a discontinuity in the enclosed mass at the matching radius).
  call spheroid%massStellarSet(0.0d0)
  do i=1,2
     select case (i)
     case (1)
        radiusFractionalDisk=0.3d0
     case (2)
        radiusFractionalDisk=2.0d0
     end select
     write (label,'(f3.1)') radiusFractionalDisk
     call disk%massGasSet(fractionDisk        *massVirial  )
     call disk%radiusSet (radiusFractionalDisk*radiusVirial)
     call Calculations_Reset(node)
     massDistribution_ => darkMatterProfileAdiabaticGnedin2004Precise_%get(node)
     select type (massDistribution_)
     type is (massDistributionSphericalAdiabaticGnedin2004)
        call Assert('disk (r_s='//trim(label)//' r_vir): initial radius equals final radius at matching radius',massDistribution_%radiusInitial(radiusMatch*(1.0d0-radiusFractionalOffset))/radiusMatch,1.0d0,relTol=1.0d-5)
        massInner=massDistribution_%massEnclosedBySphere(radiusMatch*(1.0d0-radiusFractionalOffset))
        massOuter=massDistribution_%massEnclosedBySphere(radiusMatch*(1.0d0+radiusFractionalOffset))
        call Assert('disk (r_s='//trim(label)//' r_vir): enclosed mass continuous at matching radius',massOuter/massInner,1.0d0,relTol=1.0d-5)
        massInner=massDistribution_%massEnclosedBySphere(radiusMatch*0.999d0)
        massOuter=massDistribution_%massEnclosedBySphere(radiusMatch        )
        call Assert('disk (r_s='//trim(label)//' r_vir): enclosed mass increases just inside matching radius',massOuter/massInner,1.0d0,compare=compareGreaterThan)
     end select
     !![
     <objectDestructor name="massDistribution_"/>
     !!]
  end do
  ! Test a halo with a super-universal baryon content: a compact spheroid whose mass exceeds the baryonic fraction of the halo
  ! mass. The initial mass fraction, fᵢ, and the fraction distributed like the dark matter, fₓ, can not then satisfy
  ! (fᵢ-fₓ) M = Mᵦ (the effective baryonic mass of the halo) with fᵢ ≤ 1, so the initial radius is limited to the matching radius
  ! over a range of final radii (here, from about 0.77 of the matching radius outward), in which the enclosed mass is constant. The
  ! enclosed mass must be continuous at the matching radius, the density must be consistent with it where the initial radius is not
  ! limited, and the velocity dispersion from the Jeans equation must be defined where it is limited.
  call disk    %massGasSet    (0.0d0                                     )
  call spheroid%massStellarSet(fractionBaryonsSuperUniversal*  massVirial)
  call spheroid%radiusSet     (radiusFractionalBaryons      *radiusVirial)
  call Calculations_Reset(node)
  massDistribution_ => darkMatterProfileAdiabaticGnedin2004Precise_%get(node)
  select type (massDistribution_)
  type is (massDistributionSphericalAdiabaticGnedin2004)
     massInner=massDistribution_%massEnclosedBySphere(radiusMatch*(1.0d0-radiusFractionalOffset))
     massOuter=massDistribution_%massEnclosedBySphere(radiusMatch*(1.0d0+radiusFractionalOffset))
     call Assert('super-universal baryons: enclosed mass continuous at matching radius',massOuter/massInner,1.0d0,relTol=1.0d-5)
     radiusTest    =0.10d0*radiusMatch
     massDerivative=+(                                                                    &
          &           +massDistribution_%massEnclosedBySphere(radiusTest*(1.0d0+1.0d-4))  &
          &           -massDistribution_%massEnclosedBySphere(radiusTest*(1.0d0-1.0d-4))  &
          &          )                                                                    &
          &         /(2.0d-4*radiusTest)
     coordinates   = [radiusTest,0.0d0,0.0d0]
     density       =+massDistribution_%density(coordinates)
     call Assert('super-universal baryons: density consistent with enclosed mass at 0.10 matching radii',4.0d0*Pi*radiusTest**2*density,massDerivative,relTol=1.0d-4)
     kinematicsDistribution_ => massDistribution_      %kinematicsDistribution(                                               )
     coordinates             =  [0.90d0*radiusMatch,0.0d0,0.0d0]
     velocityDispersion      =  kinematicsDistribution_%velocityDispersion1D  (coordinates,massDistribution_,massDistribution_)
     call Assert('super-universal baryons: velocity dispersion defined at 0.90 matching radii',velocityDispersion,0.0d0,compare=compareGreaterThan)
     !![
     <objectDestructor name="kinematicsDistribution_"/>
     !!]
  end select
  !![
  <objectDestructor name="massDistribution_"/>
  !!]
  ! Test a halo whose own baryons are sub-universal, but which, together with those in a satellite halo, exceed the universal
  ! fraction. The baryonic mass in the satellite must be limited to whatever remains of the universal fraction, such that the
  ! initial radius is not limited to the matching radius anywhere inside it. (If it were, the enclosed mass would be constant just
  ! inside the matching radius, inconsistent with the density there.)
  call spheroid%massStellarSet(fractionBaryonsSatellite*massVirial)
  nodeSatellite        => treeNode              (                 )
  nodeSatellite%parent => node
  node%firstSatellite  => nodeSatellite
  spheroidSatellite    => nodeSatellite%spheroid(autoCreate=.true.)
  call spheroidSatellite%massStellarSet(fractionBaryonsSatellite*massVirial  )
  call spheroidSatellite%radiusSet     (radiusFractionalBaryons *radiusVirial)
  call Calculations_Reset(node)
  massDistribution_ => darkMatterProfileAdiabaticGnedin2004Precise_%get(node)
  select type (massDistribution_)
  type is (massDistributionSphericalAdiabaticGnedin2004)
     massInner=massDistribution_%massEnclosedBySphere(radiusMatch*(1.0d0-radiusFractionalOffset))
     massOuter=massDistribution_%massEnclosedBySphere(radiusMatch*(1.0d0+radiusFractionalOffset))
     call Assert('satellite baryons: enclosed mass continuous at matching radius',massOuter/massInner,1.0d0,relTol=1.0d-5)
     radiusTest    =0.99d0*radiusMatch
     massDerivative=+(                                                                    &
          &           +massDistribution_%massEnclosedBySphere(radiusTest*(1.0d0+1.0d-4))  &
          &           -massDistribution_%massEnclosedBySphere(radiusTest*(1.0d0-1.0d-4))  &
          &          )                                                                    &
          &         /(2.0d-4*radiusTest)
     coordinates   = [radiusTest,0.0d0,0.0d0]
     density       =+massDistribution_%density(coordinates)
     call Assert('satellite baryons: density consistent with enclosed mass at 0.99 matching radii',4.0d0*Pi*radiusTest**2*density,massDerivative,relTol=1.0d-4)
  end select
  !![
  <objectDestructor name="massDistribution_"/>
  !!]
  node%firstSatellite => null()
  call nodeSatellite%destroy()
  deallocate(nodeSatellite)
  ! End unit tests.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  ! Uninitialize node components.
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()
  ! Clean up objects.
  call node%destroy()
  deallocate(radiusFractionalInitialContra,radiusFractionalInitial,node)
  !![
  <objectDestructor name="cosmologyParameters_"                        />
  <objectDestructor name="cosmologyFunctions_"                         />
  <objectDestructor name="virialDensityContrast_"                      />
  <objectDestructor name="darkMatterHaloScale_"                        />
  <objectDestructor name="darkMatterProfileDMONFW_"                    />
  <objectDestructor name="darkMatterProfileAdiabaticGnedin2004_"       />
  <objectDestructor name="darkMatterProfileAdiabaticGnedin2004Precise_"/>
  !!]
end program Test_Dark_Matter_Profiles_Gnedin2004
