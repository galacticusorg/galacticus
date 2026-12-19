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
Contains a program which tests the isothermal cooling radius class for halos with CGM truncated inside the virial radius.
!!}

program Test_Cooling_Radius_Isothermal
  !!{RST
  Tests that the cooling radius computed by :galacticus-class:`coolingRadiusIsothermal` is
  :math:`r_\mathrm{outer}(t_\mathrm{available}/t_\mathrm{cool,outer})^{1/2}`, where :math:`r_\mathrm{outer}` is the outer radius of
  the CGM and :math:`t_\mathrm{cool,outer}` is the cooling time there (evaluated here directly from the
  :galacticus-class:`coolingTime` class), limited to :math:`r_\mathrm{outer}`, along with the corresponding growth rate.

  This is tested both for halos in which the CGM extends to the virial radius, and for those in which it has been stripped to a
  smaller outer radius. In the latter there is no gas at the virial radius, and so the cooling time there is effectively infinite.
  !!}
  use :: Abundances_Structure         , only : abundances                             , zeroAbundances
  use :: Chemical_Abundances_Structure, only : chemicalAbundances
  use :: Cooling_Radii                , only : coolingRadius                          , coolingRadiusClass
  use :: Cooling_Times                , only : coolingTime                            , coolingTimeClass
  use :: Cooling_Times_Available      , only : coolingTimeAvailable                   , coolingTimeAvailableClass
  use :: Coordinates                  , only : coordinateSpherical                    , assignment(=)
  use :: Cosmology_Functions          , only : cosmologyFunctions                     , cosmologyFunctionsClass
  use :: Dark_Matter_Halo_Scales      , only : darkMatterHaloScale                    , darkMatterHaloScaleClass
  use :: Display                      , only : displayVerbositySet                    , verbosityLevelStandard
  use :: Error                        , only : Error_Handler_Register
  use :: Events_Hooks                 , only : eventsHooksInitialize
  use :: Galactic_Structure_Options   , only : componentTypeCGMHot                    , massTypeGaseous
  use :: Galacticus_Nodes             , only : nodeClassHierarchyInitialize           , nodeComponentBasic               , &
       &                                       nodeComponentCGM                       , treeNode
  use :: IO_HDF5                      , only : ioHDF5AccessInitialize
  use :: ISO_Varying_String           , only : assignment(=)                          , varying_string
  use :: Input_Parameters             , only : inputParameters
  use :: Mass_Distributions           , only : massDistributionClass                  , kinematicsDistributionClass
  use :: Node_Components              , only : Node_Components_Initialize             , Node_Components_Thread_Initialize, &
       &                                       Node_Components_Thread_Uninitialize    , Node_Components_Uninitialize
  use :: Radiation_Fields             , only : radiationFieldCosmicMicrowaveBackground
  use :: Unit_Tests                   , only : Assert                                 , Unit_Tests_Begin_Group           , &
       &                                       Unit_Tests_End_Group                   , Unit_Tests_Finish
  implicit none
  class           (cosmologyFunctionsClass                ), pointer               :: cosmologyFunctions_
  class           (darkMatterHaloScaleClass               ), pointer               :: darkMatterHaloScale_
  class           (coolingTimeClass                       ), pointer               :: coolingTime_
  class           (coolingTimeAvailableClass              ), pointer               :: coolingTimeAvailable_
  class           (coolingRadiusClass                     ), pointer               :: coolingRadius_
  class           (massDistributionClass                  ), pointer               :: massDistribution_
  class           (kinematicsDistributionClass            ), pointer               :: kinematicsDistribution_
  type            (radiationFieldCosmicMicrowaveBackground), pointer               :: radiation
  type            (treeNode                               ), pointer               :: node
  class           (nodeComponentBasic                     ), pointer               :: basic
  class           (nodeComponentCGM                       ), pointer               :: CGM
  type            (coordinateSpherical                    )                        :: coordinates
  type            (varying_string                         )                        :: parameterFile
  type            (inputParameters                        )                        :: parameters
  type            (abundances                             )                        :: abundancesGas
  type            (chemicalAbundances                     )                        :: densityChemicals
  ! Test cases: halo masses, the outer radius of the CGM (in units of the virial radius), and the fraction of the halo mass in the
  ! CGM. In the first three cases only part of the CGM is able to cool, and in the final two all of it is.
  integer                                                  , parameter             :: countCases         =5     , countPartial            =3
  double precision                                         , dimension(countCases) :: massHalo           =[1.0d12,1.0d12,1.0d12,1.0d11,1.0d12], &
       &                                                                              radiusOuterFraction=[1.0d+0,5.0d-1,1.0d-1,1.0d+0,1.0d-1], &
       &                                                                              massHotFraction    =[1.0d-2,1.0d-3,1.0d-5,5.0d-1,1.0d-1]
  double precision                                         , parameter             :: redshift           =1.0d0
  double precision                                         , dimension(countCases) :: radiusCooling             , radiusCoolingExpected     , &
       &                                                                              radiusGrowthRate          , radiusGrowthRateExpected  , &
       &                                                                              radiusOuter
  integer                                                                          :: i
  double precision                                                                 :: time                      , timeAvailable             , &
       &                                                                              density                   , temperature               , &
       &                                                                              timeCooling

  ! Establish error handlers, so that errors reported by the GSL are trapped rather than aborting.
  call Error_Handler_Register()
  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Initialize the lock used to serialize access to the HDF5 library (needed by the tabulated cooling function).
  call ioHDF5AccessInitialize()
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Isothermal cooling radius")
  ! Read in controlling parameters and initialize the node component hierarchy.
  parameterFile='testSuite/parameters/coolingRadiusIsothermal.xml'
  parameters=inputParameters(parameterFile)
  call eventsHooksInitialize            (          )
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  call nodeClassHierarchyInitialize     (parameters)
  call Node_Components_Initialize       (parameters)
  call Node_Components_Thread_Initialize(parameters)
  !![
  <objectBuilder class="cosmologyFunctions"   name="cosmologyFunctions_"   source="parameters"/>
  <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
  <objectBuilder class="coolingTime"          name="coolingTime_"          source="parameters"/>
  <objectBuilder class="coolingTimeAvailable" name="coolingTimeAvailable_" source="parameters"/>
  <objectBuilder class="coolingRadius"        name="coolingRadius_"        source="parameters"/>
  !!]
  allocate(radiation)
  !![
  <referenceConstruct object="radiation" constructor="radiationFieldCosmicMicrowaveBackground(cosmologyFunctions_)"/>
  !!]
  time=cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshift))
  call radiation%timeSet(time)
  do i=1,countCases
     ! Build a halo containing CGM with the required mass and outer radius.
     node  => treeNode      (                 )
     basic => node    %basic(autoCreate=.true.)
     CGM   => node    %CGM  (autoCreate=.true.)
     call basic%massSet            (                   massHalo(i))
     call basic%timeSet            (                   time       )
     call basic%timeLastIsolatedSet(                   time       )
     radiusOuter(i)=radiusOuterFraction(i)*darkMatterHaloScale_%radiusVirial(node)
     call CGM  %massSet            (massHotFraction(i)*massHalo(i))
     call CGM  %outerRadiusSet     (                radiusOuter(i))
     call CGM  %abundancesSet      (                zeroAbundances)
     ! Find the cooling time of the CGM at its outer radius.
     coordinates             =  [radiusOuter(i),0.0d0,0.0d0]
     massDistribution_       => node                   %massDistribution      (componentTypeCGMHot,massTypeGaseous)
     kinematicsDistribution_ => massDistribution_      %kinematicsDistribution(                                   )
     density                 =  massDistribution_      %density               (coordinates                        )
     temperature             =  kinematicsDistribution_%temperature           (coordinates                        )
     !![
     <objectDestructor name="massDistribution_"      />
     <objectDestructor name="kinematicsDistribution_"/>
     !!]
     abundancesGas=CGM%abundances()
     call abundancesGas%massToMassFraction(CGM%mass())
     timeCooling             =  coolingTime_           %time         (node,temperature,density,abundancesGas,densityChemicals,radiation)
     timeAvailable           =  coolingTimeAvailable_  %timeAvailable(node                                                             )
     ! Find the expected cooling radius and its growth rate.
     if (timeCooling < timeAvailable) then
        radiusCoolingExpected   (i)=+radiusOuter(i)
        radiusGrowthRateExpected(i)=+0.0d0
     else
        radiusCoolingExpected   (i)=+radiusOuter(i)                                        &
             &                      *sqrt(                                                 &
             &                            +timeAvailable                                   &
             &                            /timeCooling                                     &
             &                           )
        radiusGrowthRateExpected(i)=+0.5d0                                                 &
             &                      *radiusCoolingExpected                          (i   ) &
             &                      *coolingTimeAvailable_%timeAvailableIncreaseRate(node) &
             &                      /timeAvailable
     end if
     ! Evaluate the cooling radius and its growth rate.
     radiusCooling   (i)=coolingRadius_%radius          (node)
     radiusGrowthRate(i)=coolingRadius_%radiusGrowthRate(node)
     call node%destroy()
     deallocate(node)
  end do
  ! Check that the test cases cover both regimes.
  call Assert("only part of the CGM can cool in the first cases",all(radiusCoolingExpected(             1:countPartial) < 0.99d0*radiusOuter(1:countPartial)),.true.)
  call Assert("all of the CGM can cool in the final cases"      ,all(radiusCoolingExpected(countPartial+1:countCases  ) == radiusOuter(countPartial+1:countCases)),.true.)
  call Assert("cooling radius"                                  ,radiusCooling   /radiusOuter,radiusCoolingExpected   /radiusOuter,absTol=1.0d-6)
  call Assert("cooling radius growth rate"                      ,radiusGrowthRate/radiusOuter,radiusGrowthRateExpected/radiusOuter,absTol=1.0d-6)
  ! End unit tests.
  call Unit_Tests_End_Group               ()
  call Unit_Tests_Finish                  ()
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  !![
  <objectDestructor name="cosmologyFunctions_"  />
  <objectDestructor name="darkMatterHaloScale_" />
  <objectDestructor name="coolingTime_"         />
  <objectDestructor name="coolingTimeAvailable_"/>
  <objectDestructor name="coolingRadius_"       />
  <objectDestructor name="radiation"            />
  !!]
end program Test_Cooling_Radius_Isothermal
