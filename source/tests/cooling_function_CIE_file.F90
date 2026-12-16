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


!+    Contributions to this file made by: Claude.

!!{RST
Contains a program which tests the :galacticus-class:`coolingFunctionCIEFile` and :galacticus-class:`chemicalStateCIEFile` classes.
!!}

program Test_Cooling_Function_CIE_File
  !!{RST
  Tests the :galacticus-class:`coolingFunctionCIEFile` and :galacticus-class:`chemicalStateCIEFile` classes, using tables
  written by this program. The tabulated cooling function and electron density are piecewise power laws in temperature, with a
  different slope in each interval, so that the expected values and slopes, both within and beyond the tabulated range, are
  known exactly.

  Two properties are tested:

  * temperature extrapolation: for the ``extrapolate`` option the cooling function is extrapolated as a power law, with the
    slope of the end interval, and its reported logarithmic slope agrees with a numerical derivative of the cooling function
    itself; for the ``fix`` option the quantity is held fixed at its end-point value, and its slope is zero. At zero temperature
    (used to indicate that no temperature is defined), which a power law can not reach, ``extrapolate`` gives the end-point
    value. The electron density, being bounded, is held fixed beyond the table for both options;
  * that results do not depend on the order in which temperatures and metallicities are requested - the interpolating factors
    are memoized, and a request at one temperature or metallicity must not be answered with the factors computed for another.
  !!}
  use :: Abundances_Structure         , only : abundances                  , metallicityTypeLinearByMassSolar
  use :: Chemical_Abundances_Structure, only : chemicalAbundances          , zeroChemicalAbundances
  use :: Chemical_States              , only : chemicalStateCIEFile
  use :: Cooling_Functions            , only : coolingFunctionCIEFile
  use :: Display                      , only : displayVerbositySet         , verbosityLevelStandard
  use :: Events_Hooks                 , only : eventsHooksInitialize
  use :: Galacticus_Nodes             , only : nodeClassHierarchyInitialize, nodeComponentBasic               , treeNode                           , nodeClassHierarchyFinalize
  use :: Input_Parameters             , only : inputParameters
  use :: ISO_Varying_String           , only : var_str
  use :: Node_Components              , only : Node_Components_Initialize  , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Radiation_Fields             , only : radiationFieldNull
  use :: Unit_Tests                   , only : Assert                      , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  type            (treeNode              ), pointer                 :: node
  class           (nodeComponentBasic    ), pointer                 :: basic
  type            (coolingFunctionCIEFile)                          :: coolingFunctionExtrapolate, coolingFunctionFix             , &
       &                                                               coolingFunctionOrder      , coolingFunctionOrderMetallicity
  type            (chemicalStateCIEFile  )                          :: chemicalStateExtrapolate  , chemicalStateFix               , &
       &                                                               chemicalStateOrder        , chemicalStateOrderMetallicity
  type            (radiationFieldNull    )                          :: radiation
  type            (abundances            )                          :: gasAbundances             , gasAbundancesSolar
  type            (chemicalAbundances    )                          :: chemicalDensities
  type            (inputParameters       )                          :: parameters
  ! The tabulation: temperatures [K], and the logarithmic slopes of the cooling function and electron density in each interval.
  integer                                 , parameter               :: countTemperatures         =4
  double precision                        , parameter, dimension(4) :: temperatures              =[1.0d4,1.0d5,1.0d6,1.0d7]
  double precision                        , parameter, dimension(3) :: slopesCooling             =[2.0d0,-1.0d0,0.5d0]           , &
       &                                                               slopesElectron            =[3.0d0,+1.0d0,0.1d0]
  ! Values at the lowest tabulated temperature: cooling function [erg cm³ s⁻¹] and electron density relative to hydrogen.
  double precision                        , parameter               :: coolingFunctionMinimum    =1.0d-23                        , &
       &                                                               electronDensityMinimum    =1.0d-04
  ! Temperatures [K] below, within, and above the tabulated range.
  double precision                        , parameter               :: temperatureLow            =1.0d3                          , &
       &                                                               temperatureWithin         =3.0d5                          , &
       &                                                               temperatureHigh           =1.0d8
  ! Temperatures [K] in the first and last intervals, used to test the order independence of results.
  double precision                        , parameter               :: temperatureFirstInterval  =3.0d4                          , &
       &                                                               temperatureLastInterval   =3.0d6
  ! At Solar metallicity the electron density has a logarithmic slope larger by this amount, and the cumulative fraction of power
  ! emitted below the second continuum energy is larger by this amount, than at zero metallicity.
  double precision                        , parameter               :: slopeOffsetSolar          =0.5d0                          , &
       &                                                               fractionOffsetSolar       =0.05d0
  ! Energies [keV] of the tabulated continuum.
  double precision                        , parameter, dimension(3) :: energiesContinuum         =[0.1d0,1.0d0,10.0d0]
  ! Logarithmic step used in the numerical derivatives.
  double precision                        , parameter               :: stepLogarithmic           =1.0d-4
  double precision                        , parameter               :: numberDensityHydrogen     =1.0d0
  character       (len=*                 ), parameter               :: fileNameCoolingExtrapolate='testSuite/outputs/coolingFunctionCIEFileExtrapolate.hdf5', &
       &                                                               fileNameCoolingFix        ='testSuite/outputs/coolingFunctionCIEFileFix.hdf5'        , &
       &                                                               fileNameChemicalExtrapolate='testSuite/outputs/chemicalStateCIEFileExtrapolate.hdf5' , &
       &                                                               fileNameChemicalFix       ='testSuite/outputs/chemicalStateCIEFileFix.hdf5'
  double precision                        , dimension(4)            :: coolingFunctionTabulated  , electronDensityTabulated
  integer                                                           :: i

  ! Initialize.
  parameters=inputParameters()
  call displayVerbositySet              (verbosityLevelStandard)
  call eventsHooksInitialize            (                      )
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  call nodeClassHierarchyInitialize     (parameters            )
  call Node_Components_Initialize       (parameters            )
  call Node_Components_Thread_Initialize(parameters            )
  node  => treeNode      (                 )
  basic => node    %basic(autoCreate=.true.)
  call basic%timeSet            (13.8d0)
  call basic%timeLastIsolatedSet(13.8d0)
  radiation        =radiationFieldNull()
  chemicalDensities=zeroChemicalAbundances
  call gasAbundances     %metallicitySet(0.0d0,metallicityType=metallicityTypeLinearByMassSolar)
  call gasAbundancesSolar%metallicitySet(1.0d0,metallicityType=metallicityTypeLinearByMassSolar)
  ! Construct the tabulations as piecewise power laws.
  coolingFunctionTabulated(1)=coolingFunctionMinimum
  electronDensityTabulated(1)=electronDensityMinimum
  do i=2,countTemperatures
     coolingFunctionTabulated(i)=coolingFunctionTabulated(i-1)*(temperatures(i)/temperatures(i-1))**slopesCooling (i-1)
     electronDensityTabulated(i)=electronDensityTabulated(i-1)*(temperatures(i)/temperatures(i-1))**slopesElectron(i-1)
  end do
  call tablesWrite(fileNameCoolingExtrapolate,fileNameChemicalExtrapolate,'extrapolate')
  call tablesWrite(fileNameCoolingFix        ,fileNameChemicalFix        ,'fix'        )
  coolingFunctionExtrapolate=coolingFunctionCIEFile(var_str(fileNameCoolingExtrapolate ))
  coolingFunctionFix        =coolingFunctionCIEFile(var_str(fileNameCoolingFix         ))
  coolingFunctionOrder      =coolingFunctionCIEFile(var_str(fileNameCoolingExtrapolate ))
  chemicalStateExtrapolate  =chemicalStateCIEFile  (        fileNameChemicalExtrapolate )
  chemicalStateFix          =chemicalStateCIEFile  (        fileNameChemicalFix         )
  chemicalStateOrder        =chemicalStateCIEFile  (        fileNameChemicalExtrapolate )
  coolingFunctionOrderMetallicity=coolingFunctionCIEFile(var_str(fileNameCoolingExtrapolate ))
  chemicalStateOrderMetallicity  =chemicalStateCIEFile  (        fileNameChemicalExtrapolate )
  call Unit_Tests_Begin_Group("CIE file tables")
  ! Cooling function.
  call Unit_Tests_Begin_Group("Cooling function: extrapolate")
  call Assert('value within the table'      ,coolingFunctionExtrapolate%coolingFunction                   (node,numberDensityHydrogen,temperatureWithin,gasAbundances,chemicalDensities,radiation),coolingFunctionTabulated(2)*(temperatureWithin/temperatures(2))**slopesCooling(2),relTol=1.0d-9)
  call Assert('slope within the table'      ,coolingFunctionExtrapolate%coolingFunctionTemperatureLogSlope(node,numberDensityHydrogen,temperatureWithin,gasAbundances,chemicalDensities,radiation),                                                       slopesCooling(2),relTol=1.0d-9)
  call Assert('value below the table'       ,coolingFunctionExtrapolate%coolingFunction                   (node,numberDensityHydrogen,temperatureLow   ,gasAbundances,chemicalDensities,radiation),coolingFunctionTabulated(1)*(temperatureLow   /temperatures(1))**slopesCooling(1),relTol=1.0d-9)
  call Assert('slope below the table'       ,coolingFunctionExtrapolate%coolingFunctionTemperatureLogSlope(node,numberDensityHydrogen,temperatureLow   ,gasAbundances,chemicalDensities,radiation),                                                       slopesCooling(1),relTol=1.0d-9)
  call Assert('slope is consistent below'   ,coolingFunctionExtrapolate%coolingFunctionTemperatureLogSlope(node,numberDensityHydrogen,temperatureLow   ,gasAbundances,chemicalDensities,radiation),slopeCoolingNumerical(coolingFunctionExtrapolate,temperatureLow ),absTol=1.0d-6)
  call Assert('value above the table'       ,coolingFunctionExtrapolate%coolingFunction                   (node,numberDensityHydrogen,temperatureHigh  ,gasAbundances,chemicalDensities,radiation),coolingFunctionTabulated(4)*(temperatureHigh  /temperatures(4))**slopesCooling(3),relTol=1.0d-9)
  call Assert('slope above the table'       ,coolingFunctionExtrapolate%coolingFunctionTemperatureLogSlope(node,numberDensityHydrogen,temperatureHigh  ,gasAbundances,chemicalDensities,radiation),                                                       slopesCooling(3),relTol=1.0d-9)
  call Assert('slope is consistent above'   ,coolingFunctionExtrapolate%coolingFunctionTemperatureLogSlope(node,numberDensityHydrogen,temperatureHigh  ,gasAbundances,chemicalDensities,radiation),slopeCoolingNumerical(coolingFunctionExtrapolate,temperatureHigh),absTol=1.0d-6)
  ! Zero temperature (used to indicate that no temperature is defined) can not be reached by a power law, and so takes the value
  ! at the end of the table.
  call Assert('value at zero temperature'   ,coolingFunctionExtrapolate%coolingFunction                   (node,numberDensityHydrogen,0.0d0            ,gasAbundances,chemicalDensities,radiation),coolingFunctionTabulated(1)                                                     ,relTol=1.0d-9)
  call Assert('slope at zero temperature'   ,coolingFunctionExtrapolate%coolingFunctionTemperatureLogSlope(node,numberDensityHydrogen,0.0d0            ,gasAbundances,chemicalDensities,radiation),                                                       slopesCooling(1),relTol=1.0d-9)
  call Unit_Tests_End_Group()
  call Unit_Tests_Begin_Group("Cooling function: fix")
  call Assert('value below the table'       ,coolingFunctionFix        %coolingFunction                   (node,numberDensityHydrogen,temperatureLow   ,gasAbundances,chemicalDensities,radiation),coolingFunctionTabulated(1)                                                     ,relTol=1.0d-9)
  call Assert('slope below the table'       ,coolingFunctionFix        %coolingFunctionTemperatureLogSlope(node,numberDensityHydrogen,temperatureLow   ,gasAbundances,chemicalDensities,radiation),0.0d0                                                                           ,absTol=1.0d-9)
  call Assert('value above the table'       ,coolingFunctionFix        %coolingFunction                   (node,numberDensityHydrogen,temperatureHigh  ,gasAbundances,chemicalDensities,radiation),coolingFunctionTabulated(4)                                                     ,relTol=1.0d-9)
  call Assert('slope above the table'       ,coolingFunctionFix        %coolingFunctionTemperatureLogSlope(node,numberDensityHydrogen,temperatureHigh  ,gasAbundances,chemicalDensities,radiation),0.0d0                                                                           ,absTol=1.0d-9)
  call Unit_Tests_End_Group()
  ! Electron density.
  call Unit_Tests_Begin_Group("Electron density: extrapolate")
  ! Densities relative to hydrogen are bounded, so "extrapolate" holds them fixed beyond the table, as for "fix".
  call Assert('value within the table'      ,chemicalStateExtrapolate  %electronDensity                   (     numberDensityHydrogen,temperatureWithin,gasAbundances,                  radiation),electronDensityTabulated(2)*(temperatureWithin/temperatures(2))**slopesElectron(2),relTol=1.0d-9)
  call Assert('value below the table'       ,chemicalStateExtrapolate  %electronDensity                   (     numberDensityHydrogen,temperatureLow   ,gasAbundances,                  radiation),electronDensityTabulated(1)                                                       ,relTol=1.0d-9)
  call Assert('slope below the table'       ,chemicalStateExtrapolate  %electronDensityTemperatureLogSlope(     numberDensityHydrogen,temperatureLow   ,gasAbundances,                  radiation),0.0d0                                                                             ,absTol=1.0d-9)
  call Assert('slope is consistent below'   ,chemicalStateExtrapolate  %electronDensityTemperatureLogSlope(     numberDensityHydrogen,temperatureLow   ,gasAbundances,                  radiation),slopeElectronNumerical(chemicalStateExtrapolate,temperatureLow ),absTol=1.0d-6)
  call Assert('value above the table'       ,chemicalStateExtrapolate  %electronDensity                   (     numberDensityHydrogen,temperatureHigh  ,gasAbundances,                  radiation),electronDensityTabulated(4)                                                       ,relTol=1.0d-9)
  call Assert('slope above the table'       ,chemicalStateExtrapolate  %electronDensityTemperatureLogSlope(     numberDensityHydrogen,temperatureHigh  ,gasAbundances,                  radiation),0.0d0                                                                             ,absTol=1.0d-9)
  call Assert('slope is consistent above'   ,chemicalStateExtrapolate  %electronDensityTemperatureLogSlope(     numberDensityHydrogen,temperatureHigh  ,gasAbundances,                  radiation),slopeElectronNumerical(chemicalStateExtrapolate,temperatureHigh),absTol=1.0d-6)
  call Assert('value at zero temperature'   ,chemicalStateExtrapolate  %electronDensity                   (     numberDensityHydrogen,0.0d0            ,gasAbundances,                  radiation),electronDensityTabulated(1)                                                       ,relTol=1.0d-9)
  call Assert('slope at zero temperature'   ,chemicalStateExtrapolate  %electronDensityTemperatureLogSlope(     numberDensityHydrogen,0.0d0            ,gasAbundances,                  radiation),0.0d0                                                                             ,absTol=1.0d-9)
  call Unit_Tests_End_Group()
  call Unit_Tests_Begin_Group("Electron density: fix")
  call Assert('value below the table'       ,chemicalStateFix          %electronDensity                   (     numberDensityHydrogen,temperatureLow   ,gasAbundances,                  radiation),electronDensityTabulated(1)                                                       ,relTol=1.0d-9)
  call Assert('slope below the table'       ,chemicalStateFix          %electronDensityTemperatureLogSlope(     numberDensityHydrogen,temperatureLow   ,gasAbundances,                  radiation),0.0d0                                                                             ,absTol=1.0d-9)
  call Unit_Tests_End_Group()
  ! Order independence. Each sequence first evaluates at a temperature in the first interval, then evaluates some other quantity
  ! in the last interval, then asks for a quantity at the first temperature again - which must be computed for the first interval.
  call Unit_Tests_Begin_Group("Order independence")
  call Assert('cooling function value'      ,coolingFunctionOrder      %coolingFunction                   (node,numberDensityHydrogen,temperatureFirstInterval,gasAbundances,chemicalDensities,radiation),coolingFunctionTabulated(1)*(temperatureFirstInterval/temperatures(1))**slopesCooling(1),relTol=1.0d-9)
  call Assert('fraction in band (last interval)' ,coolingFunctionOrder %coolingFunctionFractionInBand     (node,numberDensityHydrogen,temperatureLastInterval ,gasAbundances,chemicalDensities,radiation,energiesContinuum(1),energiesContinuum(2)),fractionInBandExpected(temperatureLastInterval ),relTol=1.0d-9)
  call Assert('fraction in band (first interval)',coolingFunctionOrder %coolingFunctionFractionInBand     (node,numberDensityHydrogen,temperatureFirstInterval,gasAbundances,chemicalDensities,radiation,energiesContinuum(1),energiesContinuum(2)),fractionInBandExpected(temperatureFirstInterval),relTol=1.0d-9)
  call Assert('cooling function slope'      ,coolingFunctionOrder      %coolingFunctionTemperatureLogSlope(node,numberDensityHydrogen,temperatureFirstInterval,gasAbundances,chemicalDensities,radiation),slopesCooling (1),relTol=1.0d-9)
  call Assert('electron density value'      ,chemicalStateOrder        %electronDensity                   (     numberDensityHydrogen,temperatureFirstInterval,gasAbundances,                  radiation),electronDensityTabulated(1)*(temperatureFirstInterval/temperatures(1))**slopesElectron(1),relTol=1.0d-9)
  call Assert('electron density slope (last interval)' ,chemicalStateOrder%electronDensityTemperatureLogSlope(numberDensityHydrogen,temperatureLastInterval ,gasAbundances,                  radiation),slopesElectron(3),relTol=1.0d-9)
  call Assert('electron density slope (first interval)',chemicalStateOrder%electronDensityTemperatureLogSlope(numberDensityHydrogen,temperatureFirstInterval,gasAbundances,                  radiation),slopesElectron(1),relTol=1.0d-9)
  call Unit_Tests_End_Group()
  ! As above, but alternating between zero and Solar metallicity at a fixed temperature.
  call Unit_Tests_Begin_Group("Order independence: metallicity")
  call Assert('cooling function value'      ,coolingFunctionOrderMetallicity%coolingFunction              (node,numberDensityHydrogen,temperatureFirstInterval,gasAbundances     ,chemicalDensities,radiation),coolingFunctionTabulated(1)*(temperatureFirstInterval/temperatures(1))**slopesCooling(1),relTol=1.0d-9)
  call Assert('fraction in band (Solar)'    ,coolingFunctionOrderMetallicity%coolingFunctionFractionInBand(node,numberDensityHydrogen,temperatureFirstInterval,gasAbundancesSolar,chemicalDensities,radiation,energiesContinuum(1),energiesContinuum(2)),fractionInBandExpected(temperatureFirstInterval)+fractionOffsetSolar,relTol=1.0d-9)
  call Assert('fraction in band (zero)'     ,coolingFunctionOrderMetallicity%coolingFunctionFractionInBand(node,numberDensityHydrogen,temperatureFirstInterval,gasAbundances     ,chemicalDensities,radiation,energiesContinuum(1),energiesContinuum(2)),fractionInBandExpected(temperatureFirstInterval)                    ,relTol=1.0d-9)
  call Assert('electron density value'      ,chemicalStateOrderMetallicity  %electronDensity                   (numberDensityHydrogen,temperatureFirstInterval,gasAbundances     ,                  radiation),electronDensityTabulated(1)*(temperatureFirstInterval/temperatures(1))**slopesElectron(1),relTol=1.0d-9)
  call Assert('electron density slope (Solar)',chemicalStateOrderMetallicity%electronDensityTemperatureLogSlope(numberDensityHydrogen,temperatureFirstInterval,gasAbundancesSolar,                  radiation),slopesElectron(1)+slopeOffsetSolar,relTol=1.0d-9)
  call Assert('electron density slope (zero)' ,chemicalStateOrderMetallicity%electronDensityTemperatureLogSlope(numberDensityHydrogen,temperatureFirstInterval,gasAbundances     ,                  radiation),slopesElectron(1)                 ,relTol=1.0d-9)
  call Unit_Tests_End_Group()
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  ! Clean up.
  call node%destroy()
  deallocate(node)
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()

contains

  subroutine tablesWrite(fileNameCooling,fileNameChemical,extrapolationType)
    !!{RST
    Write cooling function and chemical state tables, with the given temperature extrapolation type.
    !!}
    use :: IO_HDF5, only : hdf5File, hdf5Dataset
    implicit none
    character       (len=*), intent(in   )    :: fileNameCooling  , fileNameChemical, &
         &                                       extrapolationType
    double precision       , dimension(2,4  ) :: coolingRate      , electronDensity
    double precision       , dimension(2,4,3) :: powerCumulative
    integer                                   :: j

    ! Two metallicities (zero and Solar). The cooling function is the same for both, while the electron density and the emitted
    ! power differ, so that results computed at the wrong metallicity can be detected.
    do j=1,countTemperatures
       coolingRate    (:,j  )=coolingFunctionTabulated(j)
       electronDensity(1,j  )=electronDensityTabulated(j)
       electronDensity(2,j  )=electronDensityTabulated(j)*(temperatures(j)/temperatures(1))**slopeOffsetSolar
       ! The cumulative fraction of power emitted below the second continuum energy differs in each temperature interval.
       powerCumulative(:,j,1)=0.0d0
       powerCumulative(1,j,2)=0.1d0*dble(j)
       powerCumulative(2,j,2)=0.1d0*dble(j)+fractionOffsetSolar
       powerCumulative(:,j,3)=1.0d0
    end do
    write1: block
      type(hdf5File   ) :: file
      type(hdf5Dataset) :: dataset
      file=hdf5File(fileNameCooling,overWrite=.true.,readOnly=.false.)
      call file   %writeAttribute(1                                       ,'fileFormat'                                              )
      call file   %writeDataset  ([-999.0d0,0.0d0]                        ,'metallicity'                     ,datasetReturned=dataset)
      call dataset%writeAttribute('fix'                                   ,'extrapolateLow'                                          )
      call dataset%writeAttribute('fix'                                   ,'extrapolateHigh'                                         )
      call file   %writeDataset  (temperatures                            ,'temperature'                     ,datasetReturned=dataset)
      call dataset%writeAttribute(extrapolationType                       ,'extrapolateLow'                                          )
      call dataset%writeAttribute(extrapolationType                       ,'extrapolateHigh'                                         )
      call file   %writeDataset  (coolingRate                             ,'coolingRate'                                             )
      call file   %writeDataset  (energiesContinuum                       ,'energyContinuum'                                         )
      call file   %writeDataset  (powerCumulative                         ,'powerEmittedFractionalCumulative'                        )
    end block write1
    write2: block
      type(hdf5File   ) :: file
      type(hdf5Dataset) :: dataset
      file=hdf5File(fileNameChemical,overWrite=.true.,readOnly=.false.)
      call file   %writeAttribute(1                                       ,'fileFormat'                                              )
      call file   %writeDataset  ([-999.0d0,0.0d0]                        ,'metallicity'                     ,datasetReturned=dataset)
      call dataset%writeAttribute('fix'                                   ,'extrapolateLow'                                          )
      call dataset%writeAttribute('fix'                                   ,'extrapolateHigh'                                         )
      call file   %writeDataset  (temperatures                            ,'temperature'                     ,datasetReturned=dataset)
      call dataset%writeAttribute(extrapolationType                       ,'extrapolateLow'                                          )
      call dataset%writeAttribute(extrapolationType                       ,'extrapolateHigh'                                         )
      call file   %writeDataset  (electronDensity                         ,'electronDensity'                                         )
    end block write2
    return
  end subroutine tablesWrite

  double precision function slopeCoolingNumerical(coolingFunction_,temperature)
    !!{RST
    Numerical logarithmic derivative of the cooling function with respect to temperature.
    !!}
    implicit none
    type            (coolingFunctionCIEFile), intent(inout) :: coolingFunction_
    double precision                        , intent(in   ) :: temperature

    slopeCoolingNumerical=+(                                                                                                                                               &
         &                  +log(coolingFunction_%coolingFunction(node,numberDensityHydrogen,temperature*exp(+stepLogarithmic),gasAbundances,chemicalDensities,radiation)) &
         &                  -log(coolingFunction_%coolingFunction(node,numberDensityHydrogen,temperature*exp(-stepLogarithmic),gasAbundances,chemicalDensities,radiation)) &
         &                 )                                                                                                                                               &
         &                /2.0d0                                                                                                                                           &
         &                /stepLogarithmic
    return
  end function slopeCoolingNumerical

  double precision function slopeElectronNumerical(chemicalState_,temperature)
    !!{RST
    Numerical logarithmic derivative of the electron density with respect to temperature.
    !!}
    implicit none
    type            (chemicalStateCIEFile), intent(inout) :: chemicalState_
    double precision                      , intent(in   ) :: temperature

    slopeElectronNumerical=+(                                                                                                                      &
         &                   +log(chemicalState_%electronDensity(numberDensityHydrogen,temperature*exp(+stepLogarithmic),gasAbundances,radiation)) &
         &                   -log(chemicalState_%electronDensity(numberDensityHydrogen,temperature*exp(-stepLogarithmic),gasAbundances,radiation)) &
         &                  )                                                                                                                      &
         &                 /2.0d0                                                                                                                  &
         &                 /stepLogarithmic
    return
  end function slopeElectronNumerical

  double precision function fractionInBandExpected(temperature)
    !!{RST
    The expected fraction of power emitted between the first two continuum energies, interpolated linearly in the logarithm of
    temperature.
    !!}
    implicit none
    double precision, intent(in   ) :: temperature
    integer                         :: j
    double precision                :: h

    j=min(int(log10(temperature/temperatures(1)))+1,countTemperatures-1)
    h=log10(temperature/temperatures(j))
    fractionInBandExpected=0.1d0*(dble(j)+h)
    return
  end function fractionInBandExpected

end program Test_Cooling_Function_CIE_File
