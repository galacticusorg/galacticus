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
Contains a program that tests primordial power spectrum calculations.
!!}

program Tests_Power_Spectrum_Primordial
  !!{RST
  Tests primordial power spectrum calculations.
  !!}
  use :: Cosmology_Functions                 , only : cosmologyFunctionsMatterLambda
  use :: Cosmology_Parameters                , only : cosmologyParametersSimple
  use :: Display                             , only : displayVerbositySet                     , verbosityLevelStandard
  use :: Error                               , only : Error_Handler_Register
  use :: Functions_Global_Utilities          , only : Functions_Global_Set
  use :: Numerical_Constants_Math            , only : Pi
  use :: Power_Spectra_Primordial            , only : powerSpectrumPrimordialCosmologicalCube , powerSpectrumPrimordialPiecewisePowerLaw, powerSpectrumPrimordialPowerLaw
  use :: Unit_Tests                          , only : Assert                                  , Unit_Tests_Begin_Group                  , Unit_Tests_End_Group           , Unit_Tests_Finish
  implicit none
  type            (powerSpectrumPrimordialPiecewisePowerLaw), pointer                 :: powerSpectrumPrimordial_
  type            (powerSpectrumPrimordialPowerLaw         ), pointer                 :: powerSpectrumPrimordialPowerLaw_
  type            (powerSpectrumPrimordialCosmologicalCube ), pointer                 :: powerSpectrumPrimordialCosmologicalCube_
  double precision                                          , parameter, dimension(4) :: wavenumbersCube                         =[1.2d0,1.5d0,1.6d0,1.7d0]
  double precision                                          , parameter               :: tolerance                               =1.0d-6                    , stepLogarithmic                =1.0d-4
  double precision                                          , parameter, dimension(4) :: wavenumbers                             =[0.1d0,3.0d0,5.0d0,20.0d0]
  double precision                                                     , dimension(4) :: logarithmicDerivative                                              , logarithmicDerivativeNumerical
  integer                                                                             :: i
  type            (cosmologyParametersSimple               ), pointer                 :: cosmologyParameters_
  type            (cosmologyFunctionsMatterLambda          ), pointer                 :: cosmologyFunctions_

  ! Initialize error handling and global functions.
  call Error_Handler_Register()
  call Functions_Global_Set  ()
  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Primordial power spectra")
  ! Test that index is correct.
  allocate(powerSpectrumPrimordial_)
  !![
  <referenceConstruct object="powerSpectrumPrimordial_">
   <constructor>
     powerSpectrumPrimordialPiecewisePowerLaw(                                                &amp;
      &amp;                                   index_             =[0.900d0,0.950d0, 1.000d0], &amp;
      &amp;                                   running            =[0.000d0,0.000d0, 0.000d0], &amp;
      &amp;                                   runningRunning     =[0.000d0,0.000d0, 0.000d0], &amp;
      &amp;                                   wavenumberReference=[        1.000d0,10.000d0]  &amp;
      &amp;                                  )
   </constructor>
  </referenceConstruct>
  !!]
  call Assert(                                                                                                                                                                         &
       &      'dlnPₚ/dlnk(k) = nₛ(k)'                                                                                                                                                , &
       &      [powerSpectrumPrimordial_%logarithmicDerivative(0.50d0),powerSpectrumPrimordial_%logarithmicDerivative(3.00d0),powerSpectrumPrimordial_%logarithmicDerivative(20.00d0)], &
       &      [                                               0.90d0 ,                                               0.95d0 ,                                                1.00d0 ], &
       &      relTol=1.0d-6                                                                                                                                                            &
       &     )
  !![
  <objectDestructor name="powerSpectrumPrimordial_"/>
  !!]
  ! Test that power spectrum is continuous.
  allocate(powerSpectrumPrimordial_)
  !![
  <referenceConstruct object="powerSpectrumPrimordial_">
   <constructor>
     powerSpectrumPrimordialPiecewisePowerLaw(                                                &amp;
      &amp;                                   index_             =[0.900d0,0.950d0, 1.000d0], &amp;
      &amp;                                   running            =[0.020d0,0.010d0, 0.000d0], &amp;
      &amp;                                   runningRunning     =[0.005d0,0.003d0, 0.000d0], &amp;
      &amp;                                   wavenumberReference=[        1.000d0,10.000d0]  &amp;
      &amp;                                  )
   </constructor>
  </referenceConstruct>
  !!]
  call Assert(                                                                                                                    &
       &      'Pₚ(k) continuous'                                                                                                , &
       &      [powerSpectrumPrimordial_%power(1.0d0*(1.0d0-tolerance)),powerSpectrumPrimordial_%power(10.0d0*(1.0d0-tolerance))], &
       &      [powerSpectrumPrimordial_%power(1.0d0*(1.0d0+tolerance)),powerSpectrumPrimordial_%power(10.0d0*(1.0d0+tolerance))], &
       &      relTol=2.0d0*tolerance                                                                                              &
       &     )
  ! Test that the logarithmic derivative matches a numerical derivative of the power spectrum when the index runs.
  do i=1,size(wavenumbers)
     logarithmicDerivativeNumerical(i)=+(                                                                           &
          &                              +log(powerSpectrumPrimordial_%power(wavenumbers(i)*exp(+stepLogarithmic))) &
          &                              -log(powerSpectrumPrimordial_%power(wavenumbers(i)*exp(-stepLogarithmic))) &
          &                             )                                                                           &
          &                            /2.0d0                                                                       &
          &                            /stepLogarithmic
     logarithmicDerivative         (i)=+powerSpectrumPrimordial_%logarithmicDerivative(wavenumbers(i))
  end do
  call Assert(                                &
       &      'dlnPₚ/dlnk(k) with running'  , &
       &      logarithmicDerivative         , &
       &      logarithmicDerivativeNumerical, &
       &      relTol=1.0d-6                   &
       &     )
  !![
  <objectDestructor name="powerSpectrumPrimordial_"/>
  !!]
  ! Test that the logarithmic derivative of the cosmological cube power spectrum matches a numerical derivative of the power
  ! spectrum. The cube length is chosen such that the minimum wavenumber is 1, so the test wavenumbers span both the
  ! 1 < k/k_min < √2 and √2 < k/k_min < √3 regimes.
  allocate(powerSpectrumPrimordialPowerLaw_        )
  allocate(powerSpectrumPrimordialCosmologicalCube_)
  !![
  <referenceConstruct object="powerSpectrumPrimordialPowerLaw_">
   <constructor>
     powerSpectrumPrimordialPowerLaw        (                                                           &amp;
      &amp;                                  index_                  =1.0d0                           , &amp;
      &amp;                                  running                 =0.0d0                           , &amp;
      &amp;                                  runningRunning          =0.0d0                           , &amp;
      &amp;                                  wavenumberReference     =1.0d0                           , &amp;
      &amp;                                  runningSmallScalesOnly  =.false.                           &amp;
      &amp;                                 )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="powerSpectrumPrimordialCosmologicalCube_">
   <constructor>
     powerSpectrumPrimordialCosmologicalCube(                                                           &amp;
      &amp;                                  lengthCube              =2.0d0*Pi                        , &amp;
      &amp;                                  wavenumberMinimumFactor =1.0d0                           , &amp;
      &amp;                                  powerSpectrumPrimordial_=powerSpectrumPrimordialPowerLaw_  &amp;
      &amp;                                 )
   </constructor>
  </referenceConstruct>
  !!]
  do i=1,size(wavenumbersCube)
     logarithmicDerivativeNumerical(i)=+(                                                                                               &
          &                              +log(powerSpectrumPrimordialCosmologicalCube_%power(wavenumbersCube(i)*exp(+stepLogarithmic))) &
          &                              -log(powerSpectrumPrimordialCosmologicalCube_%power(wavenumbersCube(i)*exp(-stepLogarithmic))) &
          &                             )                                                                                               &
          &                            /2.0d0                                                                                           &
          &                            /stepLogarithmic
     logarithmicDerivative         (i)=+powerSpectrumPrimordialCosmologicalCube_%logarithmicDerivative(wavenumbersCube(i))
  end do
  call Assert(                                         &
       &      'dlnPₚ/dlnk(k) for a cosmological cube', &
       &      logarithmicDerivative                  , &
       &      logarithmicDerivativeNumerical         , &
       &      relTol=1.0d-6                            &
       &     )
  !![
  <objectDestructor name="powerSpectrumPrimordialCosmologicalCube_"/>
  <objectDestructor name="powerSpectrumPrimordialPowerLaw_"        />
  !!]
  call Unit_Tests_End_Group()
  ! Test a transferred primordial power spectrum read from file, for each type of extrapolation.
  call Unit_Tests_Begin_Group("Transferred primordial power spectrum read from file")
  allocate(cosmologyParameters_)
  allocate(cosmologyFunctions_ )
  !![
  <referenceConstruct object="cosmologyParameters_">
   <constructor>
    cosmologyParametersSimple     (                                           &amp;
     &amp;                         OmegaMatter         = 0.30000d0          , &amp;
     &amp;                         OmegaBaryon         = 0.05000d0          , &amp;
     &amp;                         OmegaDarkEnergy     = 0.70000d0          , &amp;
     &amp;                         temperatureCMB      = 2.72548d0          , &amp;
     &amp;                         HubbleConstant      =70.00000d0            &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctions_" >
   <constructor>
    cosmologyFunctionsMatterLambda(                                           &amp;
     &amp;                         cosmologyParameters_=cosmologyParameters_  &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  !!]
  call checkTransferredFile('extrapolate')
  call checkTransferredFile('fix'        )
  call checkTransferredFile('zero'       )
  !![
  <objectDestructor name="cosmologyFunctions_" />
  <objectDestructor name="cosmologyParameters_"/>
  !!]
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()

contains

  subroutine checkTransferredFile(extrapolationType)
    !!{RST
    Check a transferred primordial power spectrum read from file with the given ``extrapolationType`` (used in both wavenumber
    and redshift). The tabulated power spectrum is a pure power law, :math:`P(k,z) = A k^n/(1+z)^2`, which linear interpolation in
    :math:`(\ln k, \ln t)` reproduces exactly at the tabulated redshifts.
    !!}
    use :: IO_HDF5                             , only : hdf5File                              , hdf5Group
    use :: ISO_Varying_String                  , only : varying_string                        , var_str  , operator(//), char
    use :: Power_Spectra_Primordial_Transferred, only : powerSpectrumPrimordialTransferredFile
    use :: Power_Spectrum_Normalizers          , only : powerSpectrumNormalizerIdentity
    implicit none
    character       (len=*                                 ), intent(in   )            :: extrapolationType
    double precision                                        , parameter, dimension(5)  :: wavenumberTable                    =[1.0d-2,1.0d-1,1.0d0,1.0d1,1.0d2]
    double precision                                        , parameter, dimension(3)  :: redshiftTable                      =[0.0d0,1.0d0,3.0d0]
    double precision                                        , parameter                :: amplitude                          =1.0d3                            , index_        =-1.5d0, &
         &                                                                                wavenumberLow                      =1.0d-3                           , wavenumberHigh=+1.0d3
    double precision                                                   , dimension(5,3) :: powerTable
    type            (powerSpectrumNormalizerIdentity       ), pointer                  :: powerSpectrumNormalizer_
    type            (powerSpectrumPrimordialTransferredFile), pointer                  :: powerSpectrumPrimordialTransferred_
    type            (varying_string                        )                           :: fileName
    double precision                                                                   :: timePresent                                                          , timeEarly
    integer                                                                            :: i

    ! Write the tabulated power spectrum to file. The file and group are closed when they are finalized at the end of this block.
    do i=1,size(redshiftTable)
       powerTable(:,i)=amplitude*wavenumberTable**index_/(1.0d0+redshiftTable(i))**2
    end do
    fileName=var_str('testSuite/outputs/powerSpectrumPrimordialTransferredFile_')//extrapolationType//'.hdf5'
    block
      type(hdf5File ) :: fileObject
      type(hdf5Group) :: groupParameters
      fileObject=hdf5File(char(fileName),overWrite=.true.,readOnly=.false.)
      call fileObject     %writeAttribute(1                                     ,'fileFormat'             )
      call fileObject     %writeAttribute(extrapolationType                     ,'extrapolationWavenumber')
      call fileObject     %writeAttribute(extrapolationType                     ,'extrapolationRedshift'  )
      call fileObject     %writeDataset  (wavenumberTable                       ,'wavenumber'             )
      call fileObject     %writeDataset  (redshiftTable                         ,'redshift'               )
      call fileObject     %writeDataset  (powerTable                            ,'power'                  )
      groupParameters=fileObject%openGroup('parameters')
      call groupParameters%writeAttribute(cosmologyParameters_%OmegaMatter    (),'OmegaMatter'            )
      call groupParameters%writeAttribute(cosmologyParameters_%OmegaDarkEnergy(),'OmegaDarkEnergy'        )
      call groupParameters%writeAttribute(cosmologyParameters_%OmegaBaryon    (),'OmegaBaryon'            )
      call groupParameters%writeAttribute(cosmologyParameters_%HubbleConstant (),'HubbleConstant'         )
      call groupParameters%writeAttribute(cosmologyParameters_%temperatureCMB (),'temperatureCMB'         )
    end block
    allocate(powerSpectrumNormalizer_           )
    allocate(powerSpectrumPrimordialTransferred_)
    !![
    <referenceConstruct object="powerSpectrumNormalizer_"           >
     <constructor>
      powerSpectrumNormalizerIdentity       (                                                   &amp;
       &amp;                                )
     </constructor>
    </referenceConstruct>
    <referenceConstruct object="powerSpectrumPrimordialTransferred_">
     <constructor>
      powerSpectrumPrimordialTransferredFile(                                                   &amp;
       &amp;                                 fileName                =fileName                , &amp;
       &amp;                                 cosmologyParameters_    =cosmologyParameters_    , &amp;
       &amp;                                 cosmologyFunctions_     =cosmologyFunctions_     , &amp;
       &amp;                                 powerSpectrumNormalizer_=powerSpectrumNormalizer_  &amp;
       &amp;                                )
     </constructor>
    </referenceConstruct>
    !!]
    timePresent=cosmologyFunctions_%cosmicTime(                                                1.0d0 )
    timeEarly  =cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(5.0d0))
    ! Within the table.
    call Assert(                                                                                                                                             &
         &      'P(k) within the table ('//extrapolationType//')'                                                                                          , &
         &      [powerSpectrumPrimordialTransferred_%power                (1.0d0,timePresent),powerSpectrumPrimordialTransferred_%power(3.0d0,timePresent)], &
         &      [amplitude                                                                   ,amplitude*3.0d0**index_                                     ], &
         &      relTol=1.0d-6                                                                                                                                &
         &     )
    call Assert(                                                                                                                                             &
         &      'dlnP/dlnk within the table ('//extrapolationType//')'                                                                                     , &
         &      powerSpectrumPrimordialTransferred_%logarithmicDerivative(3.0d0,timePresent)                                                               , &
         &      index_                                                                                                                                     , &
         &      relTol=1.0d-6                                                                                                                                &
         &     )
    ! Beyond the table.
    select case (extrapolationType)
    case ('extrapolate')
       call Assert(                                                                                                                                                                                                                                         &
            &      'P(k) beyond the table (extrapolate)'                                                                                                                                                                                                  , &
            &      [powerSpectrumPrimordialTransferred_%power                (wavenumberLow,timePresent),powerSpectrumPrimordialTransferred_%power                (wavenumberHigh,timePresent)                                                           ], &
            &      amplitude*[wavenumberLow,wavenumberHigh]**index_                                                                                                                                                                                       , &
            &      relTol=1.0d-6                                                                                                                                                                                                                            &
            &     )
       call Assert(                                                                                                                                                                                                                                         &
            &      'dlnP/dlnk beyond the table (extrapolate)'                                                                                                                                                                                             , &
            &      [powerSpectrumPrimordialTransferred_%logarithmicDerivative(wavenumberLow,timePresent),powerSpectrumPrimordialTransferred_%logarithmicDerivative(wavenumberHigh,timePresent)                                                           ], &
            &      [index_,index_]                                                                                                                                                                                                                        , &
            &      relTol=1.0d-6                                                                                                                                                                                                                            &
            &     )
    case ('fix'        )
       call Assert(                                                                                                                                                                                                                                         &
            &      'P(k) beyond the table (fix)'                                                                                                                                                                                                          , &
            &      [powerSpectrumPrimordialTransferred_%power                (wavenumberLow,timePresent),powerSpectrumPrimordialTransferred_%power                (wavenumberHigh,timePresent)                                                           ], &
            &      amplitude*[wavenumberTable(1),wavenumberTable(size(wavenumberTable))]**index_                                                                                                                                                          , &
            &      relTol=1.0d-6                                                                                                                                                                                                                            &
            &     )
       call Assert(                                                                                                                                                                                                                                         &
            &      'dlnP/dlnk beyond the table (fix)'                                                                                                                                                                                                     , &
            &      [powerSpectrumPrimordialTransferred_%logarithmicDerivative(wavenumberLow,timePresent),powerSpectrumPrimordialTransferred_%logarithmicDerivative(wavenumberHigh,timePresent)                                                           ], &
            &      [0.0d0,0.0d0]                                                                                                                                                                                                                          , &
            &      absTol=1.0d-12                                                                                                                                                                                                                           &
            &     )
    case ('zero'       )
       call Assert(                                                                                                                                                                                                                                         &
            &      'P(k) beyond the table (zero)'                                                                                                                                                                                                         , &
            &      [powerSpectrumPrimordialTransferred_%power                (wavenumberLow,timePresent),powerSpectrumPrimordialTransferred_%power                (wavenumberHigh,timePresent),powerSpectrumPrimordialTransferred_%power(1.0d0,timeEarly)], &
            &      [0.0d0,0.0d0,0.0d0]                                                                                                                                                                                                                    , &
            &      absTol=1.0d-30                                                                                                                                                                                                                           &
            &     )
       call Assert(                                                                                                                                                                                                                                         &
            &      'dlnP/dlnk beyond the table (zero)'                                                                                                                                                                                                    , &
            &      [powerSpectrumPrimordialTransferred_%logarithmicDerivative(wavenumberLow,timePresent),powerSpectrumPrimordialTransferred_%logarithmicDerivative(wavenumberHigh,timePresent)                                                           ], &
            &      [0.0d0,0.0d0]                                                                                                                                                                                                                          , &
            &      absTol=1.0d-12                                                                                                                                                                                                                           &
            &     )
    end select
    !![
    <objectDestructor name="powerSpectrumPrimordialTransferred_"/>
    <objectDestructor name="powerSpectrumNormalizer_"           />
    !!]
    return
  end subroutine checkTransferredFile

end program Tests_Power_Spectrum_Primordial
