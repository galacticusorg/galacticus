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
Implements a nonlinear power spectrum class in which the nonlinear power spectrum is computed using the code of :cite:t:`moran_mira-titan_2023`.
!!}

  use :: Cosmological_Density_Field, only : cosmologicalMassVarianceClass
  use :: Cosmology_Functions       , only : cosmologyFunctionsClass
  use :: Cosmology_Parameters      , only : cosmologyParametersClass
  use :: File_Utilities            , only : lockDescriptor
  use :: Numerical_Interpolation   , only : interpolator
  use :: Power_Spectra_Primordial  , only : powerSpectrumPrimordialClass

  !![
  <powerSpectrumNonlinear name="powerSpectrumNonlinearCosmicEmu" docformat="rst">
   <description>
   Provides a nonlinear power spectrum class in which the power spectrum is computed using the code of :cite:t:`moran_mira-titan_2023`. The CosmicEmu code will be downloaded, compiled and run as necessary if this option is utilized.
   </description>
  </powerSpectrumNonlinear>
  !!]
  type, extends(powerSpectrumNonlinearClass) :: powerSpectrumNonlinearCosmicEmu
     !!{RST
     A nonlinear power spectrum class in which the nonlinear power spectrum is computed using the code of :cite:t:`moran_mira-titan_2023`.
     !!}
     private
     integer                                                                    :: wavenumberCount
     double precision                               , allocatable, dimension(:) :: powerSpectrumTable                 , wavenumberTable
     type            (interpolator                 ), allocatable               :: interpolator_
     double precision                                                           :: timePrevious
     type            (lockDescriptor               )                            :: fileLock
     class           (cosmologyFunctionsClass      ), pointer                   :: cosmologyFunctions_       => null()
     class           (cosmologyParametersClass     ), pointer                   :: cosmologyParameters_      => null()
     class           (powerSpectrumPrimordialClass ), pointer                   :: powerSpectrumPrimordial_  => null()
     class           (cosmologicalMassVarianceClass), pointer                   :: cosmologicalMassVariance_ => null()
   contains
     final     ::          cosmicEmuDestructor
     procedure :: value => cosmicEmuValue
  end type powerSpectrumNonlinearCosmicEmu

  interface powerSpectrumNonlinearCosmicEmu
     !!{RST
     Constructors for the :galacticus-class:`powerSpectrumNonlinearCosmicEmu` nonlinear power spectrum class.
     !!}
     module procedure cosmicEmuConstructorParameters
     module procedure cosmicEmuConstructorInternal
  end interface powerSpectrumNonlinearCosmicEmu

  ! Wavenumber range used for testing shape of primordial power spectrum.
  double precision, parameter :: wavenumberLong        =0.01d+0, wavenumberShort=1.0d0
  ! Tolerance within which the dark energy equation of state must match the CPL form, w(a)=w₀+w_a(1-a), assumed by CosmicEmu,
  ! along with the expansion factor at which that form is tested.
  double precision, parameter :: toleranceEquationState=1.00d-3
  double precision, parameter :: expansionFactorTest   =0.50d+0

  ! Generate a source digest.
  !![
  <sourceDigest name="cosmicEmuSourceDigest"/>
  !!]

contains

  function cosmicEmuConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the cosmicEmu nonlinear power spectrum class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (powerSpectrumNonlinearCosmicEmu)                :: self
    type (inputParameters                ), intent(inout) :: parameters
    class(cosmologyFunctionsClass        ), pointer       :: cosmologyFunctions_
    class(cosmologyParametersClass       ), pointer       :: cosmologyParameters_
    class(powerSpectrumPrimordialClass   ), pointer       :: powerSpectrumPrimordial_
    class(cosmologicalMassVarianceClass  ), pointer       :: cosmologicalMassVariance_

    ! Check and read parameters.
    ! Construct required objects.
    !![
    <objectBuilder class="cosmologyFunctions"       name="cosmologyFunctions_"       source="parameters"/>
    <objectBuilder class="cosmologyParameters"      name="cosmologyParameters_"      source="parameters"/>
    <objectBuilder class="powerSpectrumPrimordial"  name="powerSpectrumPrimordial_"  source="parameters"/>
    <objectBuilder class="cosmologicalMassVariance" name="cosmologicalMassVariance_" source="parameters"/>
    !!]
    ! Call the internal constructor.
    self=powerSpectrumNonlinearCosmicEmu(cosmologyFunctions_,cosmologyParameters_,powerSpectrumPrimordial_,cosmologicalMassVariance_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"      />
    <objectDestructor name="cosmologyParameters_"     />
    <objectDestructor name="powerSpectrumPrimordial_" />
    <objectDestructor name="cosmologicalMassVariance_"/>
    !!]
    return
  end function cosmicEmuConstructorParameters

  function cosmicEmuConstructorInternal(cosmologyFunctions_,cosmologyParameters_,powerSpectrumPrimordial_,cosmologicalMassVariance_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`powerSpectrumNonlinearCosmicEmu` nonlinear power spectrum class.
    !!}
    use :: Error               , only : Error_Report
    use :: Numerical_Comparison, only : Values_Differ
    implicit none
    type            (powerSpectrumNonlinearCosmicEmu)                        :: self
    class           (cosmologyFunctionsClass        ), intent(in   ), target :: cosmologyFunctions_
    class           (cosmologyParametersClass       ), intent(in   ), target :: cosmologyParameters_
    class           (powerSpectrumPrimordialClass   ), intent(in   ), target :: powerSpectrumPrimordial_
    class           (cosmologicalMassVarianceClass  ), intent(in   ), target :: cosmologicalMassVariance_
    double precision                                                         :: equationOfState0         , equationOfStateA, &
         &                                                                      equationOfStateTest
    !![
    <constructorAssign variables="*cosmologyFunctions_, *cosmologyParameters_, *powerSpectrumPrimordial_, *cosmologicalMassVariance_"/>
    !!]

    ! Initialize state.
    self%timePrevious=-1.0d0
    ! Check that this is a flat cosmology.
    if     (                                                                                      &
         &  Values_Differ(                                                                        &
         &                +self%cosmologyParameters_%OmegaMatter    ()                            &
         &                +self%cosmologyParameters_%OmegaDarkEnergy()                         ,  &
         &                       1.0d+0                                                        ,  &
         &                absTol=1.0d-3                                                           &
         &               )                                                                        &
         & )                                                                                      &
         & call Error_Report(                                                                     &
         &                   'this method is applicable only to flat matter+dark energy models'// &
         &                    {introspection:location}                                            &
         &                  )
    ! Check that the primordial power spectrum has no running of the spectral index.
    if     (                                                                                                    &
         &  Values_Differ(                                                                                      &
         &                self%powerSpectrumPrimordial_%logarithmicDerivative(wavenumberShort),                 &
         &                self%powerSpectrumPrimordial_%logarithmicDerivative(wavenumberLong ),                 &
         &                relTol=1.0d-3                                                                         &
         &               )                                                                                      &
         & )                                                                                                    &
         & call Error_Report(                                                                                   &
         &                   'this method is applicable only to models with no running of the spectral index'// &
         &                    {introspection:location}                                                          &
         &                  )
    ! Check that the dark energy equation of state follows the CPL form, w(a)=w₀+w_a(1-a), assumed by CosmicEmu. The coefficient
    ! w_a is identified by matching the derivative of w(a) at the present epoch, so the CPL form is exact for a constant equation
    ! of state, but not, in general, for the w(a)=w₀+w₁a(1-a) form of `cosmologyFunctionsMatterDarkEnergy`.
    equationOfState0   =self%cosmologyFunctions_%equationOfStateDarkEnergy(expansionFactor=1.0d0              )
    equationOfStateA   =cosmicEmuEquationOfStateA(self)
    equationOfStateTest=self%cosmologyFunctions_%equationOfStateDarkEnergy(expansionFactor=expansionFactorTest)
    if     (                                                                                                                   &
         &  Values_Differ(                                                                                                     &
         &                +equationOfStateTest                                                                               , &
         &                +equationOfState0                                                                                    &
         &                +equationOfStateA                                                                                    &
         &                *(1.0d0-expansionFactorTest)                                                                       , &
         &                absTol=toleranceEquationState                                                                        &
         &               )                                                                                                     &
         & )                                                                                                                   &
         & call Error_Report(                                                                                                  &
         &                   'this method is applicable only to dark energy equations of state of the form w(a)=w₀+w_a(1-a)'// &
         &                    {introspection:location}                                                                         &
         &                  )
   return
  end function cosmicEmuConstructorInternal

  double precision function cosmicEmuEquationOfStateA(self) result(equationOfStateA)
    !!{RST
    Return the coefficient :math:`w_\mathrm{a}` of the CPL dark energy equation of state, :math:`w(a)=w_0+w_\mathrm{a}(1-a)`,
    found by matching the derivative :math:`\mathrm{d}w/\mathrm{d}a` at the present epoch.
    !!}
    implicit none
    class           (powerSpectrumNonlinearCosmicEmu), intent(inout) :: self
    double precision                                 , parameter     :: expansionFactorOffset=1.0d-3

    equationOfStateA=-(                                                                                                 &
         &             +self%cosmologyFunctions_%equationOfStateDarkEnergy(expansionFactor=1.0d0                      ) &
         &             -self%cosmologyFunctions_%equationOfStateDarkEnergy(expansionFactor=1.0d0-expansionFactorOffset) &
         &            )                                                                                                 &
         &           /expansionFactorOffset
    return
  end function cosmicEmuEquationOfStateA

  subroutine cosmicEmuDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`powerSpectrumNonlinearCosmicEmu` nonlinear power spectrum class.
    !!}
    implicit none
    type(powerSpectrumNonlinearCosmicEmu), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyFunctions_"      />
    <objectDestructor name="self%cosmologyParameters_"     />
    <objectDestructor name="self%powerSpectrumPrimordial_" />
    <objectDestructor name="self%cosmologicalMassVariance_"/>
    !!]
    return
  end subroutine cosmicEmuDestructor

  double precision function cosmicEmuValue(self,waveNumber,time)
    !!{RST
    Return a nonlinear power spectrum equal using the code of :cite:t:`lawrence_coyote_2010`.
    !!}
    use :: Cosmology_Parameters, only : hubbleUnitsLittleH
    use :: Dependencies        , only : dependencyVersion
    use :: Display             , only : displayMessage              , verbosityLevelWorking
    use :: File_Utilities      , only : Count_Lines_In_File         , Directory_Make       , File_Exists, File_Lock, &
         &                              File_Name_Temporary         , Directory_Remove     , File_Unlock, File_Path, &
         &                              File_Remove
    use :: Error               , only : Error_Report
    use :: Hashes_Cryptographic, only : Hash_MD5
    use :: Input_Paths         , only : inputPath                   , pathTypeDataDynamic
    use :: ISO_Varying_String  , only : varying_string
    use :: Numerical_Comparison, only : Values_Differ
    use :: String_Handling     , only : String_C_To_Fortran
    use :: System_Command      , only : System_Command_Do           , shellEscape
    use :: System_Compilers    , only : languageC                   , compilerValidate
    use :: System_Download     , only : download
    use :: Table_Labels        , only : extrapolationTypeExtrapolate
    implicit none
    class           (powerSpectrumNonlinearCosmicEmu), intent(inout) :: self
    double precision                                 , intent(in   ) :: time                , waveNumber
    double precision                                                 :: redshift
    type            (varying_string                 )                :: parameterFile       , powerSpectrumFile   , &
         &                                                              parameters          , escapedZipFile      , &
         &                                                              escapedDynamicPath  , escapedBuildDir     , &
         &                                                              escapedWorkDir      , escapedExecutable   , &
         &                                                              escapedParameterFile, escapedPowerSpectrum, &
         &                                                              cosmicEmuVersion    , cosmicEmuPath       , &
         &                                                              uniqueLabel
    character       (len=32                         )                :: parameterLabel
    integer                                                          :: iWavenumber         , powerSpectrumUnit   , &
         &                                                              status

    ! If the time has changed, recompute the power spectrum.
    if (time /= self%timePrevious) then
       ! Store the new time and find the corresponding redshift.
       self%timePrevious=time
       redshift         =self%cosmologyFunctions_%redshiftFromExpansionFactor(self%cosmologyFunctions_%expansionFactor(time))
       ! Generate parameters and a file name for this power spectrum. CosmicEmu publishes no releases, so it is pinned to a
       ! specific commit, and unpacked to a directory named for that commit. That commit, along with a digest of this source
       ! file, forms part of the cache key - without it, a power spectrum emulated by an earlier CosmicEmu would be silently
       ! reused after the pin was moved.
       cosmicEmuVersion =dependencyVersion("cosmicemu")
       cosmicEmuPath    =inputPath(pathTypeDataDynamic)//"CosmicEmu-"//cosmicEmuVersion
       uniqueLabel      ="_version:"                                  // &
            &            cosmicEmuVersion                             // &
            &            "_sourceDigest:"                             // &
            &            String_C_To_Fortran(cosmicEmuSourceDigest)
       call Directory_Make(inputPath(pathTypeDataDynamic)//"largeScaleStructure")
       powerSpectrumFile=inputPath(pathTypeDataDynamic)//"largeScaleStructure/powerSpectrumCosmicEmu"
       powerSpectrumFile=powerSpectrumFile//"_"//Hash_MD5(uniqueLabel)
       parameters       =''
       write (parameterLabel,'(f5.3)') +self%cosmologyParameters_     %OmegaMatter              (                                  )
       powerSpectrumFile=powerSpectrumFile//"_OmegaMatter"//trim(adjustl(parameterLabel))
       write (parameterLabel,'(f5.3)') +self%cosmologyParameters_     %OmegaMatter              (                                  )    &
            &                          *self%cosmologyParameters_     %HubbleConstant           (units          =hubbleUnitsLittleH)**2
       parameters=parameters//trim(adjustl(parameterLabel))//" "
       write (parameterLabel,'(f6.4)') +self%cosmologyParameters_     %OmegaBaryon              (                                  )
       powerSpectrumFile=powerSpectrumFile//"_OmegaBaryon"//trim(adjustl(parameterLabel))
       write (parameterLabel,'(f5.3)') +self%cosmologyParameters_     %OmegaBaryon              (                                  )    &
            &                          *self%cosmologyParameters_     %HubbleConstant           (units          =hubbleUnitsLittleH)**2
       parameters=parameters//trim(adjustl(parameterLabel))//" "
       write (parameterLabel,'(f6.4)') +self%cosmologicalMassVariance_%sigma8                   (                                  )
       powerSpectrumFile=powerSpectrumFile//"_sigma8"//trim(adjustl(parameterLabel))
       parameters=parameters//trim(adjustl(parameterLabel))//" "
       write (parameterLabel,'(f7.4)') +self%cosmologyParameters_     %HubbleConstant           (units          =hubbleUnitsLittleH)
       powerSpectrumFile=powerSpectrumFile//"_HubbleConstant"//trim(adjustl(parameterLabel))
       parameters=parameters//trim(adjustl(parameterLabel))//" "
       write (parameterLabel,'(f6.4)') +self%powerSpectrumPrimordial_ %logarithmicDerivative    (                wavenumberShort   )
       powerSpectrumFile=powerSpectrumFile//"_powerSpectrumIndex"//trim(adjustl(parameterLabel))
       parameters=parameters//trim(adjustl(parameterLabel))//" "
       write (parameterLabel,'(f6.3)') +self%cosmologyFunctions_      %equationOfStateDarkEnergy(expansionFactor=1.0d0             )
       powerSpectrumFile=powerSpectrumFile//"_w0"//trim(adjustl(parameterLabel))
       parameters=parameters//trim(adjustl(parameterLabel))//" "
       write (parameterLabel,'(f6.3)') +cosmicEmuEquationOfStateA                              (self                               )
       powerSpectrumFile=powerSpectrumFile//"_wa"//trim(adjustl(parameterLabel))
       parameters=parameters//trim(adjustl(parameterLabel))//" "
       parameters=parameters//"0.0 " ! Neutrino density parameter - not currently implemented.
       write (parameterLabel,'(f7.4)') +redshift
       powerSpectrumFile=powerSpectrumFile//"_redshift"//trim(adjustl(parameterLabel))
       parameters=parameters//trim(adjustl(parameterLabel))
       powerSpectrumFile=powerSpectrumFile//".txt"
       ! Check for existence of the power spectrum, building it if necessary.
       call File_Lock(powerSpectrumFile,self%fileLock,lockIsShared=.true.)
       if (.not.File_Exists(powerSpectrumFile)) then
          ! The power spectrum must be built, so upgrade to an exclusive lock. No sync is requested when releasing the shared lock
          ! - nothing has been written under it, and, since `File_Unlock()` syncs by opening the file with `status='unknown'`, a
          ! sync here would create an empty power spectrum file, causing the re-test below to always find it.
          call File_Unlock(self%fileLock,sync=.false.)
          call File_Lock  (powerSpectrumFile,self%fileLock,lockIsShared=.false.)
       end if
       ! Re-test for the file - another thread or process may have built it while we were waiting for the exclusive lock.
       if (.not.File_Exists(powerSpectrumFile)) then
          ! Create a working directory, and write the parameter file into it. This is done only if CosmicEmu must actually be run
          ! - otherwise the working directory would be created (and left behind, as the clean up below is never reached) on every
          ! call for which the time had changed.
          parameterFile=File_Name_Temporary("cosmicEmuParameters",char(inputPath(pathTypeDataDynamic)//"largeScaleStructure"))//"/xstar.dat"
          call Directory_Make(File_Path(parameterFile))
          open(newUnit=powerSpectrumUnit,file=char(parameterFile),status='unknown',form='formatted')
          write (powerSpectrumUnit,'(a)') char(parameters)
          close(powerSpectrumUnit)
          ! Check for presence of the executable.
          call Directory_Make(cosmicEmuPath)
          if (.not.File_Exists(cosmicEmuPath//"/emu.exe")) then
             call compilerValidate(languageC,'CosmicEmu')
             ! Check for presence of the source code.
             if (.not.File_Exists(cosmicEmuPath//"/2022-Mira-Titan-IV/P_cb/emu.c")) then
                ! Download the code.
                if (.not.File_Exists(cosmicEmuPath//".zip")) then
                   call displayMessage("downloading CosmicEmu code....",verbosityLevelWorking)
                   call download("https://github.com/lanl/CosmicEmu/archive/"//char(cosmicEmuVersion)//".zip",char(cosmicEmuPath)//".zip",retries=5,retryWait=60,status=status)
                   if (status /= 0 .or. .not.File_Exists(cosmicEmuPath//".zip")) &
                        & call Error_Report("failed to download CosmicEmu code"//{introspection:location})
                end if
                ! Unpack the code.
                call displayMessage("unpacking CosmicEmu code....",verbosityLevelWorking)
                escapedZipFile    =cosmicEmuPath//".zip"
                escapedZipFile    =shellEscape(escapedZipFile     )
                escapedDynamicPath=inputPath  (pathTypeDataDynamic)
                escapedDynamicPath=shellEscape(escapedDynamicPath )
                call System_Command_Do("unzip "//escapedZipFile//" -d "//escapedDynamicPath)
                if (.not.File_Exists(cosmicEmuPath//"/2022-Mira-Titan-IV/P_cb/emu.c")) &
                     & call Error_Report("failed to unpack CosmicEmu code"//{introspection:location})
             end if
             ! Build the code.
             call displayMessage("compiling CosmicEmu code....",verbosityLevelWorking)
             escapedBuildDir=cosmicEmuPath//"/2022-Mira-Titan-IV/P_cb"
             escapedBuildDir=shellEscape(escapedBuildDir)
             call System_Command_Do("cd "//escapedBuildDir//"; sed -i~ -r s/""^(\s*gcc.*\-lm)(\s+.*)$""/""\1 \-I\`gsl\-config \-\-prefix\`\2\n""/ makefile; make");
             if (.not.File_Exists(cosmicEmuPath//"/2022-Mira-Titan-IV/P_cb/emu.exe")) &
                  & call Error_Report("failed to build Cosmic_Emu code"//{introspection:location})
          end if
          ! Generate the power spectrum.
          escapedWorkDir      =File_Path  (parameterFile    )
          escapedWorkDir      =shellEscape(escapedWorkDir   )
          escapedExecutable   =cosmicEmuPath//"/2022-Mira-Titan-IV/P_cb/emu.exe"
          escapedExecutable   =shellEscape(escapedExecutable)
          escapedParameterFile=shellEscape(parameterFile    )
          escapedPowerSpectrum=shellEscape(powerSpectrumFile)
          call System_Command_Do("cd "//escapedWorkDir//"; "//escapedExecutable//" < "//escapedParameterFile//"; mv EMU0.txt "//escapedPowerSpectrum)
          ! Destroy the parameter file and temporary directory.
          call      File_Remove(          parameterFile )
          call Directory_Remove(File_Path(parameterFile))
       end if
       ! Read the data file.
       self%wavenumberCount=Count_Lines_In_File(powerSpectrumFile)
       if (allocated(self%wavenumberTable   )) deallocate(self%wavenumberTable   )
       if (allocated(self%powerSpectrumTable)) deallocate(self%powerSpectrumTable)
       allocate(self%wavenumberTable   (self%wavenumberCount))
       allocate(self%powerSpectrumTable(self%wavenumberCount))
       open(newunit=powerSpectrumUnit,file=char(powerSpectrumFile),status='old',form='formatted')
       do iWavenumber=1,self%wavenumberCount
          read (powerSpectrumUnit,*) self%wavenumberTable(iWavenumber),self%powerSpectrumTable(iWavenumber)
       end do
       close(powerSpectrumUnit)
       ! Convert to logarithmic values.
       self%wavenumberTable   =log(self%wavenumberTable   )
       self%powerSpectrumTable=log(self%powerSpectrumTable)
       ! Build the interpolator.
       if (allocated(self%interpolator_)) deallocate(self%interpolator_)
       allocate(self%interpolator_)
       self%interpolator_=interpolator(self%wavenumberTable,self%powerSpectrumTable,extrapolationType=extrapolationTypeExtrapolate)
       call File_Unlock(self%fileLock)
    end if
    ! Interpolate in the tabulated data to get the power spectrum.
    cosmicEmuValue=exp(self%interpolator_%interpolate(log(wavenumber)))
    return
  end function cosmicEmuValue
