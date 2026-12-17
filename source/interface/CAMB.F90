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
Contains a module which provides various interfaces to the :term:`CAMB` code.
!!}

module Interfaces_CAMB
  !!{RST
  Provides various interfaces to the :term:`CAMB` code.
  !!}
  use :: File_Utilities, only : lockDescriptor
  private
  public :: Interface_CAMB_Initialize, Interface_CAMB_Transfer_Function

  ! Current file format version for transfer function files. Note that this file format matches that used by the "file" transfer
  ! function class.
  integer                         , parameter :: cambFormatVersionCurrent       =     2

  ! Default maximum wavenumber to tabulate.
  double precision                , parameter :: cambLogWavenumberMaximumDefault=log(10.0d0)

  !![
  <enumeration docformat="rst">
   <name>cambSpecies</name>
   <description>
   Enumeration of particle species tracked by the CAMB Boltzmann code when computing transfer functions: ``darkMatter`` and ``baryons``, used to select which species' transfer function is returned.
   </description>
   <visibility>public</visibility>
   <indexing>1</indexing>
   <entry label="darkMatter"/>
   <entry label="baryons"   />
  </enumeration>
  !!]

  ! Generate a source digest.
  !![
  <sourceDigest name="cambSourceDigest"/>
  !!]

contains

  subroutine Interface_CAMB_Initialize(cambPath,cambVersion,static)
    !!{RST
    Initialize the interface with CAMB, including downloading and compiling CAMB if necessary.
    !!}
    use :: Dependencies      , only : dependencyVersion
    use :: Display           , only : displayMessage   , verbosityLevelWorking
    use :: File_Utilities    , only : Directory_Make   , File_Exists          , File_Lock      , File_Unlock, &
          &                           lockDescriptor
    use :: Error             , only : Error_Report
    use :: Input_Paths       , only : inputPath        , pathTypeTools
    use :: ISO_Varying_String, only : assignment(=)    , char                 , operator(//)   , replace    , &
          &                           varying_string
    use :: String_Handling   , only : stringSubstitute
    use :: System_Command    , only : System_Command_Do, shellEscape
    use :: System_Download   , only : download
    use :: System_Compilers  , only : compiler         , compilerOptions      , languageFortran, compilerValidate
    implicit none
    type     (varying_string), intent(  out)           :: cambPath            , cambVersion
    logical                  , intent(in   ), optional :: static
    integer                                            :: status
    type     (varying_string)                          :: command             , forutilsVersion   , &
         &                                                makeFile            , makeFileForUtils  , &
         &                                                tarBall             , executable        , &
         &                                                url                 , tarBallForUtils   , &
         &                                                escapedToolsPath    , escapedTarFile    , &
         &                                                escapedForUtilsDir  , escapedForUtilsTar, &
         &                                                escapedCambPath     , stampForUtils     , &
         &                                                escapedForUtilsStamp
    type     (lockDescriptor)                          :: fileLock
    !![
    <optionalArgument name="static" defaultsTo=".false." />
    !!]

    ! Set path and version
    cambVersion     =dependencyVersion("camb"    )
    forutilsVersion =dependencyVersion("forutils")
    cambPath        =inputPath(pathTypeTools)//"CAMB-"//cambVersion//"/fortran/"
    executable      =cambPath//"camb"
    makeFile        =cambPath//"Makefile"
    makeFileForUtils=cambPath//"../forutils/Makefile"
    tarBall         =inputPath(pathTypeTools)//"CAMB_"//char(cambVersion)//".tar.gz"
    tarBallForUtils =cambPath//"../forutils_"//char(forutilsVersion)//".tar.gz"
    ! CAMB's build system requires forutils to be unpacked to a fixed path relative to the CAMB source, so the directory name can
    ! not carry the forutils version. Instead, record the unpacked version in a stamp file. A change of forutils version then
    ! leaves no matching stamp, forcing forutils to be re-unpacked and CAMB to be rebuilt against it.
    stampForUtils   =cambPath//"../forutils/.galacticusForUtilsVersion_"//char(forutilsVersion)
    ! Build the CAMB code.
    if (.not.File_Exists(executable) .or. .not.File_Exists(stampForUtils)) then
       call compilerValidate(languageFortran,'CAMB')
       call Directory_Make(cambPath                                      )
       call File_Lock     (cambPath//"camb",fileLock,lockIsShared=.false.)
       ! Another process may have built CAMB while we waited for the lock, so check again.
       if (File_Exists(executable) .and. File_Exists(stampForUtils)) then
          call File_Unlock(fileLock)
          return
       end if
       ! Unpack the code.
       if (.not.File_Exists(makeFile)) then
          ! Download CAMB if necessary.
          if (.not.File_Exists(tarBall)) then
             call displayMessage("downloading CAMB code....",verbosityLevelWorking)
             url="https://github.com/cmbant/CAMB/archive/refs/tags/"//cambVersion//".tar.gz"
             call download(url,tarBall,status=status,retries=5,retryWait=60)
             if (status /= 0 .or. .not.File_Exists(tarBall)) call Error_Report("unable to download CAMB"//{introspection:location})
          end if
          call displayMessage("unpacking CAMB code....",verbosityLevelWorking)
          escapedToolsPath=inputPath(pathTypeTools)
          escapedToolsPath=shellEscape(escapedToolsPath)
          escapedTarFile=inputPath    (pathTypeTools   )//"CAMB_"//cambVersion//".tar.gz"
          escapedTarFile=shellEscape  (escapedTarFile  )
          command="tar -x -v -z -C "//escapedToolsPath//" -f "//escapedTarFile
          call System_Command_Do(command,status);
          if (status /= 0 .or. .not.File_Exists(cambPath)) call Error_Report('failed to unpack CAMB code'//{introspection:location})
       end if
       ! Unpack the "forutils" package at the required version if not already present. Any previously-unpacked version is removed
       ! first, so that a change of forutils version does not leave a mixture of the two.
       if (.not.File_Exists(stampForUtils)) then
          if (.not.File_Exists(tarBallForUtils)) then
             call displayMessage("downloading forutils code....",verbosityLevelWorking)
             url="https://github.com/cmbant/forutils/archive/refs/tags/"//forutilsVersion//".tar.gz"
             call download(url,tarBallForUtils,status=status,retries=5,retryWait=60)
             if (status /= 0 .or. .not.File_Exists(tarBallForUtils)) call Error_Report("unable to download forutils"//{introspection:location})
          end if
          call displayMessage("unpacking forutils code....",verbosityLevelWorking)
          escapedForUtilsDir  =shellEscape(cambPath//"../forutils"                             )
          escapedForUtilsTar  =shellEscape(cambPath//"../forutils_"//forutilsVersion//".tar.gz")
          escapedForUtilsStamp=shellEscape(stampForUtils                                       )
          command="rm -rf "//escapedForUtilsDir//"; mkdir -p "//escapedForUtilsDir//"; tar -x -v -z -C "//escapedForUtilsDir//" -f "//escapedForUtilsTar//" --strip-components 1"
          call System_Command_Do(command,status);
          if (status /= 0 .or. .not.File_Exists(makeFileForUtils)) call Error_Report('failed to unpack forutils code'//{introspection:location})
          command="touch "//escapedForUtilsStamp
          call System_Command_Do(command,status);
          if (status /= 0 .or. .not.File_Exists(stampForUtils)) call Error_Report('failed to stamp forutils version'//{introspection:location})
       end if
       call displayMessage("compiling CAMB code",verbosityLevelWorking)
       ! The Makefiles are edited in place, and are not re-unpacked on a retry (e.g. after a failed build), so each edit must be
       ! idempotent. In particular, "gfortran" is replaced by the compiler name only where it stands alone as a word: matching it
       ! anywhere would turn an already-substituted "gfortran-16" into "gfortran-16-16", and "libgfortran" into "libgfortran-16".
       escapedCambPath=shellEscape(cambPath)
       command='cd '//escapedCambPath//'; sed -E -i~ s/"ifortErr[[:space:]]*=.*"/"ifortErr = 1"/ Makefile; sed -E -i~ s/"gfortErr[[:space:]]*=.*"/"gfortErr = 0"/ Makefile; sed -E -i~ s/"(^|[^-_./[:alnum:]])gfortran([^-_./[:alnum:]]|$)"/"\1'//stringSubstitute(compiler(languageFortran),"/","\/")//'\2"/ Makefile; sed -E -i~ s/"(^|[^-_./[:alnum:]])gfortran([^-_./[:alnum:]]|$)"/"\1'//stringSubstitute(compiler(languageFortran),"/","\/")//'\2"/ ../forutils/Makefile_compiler; sed -E -i~ s/"^FFLAGS[[:space:]]*\+=[[:space:]]*\-march=native"/"FFLAGS+="/ Makefile; sed -E -i~ s/"^FFLAGS[[:space:]]*=[[:space:]]*.*"/"FFLAGS = -cpp -Ofast -fopenmp '//stringSubstitute(compilerOptions(languageFortran),"/","\/")
       if (static_) command=command//" -static -Wl,--whole-archive -lpthread -ldl -Wl,--no-whole-archive"
       command=command//'"/ Makefile'
       if (static_) command=command//'; cp "$GALACTICUS_EXEC_PATH/source/utility/OpenMP/workaround.c" '//escapedCambPath//'; gcc -DSTATIC -c workaround.c -o workaround.o; sed -E -i~ s/"\-o camb$"/"workaround\.o \-o camb"/ Makefile_main'
       command=command//'; find . -name "*.f90" | xargs sed -E -i~ s/"error stop"/"error stop "/; make -j1 camb'
       call System_Command_Do(command,status);
       if (status /= 0 .or. .not.File_Exists(executable)) call Error_Report("failed to build CAMB code"//{introspection:location})
       call File_Unlock(fileLock)
    end if
    return
  end subroutine Interface_CAMB_Initialize

  subroutine Interface_CAMB_Transfer_Function(cosmologyParameters_,redshifts,wavenumberRequired,wavenumberMaximum,countPerLogInterval,fileName,wavenumberMaximumReached,transferFunctionDarkMatter,transferFunctionBaryons,equationOfState0,equationOfStateA)
    !!{RST
    Run CAMB as necessary to compute transfer functions. If given, ``equationOfState0`` and ``equationOfStateA`` are the
    parameters, :math:`w_0` and :math:`w_a`, of a CPL dark energy equation of state, :math:`w(a)=w_0+w_a(1-a)` (which CAMB is
    told to model using its parameterized post-Friedmann treatment, which, unlike its fluid treatment, allows :math:`w` to cross
    -1); otherwise the dark energy is a cosmological constant.
    !!}
    use            :: Cosmology_Parameters            , only : cosmologyParametersClass    , hubbleUnitsLittleH
    use            :: Dependencies                    , only : dependencyVersion           , dependencyVersionLabel
    use            :: File_Utilities                  , only : Count_Lines_In_File         , Directory_Make                  , File_Exists   , File_Lock     , &
         &                                                     File_Path                   , File_Remove                     , File_Unlock   , lockDescriptor, &
         &                                                     File_Name_Temporary
    use            :: Error                           , only : Error_Report
    use            :: Input_Paths                     , only : inputPath                   , pathTypeDataDynamic
    use            :: HDF5                            , only : hsize_t
    use            :: Hashes_Cryptographic            , only : Hash_MD5
    use            :: HDF5_Access                     , only : hdf5Access
    use            :: IO_HDF5                         , only : hdf5File                    , hdf5Group
    use, intrinsic :: ISO_C_Binding                   , only : c_size_t
    use            :: ISO_Varying_String              , only : assignment(=)               , char                            , extract       , len           , &
          &                                                    operator(//)                , operator(==)                    , varying_string, var_str
    use            :: Input_Parameters                , only : inputParameters
    use            :: Numerical_Constants_Astronomical, only : heliumByMassPrimordial
    use            :: Numerical_Interpolation         , only : GSL_Interp_cSpline
    use            :: Sorting                         , only : sortIndex
    use            :: String_Handling                 , only : String_C_To_Fortran         , operator(//)
    use            :: System_Command                  , only : System_Command_Do           , shellEscape                     , System_Command_Failure_Report
    use            :: Table_Labels                    , only : extrapolationTypeExtrapolate, enumerationExtrapolationTypeType
    use            :: Tables                          , only : table                       , table1DGeneric
    implicit none
    class           (cosmologyParametersClass        ), intent(inout)                   :: cosmologyParameters_
    double precision                                  , intent(in   ), dimension(:    ) :: redshifts
    double precision                                  , intent(in   )                   :: wavenumberRequired                        , wavenumberMaximum
    integer                                           , intent(in   ), optional         :: countPerLogInterval
    type            (varying_string                  ), intent(  out), optional         :: fileName
    type            (table1DGeneric                  ), intent(  out), optional         :: transferFunctionDarkMatter                , transferFunctionBaryons
    logical                                           , intent(inout), optional         :: wavenumberMaximumReached
    double precision                                  , intent(in   ), optional         :: equationOfState0                          , equationOfStateA
    double precision                                  , parameter                       :: toleranceEquationOfStateLambda=1.0d-6
    double precision                                  , allocatable  , dimension(:    ) :: wavenumbers                               , wavenumbersLogarithmic  , &
         &                                                                                 transferFunctionLogarithmic               , redshiftsCombined
    double precision                                  , allocatable  , dimension(:,:,:) :: transferFunctions
    character       (len= 9                          ), allocatable  , dimension(:    ) :: redshiftLabels                            , redshiftLabelsCombined
    integer         (c_size_t                        ), allocatable  , dimension(:    ) :: redshiftRanks                             , redshiftRanksCombined
    type            (varying_string                  ), allocatable  , dimension(:    ) :: datasetNames
    type            (enumerationExtrapolationTypeType)               , dimension(2    ) :: extrapolationType
    integer         (hsize_t                         ), parameter                       :: chunkSize                     =100_hsize_t
    type            (lockDescriptor                  )                                  :: fileLock
    character       (len=255                         )                                  :: cambTransferLine
    type            (varying_string                  )                                  :: cambPath                                  , cambVersion             , &
         &                                                                                 parameterFile                             , outputRoot
    double precision                                                                    :: wavenumberCAMB
    integer                                                                             :: status                                    , cambParameterFile       , &
         &                                                                                 i                                         , cambTransferFile        , &
         &                                                                                 j                                         , countRedshiftsUnique    , &
         &                                                                                 iLock
    integer         (c_size_t                        )                                  :: countWavenumber
    character       (len=32                          )                                  :: parameterLabel                            , datasetName             , &
         &                                                                                 redshiftLabel                             , indexLabel              , &
         &                                                                                 extracted
    type            (varying_string                  )                                  :: uniqueLabel                               , workPath                , &
         &                                                                                 transferFileName                          , fileName_               , &
         &                                                                                 escapedExecutable                         , escapedParameterFile    , &
         &                                                                                 logFile                                   , escapedLogFile          , &
         &                                                                                 helpMessage
    type            (inputParameters                 )                                  :: descriptor
    logical                                                                             :: allEpochsFound
    !![
    <optionalArgument name="countPerLogInterval" defaultsTo="0"     />
    <optionalArgument name="equationOfState0"    defaultsTo="-1.0d0"/>
    <optionalArgument name="equationOfStateA"    defaultsTo="+0.0d0"/>
    !!]

    if (present(equationOfState0) .neqv. present(equationOfStateA)) &
         & call Error_Report('both or neither of `equationOfState0` and `equationOfStateA` must be given'//{introspection:location})
    ! Treat a dark energy equation of state sufficiently close to that of a cosmological constant as exactly that, so that the
    ! model run by CAMB is the one identified by the descriptor (which omits the equation of state in that case).
    if     (                                                                &
         &   abs(equationOfState0_+1.0d0) <= toleranceEquationOfStateLambda &
         &  .and.                                                           &
         &   abs(equationOfStateA_      ) <= toleranceEquationOfStateLambda &
         & ) then
       equationOfState0_=-1.0d0
       equationOfStateA_=+0.0d0
    end if
    ! Build a sorted array of all redshift labels.
    allocate(redshiftRanks (size(redshifts)))
    allocate(redshiftLabels(size(redshifts)))
    redshiftRanks=sortIndex(redshifts)
    do i=1,size(redshifts)
       write (redshiftLabels(i),'(f9.4)') redshifts(redshiftRanks(i))
    end do
    ! Get a constructor descriptor for this object.
    descriptor=inputParameters()
    call cosmologyParameters_%descriptor(descriptor)
    ! Add primordial helium abundance to the descriptor.
    write (parameterLabel,'(f4.2)') heliumByMassPrimordial
    call descriptor%addParameter("Y_He"          ,parameterLabel)
    ! Add wavenumber resolution to descriptor.
    write (parameterLabel,'(i4)'  ) countPerLogInterval_
    call descriptor%addParameter("countPerLogInterval",parameterLabel)
    ! Add the dark energy equation of state to the descriptor. This is done only if it is not a cosmological constant, so that the
    ! descriptor is unchanged in that (default) case.
    if     (                                                               &
         &   abs(equationOfState0_+1.0d0) > toleranceEquationOfStateLambda &
         &  .or.                                                           &
         &   abs(equationOfStateA_      ) > toleranceEquationOfStateLambda &
         & ) then
       write (parameterLabel,'(e24.16)') equationOfState0_
       call descriptor%addParameter("w0",trim(adjustl(parameterLabel)))
       write (parameterLabel,'(e24.16)') equationOfStateA_
       call descriptor%addParameter("wa",trim(adjustl(parameterLabel)))
    end if
    ! Add the unique label string to the descriptor.
    uniqueLabel=descriptor%serializeToString()       // &
         &      "_sourceDigest:"                     // &
         &      String_C_To_Fortran(cambSourceDigest)// &
         &      dependencyVersionLabel("camb"    )   // &
         &      dependencyVersionLabel("forutils")
    call descriptor%destroy()
    ! Build the file name.
    fileName_=inputPath(pathTypeDataDynamic)               // &
         &    'largeScaleStructure/transfer_function_CAMB_'// &
         &    Hash_MD5(uniqueLabel         )               // &
         &    '.hdf5'
    if (present(fileName)) fileName=fileName_
    ! Create the directory.
    call Directory_Make(File_Path(fileName_))
    ! If the file exists but has not yet been read, read it now.
    ! Always obtain the file lock before the hdf5Access lock to avoid deadlocks between OpenMP threads.
    do iLock=1,2
       ! Get a lock on the file - first a shared lock, but if we need to remake the file, use an exclusive lock on the second pass.
       call File_Lock(fileName_,fileLock,lockIsShared=iLock == 1)
       ! Clean up workspace.
       if (allocated(transferFunctions     )) deallocate(transferFunctions     )
       if (allocated(datasetNames          )) deallocate(datasetNames          )
       if (allocated(redshiftsCombined     )) deallocate(redshiftsCombined     )
       if (allocated(redshiftRanksCombined )) deallocate(redshiftRanksCombined )
       if (allocated(redshiftLabelsCombined)) deallocate(redshiftLabelsCombined)
       ! Search for a existing tabulation.
       allEpochsFound=.false.
       if (File_Exists(fileName_)) then
          allEpochsFound=.true.
          !$ call hdf5Access%set()
          hdf5ReadScope: block
            type(hdf5File ) :: cambOutput
            type(hdf5Group) :: speciesGroup
            cambOutput=hdf5File(fileName_,readOnly=.true.)
            call cambOutput%readDataset('wavenumber',wavenumbers)
            allocate(transferFunctions(size(wavenumbers),2,size(redshifts)))
            speciesGroup=cambOutput%openGroup('darkMatter')
            do i=1,size(redshifts)
               datasetName='transferFunctionZ'//trim(adjustl(redshiftLabels(redshiftRanks(i))))
               if (speciesGroup%hasDataset(datasetName)) then
                  call speciesGroup%readDatasetStatic(datasetName,transferFunctions(:,cambSpeciesDarkMatter%ID,i))
               else
                  allEpochsFound=.false.
               end if
            end do
            speciesGroup=cambOutput%openGroup('baryons')
            do i=1,size(redshifts)
               datasetName='transferFunctionZ'//trim(adjustl(redshiftLabels(redshiftRanks(i))))
               if (speciesGroup%hasDataset(datasetName)) then
                  call speciesGroup%readDatasetStatic(datasetName,transferFunctions(:,cambSpeciesBaryons   %ID,i))
               else
                  allEpochsFound=.false.
               end if
            end do
          end block hdf5ReadScope
          !$ call hdf5Access%unset()
       end if
       if (.not.allocated(wavenumbers) .or. wavenumberRequired > wavenumbers(size(wavenumbers)) .or. .not.allEpochsFound) then
          ! The table is insufficient. If this is the first pass, cycle so that we get an exclusive lock, and then check again (in
          ! case the file has been made by another thread/process while we were waiting).
          if (iLock == 1) then
             ! Unlock then cycle so that we can request an exclusive lock.
             call File_Unlock(fileLock,sync=.false.)
             cycle
          else
             ! We now have an exclusive lock and the table is insufficient - remake it now.
             ! Find all existing epochs in the file, create a union of these and the requested epochs.
             if (File_Exists(fileName_)) then
                !$ call hdf5Access%set()
                hdf5DatasetsScope: block
                  type(hdf5File ) :: cambOutput
                  type(hdf5Group) :: speciesGroup
                  cambOutput  =hdf5File(fileName_,readOnly=.true.)
                  speciesGroup=cambOutput%openGroup('darkMatter')
                  call speciesGroup%datasets(datasetNames)
                end block hdf5DatasetsScope
                !$ call hdf5Access%unset()
             else
                allocate(datasetNames(0))
             end if
             allocate(redshiftsCombined(size(redshifts)+size(datasetNames)))
             redshiftsCombined(1:size(redshifts))=redshifts
             do i=1,size(datasetNames)
                extracted=extract(datasetNames(i),1,17)
                if (trim(extracted) == 'transferFunctionZ') then
                   redshiftLabel=extract(datasetNames(i),18,len(datasetNames(i)))
                   read (redshiftLabel,*) redshiftsCombined(size(redshifts)+i)
                else
                   call Error_Report('unknown dataset'//{introspection:location})
                end if
             end do
             allocate(redshiftRanksCombined (size(redshiftsCombined)))
             allocate(redshiftLabelsCombined(size(redshiftsCombined)))
             redshiftRanksCombined=sortIndex(redshiftsCombined)
             do i=1,size(redshiftsCombined)
                write (redshiftLabelsCombined(i),'(f9.4)') redshiftsCombined(redshiftRanksCombined(i))
             end do
             ! Remove duplicated redshifts.
             countRedshiftsUnique=size(redshiftLabelsCombined)
             i=2
             do while (i <= countRedshiftsUnique)
                if (redshiftLabelsCombined(i) == redshiftLabelsCombined(i-1)) then
                   do j=i,countRedshiftsUnique-1
                      redshiftLabelsCombined(j)=redshiftLabelsCombined(j+1)
                   end do
                   countRedshiftsUnique=countRedshiftsUnique-1
                else
                   i=i+1
                end if
             end do
             ! Ensure CAMB is initialized.
             call Interface_CAMB_Initialize(cambPath,cambVersion)
             ! Determine maximum wavenumber.
             wavenumberCAMB=exp(max(log(wavenumberRequired)+1.0d0,cambLogWavenumberMaximumDefault))
             if (wavenumberCAMB > wavenumberMaximum) then
                wavenumberCAMB=wavenumberMaximum
                if (present(wavenumberMaximumReached)) wavenumberMaximumReached=.true.
             end if
             if (allocated(wavenumbers)) wavenumberCAMB=max(wavenumberCAMB,wavenumbers(size(wavenumbers)))
             ! Construct input file for CAMB.
             workPath     =inputPath(pathTypeDataDynamic)//'largeScaleStructure/'
             parameterFile=File_Name_Temporary('transfer_function_parameters',char(workPath))//'.txt'
             outputRoot   =File_Name_Temporary('camb'                        ,char(workPath))
             call Directory_Make(workPath)
             open(newunit=cambParameterFile,file=char(parameterFile),status='unknown',form='formatted')
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'output_root                  ',char(outputRoot)
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'get_scalar_cls               ','F'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'get_vector_cls               ','F'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'get_tensor_cls               ','F'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'get_transfer                 ','T'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'do_lensing                   ','F'
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'do_nonlinear                 ',0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'l_max_scalar                 ',2200.0d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'l_max_tensor                 ',1500.0d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'k_eta_max_tensor             ',3000.0d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'ombh2                        ',(      cosmologyParameters_%OmegaBaryon   ()                                       )*cosmologyParameters_%HubbleConstant(hubbleUnitsLittleH)**2
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'omch2                        ',(      cosmologyParameters_%OmegaMatter   ()-cosmologyParameters_%OmegaBaryon    ())*cosmologyParameters_%HubbleConstant(hubbleUnitsLittleH)**2
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'omk                          ', 1.0d0-cosmologyParameters_%OmegaMatter   ()-cosmologyParameters_%OmegaDarkEnergy()
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'omnuh2                       ',(0.0d0                                                                             )*cosmologyParameters_%HubbleConstant(hubbleUnitsLittleH)**2
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'hubble                       ',                                                                                     cosmologyParameters_%HubbleConstant(                  )
             if     (                                                               &
                  &   abs(equationOfState0_+1.0d0) > toleranceEquationOfStateLambda &
                  &  .or.                                                           &
                  &   abs(equationOfStateA_      ) > toleranceEquationOfStateLambda &
                  & ) then
                ! CAMB's default (fluid) treatment of dark energy perturbations does not allow the equation of state to cross
                ! w=-1, so use its parameterized post-Friedmann treatment (as used by CLASS and AxionCAMB) instead.
                write (cambParameterFile,'(a,1x,"=",1x,a     )') 'dark_energy_model            ','ppf'
                write (cambParameterFile,'(a,1x,"=",1x,e24.16)') 'w                            ',equationOfState0_
                write (cambParameterFile,'(a,1x,"=",1x,e24.16)') 'wa                           ',equationOfStateA_
             else
                write (cambParameterFile,'(a,1x,"=",1x,e12.6 )') 'w                            ',-1.0d0
             end if
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'cs2_lam                      ',1.0d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'temp_cmb                     ',      cosmologyParameters_%temperatureCMB()
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'helium_fraction              ',heliumByMassPrimordial
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'massless_neutrinos           ',2.046d0
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'nu_mass_eigenstates          ',1
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'massive_neutrinos            ',1
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'share_delta_neff             ','T'
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'nu_mass_fractions            ',1.0d0
             write (cambParameterFile,'(a,1x,"=",1x      )') 'nu_mass_degeneracies         '
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'initial_power_num            ',1
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'pivot_scalar                 ',0.05d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'pivot_tensor                 ',0.05d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'scalar_amp(1)                ',2.1d-9
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'scalar_spectral_index(1)     ',0.96d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'scalar_nrun(1)               ',0.0d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'tensor_spectral_index(1)     ',0.0d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'initial_ratio(1)             ',1.0d0
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'reionization                 ','T'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 're_use_optical_depth         ','T'
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 're_optical_depth             ',0.09d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 're_redshift                  ',11.0d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 're_delta_redshift            ',1.5d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 're_ionization_frac           ',-1.0d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'RECFAST_fudge                ',1.14d0
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'RECFAST_fudge_He             ',0.86d0
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'RECFAST_Heswitch             ',6
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'RECFAST_Hswitch              ','T'
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'initial_condition            ',1
             write (cambParameterFile,'(a,1x,"=",1x,5(i2))') 'initial_vector               ',-1,0,0,0,0
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'vector_mode                  ',0
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'COBE_normalize               ','F'
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'CMB_outputscale              ',7.42835025d12
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'transfer_high_precision      ','F'
             write (cambParameterFile,'(a,1x,"=",1x,e12.6)') 'transfer_kmax                ',wavenumberCAMB/cosmologyParameters_%HubbleConstant(units=hubbleUnitsLittleH)
             write (cambParameterFile,'(a,1x,"=",1x,i3   )') 'transfer_k_per_logint        ',countPerLogInterval_
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'transfer_num_redshifts       ',countRedshiftsUnique
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'transfer_interp_matterpower  ','T'
             do i=countRedshiftsUnique,1,-1
                write (indexLabel,'(i4)') countRedshiftsUnique+1-i
                write (cambParameterFile,'(a,a,a,1x,"=",1x,a      )') 'transfer_redshift('   ,trim(adjustl(indexLabel)),')'               ,trim(adjustl(redshiftLabelsCombined(i)))
                write (cambParameterFile,'(a,a,a,1x,"=",1x,a,a,a,a)') 'transfer_filename('   ,trim(adjustl(indexLabel)),')','transfer_'   ,trim(adjustl(redshiftLabelsCombined(i))),'.dat'
                write (cambParameterFile,'(a,a,a,1x,"=",1x,a,a,a,a)') 'transfer_matterpower(',trim(adjustl(indexLabel)),')','matterpower_',trim(adjustl(redshiftLabelsCombined(i))),'.dat'
             end do
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'scalar_output_file           ','scalCls.dat'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'vector_output_file           ','vecCls.dat'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'tensor_output_file           ','tensCls.dat'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'total_output_file            ','totCls.dat'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'lensed_output_file           ','lensedCls.dat'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'lensed_total_output_file     ','lensedtotCls.dat'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'lens_potential_output_file   ','lenspotentialCls.dat'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'FITS_filename                ','scalCls.fits'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'do_lensing_bispectrum        ','F'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'do_primordial_bispectrum     ','F'
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'bispectrum_nfields           ',1
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'bispectrum_slice_base_L      ',0
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'bispectrum_ndelta            ',3
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'bispectrum_delta(1)          ',0
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'bispectrum_delta(2)          ',2
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'bispectrum_delta(3)          ',4
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'bispectrum_do_fisher         ','F'
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'bispectrum_fisher_noise      ',0
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'bispectrum_fisher_noise_pol  ',0
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'bispectrum_fisher_fwhm_arcmin',7
             write (cambParameterFile,'(a,1x,"=",1x      )') 'bispectrum_full_output_file  '
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'bispectrum_full_output_sparse','F'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'bispectrum_export_alpha_beta ','F'
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'feedback_level               ',1
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'derived_parameters           ','T'
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'lensing_method               ',1
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'accurate_BB                  ','F'
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'massive_nu_approx            ',1
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'accurate_polarization        ','T'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'accurate_reionization        ','T'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'do_tensor_neutrinos          ','T'
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'do_late_rad_truncation       ','T'
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'number_of_threads            ',0
             write (cambParameterFile,'(a,1x,"=",1x,a    )') 'high_accuracy_default        ','T'
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'accuracy_boost               ',1
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'l_accuracy_boost             ',1
             write (cambParameterFile,'(a,1x,"=",1x,i1   )') 'l_sample_boost               ',1
             close(cambParameterFile)
             ! Run CAMB, capturing its output so that, if it fails, the reason it gives can be reported.
             logFile             =outputRoot//'.log'
             escapedExecutable   =shellEscape(cambPath//"camb")
             escapedParameterFile=shellEscape(parameterFile   )
             escapedLogFile      =shellEscape(logFile         )
             call System_Command_Do(escapedExecutable//" "//escapedParameterFile//" > "//escapedLogFile//" 2>&1",status)
             ! A failure is detected by a non-zero exit status, or by the absence of the transfer function file - some versions of
             ! CAMB stop on invalid parameters with a zero exit status.
             !![
             <workaround type="gfortran" PR="128856" issue="1845" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=128856" docformat="rst">
               <description>
                 The file name is built in an assignment: a ``varying_string`` expression passed to ``File_Exists`` in the
                 ``if`` condition would not be deallocated, and would leak on every CAMB run.
               </description>
             </workaround>
             !!]
             transferFileName=outputRoot//'_transfer_'//trim(adjustl(redshiftLabelsCombined(1)))//'.dat'
             if (status /= 0 .or. .not.File_Exists(transferFileName)) then
                helpMessage=var_str('CAMB most often fails because the cosmological parameters given to it are invalid -')// &
                     &      ' check those of [transferFunction]=CAMB. Its parameter file is "'//parameterFile//'".'
                call System_Command_Failure_Report('CAMB',logFile,helpMessage)
             end if
             ! Read the CAMB transfer function file.
             if (allocated(wavenumbers      )) deallocate(wavenumbers      )
             if (allocated(transferFunctions)) deallocate(transferFunctions)
             allocate(wavenumbers      (0    ))
             allocate(transferFunctions(0,0,0))
             do j=1,countRedshiftsUnique
                transferFileName=outputRoot//'_transfer_'//trim(adjustl(redshiftLabelsCombined(j)))//'.dat'
                if (j == 1) then
                   countWavenumber=Count_Lines_In_File(transferFileName,"#")
                   if (allocated(wavenumbers      )) deallocate(wavenumbers      )
                   if (allocated(transferFunctions)) deallocate(transferFunctions)
                   allocate(wavenumbers      (countWavenumber                       ))
                   allocate(transferFunctions(countWavenumber,2,countRedshiftsUnique))
                end if
                open(newunit=cambTransferFile,file=char(transferFileName),status='old',form='formatted')
                i=0
                do while (i < countWavenumber)
                   read (cambTransferFile,'(a)',iostat=status) cambTransferLine
                   if (status == 0) then
                      if (cambTransferLine(1:1) /= "#") then
                         i=i+1
                         read (cambTransferLine,*) wavenumbers(i),transferFunctions(i,cambSpeciesDarkMatter%ID,j),transferFunctions(i,cambSpeciesBaryons%ID,j)
                      end if
                   else
                      call Error_Report('CAMB transfer function file "'//char(transferFileName)//'" is shorter than expected'//{introspection:location})
                   end if
                end do
                close(cambTransferFile)
             end do
             ! Remove temporary files.
             call File_Remove(parameterFile            )
             call File_Remove(logFile                  )
             call File_Remove(outputRoot//'_params.ini')
             do i=1,countRedshiftsUnique
                call File_Remove(outputRoot//'_transfer_'   //trim(adjustl(redshiftLabelsCombined(i)))//'.dat')
                call File_Remove(outputRoot//'_matterpower_'//trim(adjustl(redshiftLabelsCombined(i)))//'.dat')
             end do
             ! Convert from CAMB units to Galacticus units.
             wavenumbers=+wavenumbers                                                   &
                  &      *cosmologyParameters_%HubbleConstant(units=hubbleUnitsLittleH)
             ! Construct the output HDF5 file.
             !$ call hdf5Access%set()
             hdf5WriteScope: block
               type(hdf5File ) :: cambOutput
               type(hdf5Group) :: speciesGroup      , parametersGroup             , &
                    &              extrapolationGroup, extrapolationWavenumberGroup
               cambOutput=hdf5File(fileName_,readOnly=.false.,objectsOverwritable=.true.)
               call cambOutput%writeAttribute('Transfer functions created by CAMB.','description')
               call cambOutput%writeAttribute(cambFormatVersionCurrent     ,'fileFormat'     )
               call cambOutput%writeAttribute(dependencyVersion("camb"    ),'versionCAMB'    )
               call cambOutput%writeAttribute(dependencyVersion("forutils"),'versionForUtils')
               call cambOutput%writeDataset     (wavenumbers                  ,'wavenumber'                 ,chunkSize=chunkSize,appendTo=.not.  cambOutput%hasDataset('wavenumber'))
               speciesGroup=cambOutput%openGroup('darkMatter','Group containing transfer functions for dark matter.')
               do i=1,countRedshiftsUnique
                  datasetName='transferFunctionZ'//trim(adjustl(redshiftLabelsCombined(i)))
                  call speciesGroup%writeDataset(transferFunctions(:,cambSpeciesDarkMatter%ID,i),datasetName,chunkSize=chunkSize,appendTo=.not.speciesGroup%hasDataset(datasetName ))
               end do
               speciesGroup=cambOutput%openGroup('baryons'   ,'Group containing transfer functions for baryons.'    )
               do i=1,countRedshiftsUnique
                  datasetName='transferFunctionZ'//trim(adjustl(redshiftLabelsCombined(i)))
                  call speciesGroup%writeDataset(transferFunctions(:,cambSpeciesBaryons   %ID,i),datasetName,chunkSize=chunkSize,appendTo=.not.speciesGroup%hasDataset(datasetName ))
               end do
               parametersGroup=cambOutput%openGroup('parameters')
               call parametersGroup%writeAttribute(cosmologyParameters_%HubbleConstant (),'HubbleConstant' )
               call parametersGroup%writeAttribute(cosmologyParameters_%OmegaBaryon    (),'OmegaBaryon'    )
               call parametersGroup%writeAttribute(cosmologyParameters_%OmegaDarkEnergy(),'OmegaDarkEnergy')
               call parametersGroup%writeAttribute(cosmologyParameters_%OmegaMatter    (),'OmegaMatter'    )
               call parametersGroup%writeAttribute(cosmologyParameters_%temperatureCMB (),'temperatureCMB' )
               extrapolationGroup          =cambOutput        %openGroup('extrapolation')
               extrapolationWavenumberGroup=extrapolationGroup%openGroup('wavenumber'   )
               call extrapolationWavenumberGroup%writeAttribute('fix'        ,'low' )
               call extrapolationWavenumberGroup%writeAttribute('extrapolate','high')
             end block hdf5WriteScope
             !$ call hdf5Access%unset()
             deallocate(redshiftsCombined,redshiftRanksCombined,redshiftLabelsCombined)
          end if
       end if
       ! If necessary, construct tables of transfer functions.
       if (present(transferFunctionDarkMatter)) then
          !$ call hdf5Access%set()
          hdf5TransferDarkMatterScope: block
            type(hdf5File ) :: cambOutput
            type(hdf5Group) :: speciesGroup
            cambOutput=hdf5File(fileName_,readOnly=.true.)
            call cambOutput%readDataset('wavenumber',wavenumbersLogarithmic)
            wavenumbersLogarithmic=log(wavenumbersLogarithmic)
            extrapolationType     =extrapolationTypeExtrapolate
            call transferFunctionDarkMatter%create(                                          &
                 &                                                   wavenumbersLogarithmic, &
                 &                                 tableCount       =size(redshifts)       , &
                 &                                 extrapolationType=extrapolationType     , &
                 &                                 interpolationType=GSL_Interp_cSpline      &
                 &                                )
            deallocate(wavenumbersLogarithmic)
            speciesGroup=cambOutput%openGroup('darkMatter')
            do i=1,size(redshifts)
               datasetName='transferFunctionZ'//trim(adjustl(redshiftLabels(i)))
               call speciesGroup%readDataset(datasetName,transferFunctionLogarithmic)
               transferFunctionLogarithmic=log(transferFunctionLogarithmic)
               call transferFunctionDarkMatter%populate(transferFunctionLogarithmic,table=int(redshiftRanks(i)))
               deallocate(transferFunctionLogarithmic)
            end do
          end block hdf5TransferDarkMatterScope
          !$ call hdf5Access%unset()
       end if
       if (present(transferFunctionBaryons)) then
          !$ call hdf5Access%set()
          hdf5TransferFunctionBaryonsScope: block
            type(hdf5File ) :: cambOutput
            type(hdf5Group) :: speciesGroup
            cambOutput=hdf5File(fileName_,readOnly=.true.)
            call cambOutput%readDataset('wavenumber',wavenumbersLogarithmic)
            wavenumbersLogarithmic=log(wavenumbersLogarithmic)
            extrapolationType     =extrapolationTypeExtrapolate
            call transferFunctionBaryons   %create(                                          &
                 &                                                   wavenumbersLogarithmic, &
                 &                                 tableCount       =size(redshifts)       , &
                 &                                 extrapolationType=extrapolationType     , &
                 &                                 interpolationType=GSL_Interp_cSpline      &
                 &                                )
            deallocate(wavenumbersLogarithmic)
            speciesGroup=cambOutput%openGroup('baryons')
            do i=1,size(redshifts)
               datasetName='transferFunctionZ'//trim(adjustl(redshiftLabels(i)))
               call speciesGroup%readDataset(datasetName,transferFunctionLogarithmic)
               transferFunctionLogarithmic=log(transferFunctionLogarithmic)
               call transferFunctionBaryons   %populate(transferFunctionLogarithmic,table=int(redshiftRanks(i)))
               deallocate(transferFunctionLogarithmic)
            end do
          end block hdf5TransferFunctionBaryonsScope
          !$ call hdf5Access%unset()
       end if
       ! Unlock the file.
       call File_Unlock(fileLock,sync=iLock == 2)
       ! If we have reached this point on the first pass, the table is sufficient and we are done.
       if (iLock == 1) exit
    end do
    return
  end subroutine Interface_CAMB_Transfer_Function

end module Interfaces_CAMB
