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

  !+    Contributions to this file made by: Alex Merson, Claude.

  !!{RST
  Implements a file-based stellar population spectra class.
  !!}

  use :: Numerical_Interpolation, only : interpolator

  !![
  <deepCopyActions class="spectralTable">
   <spectralTable>
    <methodCall method="interpolatorsDeepCopy"/>
   </spectralTable>
  </deepCopyActions>
  !!]

  type spectralTableShared
     !!{RST
     Structure to hold the tabulated stellar population data read from one file. One instance exists per file, shared (read-only)
     by every :galacticus-class:`stellarPopulationSpectraFile` object, and every copy of one, that reads that file.
     !!}
     type            (varying_string     )                                :: fileName
     double precision                     , allocatable, dimension(:    ) :: ages                 , metallicities, &
          &                                                                  wavelengths
     double precision                     , allocatable, dimension(:,:,:) :: table
     type            (spectralTableShared), pointer                       :: next        => null()
  end type spectralTableShared

  type spectralTable
     !!{RST
     Structure to hold tabulated stellar population data. The tabulated arrays point into a ``spectralTableShared``
     object, so are shared between all objects (and copies of objects, including those made for each OpenMP thread) which read
     the same file. The interpolators carry mutable state, so each object holds its own.
     !!}
     ! The spectra tables.
     integer                                                                   :: agesCount                       , metallicityCount                , &
          &                                                                       wavelengthsCount
     double precision              , pointer    , contiguous, dimension(:    ) :: ages                   => null(), metallicities          => null(), &
          &                                                                       wavelengths            => null()
     double precision              , pointer    , contiguous, dimension(:,:,:) :: table                  => null()
     type            (interpolator), allocatable                               :: interpolatorAge                 , interpolatorMetallicity         , &
          &                                                                       interpolatorWavelength
   contains
     !![
     <methods docformat="rst">
       <method description="Perform deep copy actions on interpolators." method="interpolatorsDeepCopy"/>
       <method description="Assign spectral table objects."              method="assignment(=)"        />
     </methods>
     !!]
     procedure ::                          spectralTableAssignment
     generic   :: assignment(=)         => spectralTableAssignment
     procedure :: interpolatorsDeepCopy => spectralTableInterpolatorsDeepCopy
  end type spectralTable

  !![
  <stellarPopulationSpectra name="stellarPopulationSpectraFile" docformat="rst">
   <description>
   A stellar population spectra class which computes spectra via interpolation in a tabulation read from file. This should be an HDF5 file with the following structure:

   .. code-block:: none

       ages                     Dataset {ageCount}
       metallicities            Dataset {metallicityCount}
       spectra                  Dataset {metallicityCount, ageCount, wavelengthCount}
       wavelengths              Dataset {wavelengthCount}

   where the datasets contain the tabulated ages (in Gyr), metallicities (logarithmic, relative to Solar), wavelengths (in Å) and spectra (in :math:`L_\odot` Hz\ :math:`^{-1}`).

   Each file is read once, and its tables are shared, read-only, by all objects of this class (including the copies made for each
   OpenMP thread) which use that file, so memory use does not grow with the number of threads. Tables remain in memory until the
   end of the run.

   Scripts to convert the data provided by :cite:t:`maraston_evolutionary_2005` and :cite:t:`bruzual_stellar_2003` into
   Galacticus's format are provided in the ``scripts/ssps`` folder.
   </description>
   <stateStorable>
    <exclude variables="spectra, forceZeroMetallicity, fileName, fileRead"/>
   </stateStorable>
   <runTimeFileDependencies paths="fileName"/>
  </stellarPopulationSpectra>
  !!]
  type, extends(stellarPopulationSpectraClass) :: stellarPopulationSpectraFile
     !!{RST
     A stellar population spectra class which interpolates spectra given in a file.
     !!}
     private
     type   (spectralTable ) :: spectra
     logical                 :: forceZeroMetallicity, fileRead
     type   (varying_string) :: fileName
   contains
     !![
     <methods docformat="rst">
       <method description="Read the named stellar population spectra file." method="readFile" />
     </methods>
     !!]
     final     ::                       fileDestructor
     procedure :: readFile           => fileReadFile
     procedure :: luminosity         => fileLuminosity
     procedure :: tabulation         => fileTabulation
     procedure :: wavelengths        => fileWavelengths
     procedure :: wavelengthInterval => fileWavelengthInterval
  end type stellarPopulationSpectraFile

  interface stellarPopulationSpectraFile
     !!{RST
     Constructors for the file stellar spectra class.
     !!}
     module procedure fileConstructorParameters
     module procedure fileConstructorInternal
  end interface stellarPopulationSpectraFile

  ! The current file format version.
  integer, parameter :: fileFormatVersionCurrent=1

  ! The store of tables read from file, one per file, shared by all objects and threads. Entries are added under the
  ! "stellarPopulationSpectraFileStore" critical section, and are never removed, so pointers to them remain valid for the
  ! lifetime of the program.
  type(spectralTableShared), pointer :: spectralTablesShared => null()

contains

  function fileConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the file stellar spectra class which takes a parameter set as input.
    !!}
    implicit none
    type   (stellarPopulationSpectraFile)                :: self
    type   (inputParameters             ), intent(inout) :: parameters
    type   (varying_string              )                :: fileName
    logical                                              :: forceZeroMetallicity

    !![
    <inputParameter docformat="rst">
      <name>forceZeroMetallicity</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      Force the use of zero metallicity (or lowest metallicity available) for all stellar populations.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>fileName</name>
      <source>parameters</source>
      <description>
      The path to the HDF5 file containing the tabulated stellar population spectra, with datasets for ages (Gyr), metallicities (log Solar), wavelengths (Å), and spectra (:math:`L_\odot\,\mathrm{Hz}^{-1}`); see the ``scripts/ssps`` folder for conversion scripts.
      </description>
    </inputParameter>
    !!]
    self=stellarPopulationSpectraFile(forceZeroMetallicity,char(fileName))
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function fileConstructorParameters

  function fileConstructorInternal(forceZeroMetallicity,fileName) result(self)
    !!{RST
    Internal constructor for the file stellar spectra class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type     (stellarPopulationSpectraFile)                :: self
    logical                                , intent(in   ) :: forceZeroMetallicity
    character(len=*                       ), intent(in   ) :: fileName
    !![
    <constructorAssign variables="forceZeroMetallicity, fileName"/>
    !!]

    self%fileRead=.false.
    return
  end function fileConstructorInternal

  subroutine fileDestructor(self)
    !!{RST
    Destructor for the file stellar spectra class.
    !!}
    implicit none
    type(stellarPopulationSpectraFile), intent(inout) :: self

    if (allocated(self%spectra%interpolatorAge        )) deallocate(self%spectra%interpolatorAge        )
    if (allocated(self%spectra%interpolatorWavelength )) deallocate(self%spectra%interpolatorWavelength )
    if (allocated(self%spectra%interpolatorMetallicity)) deallocate(self%spectra%interpolatorMetallicity)
    return
  end subroutine fileDestructor

  double precision function fileLuminosity(self,abundancesStellar,age,wavelength,status)
    !!{RST
    Return the luminosity (in units of :math:`L_\odot` Hz\ :math:`^{-1}`) for a stellar population with composition ``abundances``, of the given ``age`` (in Gyr) and the specified ``wavelength`` (in Angstroms). This is found by interpolating in tabulated spectra.
    !!}
    use            :: Abundances_Structure, only : Abundances_Get_Metallicity           , abundances            , logMetallicityZero, max, &
          &                                        metallicityTypeLogarithmicByMassSolar
    use            :: Error               , only : Error_Report                         , errorStatusInputDomain, errorStatusSuccess
    use, intrinsic :: ISO_C_Binding       , only : c_size_t
    implicit none
    class           (stellarPopulationSpectraFile), intent(inout)            :: self
    type            (abundances                  ), intent(in   )            :: abundancesStellar
    double precision                              , intent(in   )            :: age                        , wavelength
    integer                                       , intent(  out) , optional :: status
    double precision                              , dimension(0:1)           :: hAge                       , hMetallicity, &
         &                                                                      hWavelength
    double precision                              , parameter                :: metallicityTolerance=0.01d0
    integer         (c_size_t                    )                           :: iAge                       , iMetallicity, &
         &                                                                      iWavelength
    integer                                                                  :: jWavelength                , jMetallicity, &
         &                                                                      jAge
    double precision                                                         :: metallicity
    type            (varying_string              ), save                     :: message
    !$omp threadprivate(message)
    character       (len=12                      )                           :: metallicityLabel           , label

    ! Ensure that the file has been read. The test is made here, rather than left to `readFile()` which makes it too, because
    ! this function is called for every evaluation of the integrands over stellar population spectra. Once the file has been
    ! read the call itself is the whole of the cost, and that is not negligible: the FSPS implementation of `readFile()`
    ! declares a `lockDescriptor`, whose `varying_string` component is constructed on entry and finalized on exit whether or
    ! not the body of the routine runs.
    if (.not.self%fileRead) call self%readFile()
    ! Set status code if present.
    if (present(status)) status=errorStatusSuccess
    ! Check for out of range conditions.
    if (age > self%spectra%ages(self%spectra%agesCount)) then
       write (label,'(e12.4)') age
       message='age ['//trim(label)//'] exceeds the maximum tabulated ['
       write (label,'(e12.4)') self%spectra%ages(self%spectra%agesCount)
       message=message//trim(label)//']'
       call Error_Report(message//{introspection:location})
    end if
    if (self%forceZeroMetallicity) then
       metallicity=logMetallicityZero
    else
       metallicity=Abundances_Get_Metallicity(abundancesStellar,metallicityType=metallicityTypeLogarithmicByMassSolar)
    end if
    if (metallicity > self%spectra%metallicities(self%spectra%metallicityCount)+metallicityTolerance) then
       if (present(status)) then
          metallicity=self%spectra%metallicities(self%spectra%metallicityCount)
          status     =errorStatusInputDomain
       else
          write (metallicityLabel,'(f12.6)') metallicity
          message='metallicity ['//trim(adjustl(metallicityLabel))//'] exceeds the maximum tabulated ['
          write (metallicityLabel,'(f12.6)') self%spectra%metallicities(self%spectra%metallicityCount)
          message=message//trim(adjustl(metallicityLabel))//']'
          call Error_Report(message//{introspection:location})
       end if
    end if
    ! Assume zero flux outside of the tabulated wavelength range.
    if     (                                                                      &
         &   wavelength < self%spectra%wavelengths(                            1) &
         & .or.                                                                   &
         &   wavelength > self%spectra%wavelengths(self%spectra%wavelengthsCount) &
         & ) then
       fileLuminosity=0.0d0
       return
    end if
    ! Get the interpolating factors.    
    call self%spectra%interpolatorAge       %linearFactors(age       ,iAge       ,hAge       )
    call self%spectra%interpolatorWavelength%linearFactors(wavelength,iWavelength,hWavelength)
    if      (                                                                         &
         &    metallicity == logMetallicityZero                                       &
         &   .or.                                                                     &
         &    metallicity <  self%spectra%metallicities(                           1) &
         &  ) then
       iMetallicity=1
       hMetallicity=[1.0d0,0.0d0]
    else if (                                                                         &
         &   metallicity >  self%spectra%metallicities(self%spectra%metallicityCount) &
         &  ) then
       iMetallicity=self%spectra%metallicityCount-1
       hMetallicity=[0.0d0,1.0d0]
    else
       call self%spectra%interpolatorMetallicity%linearFactors(metallicity,iMetallicity,hMetallicity)
    end if
    ! Do the interpolation.
    fileLuminosity=0.0d0
    do jAge=0,1
       do jWavelength=0,1
          do jMetallicity=0,1
             fileLuminosity=+fileLuminosity                                &
                  &         +self                                          &
                  &              %spectra                                  &
                  &                      %table(                           &
                  &                             iWavelength +jWavelength , &
                  &                             iAge        +jAge        , &
                  &                             iMetallicity+jMetallicity  &
                  &                            )                           &
                  &         *hAge              (             jAge        ) &
                  &         *hWavelength       (             jWavelength ) &
                  &         *hMetallicity      (             jMetallicity)
           end do
        end do
     end do
     ! Prevent interpolation from returning negative fluxes.
     fileLuminosity=max(fileLuminosity,0.0d0)
    return
  end function fileLuminosity

  subroutine fileReadFile(self)
    !!{RST
    Read a file of simple stellar population spectra.
    !!}
    use :: Error       , only : Error_Report
    use :: HDF5_Access , only : hdf5Access
    use :: IO_HDF5     , only : hdf5File
    use :: Table_Labels, only : extrapolationTypeExtrapolate, extrapolationTypeZero, extrapolationTypeFix
    implicit none
    class  (stellarPopulationSpectraFile), intent(inout) :: self
    type   (spectralTableShared         ), pointer       :: tableShared
    integer                                              :: fileFormatVersion

    ! Read file if necessary.
    if (.not.self%fileRead) then
       ! Find the shared table for this file, reading the file if no object has done so yet. Each file is read only once, and
       ! its tables are shared by all objects, rather than each object (and each per-thread copy of an object) holding its own
       ! copy, which, for high resolution spectra, can be very large.
       !$omp critical(stellarPopulationSpectraFileStore)
       tableShared => spectralTablesShared
       do while (associated(tableShared))
          if (tableShared%fileName == self%fileName) exit
          tableShared => tableShared%next
       end do
       if (.not.associated(tableShared)) then
          allocate(tableShared)
          tableShared%fileName=self%fileName
          !$ call hdf5Access%set()
          block
            type(hdf5File) :: spectraFile
            ! Open the HDF5 file.
            spectraFile=hdf5File(self%fileName,readOnly=.true.)
            ! Check that this file has the correct format.
            call spectraFile%readAttribute('fileFormat',fileFormatVersion)
            if (fileFormatVersion /= fileFormatVersionCurrent) call Error_Report('format of stellar tracks file is out of date'//{introspection:location})
            ! Read the wavelengths, ages, metallicities, and spectra.
            call spectraFile%readDataset('wavelengths'  ,tableShared%wavelengths  )
            call spectraFile%readDataset('ages'         ,tableShared%ages         )
            call spectraFile%readDataset('metallicities',tableShared%metallicities)
            call spectraFile%readDataset('spectra'      ,tableShared%table        )
          end block
          !$ call hdf5Access%unset()
          ! Add the table to the store only once it is complete, so that it is never seen partially read.
          tableShared%next     => spectralTablesShared
          spectralTablesShared => tableShared
       end if
       !$omp end critical(stellarPopulationSpectraFileStore)
       ! Point to the shared tables.
       self%spectra%wavelengths      => tableShared%wavelengths
       self%spectra%ages             => tableShared%ages
       self%spectra%metallicities    => tableShared%metallicities
       self%spectra%table            => tableShared%table
       self%spectra%wavelengthsCount =  size(self%spectra%wavelengths  )
       self%spectra%agesCount        =  size(self%spectra%ages         )
       self%spectra%metallicityCount =  size(self%spectra%metallicities)
       self%fileRead                 =  .true.
       ! Build interpolators.
       allocate(self%spectra%interpolatorAge        )
       allocate(self%spectra%interpolatorWavelength )
       allocate(self%spectra%interpolatorMetallicity)
       self%spectra%interpolatorAge        =interpolator(self%spectra%ages         ,extrapolationType=extrapolationTypeExtrapolate)
       self%spectra%interpolatorWavelength =interpolator(self%spectra%wavelengths  ,extrapolationType=extrapolationTypeZero       )
       self%spectra%interpolatorMetallicity=interpolator(self%spectra%metallicities,extrapolationType=extrapolationTypeFix        )
    end if
    return
  end subroutine fileReadFile

  subroutine fileTabulation(self,agesCount,metallicitiesCount,ages,metallicity)
    !!{RST
    Return a tabulation of ages and metallicities at which stellar spectra should be tabulated.
    !!}
    use :: Numerical_Constants_Astronomical, only : metallicitySolar
    implicit none
    class           (stellarPopulationSpectraFile)                           , intent(inout) :: self
    integer                                                                  , intent(  out) :: agesCount, metallicitiesCount
    double precision                              , allocatable, dimension(:), intent(  out) :: ages     , metallicity

    ! Ensure that the file has been read.
    if (.not.self%fileRead) call self%readFile()
    ! Return the relevant data.
    agesCount         =self%spectra%agesCount
    metallicitiesCount=self%spectra%metallicityCount
    allocate(ages       (agesCount         ))
    allocate(metallicity(metallicitiesCount))
    ages              =         self%spectra%ages
    metallicity       =(10.0d0**self%spectra%metallicities)*metallicitySolar
    return
  end subroutine fileTabulation

  subroutine fileWavelengths(self,wavelengthsCount,wavelengths)
    !!{RST
    Return a tabulation of wavelengths at which stellar spectra should be tabulated.
    !!}
    implicit none
    class           (stellarPopulationSpectraFile)                           , intent(inout) :: self
    integer                                                                  , intent(  out) :: wavelengthsCount
    double precision                              , allocatable, dimension(:), intent(  out) :: wavelengths

    ! Ensure that the file has been read.
    if (.not.self%fileRead) call self%readFile()
    ! Return the relevant data.
    wavelengthsCount=self%spectra  %wavelengthsCount
    allocate(wavelengths(wavelengthsCount))
    wavelengths     =self%spectra  %wavelengths
    return
  end subroutine fileWavelengths

  double precision function fileWavelengthInterval(self,wavelength)
    !!{RST
    Return a tabulation of wavelengths at which stellar spectra should be tabulated.
    !!}
    implicit none
    class           (stellarPopulationSpectraFile)                           , intent(inout) :: self
    double precision                                                         , intent(in   ) :: wavelength
    integer                                                                                  :: wavelengthsCount
    double precision                              , allocatable, dimension(:)                :: wavelengths     , wavelengthDifference

    ! Ensure that the file is read.
    if (.not.self%fileRead) call self%readFile()
    ! Return the relevant data.
    wavelengthsCount=self%spectra  %wavelengthsCount
    allocate(wavelengths(wavelengthsCount))
    wavelengths     =self%spectra  %wavelengths
    ! Check if wavelength inside range
    if     (                                            &
         &   wavelength < wavelengths(               1) &
         &  .or.                                        &
         &   wavelength > wavelengths(wavelengthsCount) &
         & ) then
       fileWavelengthInterval=-999.9d0
    else
       ! Compute difference in wavelength at position of interest
       allocate(wavelengthDifference(wavelengthsCount))
       wavelengthDifference  =+       wavelengths &
            &                 -       wavelength
       fileWavelengthInterval=+minval(wavelengths,dim=1,mask=wavelengthDifference >  0.0d0) &
            &                 -maxval(wavelengths,dim=1,mask=wavelengthDifference <= 0.0d0)
    end if
    deallocate(wavelengths)
    if(allocated(wavelengthDifference)) deallocate(wavelengthDifference)
    return
  end function fileWavelengthInterval

  subroutine spectralTableInterpolatorsDeepCopy(self)
    !!{RST
    Perform deep copy actions on interpolators.
    !!}
    implicit none
    class(spectralTable), intent(inout) :: self

    if (allocated(self%interpolatorAge        )) call self%interpolatorAge        %GSLReallocate()
    if (allocated(self%interpolatorMetallicity)) call self%interpolatorMetallicity%GSLReallocate()
    if (allocated(self%interpolatorWavelength )) call self%interpolatorWavelength %GSLReallocate()
    return
  end subroutine spectralTableInterpolatorsDeepCopy

  subroutine spectralTableAssignment(self,from)
    !!{RST
    Perform assignment of spectral tables. The tabulated arrays are shared, so only the pointers to them are copied. Each
    object holds its own interpolators, so these are copied.
    !!}
    implicit none
    class(spectralTable), intent(inout) :: self
    class(spectralTable), intent(in   ) :: from

    self%agesCount        =  from%agesCount
    self%metallicityCount =  from%metallicityCount
    self%wavelengthsCount =  from%wavelengthsCount
    self%ages             => from%ages
    self%metallicities    => from%metallicities
    self%wavelengths      => from%wavelengths
    self%table            => from%table
    if (allocated(self%interpolatorAge        )) deallocate(self%interpolatorAge        )
    if (allocated(self%interpolatorMetallicity)) deallocate(self%interpolatorMetallicity)
    if (allocated(self%interpolatorWavelength )) deallocate(self%interpolatorWavelength )
    if (allocated(from%interpolatorAge                   )) then
       allocate(self%interpolatorAge,mold=from%interpolatorAge)
       self%interpolatorAge=from%interpolatorAge
    end if
    if (allocated(from%interpolatorMetallicity                   )) then
       allocate(self%interpolatorMetallicity,mold=from%interpolatorMetallicity)
       self%interpolatorMetallicity=from%interpolatorMetallicity
    end if
    if (allocated(from%interpolatorWavelength                   )) then
       allocate(self%interpolatorWavelength,mold=from%interpolatorWavelength)
       self%interpolatorWavelength=from%interpolatorWavelength
    end if
    return
  end subroutine spectralTableAssignment
