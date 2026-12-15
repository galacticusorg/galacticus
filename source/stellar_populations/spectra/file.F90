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

  use :: Abundances_Structure   , only : alphaToIronReference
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
     type            (varying_string      )                                  :: fileName
     double precision                      , allocatable, dimension(:      ) :: ages                 , metallicities, &
          &                                                                     wavelengths          , alphaToIron
     double precision                      , allocatable, dimension(:,:,:  ) :: table
     double precision                      , allocatable, dimension(:,:,:,:) :: tableAlphaToIron
     type            (alphaToIronReference)                                  :: reference
     type            (spectralTableShared ), pointer                         :: next        => null()
  end type spectralTableShared

  type spectralTable
     !!{RST
     Structure to hold tabulated stellar population data. The tabulated arrays point into a ``spectralTableShared``
     object, so are shared between all objects (and copies of objects, including those made for each OpenMP thread) which read
     the same file. The interpolators carry mutable state, so each object holds its own.
     !!}
     ! The spectra tables. Spectra are tabulated as table(wavelength,age,metallicity,alphaToIron) - for files with no
     ! [α/Fe] axis the final dimension has size 1.
     integer                                                                             :: agesCount                       , metallicityCount                , &
          &                                                                                 wavelengthsCount                , alphaToIronCount
     double precision                      , pointer    , contiguous, dimension(:      ) :: ages                   => null(), metallicities          => null(), &
          &                                                                                 wavelengths            => null(), alphaToIron            => null()
     double precision                      , pointer    , contiguous, dimension(:,:,:,:) :: table                  => null()
     type            (interpolator        ), allocatable                                 :: interpolatorAge                 , interpolatorMetallicity         , &
          &                                                                                 interpolatorWavelength          , interpolatorAlphaToIron
     type            (alphaToIronReference)                                              :: reference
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

   where the datasets contain the tabulated ages (in Gyr), metallicities (logarithmic, relative to Solar), wavelengths (in Å) and spectra (in :math:`L_\odot` Hz\ :math:`^{-1}`). This is format 1 (the ``fileFormat`` attribute of the file).

   Format 2 files add an :math:`[\alpha/\mathrm{Fe}]` axis:

   .. code-block:: none

       alphaToIron              Dataset {alphaToIronCount}
       spectra                  Dataset {alphaToIronCount, metallicityCount, ageCount, wavelengthCount}

   where ``alphaToIron`` gives :math:`[\alpha/\mathrm{Fe}]` (in dex). Its attributes define the zero point: ``alphaElements``
   lists the :math:`\alpha` elements, and ``referenceElements`` and ``referenceAbundances`` give the reference mass abundances of
   those elements followed by iron. For a format 2 file, the :math:`[\alpha/\mathrm{Fe}]` of a stellar population is found from
   its abundances relative to this reference (see ``abundances%ratioAlphaToIron()``), using ``alphaToIronFallback`` and
   ``alphaToIronLimit``, unless it is given explicitly. Spectra are interpolated linearly in :math:`[\alpha/\mathrm{Fe}]`, and
   values beyond the tabulated range are clamped to it. How often that happens is reported at the end of the run, and stored as
   attributes of the ``metaData`` group of the output file (see the ``Stellar_Population_Alpha_To_Iron_Statistics`` module).
   The script ``scripts/ssps/mergeAlphaToIronSSPs.py`` builds a format 2 file from format 1 files computed at different
   :math:`[\alpha/\mathrm{Fe}]`.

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
     type            (spectralTable ) :: spectra
     logical                          :: forceZeroMetallicity, fileRead
     type            (varying_string) :: fileName
     double precision                 :: alphaToIronFallback , alphaToIronLimit
   contains
     !![
     <methods docformat="rst">
       <method description="Read the named stellar population spectra file." method="readFile" />
     </methods>
     !!]
     final     ::                          fileDestructor
     procedure :: readFile              => fileReadFile
     procedure :: luminosity            => fileLuminosity
     procedure :: alphaToIron           => fileAlphaToIron
     procedure :: tabulation            => fileTabulation
     procedure :: tabulationAlphaToIron => fileTabulationAlphaToIron
     procedure :: wavelengths           => fileWavelengths
     procedure :: wavelengthInterval    => fileWavelengthInterval
  end type stellarPopulationSpectraFile

  interface stellarPopulationSpectraFile
     !!{RST
     Constructors for the file stellar spectra class.
     !!}
     module procedure fileConstructorParameters
     module procedure fileConstructorInternal
  end interface stellarPopulationSpectraFile

  ! File format versions. Format 1 has no [α/Fe] axis, and is the format written by subclasses which generate their own files
  ! (e.g. FSPS). Format 2 adds an [α/Fe] axis. Both are read.
  integer, parameter :: fileFormatVersionCurrent    =1
  integer, parameter :: fileFormatVersionAlphaToIron=2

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
    type            (stellarPopulationSpectraFile)                :: self
    type            (inputParameters             ), intent(inout) :: parameters
    type            (varying_string              )                :: fileName
    logical                                                       :: forceZeroMetallicity
    double precision                                              :: alphaToIronFallback , alphaToIronLimit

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
    <inputParameter docformat="rst">
      <name>alphaToIronFallback</name>
      <defaultValue>0.0d0</defaultValue>
      <source>parameters</source>
      <description>
      For files with an :math:`[\alpha/\mathrm{Fe}]` axis, the :math:`[\alpha/\mathrm{Fe}]` (in dex) assumed for a stellar population in which both iron and the :math:`\alpha` elements are tracked, but both have zero mass.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>alphaToIronLimit</name>
      <defaultValue>1.0d0</defaultValue>
      <source>parameters</source>
      <description>
      For files with an :math:`[\alpha/\mathrm{Fe}]` axis, the largest magnitude of :math:`[\alpha/\mathrm{Fe}]` (in dex) found from the abundances of a stellar population (this value is used when only one of iron and the :math:`\alpha` elements has non-zero mass). Values beyond the tabulated range are, in any case, clamped to that range.
      </description>
    </inputParameter>
    !!]
    self=stellarPopulationSpectraFile(forceZeroMetallicity,char(fileName),alphaToIronFallback,alphaToIronLimit)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function fileConstructorParameters

  function fileConstructorInternal(forceZeroMetallicity,fileName,alphaToIronFallback,alphaToIronLimit) result(self)
    !!{RST
    Internal constructor for the file stellar spectra class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (stellarPopulationSpectraFile)                :: self
    logical                                       , intent(in   ) :: forceZeroMetallicity
    character       (len=*                       ), intent(in   ) :: fileName
    double precision                              , intent(in   ) :: alphaToIronFallback , alphaToIronLimit
    !![
    <constructorAssign variables="forceZeroMetallicity, fileName, alphaToIronFallback, alphaToIronLimit"/>
    !!]

    if (alphaToIronLimit <= 0.0d0) call Error_Report('`alphaToIronLimit` must be positive'//{introspection:location})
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
    if (allocated(self%spectra%interpolatorAlphaToIron)) deallocate(self%spectra%interpolatorAlphaToIron)
    return
  end subroutine fileDestructor

  double precision function fileLuminosity(self,abundancesStellar,age,wavelength,status,alphaToIron)
    !!{RST
    Return the luminosity (in units of :math:`L_\odot` Hz\ :math:`^{-1}`) for a stellar population with composition ``abundances``, of the given ``age`` (in Gyr) and the specified ``wavelength`` (in Angstroms). This is found by interpolating in tabulated spectra. For a file with an :math:`[\alpha/\mathrm{Fe}]` axis, ``alphaToIron`` (in dex) is used if given, otherwise :math:`[\alpha/\mathrm{Fe}]` is found from ``abundancesStellar``.
    !!}
    use            :: Abundances_Structure                       , only : Abundances_Get_Metallicity           , abundances            , logMetallicityZero, max, &
          &                                                              metallicityTypeLogarithmicByMassSolar
    use            :: Error                                      , only : Error_Report                         , errorStatusInputDomain, errorStatusSuccess
    use, intrinsic :: ISO_C_Binding                              , only : c_size_t
    use            :: Stellar_Population_Alpha_To_Iron_Statistics, only : alphaToIronStatisticsRecord
    implicit none
    class           (stellarPopulationSpectraFile), intent(inout)            :: self
    type            (abundances                  ), intent(in   )            :: abundancesStellar
    double precision                              , intent(in   )            :: age                        , wavelength
    integer                                       , intent(  out) , optional :: status
    double precision                              , intent(in   ) , optional :: alphaToIron
    double precision                              , dimension(0:1)           :: hAge                       , hMetallicity, &
         &                                                                      hWavelength                , hAlphaToIron
    double precision                              , parameter                :: metallicityTolerance=0.01d0
    integer         (c_size_t                    )                           :: iAge                       , iMetallicity, &
         &                                                                      iWavelength                , iAlphaToIron
    integer                                                                  :: jWavelength                , jMetallicity, &
         &                                                                      jAge                       , jAlphaToIron
    double precision                                                         :: metallicity                , alphaToIron_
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
    if (self%spectra%alphaToIronCount == 1) then
       ! No [α/Fe] axis.
       do jAge=0,1
          do jWavelength=0,1
             do jMetallicity=0,1
                fileLuminosity=+fileLuminosity                                &
                     &         +self                                          &
                     &              %spectra                                  &
                     &                      %table(                           &
                     &                             iWavelength +jWavelength , &
                     &                             iAge        +jAge        , &
                     &                             iMetallicity+jMetallicity, &
                     &                             1                          &
                     &                            )                           &
                     &         *hAge              (             jAge        ) &
                     &         *hWavelength       (             jWavelength ) &
                     &         *hMetallicity      (             jMetallicity)
             end do
          end do
       end do
    else
       ! Find [α/Fe], and the interpolating factors in it. Values beyond the tabulated range are clamped to that range. Values
       ! found from abundances are recorded in the statistics of clamping. Explicitly given values are not, as these are used
       ! to tabulate broadband luminosities at the tabulated values (see the "Stellar_Population_Alpha_To_Iron_Statistics"
       ! module).
       if (present(alphaToIron)) then
          alphaToIron_=alphaToIron
       else
          alphaToIron_=self%alphaToIron(abundancesStellar)
          call alphaToIronStatisticsRecord(alphaToIron_,self%spectra%alphaToIron(1),self%spectra%alphaToIron(self%spectra%alphaToIronCount))
       end if
       if      (alphaToIron_ <= self%spectra%alphaToIron(                           1)) then
          iAlphaToIron=1
          hAlphaToIron=[1.0d0,0.0d0]
       else if (alphaToIron_ >= self%spectra%alphaToIron(self%spectra%alphaToIronCount)) then
          iAlphaToIron=self%spectra%alphaToIronCount-1
          hAlphaToIron=[0.0d0,1.0d0]
       else
          call self%spectra%interpolatorAlphaToIron%linearFactors(alphaToIron_,iAlphaToIron,hAlphaToIron)
       end if
       do jAlphaToIron=0,1
          do jAge=0,1
             do jWavelength=0,1
                do jMetallicity=0,1
                   fileLuminosity=+fileLuminosity                                &
                        &         +self                                          &
                        &              %spectra                                  &
                        &                      %table(                           &
                        &                             iWavelength +jWavelength , &
                        &                             iAge        +jAge        , &
                        &                             iMetallicity+jMetallicity, &
                        &                             iAlphaToIron+jAlphaToIron  &
                        &                            )                           &
                        &         *hAge              (             jAge        ) &
                        &         *hWavelength       (             jWavelength ) &
                        &         *hMetallicity      (             jMetallicity) &
                        &         *hAlphaToIron      (             jAlphaToIron)
                end do
             end do
          end do
       end do
    end if
     ! Prevent interpolation from returning negative fluxes.
     fileLuminosity=max(fileLuminosity,0.0d0)
    return
  end function fileLuminosity

  subroutine fileReadFile(self)
    !!{RST
    Read a file of simple stellar population spectra.
    !!}
    use :: Abundances_Structure, only : alphaToIronReference
    use :: Error               , only : Error_Report
    use :: HDF5_Access         , only : hdf5Access
    use :: IO_HDF5             , only : hdf5File                    , hdf5Dataset
    use :: ISO_Varying_String  , only : char                        , operator(/=)
    use :: Table_Labels        , only : extrapolationTypeExtrapolate, extrapolationTypeZero, extrapolationTypeFix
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
            type            (hdf5File      )                              :: spectraFile
            type            (hdf5Dataset   )                              :: alphaToIronDataset
            type            (varying_string), allocatable, dimension(:  ) :: alphaElements      , referenceElements
            double precision                , allocatable, dimension(:  ) :: referenceAbundances
            integer                                                       :: i
            ! Open the HDF5 file.
            spectraFile=hdf5File(self%fileName,readOnly=.true.)
            ! Check that this file has a supported format.
            call spectraFile%readAttribute('fileFormat',fileFormatVersion)
            if     (                                                     &
                 &   fileFormatVersion /= fileFormatVersionCurrent       &
                 &  .and.                                                &
                 &   fileFormatVersion /= fileFormatVersionAlphaToIron   &
                 & ) call Error_Report('format of stellar population spectra file is not supported'//{introspection:location})
            ! Read the wavelengths, ages, metallicities, and spectra.
            call spectraFile%readDataset('wavelengths'  ,tableShared%wavelengths  )
            call spectraFile%readDataset('ages'         ,tableShared%ages         )
            call spectraFile%readDataset('metallicities',tableShared%metallicities)
            if (fileFormatVersion == fileFormatVersionAlphaToIron) then
               ! Read the [α/Fe] tabulation, and the reference abundances which define it.
               call spectraFile%readDataset('alphaToIron',tableShared%alphaToIron     )
               call spectraFile%readDataset('spectra'    ,tableShared%tableAlphaToIron)
               alphaToIronDataset=spectraFile%openDataset('alphaToIron')
               call alphaToIronDataset%readAttribute('alphaElements'      ,alphaElements      )
               call alphaToIronDataset%readAttribute('referenceElements'  ,referenceElements  )
               call alphaToIronDataset%readAttribute('referenceAbundances',referenceAbundances)
               if (size(tableShared%alphaToIron) < 2) call Error_Report('at least two [alpha/Fe] values must be tabulated'//{introspection:location})
               if     (                                                                    &
                    &   size(referenceElements  ) /= size(alphaElements)+1                 &
                    &  .or.                                                                &
                    &   size(referenceAbundances) /= size(alphaElements)+1                 &
                    & ) call Error_Report('reference abundances must be given for each alpha element, followed by iron'//{introspection:location})
               do i=1,size(alphaElements)
                  if (referenceElements(i) /= alphaElements(i)) call Error_Report('reference elements must list the alpha elements, in order, followed by iron'//{introspection:location})
               end do
               if (referenceElements(size(referenceElements)) /= 'Fe') call Error_Report('the final reference element must be iron'//{introspection:location})
               block
                 character(len=3), dimension(size(alphaElements)) :: alphaElementsLabels
                 do i=1,size(alphaElements)
                    alphaElementsLabels(i)=char(alphaElements(i))
                 end do
                 tableShared%reference=alphaToIronReference(alphaElementsLabels,referenceAbundances(1:size(alphaElements)),referenceAbundances(size(referenceAbundances)))
               end block
            else
               ! No [α/Fe] axis - treat as a single tabulation at [α/Fe]=0.
               allocate(tableShared%alphaToIron(1))
               tableShared%alphaToIron=0.0d0
               call spectraFile%readDataset('spectra',tableShared%table)
            end if
          end block
          !$ call hdf5Access%unset()
          ! Add the table to the store only once it is complete, so that it is never seen partially read.
          tableShared%next     => spectralTablesShared
          spectralTablesShared => tableShared
       end if
       !$omp end critical(stellarPopulationSpectraFileStore)
       ! Point to the shared tables. A table with no [α/Fe] axis is viewed as one with an [α/Fe] axis of size 1.
       self%spectra%wavelengths      => tableShared%wavelengths
       self%spectra%ages             => tableShared%ages
       self%spectra%metallicities    => tableShared%metallicities
       self%spectra%alphaToIron      => tableShared%alphaToIron
       self%spectra%wavelengthsCount =  size(self%spectra%wavelengths  )
       self%spectra%agesCount        =  size(self%spectra%ages         )
       self%spectra%metallicityCount =  size(self%spectra%metallicities)
       self%spectra%alphaToIronCount =  size(self%spectra%alphaToIron  )
       if (allocated(tableShared%tableAlphaToIron)) then
          self%spectra%table     => tableShared%tableAlphaToIron
          self%spectra%reference =  tableShared%reference
       else
          self%spectra%table(                                    &
               &             1:self%spectra%wavelengthsCount   , &
               &             1:self%spectra%agesCount          , &
               &             1:self%spectra%metallicityCount   , &
               &             1:1                                 &
               &            )    => tableShared%table
       end if
       self%fileRead                 =  .true.
       ! Build interpolators.
       allocate(self%spectra%interpolatorAge        )
       allocate(self%spectra%interpolatorWavelength )
       allocate(self%spectra%interpolatorMetallicity)
       self%spectra%interpolatorAge        =interpolator(self%spectra%ages         ,extrapolationType=extrapolationTypeExtrapolate)
       self%spectra%interpolatorWavelength =interpolator(self%spectra%wavelengths  ,extrapolationType=extrapolationTypeZero       )
       self%spectra%interpolatorMetallicity=interpolator(self%spectra%metallicities,extrapolationType=extrapolationTypeFix        )
       if (self%spectra%alphaToIronCount > 1) then
          allocate(self%spectra%interpolatorAlphaToIron)
          self%spectra%interpolatorAlphaToIron=interpolator(self%spectra%alphaToIron,extrapolationType=extrapolationTypeFix)
       end if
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

  subroutine fileTabulationAlphaToIron(self,alphaToIronCount,alphaToIron)
    !!{RST
    Return the tabulation of :math:`[\alpha/\mathrm{Fe}]` at which stellar spectra should be tabulated. For a file with no
    :math:`[\alpha/\mathrm{Fe}]` axis this is the single value zero.
    !!}
    implicit none
    class           (stellarPopulationSpectraFile)                           , intent(inout) :: self
    integer                                                                  , intent(  out) :: alphaToIronCount
    double precision                              , allocatable, dimension(:), intent(  out) :: alphaToIron

    ! Ensure that the file has been read.
    if (.not.self%fileRead) call self%readFile()
    ! Return the relevant data.
    alphaToIronCount=self%spectra%alphaToIronCount
    allocate(alphaToIron(alphaToIronCount))
    alphaToIron     =self%spectra%alphaToIron
    return
  end subroutine fileTabulationAlphaToIron

  double precision function fileAlphaToIron(self,abundancesStellar)
    !!{RST
    Return the :math:`[\alpha/\mathrm{Fe}]` (in dex) used for a stellar population of composition ``abundancesStellar``. For a
    file with an :math:`[\alpha/\mathrm{Fe}]` axis this is found relative to the reference abundances given in the file. For a
    file with no such axis it is zero.
    !!}
    use :: Abundances_Structure, only : abundances
    implicit none
    class(stellarPopulationSpectraFile), intent(inout) :: self
    type (abundances                  ), intent(in   ) :: abundancesStellar

    ! Ensure that the file has been read.
    if (.not.self%fileRead) call self%readFile()
    if (self%spectra%alphaToIronCount == 1) then
       fileAlphaToIron=0.0d0
    else
       fileAlphaToIron=abundancesStellar%ratioAlphaToIron(self%spectra%reference,fallback=self%alphaToIronFallback,limit=self%alphaToIronLimit)
    end if
    return
  end function fileAlphaToIron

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
    if (allocated(self%interpolatorAlphaToIron)) call self%interpolatorAlphaToIron%GSLReallocate()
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
    self%alphaToIronCount =  from%alphaToIronCount
    self%ages             => from%ages
    self%metallicities    => from%metallicities
    self%wavelengths      => from%wavelengths
    self%alphaToIron      => from%alphaToIron
    self%table            => from%table
    self%reference        =  from%reference
    if (allocated(self%interpolatorAge        )) deallocate(self%interpolatorAge        )
    if (allocated(self%interpolatorMetallicity)) deallocate(self%interpolatorMetallicity)
    if (allocated(self%interpolatorWavelength )) deallocate(self%interpolatorWavelength )
    if (allocated(self%interpolatorAlphaToIron)) deallocate(self%interpolatorAlphaToIron)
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
    if (allocated(from%interpolatorAlphaToIron                   )) then
       allocate(self%interpolatorAlphaToIron,mold=from%interpolatorAlphaToIron)
       self%interpolatorAlphaToIron=from%interpolatorAlphaToIron
    end if
    return
  end subroutine spectralTableAssignment
