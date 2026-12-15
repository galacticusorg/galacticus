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
Contains a module which reads the continuum spectra of Cloudy tabulations of HII regions, averaged over the population of HII
regions.
!!}

module HII_Region_Cloudy_Tabulations
  !!{RST
  Reads the continuum spectra (the nebular continuum emission, and the transmission of the incident stellar continuum) of
  Cloudy tabulations of HII regions (as made by ``scripts/ssps/createEmissionLinesTable.py``), averaged over the population
  of HII regions, and interpolates in the resulting tables.

  Such tabulations give quantities as a function of the age, :math:`t`, and metallicity, :math:`Z`, of the stellar
  population, the stellar mass, :math:`M_\star` (or hydrogen ionizing luminosity, :math:`Q_\mathrm{H}`), and hydrogen density,
  :math:`n_\mathrm{H}`, of the HII region, and wavelength, :math:`\lambda`. They are reduced to functions of :math:`t`,
  :math:`Z`, and :math:`\lambda` only, using the weights of the ``HII_Region_Tabulation_Weights`` module. Two types of average
  are supported:

  *Emission* (e.g. the nebular continuum luminosity, :math:`L_\nu`) is averaged as described in the
  ``HII_Region_Tabulation_Weights`` module, and normalized to unit mass of stars formed:

  .. math::

     \langle L_\nu \rangle(t,Z,\lambda) = \frac{1-f_\mathrm{esc}(t)}{F_n \bar{N}} \sum_{i,k} F_{N,i} F_{n,k} L_{\nu,ik}(t,Z,\lambda) \left[ \frac{Q_\mathrm{H}(t,Z)}{M_\star} \right],

  where :math:`N` is :math:`M_\star` (or :math:`Q_\mathrm{H}`), and the final factor (the ionizing luminosity per unit mass
  of the stellar population) applies only to tabulations by :math:`Q_\mathrm{H}`.

  *Transmission* (the fraction, :math:`T`, of the incident stellar continuum transmitted through the HII region) is averaged
  weighted by the incident light. At fixed age and metallicity the incident luminosity of an HII region is proportional to
  :math:`N`, so

  .. math::

     \langle T \rangle(t,Z,\lambda) = \frac{\sum_{i,k} F_{N,i} N_i F_{n,k} T_{ik}(t,Z,\lambda)}{\sum_{i,k} F_{N,i} N_i F_{n,k}}.

  This is the fraction of the light entering HII regions which is transmitted. It involves no escape fraction: any light
  which escapes through holes in the HII region (see :galacticus-class:`hiiRegionEscapeFractionClass`) must be accounted for
  separately.
  !!}
  private
  public :: hiiRegionCloudyTableLocate     , hiiRegionCloudyContinuumTabulate, hiiRegionCloudyTableHashAxes, &
       &    hiiRegionCloudyTableInterpolate, hiiRegionCloudyTransmissionV    , hiiRegionCloudyDepthOpticalV

contains

  function hiiRegionCloudyTableLocate(cloudyTableFileName,url) result(pathFile)
    !!{RST
    Return the path to the Cloudy tabulation ``cloudyTableFileName`` (after expansion of any path placeholders), downloading
    it from ``url`` if it is not already present. If ``url`` is ``none`` the file must already be present.
    !!}
    use :: Error             , only : Error_Report
    use :: File_Utilities    , only : Directory_Make, File_Exists, File_Lock       , File_Remove   , &
         &                            File_Unlock   , File_Path  , File_Name_Expand, lockDescriptor
    use :: ISO_Varying_String, only : varying_string, char       , operator(==)
    use :: System_Download   , only : download
    use, intrinsic :: ISO_C_Binding     , only : c_size_t
    implicit none
    type   (varying_string)                :: pathFile
    type   (varying_string), intent(in   ) :: cloudyTableFileName, url
    type   (lockDescriptor)                :: lock
    integer(c_size_t      )                :: sizeFile
    integer                                :: status

    ! The lock makes concurrent processes wait for the first of them to finish the download rather than each starting one of
    ! their own.
    pathFile=File_Name_Expand(char(cloudyTableFileName))
    if (.not.File_Exists(pathFile)) then
       if (url == 'none') call Error_Report(                                                                                  &
            &                               'the tabulation "'//char(pathFile)//'" is not present, and no `url` was given '// &
            &                               'from which to download it'//{introspection:location}                             &
            &                              )
       call Directory_Make(File_Path(pathFile)                          )
       call File_Lock     (          pathFile ,lock,lockIsShared=.false.)
       if (.not.File_Exists(pathFile)) then
          call download(char(url),char(pathFile),retries=3,retryWait=10,status=status)
          ! Judge the download by what actually landed on disk, not by the reported status alone.
          sizeFile=0_c_size_t
          if (File_Exists(pathFile)) inquire(file=char(pathFile),size=sizeFile)
          if (status /= 0 .or. sizeFile <= 0_c_size_t) then
             if (File_Exists(pathFile)) call File_Remove(pathFile)
             call File_Unlock(lock)
             call Error_Report('unable to download the tabulation from `'//char(url)//'`'//{introspection:location})
          end if
       end if
       call File_Unlock(lock)
    end if
    return
  end function hiiRegionCloudyTableLocate

  subroutine hiiRegionCloudyContinuumTabulate(pathFile,datasetName,isTransmission,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_,ages,metallicities,wavelengths,table)
    !!{RST
    Read the dataset ``datasetName`` from the ``continuum`` group of the Cloudy tabulation at ``pathFile``, and average it
    over the population of HII regions (see the description of this module), as an emission (per unit mass of stars formed,
    in the units of the tabulation) or, if ``isTransmission`` is true, as a transmission. On return ``ages`` (in Gyr),
    ``metallicities`` (relative to Solar), and ``wavelengths`` (in Å) give the axes of the averaged ``table``, which is
    ordered as (age, metallicity, wavelength). The tabulation is read in slices (one per HII region mass and density) to avoid
    holding the full table in memory.
    !!}
    use            :: Error                           , only : Error_Report
    use            :: HDF5                            , only : hsize_t
    use            :: HDF5_Access                     , only : hdf5Access
    use            :: HII_Region_Density_Distributions, only : hiiRegionDensityDistributionClass
    use            :: HII_Region_Escape_Fraction      , only : hiiRegionEscapeFractionClass
    use            :: HII_Region_Luminosity_Functions , only : hiiRegionLuminosityFunctionClass
    use            :: HII_Region_Mass_Functions       , only : hiiRegionMassFunctionClass
    use            :: HII_Region_Tabulation_Weights   , only : hiiRegionTabulationWeights
    use            :: IO_HDF5                         , only : hdf5File                         , hdf5Group, hdf5Dataset
    use            :: ISO_Varying_String              , only : varying_string                   , char
    use, intrinsic :: ISO_C_Binding                   , only : c_size_t
    implicit none
    type            (varying_string                   ), intent(in   )                                    :: pathFile
    character       (len=*                            ), intent(in   )                                    :: datasetName
    logical                                            , intent(in   )                                    :: isTransmission
    class           (hiiRegionLuminosityFunctionClass ), intent(inout)                                    :: hiiRegionLuminosityFunction_
    class           (hiiRegionMassFunctionClass       ), intent(inout)                                    :: hiiRegionMassFunction_
    class           (hiiRegionDensityDistributionClass), intent(inout)                                    :: hiiRegionDensityDistribution_
    class           (hiiRegionEscapeFractionClass     ), intent(inout)                                    :: hiiRegionEscapeFraction_
    double precision                                   , intent(  out), allocatable, dimension(:        ) :: ages                                , metallicities       , &
         &                                                                                                   wavelengths
    double precision                                   , intent(  out), allocatable, dimension(:,:,:    ) :: table
    double precision                                                  , allocatable, dimension(:        ) :: normalizationHII                    , densityHydrogen     , &
         &                                                                                                   fractionNormalization               , fractionDensity     , &
         &                                                                                                   fractionRetained
    double precision                                                  , allocatable, dimension(:,:      ) :: ionizingLuminosityHydrogenNormalized
    double precision                                                  , allocatable, dimension(:,:,:    ) :: slice
    double precision                                                  , allocatable, dimension(:,:,:,:,:) :: slab
    integer         (hsize_t                          )                            , dimension(5        ) :: readBegin                           , readCount
    integer         (c_size_t                         )                                                   :: indexAge                            , indexMetallicity    , &
         &                                                                                                   indexNormalization                  , indexDensityHydrogen, &
         &                                                                                                   i                                   , k                   , &
         &                                                                                                   iAge
    integer                                                                                               :: countAges                           , countMetallicities  , &
         &                                                                                                  countWavelengths
    logical                                                                                               :: tabulatedByMass
    double precision                                                                                      :: normalizationMean                   , fractionDensityTotal, &
         &                                                                                                   weight                              , weightTotal
    type            (hdf5File                         )                                                   :: emissionLinesFile
    type            (hdf5Group                        )                                                   :: continuum
    type            (hdf5Dataset                      )                                                   :: dataset

    ! Read the axes of the tabulation.
    !$ call hdf5Access%set()
    emissionLinesFile=hdf5File(pathFile,readOnly=.true.)
    if (.not.emissionLinesFile%hasGroup('continuum'))                                                                  &
         & call Error_Report(                                                                                          &
         &                   'the tabulation "'//char(pathFile)//'" contains no continuum - it can be regenerated, '// &
         &                   'including the continuum, with `scripts/ssps/createEmissionLinesTable.py`'             // &
         &                   {introspection:location}                                                                  &
         &                  )
    continuum=emissionLinesFile%openGroup('continuum')
    if (.not.continuum%hasDataset(datasetName))                                                                                &
         & call Error_Report(                                                                                                  &
         &                   'the tabulation "'//char(pathFile)//'" contains no `continuum/'//datasetName//'` dataset - it '// &
         &                   'can be regenerated with `scripts/ssps/createEmissionLinesTable.py`'                           // &
         &                   {introspection:location}                                                                          &
         &                  )
    ! Detect if the tabulation is by Qₕ or M⭑.
    if      (emissionLinesFile%hasDataset('ionizingLuminosityHydrogen')) then
       tabulatedByMass=.false.
       call emissionLinesFile%readDataset('ionizingLuminosityHydrogen'          ,normalizationHII                    )
       call emissionLinesFile%readDataset('ionizingLuminosityHydrogenNormalized',ionizingLuminosityHydrogenNormalized)
       dataset=emissionLinesFile%openDataset('ionizingLuminosityHydrogen')
    else if (emissionLinesFile%hasDataset('massStellar'               )) then
       tabulatedByMass=.true.
       call emissionLinesFile%readDataset('massStellar'                         ,normalizationHII                    )
       dataset=emissionLinesFile%openDataset('massStellar'               )
    else
       tabulatedByMass=.false.
       call Error_Report('expected to find either `ionizingLuminosityHydrogen` or `massStellar` in the tabulation'//{introspection:location})
    end if
    call dataset%readAttribute('index',indexNormalization)
    call emissionLinesFile%readDataset('metallicity'    ,metallicities  )
    call emissionLinesFile%readDataset('age'            ,ages           )
    call emissionLinesFile%readDataset('densityHydrogen',densityHydrogen)
    dataset=emissionLinesFile%openDataset('metallicity'    )
    call dataset%readAttribute('index',indexMetallicity    )
    dataset=emissionLinesFile%openDataset('age'            )
    call dataset%readAttribute('index',indexAge            )
    dataset=emissionLinesFile%openDataset('densityHydrogen')
    call dataset%readAttribute('index',indexDensityHydrogen)
    call continuum%readDataset('wavelength',wavelengths)
    !$ call hdf5Access%unset()
    ! Offset indexing to Fortran standard (i.e. starting from 1 instead of 0).
    indexMetallicity    =indexMetallicity    +1_c_size_t
    indexAge            =indexAge            +1_c_size_t
    indexNormalization  =indexNormalization  +1_c_size_t
    indexDensityHydrogen=indexDensityHydrogen+1_c_size_t
    countAges           =size(ages         )
    countMetallicities  =size(metallicities)
    countWavelengths    =size(wavelengths  )
    ! Find the fractions of HII regions in each interval of mass (or ionizing luminosity) and density, and the fraction of
    ! ionizing photons retained in HII regions at each age.
    call hiiRegionTabulationWeights(tabulatedByMass,normalizationHII,densityHydrogen,ages,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_,fractionNormalization,fractionDensity,fractionRetained,fractionDensityTotal,normalizationMean)
    ! Accumulate the dataset, weighted by these fractions, reading one slice (of fixed HII region mass or ionizing luminosity, and
    ! density) of the tabulation at a time. In the file the dataset is ordered as (age, metallicity, mass, density) in the order
    ! given by the `index` attributes, with wavelength as the final index.
    allocate(table(countAges,countMetallicities,countWavelengths))
    table      =0.0d0
    weightTotal=0.0d0
    readBegin                      =1_hsize_t
    readCount(indexAge            )=countAges
    readCount(indexMetallicity    )=countMetallicities
    readCount(indexNormalization  )=1_hsize_t
    readCount(indexDensityHydrogen)=1_hsize_t
    readCount(5                   )=countWavelengths
    allocate(slab(readCount(1),readCount(2),readCount(3),readCount(4),readCount(5)))
    do i=1,size(normalizationHII)
       do k=1,size(densityHydrogen)
          readBegin(indexNormalization  )=i
          readBegin(indexDensityHydrogen)=k
          !$ call hdf5Access%set()
          call continuum%readDatasetStatic(datasetName,slab,readBegin=readBegin,readCount=readCount)
          !$ call hdf5Access%unset()
          ! Reshape to (age, metallicity, wavelength) - the mass and density dimensions have size one.
          if (indexAge < indexMetallicity) then
             slice=reshape(slab,[countAges,countMetallicities,countWavelengths]              )
          else
             slice=reshape(slab,[countAges,countMetallicities,countWavelengths],order=[2,1,3])
          end if
          if (isTransmission) then
             ! Weight by the incident luminosity, which (at fixed age and metallicity) is proportional to the mass (or ionizing
             ! luminosity) of the HII region.
             weight     =+fractionNormalization(i) &
                  &      *normalizationHII     (i) &
                  &      *fractionDensity      (k)
             weightTotal=+weightTotal              &
                  &      +weight
             table      =+table                    &
                  &      +weight                   &
                  &      *slice
          else
             do iAge=1,countAges
                table(iAge,:,:)=+table                (iAge,:,:) &
                     &          +fractionRetained     (iAge    ) &
                     &          *fractionNormalization(i       ) &
                     &          *fractionDensity      (k       ) &
                     &          *slice                (iAge,:,:)
             end do
          end if
       end do
    end do
    if (isTransmission) then
       table=+table       &
            & /weightTotal
    else
       ! Normalize to the fraction of HII regions in the density interval spanned by the table, and to the mean mass (or
       ! ionizing luminosity) of HII regions in the mass (or luminosity) interval spanned by the table. HII regions outside of
       ! the tabulated intervals are therefore assumed to have the same mean emission per unit mass (or ionizing luminosity) as
       ! those within the intervals (see the ``HII_Region_Tabulation_Weights`` module).
       table  =+table                &
            &  /fractionDensityTotal &
            &  /normalizationMean
       ! For a tabulation by ionizing luminosity, convert to emission per unit mass of stars formed using the ionizing
       ! luminosity per unit mass of the stellar population at each age and metallicity.
       if (.not.tabulatedByMass) then
          do i=1,countWavelengths
             table(:,:,i)=+table                               (:,:,i) &
                  &       *ionizingLuminosityHydrogenNormalized(:,:  )
          end do
       end if
    end if
    return
  end subroutine hiiRegionCloudyContinuumTabulate

  function hiiRegionCloudyTableHashAxes(ages,metallicities,wavelengths) result(hashAxes)
    !!{RST
    Return a hash of the given axes of an averaged tabulation, used to determine if interpolators built for one set of axes
    can be reused (see ``hiiRegionCloudyTableInterpolate``).
    !!}
    use :: Hashes_Cryptographic, only : Hash_MD5
    use :: ISO_Varying_String  , only : varying_string, assignment(=), char, operator(//)
    implicit none
    character       (len=32        )                              :: hashAxes
    double precision                , dimension(:), intent(in   ) :: ages       , metallicities, &
         &                                                           wavelengths
    type            (varying_string)                              :: text
    character       (len=24        )                              :: label
    integer                                                       :: i

    text=""
    !$omp critical(gfortranInternalIO)
    do i=1,size(ages)
       write (label,'(e24.17)') ages         (i)
       text=text//label
    end do
    text=text//":"
    do i=1,size(metallicities)
       write (label,'(e24.17)') metallicities(i)
       text=text//label
    end do
    text=text//":"
    do i=1,size(wavelengths)
       write (label,'(e24.17)') wavelengths  (i)
       text=text//label
    end do
    !$omp end critical(gfortranInternalIO)
    hashAxes=char(Hash_MD5(text))
    return
  end function hiiRegionCloudyTableHashAxes

  double precision function hiiRegionCloudyTableInterpolate(hashAxes,ages,metallicities,wavelengths,table,age,metallicity,wavelength) result(value)
    !!{RST
    Interpolate linearly in an averaged tabulation (with axes ``ages``, ``metallicities``, and ``wavelengths``, whose hash is
    ``hashAxes``) to the given ``age`` (in Gyr), ``metallicity`` (relative to Solar), and ``wavelength`` (in Å). Outside of the
    tabulated ranges the values at the nearest tabulated point are used: callers which require some other behavior (e.g. zero
    outside of the tabulated range of wavelengths) must test for it.

    This function may be called concurrently by multiple threads. Interpolators cache the location of their most recent
    look-up, so can not be shared between threads. Each thread therefore keeps its own interpolators, which are rebuilt only if
    the axes of the tabulation differ from those for which they were built (as determined by ``hashAxes``---such that copies
    of an object holding a tabulation, including those restored from stored state, can use the same interpolators, as can
    different tabulations with the same axes).
    !!}
    use :: Numerical_Interpolation, only : interpolator
    use :: Table_Labels           , only : extrapolationTypeFix
    use, intrinsic :: ISO_C_Binding          , only : c_size_t
    implicit none
    character       (len=32      ), intent(in   )                   :: hashAxes
    double precision              , intent(in   ), dimension(:    ) :: ages                     , metallicities          , &
         &                                                             wavelengths
    double precision              , intent(in   ), dimension(:,:,:) :: table
    double precision              , intent(in   )                   :: age                      , metallicity            , &
         &                                                             wavelength
    type            (interpolator), allocatable  , save             :: interpolatorAge          , interpolatorMetallicity, &
         &                                                             interpolatorWavelength
    character       (len=32      )               , save             :: hashAxesInterpolators =''
    !$omp threadprivate(interpolatorAge,interpolatorMetallicity,interpolatorWavelength,hashAxesInterpolators)
    integer         (c_size_t    )                                  :: indexAge                 , indexMetallicity       , &
         &                                                             indexWavelength
    double precision              , dimension(0:1)                  :: factorAge                , factorMetallicity      , &
         &                                                             factorWavelength
    integer                                                         :: i                        , j                      , &
         &                                                             k

    ! Build interpolators for this thread if necessary.
    if (hashAxesInterpolators /= hashAxes) then
       if (allocated(interpolatorAge        )) deallocate(interpolatorAge        )
       if (allocated(interpolatorMetallicity)) deallocate(interpolatorMetallicity)
       if (allocated(interpolatorWavelength )) deallocate(interpolatorWavelength )
       allocate(interpolatorAge        )
       allocate(interpolatorMetallicity)
       allocate(interpolatorWavelength )
       interpolatorAge        =interpolator(ages         ,extrapolationType=extrapolationTypeFix)
       interpolatorMetallicity=interpolator(metallicities,extrapolationType=extrapolationTypeFix)
       interpolatorWavelength =interpolator(wavelengths  ,extrapolationType=extrapolationTypeFix)
       hashAxesInterpolators  =hashAxes
    end if
    ! Find interpolating factors.
    call interpolatorAge        %linearFactors(age        ,indexAge        ,factorAge        )
    call interpolatorMetallicity%linearFactors(metallicity,indexMetallicity,factorMetallicity)
    call interpolatorWavelength %linearFactors(wavelength ,indexWavelength ,factorWavelength )
    value=0.0d0
    do i=0,1
       if       (factorAge        (i) == 0.0d0) cycle
       do j=0,1
          if    (factorMetallicity(j) == 0.0d0) cycle
          do k=0,1
             if (factorWavelength (k) == 0.0d0) cycle
             value=+value                                                              &
                  &+table            (indexAge+i,indexMetallicity+j,indexWavelength+k) &
                  &*factorAge        (         i                                     ) &
                  &*factorMetallicity(                            j                  ) &
                  &*factorWavelength (                                             k )
          end do
       end do
    end do
    return
  end function hiiRegionCloudyTableInterpolate

  function hiiRegionCloudyTransmissionV(wavelengths,transmission) result(transmissionV)
    !!{RST
    Return the averaged transmission, ``transmission`` (as returned by ``hiiRegionCloudyContinuumTabulate``, ordered as (age,
    metallicity, wavelength), with wavelengths ``wavelengths``), in the :math:`V`-band---that is, at the wavelength to which
    extinction curves are normalized (see :galacticus-class:`dustExtinctionCurveClass`)---as a function of age and metallicity.
    It is interpolated linearly in wavelength, and so is exactly the value which interpolation in the full tabulation would
    give. It is limited to be no greater than unity.
    !!}
    use :: Dust_Extinction_Curves, only : wavelengthVBand
    use :: Error                 , only : Error_Report
    implicit none
    double precision, intent(in   ), dimension(:    )                                             :: wavelengths
    double precision, intent(in   ), dimension(:,:,:)                                             :: transmission
    double precision               , dimension(size(transmission,dim=1),size(transmission,dim=2)) :: transmissionV
    integer                                                                                       :: i
    double precision                                                                              :: factor

    if (wavelengthVBand < wavelengths(1) .or. wavelengthVBand > wavelengths(size(wavelengths))) &
         & call Error_Report('the tabulation does not span the V-band'//{introspection:location})
    i=1
    do while (i < size(wavelengths)-1 .and. wavelengths(i+1) < wavelengthVBand)
       i=i+1
    end do
    factor       =+(wavelengthVBand    -wavelengths(i)) &
         &        /(wavelengths   (i+1)-wavelengths(i))
    transmissionV=min(                                       &
         &            +transmission(:,:,i  )*(1.0d0-factor)  &
         &            +transmission(:,:,i+1)*       factor , &
         &            +1.0d0                                 &
         &           )
    return
  end function hiiRegionCloudyTransmissionV

  double precision function hiiRegionCloudyDepthOpticalV(hashAxes,ages,metallicities,transmissionV,age,metallicity) result(depthOptical)
    !!{RST
    Return the :math:`V`-band optical depth, :math:`\tau_\mathrm{HII}(\mathrm{V}) = -\ln \langle T(\mathrm{V}) \rangle`, of
    HII regions around a population of the given ``age`` (in Gyr) and ``metallicity`` (relative to Solar), where
    :math:`\langle T(\mathrm{V}) \rangle` is interpolated linearly in age and metallicity in ``transmissionV`` (as returned by
    ``hiiRegionCloudyTransmissionV``, with axes ``ages`` and ``metallicities``, whose hash is ``hashAxes``---see
    ``hiiRegionCloudyTableHashAxes``). Outside of the tabulated ranges the values at the nearest tabulated point are used.

    Per-thread interpolators are kept, as for ``hiiRegionCloudyTableInterpolate``, but separately from those, so that a caller
    which alternates between the two does not force them to be rebuilt.
    !!}
    use :: Numerical_Interpolation, only : interpolator
    use :: Table_Labels           , only : extrapolationTypeFix
    use, intrinsic :: ISO_C_Binding          , only : c_size_t
    implicit none
    character       (len=32      ), intent(in   )                 :: hashAxes
    double precision              , intent(in   ), dimension(:  ) :: ages                    , metallicities
    double precision              , intent(in   ), dimension(:,:) :: transmissionV
    double precision              , intent(in   )                 :: age                     , metallicity
    type            (interpolator), allocatable  , save           :: interpolatorAge         , interpolatorMetallicity
    character       (len=32      )               , save           :: hashAxesInterpolators=''
    !$omp threadprivate(interpolatorAge,interpolatorMetallicity,hashAxesInterpolators)
    integer         (c_size_t    )                                :: indexAge                , indexMetallicity
    double precision                             , dimension(0:1) :: factorAge               , factorMetallicity
    double precision                                              :: transmission
    integer                                                       :: i                       , j

    ! Build interpolators for this thread if necessary.
    if (hashAxesInterpolators /= hashAxes) then
       if (allocated(interpolatorAge        )) deallocate(interpolatorAge        )
       if (allocated(interpolatorMetallicity)) deallocate(interpolatorMetallicity)
       allocate(interpolatorAge        )
       allocate(interpolatorMetallicity)
       interpolatorAge        =interpolator(ages         ,extrapolationType=extrapolationTypeFix)
       interpolatorMetallicity=interpolator(metallicities,extrapolationType=extrapolationTypeFix)
       hashAxesInterpolators  =hashAxes
    end if
    ! Interpolate the transmission.
    call interpolatorAge        %linearFactors(age        ,indexAge        ,factorAge        )
    call interpolatorMetallicity%linearFactors(metallicity,indexMetallicity,factorMetallicity)
    transmission=0.0d0
    do i=0,1
       if    (factorAge        (i) == 0.0d0) cycle
       do j=0,1
          if (factorMetallicity(j) == 0.0d0) cycle
          transmission=+transmission                                     &
               &       +transmissionV    (indexAge+i,indexMetallicity+j) &
               &       *factorAge        (         i                   ) &
               &       *factorMetallicity(                            j)
       end do
    end do
    ! Convert to optical depth. A transmission of zero (which a physical tabulation should not contain) is limited to give a
    ! large, but finite, optical depth.
    depthOptical=-log(max(min(transmission,1.0d0),tiny(1.0d0)))
    return
  end function hiiRegionCloudyDepthOpticalV

end module HII_Region_Cloudy_Tabulations
