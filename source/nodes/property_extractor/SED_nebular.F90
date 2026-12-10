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
  Implements a property extractor class for the SED of the nebular continuum emission of a component.
  !!}
  use :: HII_Region_Luminosity_Functions , only : hiiRegionLuminosityFunctionClass
  use :: HII_Region_Mass_Functions       , only : hiiRegionMassFunctionClass
  use :: HII_Region_Density_Distributions, only : hiiRegionDensityDistributionClass
  use :: HII_Region_Escape_Fraction      , only : hiiRegionEscapeFractionClass

  !![
  <nodePropertyExtractor name="nodePropertyExtractorSEDNebular" docformat="rst">
   <description>
   A property extractor that returns the spectral energy distribution (SED) of the nebular continuum emission (i.e. excluding
   emission lines) from the HII regions around the stars of a galaxy component (disk, spheroid, or nuclear star cluster). It
   is a subclass of :galacticus-class:`nodePropertyExtractorSED`, and accepts the same parameters, except that it requires
   no ``stellarPopulationSpectra``. Its output can therefore be used in the same ways, for example to compute broadband
   luminosities (with :galacticus-class:`nodePropertyExtractorLuminosityStellarFromSED`), or to attenuate the emission by dust.

   The nebular continuum per unit mass of stars formed, as a function of the age and metallicity of the stellar population,
   is computed from the Cloudy tabulation given by ``cloudyTableFileName`` (as created by
   ``scripts/ssps/createEmissionLinesTable.py``). If this file is not present it is downloaded from ``url``. By default this
   is a tabulation computed with Cloudy 25 for the Bruzual and Charlot (2003) simple stellar populations with a Chabrier initial
   mass function, archived on Zenodo (https://doi.org/10.5281/zenodo.25021731). It is averaged over the distributions of HII region masses (or ionizing
   luminosities) and densities, and multiplied by the fraction of ionizing photons which do not escape the HII region,
   exactly as for emission lines in :galacticus-class:`nodePropertyExtractorLuminosityEmissionLine`. The same tabulation, and
   the same ``hiiRegion*`` classes, should therefore be used for both if line and continuum emission are to be consistent.
   Note that the nebular continuum, like the line emission, does not depend on the ``stellarPopulationSpectra`` class used
   elsewhere in the model, but on the spectra of the stellar populations used to make the Cloudy tabulation.

   The continuum is tabulated only over the range of wavelengths of the tabulation (from the Lyman limit, 912 Å, to
   approximately 3 μm). Outside of this range it is taken to be zero, so wavelengths outside of this range should not be
   requested. Within the range the continuum is interpolated linearly in wavelength (and in age and metallicity). At full
   resolution (a negative ``resolution``) the SED is computed at the wavelengths of the tabulation.

   For the purposes of attenuation by dust the nebular continuum is treated as arising from emission at zero age---as is line
   emission in :galacticus-class:`nodePropertyExtractorLuminosityEmissionLine`---since HII regions are embedded in the
   clouds from which their stars formed. The tabulated continuum may already include the effect of dust *within* the HII
   region (depending on the dust-to-metals ratio of the tabulation), so configuring an additional birth cloud attenuation
   risks counting the same dust twice.
   </description>
   <stateStorable>
    <!-- Not stored: templates - templates built on demand, and each records whether it has been built, so a restored object
         rebuilds them when needed. -->
    <exclude variables="templates"/>
   </stateStorable>
   <runTimeFileDependencies paths="cloudyTableFileName"/>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorSED) :: nodePropertyExtractorSEDNebular
     !!{RST
     A property extractor class for the SED of the nebular continuum emission of a component.
     !!}
     private
     class           (hiiRegionLuminosityFunctionClass ), pointer                       :: hiiRegionLuminosityFunction_  => null()
     class           (hiiRegionMassFunctionClass       ), pointer                       :: hiiRegionMassFunction_        => null()
     class           (hiiRegionDensityDistributionClass), pointer                       :: hiiRegionDensityDistribution_ => null()
     class           (hiiRegionEscapeFractionClass     ), pointer                       :: hiiRegionEscapeFraction_      => null()
     type            (varying_string                   )                                :: cloudyTableFileName                    , url
     double precision                                   , allocatable, dimension(:    ) :: agesNebular                            , metallicitiesNebular
     double precision                                   , allocatable, dimension(:,:,:) :: luminosityNebular
     ! A hash of the tabulated ages, metallicities, and wavelengths, used to determine if interpolators built for these axes can
     ! be reused (see `sedNebularLuminositySpectral`).
     character       (len=32                           )                                :: hashAxes
   contains
     final     ::                            sedNebularDestructor
     procedure :: luminositySpectral      => sedNebularLuminositySpectral
     procedure :: historyHashedDescriptor => sedNebularHistoryHashedDescriptor
     procedure :: names                   => sedNebularNames
     procedure :: descriptions            => sedNebularDescriptions
     procedure :: decompose               => sedNebularDecompose
  end type nodePropertyExtractorSEDNebular

  interface nodePropertyExtractorSEDNebular
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorSEDNebular` property extractor class.
     !!}
     module procedure sedNebularConstructorParameters
     module procedure sedNebularConstructorInternal
  end interface nodePropertyExtractorSEDNebular

contains

  function sedNebularConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorSEDNebular` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters              , only : inputParameters
    use :: Galactic_Structure_Options    , only : enumerationComponentTypeEncode
    use :: Stellar_Luminosities_Structure, only : enumerationFrameEncode
    use :: IO_HDF5                       , only : hdf5Group
    implicit none
    type            (nodePropertyExtractorSEDNebular           )                         :: self
    type            (inputParameters                           ), intent(inout), target  :: parameters
    class           (stellarPopulationSpectraPostprocessorClass)               , pointer :: stellarPopulationSpectraPostprocessor_
    class           (starFormationHistoryClass                 )               , pointer :: starFormationHistory_
    class           (outputTimesClass                          )               , pointer :: outputTimes_
    class           (cosmologyFunctionsClass                   )               , pointer :: cosmologyFunctions_
    class           (hiiRegionLuminosityFunctionClass          )               , pointer :: hiiRegionLuminosityFunction_
    class           (hiiRegionMassFunctionClass                )               , pointer :: hiiRegionMassFunction_
    class           (hiiRegionDensityDistributionClass         )               , pointer :: hiiRegionDensityDistribution_
    class           (hiiRegionEscapeFractionClass              )               , pointer :: hiiRegionEscapeFraction_
    type            (hdf5Group                                 )                         :: parametersGroup
    type            (varying_string                            )                         :: component                             , frame            , &
         &                                                                                  cloudyTableFileName                   , url
    double precision                                                                     :: wavelengthMinimum                     , wavelengthMaximum, &
         &                                                                                  resolution                            , toleranceRelative

    !![
    <inputParameter docformat="rst">
      <name>cloudyTableFileName</name>
      <defaultValue>var_str('%DATADYNAMICPATH%/hiiRegions/emissionLineLuminosities_Cloudy25_BC2003_highResolution_imfChabrier.hdf5')</defaultValue>
      <source>parameters</source>
      <description>
      The file of Cloudy HII region models (including the nebular continuum) to use.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>url</name>
      <defaultValue>var_str('https://zenodo.org/records/25021731/files/emissionLineLuminosities_Cloudy25_BC2003_highResolution_imfChabrier.hdf5')</defaultValue>
      <source>parameters</source>
      <description>
      The URL from which to download ``cloudyTableFileName`` if it is not already present. If ``none``, the file must be
      supplied by other means.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>component</name>
      <source>parameters</source>
      <description>
      The component for which to compute the nebular continuum SED.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>frame</name>
      <source>parameters</source>
      <defaultValue>var_str('rest')</defaultValue>
      <description>
      The frame (``rest`` or ``observed``) for which to compute the SED.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>wavelengthMinimum</name>
      <source>parameters</source>
      <defaultValue>0.0d0</defaultValue>
      <description>
      The minimum wavelength at which to compute the SED.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>wavelengthMaximum</name>
      <source>parameters</source>
      <defaultValue>huge(0.0d0)</defaultValue>
      <description>
      The maximum wavelength at which to compute the SED.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>resolution</name>
      <source>parameters</source>
      <defaultValue>-1.0d0</defaultValue>
      <description>
      The resolution, :math:`\lambda/\Delta\lambda`, at which to compute the SED. If a negative value is given the SED will be
      computed at the wavelengths of the Cloudy tabulation. In the observed frame the wavelengths of a full-resolution SED depend
      on the time, so it can be output only at output times: lightcone and trajectory output of an observed-frame SED require a
      positive resolution.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelative</name>
      <source>parameters</source>
      <defaultValue>1.0d-3</defaultValue>
      <description>
      The relative tolerance used in integration over the nebular continuum spectra.
      </description>
    </inputParameter>
    <objectBuilder class="stellarPopulationSpectraPostprocessor" name="stellarPopulationSpectraPostprocessor_" source="parameters"/>
    <objectBuilder class="starFormationHistory"                  name="starFormationHistory_"                  source="parameters"/>
    <objectBuilder class="outputTimes"                           name="outputTimes_"                           source="parameters"/>
    <objectBuilder class="cosmologyFunctions"                    name="cosmologyFunctions_"                    source="parameters"/>
    <objectBuilder class="hiiRegionLuminosityFunction"           name="hiiRegionLuminosityFunction_"           source="parameters"/>
    <objectBuilder class="hiiRegionMassFunction"                 name="hiiRegionMassFunction_"                 source="parameters"/>
    <objectBuilder class="hiiRegionDensityDistribution"          name="hiiRegionDensityDistribution_"          source="parameters"/>
    <objectBuilder class="hiiRegionEscapeFraction"               name="hiiRegionEscapeFraction_"               source="parameters"/>
    !!]
    self=nodePropertyExtractorSEDNebular(cloudyTableFileName,url,enumerationComponentTypeEncode(char(component),includesPrefix=.false.),enumerationFrameEncode(char(frame),includesPrefix=.false.),wavelengthMinimum,wavelengthMaximum,resolution,toleranceRelative,stellarPopulationSpectraPostprocessor_,starFormationHistory_,outputTimes_,cosmologyFunctions_,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_)
    parametersGroup=parameters%parametersGroup()
    self%parametersGroupPath=parametersGroup%pathTo(includeFileName=.false.)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="stellarPopulationSpectraPostprocessor_"/>
    <objectDestructor name="starFormationHistory_"                 />
    <objectDestructor name="outputTimes_"                          />
    <objectDestructor name="cosmologyFunctions_"                   />
    <objectDestructor name="hiiRegionLuminosityFunction_"          />
    <objectDestructor name="hiiRegionMassFunction_"                />
    <objectDestructor name="hiiRegionDensityDistribution_"         />
    <objectDestructor name="hiiRegionEscapeFraction_"              />
    !!]
    return
  end function sedNebularConstructorParameters

  function sedNebularConstructorInternal(cloudyTableFileName,url,component,frame,wavelengthMinimum,wavelengthMaximum,resolution,toleranceRelative,stellarPopulationSpectraPostprocessor_,starFormationHistory_,outputTimes_,cosmologyFunctions_,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorSEDNebular` property extractor class.

    The nebular continuum, :math:`L_\nu`, is read from the Cloudy tabulation, in which it is given as a function of the age and
    metallicity of the stellar population, the stellar mass (or ionizing luminosity) of the HII region, and the hydrogen density
    of the HII region. It is reduced to a function of age, metallicity, and wavelength only, by averaging over the
    distributions of HII region mass (or ionizing luminosity) and density, weighted by the fraction of ionizing photons which
    do not escape, and then normalized to unit mass of stars formed. This follows exactly the procedure used for emission lines
    by :galacticus-class:`nodePropertyExtractorLuminosityEmissionLine`, which see for details. The tabulation is read in slices
    (one per HII region mass and density) to avoid holding the full table in memory.
    !!}
    use :: Atomic_Data                     , only : Abundance_Pattern_Lookup
    use :: Error                           , only : Error_Report
    use :: File_Utilities                  , only : Directory_Make            , File_Exists          , File_Lock                      , File_Remove     , &
         &                                          File_Unlock               , File_Name_Expand     , File_Path                      , lockDescriptor
    use :: Galactic_Structure_Options      , only : componentTypeDisk         , componentTypeSpheroid, componentTypeNuclearStarCluster
    use :: ISO_Varying_String              , only : operator(==)
    use :: System_Download                 , only : download
    use :: HDF5_Access                     , only : hdf5Access
    use :: HII_Region_Tabulation_Weights   , only : hiiRegionTabulationWeights
    use :: IO_HDF5                         , only : hdf5File                  , hdf5Group            , hdf5Dataset
    use :: HDF5                            , only : hsize_t
    use :: Numerical_Constants_Astronomical, only : luminositySolar
    use :: Numerical_Constants_Units       , only : ergs
    implicit none
    type            (nodePropertyExtractorSEDNebular           )                                      :: self
    type            (varying_string                            ), intent(in   )                       :: cloudyTableFileName                   , url
    type            (enumerationComponentTypeType              ), intent(in   )                       :: component
    type            (enumerationFrameType                      ), intent(in   )                       :: frame
    double precision                                            , intent(in   )                       :: wavelengthMinimum                     , wavelengthMaximum   , &
         &                                                                                               resolution                            , toleranceRelative
    class           (stellarPopulationSpectraPostprocessorClass), intent(in   ), target               :: stellarPopulationSpectraPostprocessor_
    class           (starFormationHistoryClass                 ), intent(in   ), target               :: starFormationHistory_
    class           (outputTimesClass                          ), intent(in   ), target               :: outputTimes_
    class           (cosmologyFunctionsClass                   ), intent(in   ), target               :: cosmologyFunctions_
    class           (hiiRegionLuminosityFunctionClass          ), intent(in   ), target               :: hiiRegionLuminosityFunction_
    class           (hiiRegionMassFunctionClass                ), intent(in   ), target               :: hiiRegionMassFunction_
    class           (hiiRegionDensityDistributionClass         ), intent(in   ), target               :: hiiRegionDensityDistribution_
    class           (hiiRegionEscapeFractionClass              ), intent(in   ), target               :: hiiRegionEscapeFraction_
    double precision                                            , allocatable  , dimension(:        ) :: normalizationHII                      , densityHydrogen     , &
         &                                                                                               fractionNormalization                 , fractionDensity     , &
         &                                                                                               fractionRetained
    double precision                                            , allocatable  , dimension(:,:      ) :: ionizingLuminosityHydrogenNormalized
    double precision                                            , allocatable  , dimension(:,:,:    ) :: slice
    double precision                                            , allocatable  , dimension(:,:,:,:,:) :: slab
    integer         (hsize_t                                   )               , dimension(5        ) :: readBegin                             , readCount
    integer         (c_size_t                                  )                                      :: indexAge                              , indexMetallicity    , &
         &                                                                                               indexNormalization                    , indexDensityHydrogen, &
         &                                                                                               i                                     , k                   , &
         &                                                                                               iAge
    integer                                                                                           :: countAges                             , countMetallicities  , &
         &                                                                                               countWavelengths
    logical                                                                                           :: tabulatedByMass
    double precision                                                                                  :: normalizationMean                     , fractionDensityTotal
    type            (hdf5File                                  )                                      :: emissionLinesFile
    type            (hdf5Group                                 )                                      :: continuum
    type            (hdf5Dataset                               )                                      :: dataset
    type            (lockDescriptor                            )                                      :: lock
    type            (varying_string                            )                                      :: pathFile
    integer         (c_size_t                                  )                                      :: sizeFile
    integer                                                                                           :: status
    !![
    <constructorAssign variables="cloudyTableFileName, url, component, frame, wavelengthMinimum, wavelengthMaximum, resolution, toleranceRelative, *stellarPopulationSpectraPostprocessor_, *starFormationHistory_, *outputTimes_, *cosmologyFunctions_, *hiiRegionLuminosityFunction_, *hiiRegionMassFunction_, *hiiRegionDensityDistribution_, *hiiRegionEscapeFraction_"/>
    !!]

    if     (                                                                                                                          &
         &   component /= componentTypeDisk                                                                                           &
         &  .and.                                                                                                                     &
         &   component /= componentTypeSpheroid                                                                                       &
         &  .and.                                                                                                                     &
         &   component /= componentTypeNuclearStarCluster                                                                             &
         & ) call Error_Report("only 'disk', 'spheroid' and 'nuclearStarCluster' components are supported"//{introspection:location})
    self%metallicityBoundaries=self%starFormationHistory_%metallicityBoundaries()
    self%abundanceIndex       =Abundance_Pattern_Lookup(abundanceName="solar")
    self%parametersGroupPath  =""
    ! Compute the factor by which the minimum/maximum wavelength in a resolution element differ from the central wavelength.
    if (resolution > 0.0d0) self%factorWavelength=(1.0d0+sqrt(1.0d0+4.0d0*resolution**2))/2.0d0/resolution
    ! Locate the tabulation, downloading it if we do not already have it. The lock makes concurrent processes wait for the first
    ! of them to finish the download rather than each starting one of their own.
    pathFile=File_Name_Expand(char(self%cloudyTableFileName))
    if (.not.File_Exists(pathFile)) then
       if (self%url == 'none') call Error_Report(                                                                                  &
            &                                    'the tabulation "'//char(pathFile)//'" is not present, and no `url` was given '// &
            &                                    'from which to download it'//{introspection:location}                             &
            &                                   )
       call Directory_Make(File_Path(pathFile)                          )
       call File_Lock     (          pathFile ,lock,lockIsShared=.false.)
       if (.not.File_Exists(pathFile)) then
          call download(char(self%url),char(pathFile),retries=3,retryWait=10,status=status)
          ! Judge the download by what actually landed on disk, not by the reported status alone.
          sizeFile=0_c_size_t
          if (File_Exists(pathFile)) inquire(file=char(pathFile),size=sizeFile)
          if (status /= 0 .or. sizeFile <= 0_c_size_t) then
             if (File_Exists(pathFile)) call File_Remove(pathFile)
             call File_Unlock(lock)
             call Error_Report('unable to download the tabulation from `'//char(self%url)//'`'//{introspection:location})
          end if
       end if
       call File_Unlock(lock)
    end if
    ! Read the tabulation.
    !$ call hdf5Access%set()
    emissionLinesFile=hdf5File(pathFile,readOnly=.true.)
    if (.not.emissionLinesFile%hasGroup('continuum'))                                                                             &
         & call Error_Report(                                                                                                     &
         &                   'the tabulation "'//char(self%cloudyTableFileName)//'" contains no nebular continuum - it can be '// &
         &                   'regenerated, including the continuum, with `scripts/ssps/createEmissionLinesTable.py`'           // &
         &                   {introspection:location}                                                                             &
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
    call emissionLinesFile%readDataset('metallicity'    ,self%metallicitiesNebular)
    call emissionLinesFile%readDataset('age'            ,self%agesNebular         )
    call emissionLinesFile%readDataset('densityHydrogen',     densityHydrogen     )
    dataset=emissionLinesFile%openDataset('metallicity'    )
    call dataset%readAttribute('index',indexMetallicity    )
    dataset=emissionLinesFile%openDataset('age'            )
    call dataset%readAttribute('index',indexAge            )
    dataset=emissionLinesFile%openDataset('densityHydrogen')
    call dataset%readAttribute('index',indexDensityHydrogen)
    continuum=emissionLinesFile%openGroup('continuum')
    call continuum%readDataset('wavelength',self%wavelengths_)
    !$ call hdf5Access%unset()
    ! Offset indexing to Fortran standard (i.e. starting from 1 instead of 0).
    indexMetallicity    =indexMetallicity    +1_c_size_t
    indexAge            =indexAge            +1_c_size_t
    indexNormalization  =indexNormalization  +1_c_size_t
    indexDensityHydrogen=indexDensityHydrogen+1_c_size_t
    countAges         =size(self%agesNebular         )
    countMetallicities=size(self%metallicitiesNebular)
    countWavelengths  =size(self%wavelengths_        )
    ! Set the properties of the tabulation needed by our parent class.
    self%countWavelengths            =countWavelengths
    self%agePopulationMaximum        =maxval(self%agesNebular         )
    self%metallicityPopulationMinimum=minval(self%metallicitiesNebular)
    self%metallicityPopulationMaximum=maxval(self%metallicitiesNebular)
    ! Compute a hash of the tabulated axes.
    self%hashAxes=sedNebularHashAxes(self%agesNebular,self%metallicitiesNebular,self%wavelengths_)
    ! Find the fractions of HII regions in each interval of mass (or ionizing luminosity) and density, and the fraction of
    ! ionizing photons retained in HII regions at each age.
    call hiiRegionTabulationWeights(tabulatedByMass,normalizationHII,densityHydrogen,self%agesNebular,self%hiiRegionLuminosityFunction_,self%hiiRegionMassFunction_,self%hiiRegionDensityDistribution_,self%hiiRegionEscapeFraction_,fractionNormalization,fractionDensity,fractionRetained,fractionDensityTotal,normalizationMean)
    ! Accumulate the continuum, weighted by these fractions, reading one slice (of fixed HII region mass or ionizing luminosity,
    ! and density) of the tabulation at a time. In the file the luminosity is ordered as (age, metallicity, mass, density) in
    ! the order given by the `index` attributes, with wavelength as the final index.
    allocate(self%luminosityNebular(countAges,countMetallicities,countWavelengths))
    self%luminosityNebular=0.0d0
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
          call continuum%readDatasetStatic('luminosity',slab,readBegin=readBegin,readCount=readCount)
          !$ call hdf5Access%unset()
          ! Reshape to (age, metallicity, wavelength) - the mass and density dimensions have size one.
          if (indexAge < indexMetallicity) then
             slice=reshape(slab,[countAges,countMetallicities,countWavelengths]              )
          else
             slice=reshape(slab,[countAges,countMetallicities,countWavelengths],order=[2,1,3])
          end if
          do iAge=1,countAges
             self%luminosityNebular(iAge,:,:)=+self%luminosityNebular    (iAge,:,:) &
                  &                           +     fractionRetained     (iAge    ) &
                  &                           *     fractionNormalization(i       ) &
                  &                           *     fractionDensity      (k       ) &
                  &                           *     slice                (iAge,:,:)
          end do
       end do
    end do
    ! Normalize to the fraction of HII regions in the density interval spanned by the table, and to the mean mass (or ionizing
    ! luminosity) of HII regions in the mass (or luminosity) interval spanned by the table. As for emission lines, HII regions
    ! outside of the tabulated intervals are therefore assumed to have the same mean continuum luminosity per unit mass (or
    ! ionizing luminosity) as those within the intervals (see the ``HII_Region_Tabulation_Weights`` module).
    self%luminosityNebular=+self%luminosityNebular    &
         &                 /     fractionDensityTotal &
         &                 /     normalizationMean
    ! For a tabulation by ionizing luminosity, convert to luminosity per unit mass of stars formed using the ionizing luminosity
    ! per unit mass of the stellar population at each age and metallicity.
    if (.not.tabulatedByMass) then
       do i=1,countWavelengths
          self%luminosityNebular(:,:,i)=+self%luminosityNebular                   (:,:,i) &
               &                        *     ionizingLuminosityHydrogenNormalized(:,:  )
       end do
    end if
    ! Convert from erg s¯¹ Hz¯¹ to L☉ Hz¯¹.
    self%luminosityNebular=+self%luminosityNebular &
         &                 *     ergs              &
         &                 /     luminositySolar
    return
  end function sedNebularConstructorInternal

  subroutine sedNebularDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorSEDNebular` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorSEDNebular), intent(inout) :: self

    !![
    <objectDestructor name="self%hiiRegionLuminosityFunction_" />
    <objectDestructor name="self%hiiRegionMassFunction_"       />
    <objectDestructor name="self%hiiRegionDensityDistribution_"/>
    <objectDestructor name="self%hiiRegionEscapeFraction_"     />
    !!]
    return
  end subroutine sedNebularDestructor

  double precision function sedNebularLuminositySpectral(self,stellarPopulationSpectra_,abundancesStellar,age,wavelength) result(luminosity)
    !!{RST
    Return the spectral luminosity, :math:`L_\nu` (in units of :math:`\mathrm{L}_\odot` Hz\ :math:`^{-1}` per
    :math:`\mathrm{M}_\odot` of stars formed), of the nebular continuum emitted by a stellar population with the given abundances
    and age (in Gyr) at the given wavelength (in Å), interpolated linearly in age, metallicity, and wavelength from the reduced
    tabulation. Ages and metallicities outside of the tabulated range are clamped to the range. The continuum is zero outside
    of the tabulated range of wavelengths.

    This function is called concurrently by multiple threads (from the integrands of
    :galacticus-class:`nodePropertyExtractorSED`), all sharing this object. Interpolators cache the location of their most recent
    look-up, so can not be shared between threads. Each thread therefore keeps its own interpolators, which are rebuilt only if
    the axes of the tabulation differ from those for which they were built (as determined by a hash of the axes---such that
    copies of this object, including those restored from stored state, can use the same interpolators).
    !!}
    use :: Abundances_Structure   , only : abundances          , metallicityTypeLinearByMassSolar
    use :: Numerical_Interpolation, only : interpolator
    use :: Table_Labels           , only : extrapolationTypeFix, extrapolationTypeZero
    implicit none
    class           (nodePropertyExtractorSEDNebular), intent(inout)          :: self
    class           (stellarPopulationSpectraClass  ), intent(in   ), pointer :: stellarPopulationSpectra_
    type            (abundances                     ), intent(in   )          :: abundancesStellar
    double precision                                 , intent(in   )          :: age                         , wavelength
    type            (interpolator                   ), allocatable  , save    :: interpolatorAge             , interpolatorMetallicity, &
         &                                                                       interpolatorWavelength
    character       (len=32                         )               , save    :: hashAxes                 =''
    !$omp threadprivate(interpolatorAge,interpolatorMetallicity,interpolatorWavelength,hashAxes)
    integer         (c_size_t                       )                         :: indexAge                    , indexMetallicity       , &
         &                                                                       indexWavelength
    double precision                                 , dimension(0:1)         :: factorAge                   , factorMetallicity      , &
         &                                                                       factorWavelength
    integer                                                                   :: i                           , j                      , &
         &                                                                       k
    !$GLC attributes unused :: stellarPopulationSpectra_

    ! Build interpolators for this thread if necessary.
    if (hashAxes /= self%hashAxes) then
       if (allocated(interpolatorAge        )) deallocate(interpolatorAge        )
       if (allocated(interpolatorMetallicity)) deallocate(interpolatorMetallicity)
       if (allocated(interpolatorWavelength )) deallocate(interpolatorWavelength )
       allocate(interpolatorAge        )
       allocate(interpolatorMetallicity)
       allocate(interpolatorWavelength )
       interpolatorAge        =interpolator(self%agesNebular         ,extrapolationType=extrapolationTypeFix )
       interpolatorMetallicity=interpolator(self%metallicitiesNebular,extrapolationType=extrapolationTypeFix )
       interpolatorWavelength =interpolator(self%wavelengths_        ,extrapolationType=extrapolationTypeZero)
       hashAxes               =self%hashAxes
    end if
    ! Find interpolating factors. Outside of the tabulated range of wavelengths the factors are zero, so the continuum is zero.
    call interpolatorAge        %linearFactors(age                                                            ,indexAge        ,factorAge        )
    call interpolatorMetallicity%linearFactors(abundancesStellar%metallicity(metallicityTypeLinearByMassSolar),indexMetallicity,factorMetallicity)
    call interpolatorWavelength %linearFactors(wavelength                                                     ,indexWavelength ,factorWavelength )
    luminosity=0.0d0
    do i=0,1
       if       (factorAge        (i) == 0.0d0) cycle
       do j=0,1
          if    (factorMetallicity(j) == 0.0d0) cycle
          do k=0,1
             if (factorWavelength (k) == 0.0d0) cycle
             luminosity=+luminosity                                                              &
                  &     +self%luminosityNebular(indexAge+i,indexMetallicity+j,indexWavelength+k) &
                  &     *     factorAge        (         i                                     ) &
                  &     *     factorMetallicity(                            j                  ) &
                  &     *     factorWavelength (                                             k )
          end do
       end do
    end do
    return
  end function sedNebularLuminositySpectral

  function sedNebularHashAxes(ages,metallicities,wavelengths) result(hashAxes)
    !!{RST
    Return a hash of the given axes of the tabulation of the nebular continuum.
    !!}
    use :: Hashes_Cryptographic, only : Hash_MD5
    use :: ISO_Varying_String  , only : assignment(=), char, operator(//)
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
  end function sedNebularHashAxes

  function sedNebularHistoryHashedDescriptor(self,node,indexOutput,starFormationHistory,redshiftIndependent) result(hashedDescriptor)
    !!{RST
    Return a hashed descriptor of the object which incorporates the time and metallicity binning of the star formation history.
    This extends the descriptor of our parent class with the HII region classes, and the Cloudy tabulation (including its
    modification time).
    !!}
    use :: Error               , only : Error_Report          , errorStatusSuccess, errorStatusNotExist
    use :: File_Utilities      , only : File_Modification_Time
    use :: FoX_DOM             , only : setLiveNodeLists
    use :: Hashes_Cryptographic, only : Hash_MD5
    use :: Histories           , only : history
    use :: Input_Parameters    , only : inputParameters
    use :: String_Handling     , only : String_C_To_Fortran
    implicit none
    type     (varying_string                 )                :: hashedDescriptor
    class    (nodePropertyExtractorSEDNebular), intent(in   ) :: self
    type     (treeNode                       ), intent(inout) :: node
    integer  (c_size_t                       ), intent(in   ) :: indexOutput
    type     (history                        ), intent(in   ) :: starFormationHistory
    logical                                   , intent(in   ) :: redshiftIndependent
    type     (inputParameters                )                :: descriptor
    type     (varying_string                 )                :: descriptorString
    character(len=30                         )                :: timeModification
    integer                                                   :: status

    descriptor=inputParameters()
    call setLiveNodeLists(descriptor%document%document,.false.)
    call self%hiiRegionLuminosityFunction_ %descriptor(descriptor)
    call self%hiiRegionMassFunction_       %descriptor(descriptor)
    call self%hiiRegionDensityDistribution_%descriptor(descriptor)
    call self%hiiRegionEscapeFraction_     %descriptor(descriptor)
    timeModification=File_Modification_Time(self%cloudyTableFileName,status)
    if (status == errorStatusSuccess) then
       call descriptor%addParameter('runTimeFileDependency1',char(self%cloudyTableFileName//": "//trim(timeModification)))
    else if (status /= errorStatusNotExist) then
       call Error_Report('unable to get file modification time'//{introspection:location})
    end if
    descriptorString=descriptor%serializeToString()
    call descriptor%destroy()
    descriptorString= sedHistoryHashedDescriptor(self,node,indexOutput,starFormationHistory,redshiftIndependent) &
         &           //":"                                                                                       &
         &           //descriptorString                                                                          &
         &           //":sourceDigest{"//String_C_To_Fortran(nodePropertyExtractorSEDNebular5)//"}"
    hashedDescriptor=Hash_MD5(descriptorString)
    return
  end function sedNebularHistoryHashedDescriptor

  subroutine sedNebularNames(self,names,time)
    !!{RST
    Return the names of the ``sedNebular`` properties.
    !!}
    use :: Galactic_Structure_Options, only : enumerationComponentTypeDecode
    implicit none
    class           (nodePropertyExtractorSEDNebular), intent(inout)                             :: self
    double precision                                 , intent(in   ), optional                   :: time
    type            (varying_string                 ), intent(inout), dimension(:) , allocatable :: names
    !$GLC attributes unused :: time

    allocate(names(1))
    names(1)=enumerationComponentTypeDecode(self%component,includePrefix=.false.)//"NebularSED:"//self%stellarPopulationSpectraPostprocessor_%objectType(short=.true.)
    return
  end subroutine sedNebularNames

  subroutine sedNebularDescriptions(self,descriptions,time)
    !!{RST
    Return descriptions of the ``sedNebular`` property.
    !!}
    use :: Galactic_Structure_Options, only : enumerationComponentTypeDecode
    implicit none
    class           (nodePropertyExtractorSEDNebular), intent(inout)                             :: self
    double precision                                 , intent(in   ), optional                   :: time
    type            (varying_string                 ), intent(inout), dimension(:) , allocatable :: descriptions
    !$GLC attributes unused :: time

    allocate(descriptions(1))
    descriptions(1)="Spectral energy density (SED), dL/dν, of the nebular continuum for the "//enumerationComponentTypeDecode(self%component,includePrefix=.false.)//" [L☉ Hz⁻¹]."
    return
  end subroutine sedNebularDescriptions

  function sedNebularDecompose(self,node,time,request) result(decomposition)
    !!{RST
    Decompose the nebular continuum SED into parcels of emission which may be attenuated separately. The decomposition is
    that of our parent class, except that every parcel is marked as nebular emission arising at zero age (see the description
    of this class).
    !!}
    use :: Dust_Attenuation_Descriptors, only : emissionSourceNebular
    implicit none
    type            (luminosityDecomposition        )                         :: decomposition
    class           (nodePropertyExtractorSEDNebular), intent(inout), target  :: self
    type            (treeNode                       ), intent(inout), target  :: node
    double precision                                 , intent(in   )          :: time
    type            (decompositionRequest           ), intent(in   )          :: request
    integer                                                                   :: i

    ! Call the decomposition procedure of our parent class directly (rather than through our parent type component), so that
    ! methods which it calls on `self` dispatch to those of this class.
    decomposition=sedDecompose(self,node,time,request)
    do i=1,decomposition%countTerms()
       decomposition%descriptors(i)%sourceType=emissionSourceNebular
       decomposition%descriptors(i)%ageMinimum=0.0d0
       decomposition%descriptors(i)%ageMaximum=0.0d0
    end do
    return
  end function sedNebularDecompose
