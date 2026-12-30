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
  use :: Abundances_Structure            , only : alphaToIronReference
  use :: Dust_Extinction_Curves          , only : dustExtinctionCurveClass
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
   elsewhere in the model, but on the spectra of the stellar populations used to make the Cloudy tabulation. In older
   tabulations, including at present the default tabulation, the gas of the HII regions has a lower metallicity (by a factor
   of 0.80) than the stars which ionize it (see the ``HII_Region_Cloudy_Tabulations`` module).

   The continuum is tabulated only over the range of wavelengths of the tabulation (from the Lyman limit, 912 Å, to
   approximately 3 μm). Outside of this range it is taken to be zero, so wavelengths outside of this range should not be
   requested. Within the range the continuum is interpolated linearly in wavelength (and in age and metallicity). At full
   resolution (a negative ``resolution``) the SED is computed at the wavelengths of the tabulation.

   If the tabulation has an :math:`[\alpha/\mathrm{Fe}]` axis (see the ``HII_Region_Cloudy_Tabulations`` module), templates are
   computed at each tabulated :math:`[\alpha/\mathrm{Fe}]`, and the stars formed in each bin of the star formation history are
   given the continuum interpolated linearly to the mass-weighted mean :math:`[\alpha/\mathrm{Fe}]` of that bin (clamped to the
   tabulated range), exactly as are stellar spectra by :galacticus-class:`nodePropertyExtractorSED`. This
   :math:`[\alpha/\mathrm{Fe}]`, tracked by the star formation history (see, for example,
   :galacticus-class:`starFormationHistoryAdaptive`), is measured relative to the zero point of the stellar population spectra
   used by the star formation history, which should therefore match the stellar zero point of the tabulation (its
   ``stellarReference*`` attributes). If the history does not track :math:`[\alpha/\mathrm{Fe}]`, the
   :math:`[\alpha/\mathrm{Fe}]` of the gas of the component (measured relative to the zero point of the gas of the
   tabulation) is used for all stars, and a message is given. As the :math:`[\alpha/\mathrm{Fe}]` of the gas can be found only
   if iron and some :math:`\alpha` elements are tracked (see ``[elementsToTrack]``), it is otherwise taken to be zero.

   For the purposes of attenuation by dust the nebular continuum is treated as arising from emission at zero age---as is line
   emission in :galacticus-class:`nodePropertyExtractorLuminosityEmissionLine`---since HII regions are embedded in the
   clouds from which their stars formed. The tabulated continuum may already include the effect of dust *within* the HII
   region (depending on the dust-to-metals ratio of the tabulation), so configuring an additional birth cloud attenuation
   risks counting the same dust twice. Setting ``couplingBirthCloud`` to ``true`` avoids this, by counting the dust of the HII
   region as part of the optical depth of the birth cloud, exactly as does
   :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption` for the light processed by HII regions. The
   continuum is then multiplied by :math:`\exp[\tau_\mathrm{HII}(\mathrm{V},t,Z) k(\lambda)/k(\mathrm{V})]`, where
   :math:`\tau_\mathrm{HII}(\mathrm{V},t,Z) = -\ln \langle T \rangle(\mathrm{V},t,Z)` is the :math:`V`-band optical depth of
   the HII regions (from the ``continuum/transmission`` dataset of the same tabulation), and :math:`k(\lambda)/k(\mathrm{V})`
   is the extinction curve of the birth clouds (given by the ``dustExtinctionCurve`` object of this class), at all ages, since
   the continuum is attenuated by birth clouds at all ages. This requires that the dust attenuation include birth clouds with
   the same extinction curve, which :galacticus-class:`nodePropertyExtractorDustAttenuation` checks. Without coupling no such
   check is made.

   The ``stellarPopulationSpectraPostprocessor`` of this class is applied to the nebular continuum, and so should describe
   only processes outside of the galaxy, such as absorption by the intergalactic medium. Absorption within HII regions (by
   :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption`) applies to stellar light only, and is
   reported as an error.
   </description>
   <stateStorable>
    <!-- Not stored: templates - templates built on demand, and each records whether it has been built, so a restored object
         rebuilds them when needed. -->
    <exclude variables="templates, referenceGas"/>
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
     class           (dustExtinctionCurveClass         ), pointer                       :: dustExtinctionCurve_          => null()
     type            (varying_string                   )                                :: cloudyTableFileName                    , url
     logical                                                                            :: couplingBirthCloud
     double precision                                   , allocatable, dimension(:      ) :: agesNebular                            , metallicitiesNebular
     double precision                                   , allocatable, dimension(:,:,:  ) :: transmissionV
     double precision                                   , allocatable, dimension(:,:,:,:) :: luminosityNebular
     ! The zero point of [α/Fe] of the gas of the tabulation.
     type            (alphaToIronReference             )                                  :: referenceGas
     ! Hashes of the tabulated ages, metallicities, and wavelengths (and of the ages and metallicities of the V-band
     ! transmission), used to determine if interpolators built for these axes can be reused (see
     ! `sedNebularLuminositySpectral`).
     character       (len=32                           )                                :: hashAxes                               , hashAxesV
   contains
     final     ::                            sedNebularDestructor
     procedure :: luminositySpectral      => sedNebularLuminositySpectral
     procedure :: historyHashedDescriptor => sedNebularHistoryHashedDescriptor
     procedure :: names                   => sedNebularNames
     procedure :: descriptions            => sedNebularDescriptions
     procedure :: decompose               => sedNebularDecompose
     procedure :: hiiRegionDustCoupling   => sedNebularHIIRegionDustCoupling
     procedure :: alphaToIronUntracked    => sedNebularAlphaToIronUntracked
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
    class           (dustExtinctionCurveClass                  )               , pointer :: dustExtinctionCurve_
    type            (hdf5Group                                 )                         :: parametersGroup
    type            (varying_string                            )                         :: component                             , frame            , &
         &                                                                                  cloudyTableFileName                   , url
    double precision                                                                     :: wavelengthMinimum                     , wavelengthMaximum, &
         &                                                                                  resolution                            , toleranceRelative
    logical                                                                              :: couplingBirthCloud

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
    <inputParameter docformat="rst">
      <name>couplingBirthCloud</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      If true, absorption by dust within HII regions is counted as part of the optical depth of the birth clouds in which they
      are embedded, as described for this class. This requires that the dust attenuation applied to the emission include birth
      clouds with the same ``dustExtinctionCurve``.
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
    nullify(dustExtinctionCurve_)
    if (couplingBirthCloud) then
       !![
       <objectBuilder class="dustExtinctionCurve" name="dustExtinctionCurve_" source="parameters"/>
       !!]
    end if
    self=nodePropertyExtractorSEDNebular(cloudyTableFileName,url,enumerationComponentTypeEncode(char(component),includesPrefix=.false.),enumerationFrameEncode(char(frame),includesPrefix=.false.),wavelengthMinimum,wavelengthMaximum,resolution,toleranceRelative,stellarPopulationSpectraPostprocessor_,starFormationHistory_,outputTimes_,cosmologyFunctions_,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_,dustExtinctionCurve_)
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
    if (associated(dustExtinctionCurve_)) then
       !![
       <objectDestructor name="dustExtinctionCurve_"/>
       !!]
    end if
    return
  end function sedNebularConstructorParameters

  function sedNebularConstructorInternal(cloudyTableFileName,url,component,frame,wavelengthMinimum,wavelengthMaximum,resolution,toleranceRelative,stellarPopulationSpectraPostprocessor_,starFormationHistory_,outputTimes_,cosmologyFunctions_,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_,dustExtinctionCurve_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorSEDNebular` property extractor class.

    The nebular continuum, :math:`L_\nu`, is read from the Cloudy tabulation, in which it is given as a function of the age and
    metallicity of the stellar population, the stellar mass (or ionizing luminosity) of the HII region, and the hydrogen density
    of the HII region. It is reduced to a function of age, metallicity, and wavelength only, by averaging over the
    distributions of HII region mass (or ionizing luminosity) and density, weighted by the fraction of ionizing photons which
    do not escape, and then normalized to unit mass of stars formed. This follows exactly the procedure used for emission lines
    by :galacticus-class:`nodePropertyExtractorLuminosityEmissionLine`, which see for details. The tabulation is read in slices
    (one per HII region mass and density) to avoid holding the full table in memory.

    If ``dustExtinctionCurve_`` is given, absorption by dust within HII regions is counted as part of the optical depth of birth
    clouds with that extinction curve (see the description of this class).
    !!}
    use :: Atomic_Data                     , only : Abundance_Pattern_Lookup
    use :: Dust_Attenuation_Descriptors    , only : hiiRegionDustCouplingNone
    use :: Dust_Extinction_Curves          , only : wavelengthVBand
    use :: Error                           , only : Error_Report
    use :: Galactic_Structure_Options      , only : componentTypeDisk         , componentTypeSpheroid           , componentTypeNuclearStarCluster
    use :: HDF5_Access                     , only : hdf5Access
    use :: HII_Region_Cloudy_Tabulations   , only : hiiRegionCloudyTableLocate, hiiRegionCloudyContinuumTabulate, hiiRegionCloudyTableHashAxes   , &
         &                                          hiiRegionCloudyTransmissionV, hiiRegionCloudyTableAlphaToIron
    use :: IO_HDF5                         , only : hdf5File
    use :: Numerical_Constants_Astronomical, only : luminositySolar
    use :: Numerical_Constants_Units       , only : ergs
    implicit none
    type            (nodePropertyExtractorSEDNebular           )                        :: self
    type            (varying_string                            ), intent(in   )         :: cloudyTableFileName                   , url
    type            (enumerationComponentTypeType              ), intent(in   )         :: component
    type            (enumerationFrameType                      ), intent(in   )         :: frame
    double precision                                            , intent(in   )         :: wavelengthMinimum                     , wavelengthMaximum   , &
         &                                                                                 resolution                            , toleranceRelative
    class           (stellarPopulationSpectraPostprocessorClass), intent(in   ), target :: stellarPopulationSpectraPostprocessor_
    class           (starFormationHistoryClass                 ), intent(in   ), target :: starFormationHistory_
    class           (outputTimesClass                          ), intent(in   ), target :: outputTimes_
    class           (cosmologyFunctionsClass                   ), intent(in   ), target :: cosmologyFunctions_
    class           (hiiRegionLuminosityFunctionClass          ), intent(in   ), target :: hiiRegionLuminosityFunction_
    class           (hiiRegionMassFunctionClass                ), intent(in   ), target :: hiiRegionMassFunction_
    class           (hiiRegionDensityDistributionClass         ), intent(in   ), target :: hiiRegionDensityDistribution_
    class           (hiiRegionEscapeFractionClass              ), intent(in   ), target           :: hiiRegionEscapeFraction_
    class           (dustExtinctionCurveClass                  ), intent(in   ), target, optional :: dustExtinctionCurve_
    type            (varying_string                            )                                    :: pathFile                 , descriptorExtinctionCurve
    double precision                                            , allocatable  , dimension(:      ) :: agesTransmission         , metallicitiesTransmission, &
         &                                                                                             wavelengthsTransmission  , alphaToIronTransmission  , &
         &                                                                                             alphaToIron
    double precision                                            , allocatable  , dimension(:,:,:,:) :: transmission
    double precision                                                                                :: timescale
    type            (hdf5File                                  )                                    :: emissionLinesFile
    integer                                                                                         :: indexAlphaToIron
    !![
    <constructorAssign variables="cloudyTableFileName, url, component, frame, wavelengthMinimum, wavelengthMaximum, resolution, toleranceRelative, *stellarPopulationSpectraPostprocessor_, *starFormationHistory_, *outputTimes_, *cosmologyFunctions_, *hiiRegionLuminosityFunction_, *hiiRegionMassFunction_, *hiiRegionDensityDistribution_, *hiiRegionEscapeFraction_, *dustExtinctionCurve_"/>
    !!]

    if     (                                                                                                                          &
         &   component /= componentTypeDisk                                                                                           &
         &  .and.                                                                                                                     &
         &   component /= componentTypeSpheroid                                                                                       &
         &  .and.                                                                                                                     &
         &   component /= componentTypeNuclearStarCluster                                                                             &
         & ) call Error_Report("only 'disk', 'spheroid' and 'nuclearStarCluster' components are supported"//{introspection:location})
    if (self%stellarPopulationSpectraPostprocessor_%hiiRegionDustCoupling(timescale,descriptorExtinctionCurve) /= hiiRegionDustCouplingNone) &
         & call Error_Report(                                                                                                                &
         &                   'the postprocessor of the nebular continuum includes absorption within HII regions, which applies to stellar'// &
         &                   ' light only - give this extractor a postprocessor of its own, without such absorption'                      // &
         &                   {introspection:location}                                                                                        &
         &                  )
    self%couplingBirthCloud   =present(dustExtinctionCurve_)
    self%metallicityBoundaries=self%starFormationHistory_%metallicityBoundaries()
    self%abundanceIndex       =Abundance_Pattern_Lookup(abundanceName="solar")
    self%parametersGroupPath  =""
    ! Compute the factor by which the minimum/maximum wavelength in a resolution element differ from the central wavelength.
    if (resolution > 0.0d0) self%factorWavelength=(1.0d0+sqrt(1.0d0+4.0d0*resolution**2))/2.0d0/resolution
    ! Locate the tabulation, downloading it if we do not already have it.
    pathFile=hiiRegionCloudyTableLocate(self%cloudyTableFileName,self%url)
    ! Read the nebular continuum, averaged over the population of HII regions (see the ``HII_Region_Cloudy_Tabulations``
    ! module).
    call hiiRegionCloudyContinuumTabulate(pathFile,'luminosity',.false.,self%hiiRegionLuminosityFunction_,self%hiiRegionMassFunction_,self%hiiRegionDensityDistribution_,self%hiiRegionEscapeFraction_,self%agesNebular,self%metallicitiesNebular,self%wavelengths_,alphaToIron,self%luminosityNebular)
    ! Read the zero point of [α/Fe] of the gas, if the tabulation has an [α/Fe] axis.
    !$ call hdf5Access%set()
    emissionLinesFile=hdf5File(pathFile,readOnly=.true.)
    call hiiRegionCloudyTableAlphaToIron(emissionLinesFile,alphaToIron,indexAlphaToIron,self%referenceGas)
    !$ call hdf5Access%unset()
    ! Set the properties of the tabulation needed by our parent class. Templates are computed at each tabulated [α/Fe] (see
    ! `sedNebularLuminositySpectral`).
    self%countWavelengths            =size  (self%wavelengths_        )
    self%agePopulationMaximum        =maxval(self%agesNebular         )
    self%metallicityPopulationMinimum=minval(self%metallicitiesNebular)
    self%metallicityPopulationMaximum=maxval(self%metallicitiesNebular)
    self%alphaToIronCount            =size  (alphaToIron              )
    self%alphaToIron_                =       alphaToIron
    ! Compute a hash of the tabulated axes.
    self%hashAxes=hiiRegionCloudyTableHashAxes(self%agesNebular,self%metallicitiesNebular,self%wavelengths_,self%alphaToIron_)
    ! For coupling to birth clouds, read the transmission through the HII regions, and find it in the V-band. The transmission
    ! is tabulated on the same axes as the nebular continuum.
    if (self%couplingBirthCloud) then
       call hiiRegionCloudyContinuumTabulate(pathFile,'transmission',.true.,self%hiiRegionLuminosityFunction_,self%hiiRegionMassFunction_,self%hiiRegionDensityDistribution_,self%hiiRegionEscapeFraction_,agesTransmission,metallicitiesTransmission,wavelengthsTransmission,alphaToIronTransmission,transmission)
       self%transmissionV=hiiRegionCloudyTransmissionV(wavelengthsTransmission,transmission)
       self%hashAxesV    =hiiRegionCloudyTableHashAxes(agesTransmission,metallicitiesTransmission,[wavelengthVBand],alphaToIronTransmission)
       if     (                                                                                                 &
            &   any(agesTransmission          /= self%agesNebular         )                                     &
            &  .or.                                                                                             &
            &   any(metallicitiesTransmission /= self%metallicitiesNebular)                                     &
            &  .or.                                                                                             &
            &   any(alphaToIronTransmission   /= self%alphaToIron_        )                                     &
            & ) call Error_Report('the transmission and nebular continuum must be tabulated on the same axes'// &
            &                     {introspection:location}                                                      &
            &                    )
    else
       self%hashAxesV    =''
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
    <objectDestructor name="self%dustExtinctionCurve_"         />
    !!]
    return
  end subroutine sedNebularDestructor

  double precision function sedNebularLuminositySpectral(self,stellarPopulationSpectra_,abundancesStellar,age,wavelength,alphaToIron) result(luminosity)
    !!{RST
    Return the spectral luminosity, :math:`L_\nu` (in units of :math:`\mathrm{L}_\odot` Hz\ :math:`^{-1}` per
    :math:`\mathrm{M}_\odot` of stars formed), of the nebular continuum emitted by a stellar population with the given abundances
    and age (in Gyr) at the given wavelength (in Å) and :math:`[\alpha/\mathrm{Fe}]`, interpolated linearly in age,
    metallicity, wavelength, and :math:`[\alpha/\mathrm{Fe}]` from the reduced tabulation. Ages, metallicities, and
    :math:`[\alpha/\mathrm{Fe}]` outside of the tabulated range are clamped to the range. The continuum is zero outside of the
    tabulated range of wavelengths. With coupling to birth clouds the continuum is multiplied by
    :math:`\exp[\tau_\mathrm{HII}(\mathrm{V},t,Z) k(\lambda)/k(\mathrm{V})]` (see the description of this class).

    This function is called concurrently by multiple threads (from the integrands of
    :galacticus-class:`nodePropertyExtractorSED`), all sharing this object---which is safe as the interpolation (see the
    ``HII_Region_Cloudy_Tabulations`` module) keeps its interpolators per thread.
    !!}
    use :: Abundances_Structure         , only : abundances                     , metallicityTypeLinearByMassSolar
    use :: HII_Region_Cloudy_Tabulations, only : hiiRegionCloudyTableInterpolate, hiiRegionCloudyDepthOpticalV
    implicit none
    class           (nodePropertyExtractorSEDNebular), intent(inout)          :: self
    class           (stellarPopulationSpectraClass  ), intent(in   ), pointer :: stellarPopulationSpectra_
    type            (abundances                     ), intent(in   )          :: abundancesStellar
    double precision                                 , intent(in   )          :: age                      , wavelength, &
         &                                                                       alphaToIron
    double precision                                                          :: metallicity              , depthOpticalV
    !$GLC attributes unused :: stellarPopulationSpectra_

    if (wavelength < self%wavelengths_(1) .or. wavelength > self%wavelengths_(self%countWavelengths)) then
       luminosity=0.0d0
    else
       metallicity=abundancesStellar%metallicity(metallicityTypeLinearByMassSolar)
       luminosity =hiiRegionCloudyTableInterpolate(                           &
            &                                      self%hashAxes            , &
            &                                      self%agesNebular         , &
            &                                      self%metallicitiesNebular, &
            &                                      self%wavelengths_        , &
            &                                      self%alphaToIron_        , &
            &                                      self%luminosityNebular   , &
            &                                      age                      , &
            &                                      metallicity              , &
            &                                      wavelength               , &
            &                                      alphaToIron                &
            &                                     )
       if (self%couplingBirthCloud) then
          depthOpticalV=hiiRegionCloudyDepthOpticalV(self%hashAxesV,self%agesNebular,self%metallicitiesNebular,self%alphaToIron_,self%transmissionV,age,metallicity,alphaToIron)
          luminosity   =+luminosity                                                     &
               &        *exp(                                                           &
               &             +depthOpticalV                                             &
               &             *self%dustExtinctionCurve_%attenuationRelative(wavelength) &
               &            )
       end if
    end if
    return
  end function sedNebularLuminositySpectral

  function sedNebularHistoryHashedDescriptor(self,node,indexOutput,starFormationHistory,redshiftIndependent) result(hashedDescriptor)
    !!{RST
    Return a hashed descriptor of the object which incorporates the time and metallicity binning of the star formation history.
    This extends the descriptor of our parent class with the HII region classes, the extinction curve of birth clouds (if coupled
    to them), and the Cloudy tabulation (including its modification time).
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
    if (self%couplingBirthCloud) &
         & call self%dustExtinctionCurve_%descriptor(descriptor)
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

  function sedNebularHIIRegionDustCoupling(self,timescale,descriptorExtinctionCurve) result(coupling)
    !!{RST
    Return how the nebular continuum accounts for absorption by dust within HII regions. With coupling to birth clouds this is
    as part of their optical depth, at all ages (so a negative ``timescale`` is returned). Otherwise none is reported, although
    the tabulated continuum may include such absorption (see the description of this class), so that the behavior of models
    made before coupling was available is unchanged.
    !!}
    use :: Dust_Attenuation_Descriptors, only : enumerationHiiRegionDustCouplingType, hiiRegionDustCouplingNone, hiiRegionDustCouplingCoupled
    use :: ISO_Varying_String          , only : assignment(=)
    implicit none
    type            (enumerationHiiRegionDustCouplingType)                :: coupling
    class           (nodePropertyExtractorSEDNebular     ), intent(inout) :: self
    double precision                                      , intent(  out) :: timescale
    type            (varying_string                      ), intent(  out) :: descriptorExtinctionCurve

    if (self%couplingBirthCloud) then
       coupling                 =hiiRegionDustCouplingCoupled
       timescale                =-1.0d0
       descriptorExtinctionCurve=self%dustExtinctionCurve_%hashedDescriptor()
    else
       coupling                 =hiiRegionDustCouplingNone
       timescale                =+0.0d0
       descriptorExtinctionCurve=''
    end if
    return
  end function sedNebularHIIRegionDustCoupling

  double precision function sedNebularAlphaToIronUntracked(self,node) result(alphaToIron)
    !!{RST
    Return the :math:`[\alpha/\mathrm{Fe}]` assumed for all stars of ``node`` if the star formation history does not track
    :math:`[\alpha/\mathrm{Fe}]`: that of the gas of the component, relative to the zero point of the gas of the tabulation
    (see the description of this class). A message is given (once).
    !!}
    use :: Abundances_Structure      , only : abundances
    use :: Display                   , only : displayMessage   , verbosityLevelStandard
    use :: Galactic_Structure_Options, only : componentTypeDisk, componentTypeSpheroid , componentTypeNuclearStarCluster
    use :: Galacticus_Nodes          , only : nodeComponentDisk, nodeComponentSpheroid , nodeComponentNSC
    implicit none
    class(nodePropertyExtractorSEDNebular), intent(inout) :: self
    type (treeNode                       ), intent(inout) :: node
    class(nodeComponentDisk              ), pointer       :: disk
    class(nodeComponentSpheroid          ), pointer       :: spheroid
    class(nodeComponentNSC               ), pointer       :: nuclearStarCluster
    type (abundances                     )                :: abundancesGas

    select case (self%component%ID)
    case (componentTypeDisk              %ID)
       disk               => node              %disk         ()
       abundancesGas      =  disk              %abundancesGas()
    case (componentTypeSpheroid          %ID)
       spheroid           => node              %spheroid     ()
       abundancesGas      =  spheroid          %abundancesGas()
    case (componentTypeNuclearStarCluster%ID)
       nuclearStarCluster => node              %NSC          ()
       abundancesGas      =  nuclearStarCluster%abundancesGas()
    end select
    alphaToIron=abundancesGas%ratioAlphaToIron(self%referenceGas)
    if (.not.self%warnedAlphaToIron) then
       self%warnedAlphaToIron=.true.
       call displayMessage('the nebular continuum is tabulated in [α/Fe], but the star formation history does not track [α/Fe] — the [α/Fe] of the gas of the component is used for all stars; set [trackAlphaToIron]=true for the star formation history to use the [α/Fe] of each population',verbosityLevelStandard)
    end if
    return
  end function sedNebularAlphaToIronUntracked
