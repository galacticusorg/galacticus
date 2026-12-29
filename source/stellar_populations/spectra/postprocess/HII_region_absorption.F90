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
  Implements a stellar population spectra postprocessor which removes light absorbed within HII regions.
  !!}
  use :: Dust_Extinction_Curves          , only : dustExtinctionCurveClass
  use :: HII_Region_Density_Distributions, only : hiiRegionDensityDistributionClass
  use :: HII_Region_Escape_Fraction      , only : hiiRegionEscapeFractionClass
  use :: HII_Region_Luminosity_Functions , only : hiiRegionLuminosityFunctionClass
  use :: HII_Region_Mass_Functions       , only : hiiRegionMassFunctionClass
  use :: ISO_Varying_String              , only : varying_string

  !![
  <stellarPopulationSpectraPostprocessor name="stellarPopulationSpectraPostprocessorHIIRegionAbsorption" docformat="rst">
   <description>
   A stellar population spectra postprocessor which removes the light absorbed within HII regions.

   A fraction :math:`f_\mathrm{esc}(t)` of the light of a population of age :math:`t`, given by a
   :galacticus-class:`hiiRegionEscapeFractionClass` object, escapes through holes in its HII regions---at all wavelengths,
   unprocessed. The remaining :math:`1-f_\mathrm{esc}(t)` passes through the HII regions, which (as in the Cloudy models,
   which stop at the ionization front) are radiation bounded. All of its hydrogen-ionizing light is therefore absorbed, while
   longward of the Lyman limit a fraction :math:`\langle T \rangle(\lambda,t,Z)` is transmitted, the rest being absorbed by
   grains, or in lines, within the HII region. The multiplier is therefore :math:`M(\lambda,t,Z) = f_\mathrm{esc}(t)`
   shortward of the Lyman limit, and

   .. math::

      M(\lambda,t,Z) = f_\mathrm{esc}(t) + [1-f_\mathrm{esc}(t)] \langle T \rangle(\lambda,t,Z)

   longward of it.

   The transmission, :math:`\langle T \rangle`, is read from the ``continuum/transmission`` dataset of the Cloudy tabulation
   given by ``cloudyTableFileName`` (which is downloaded from ``url`` if not present; by default the same tabulation as is
   used by :galacticus-class:`nodePropertyExtractorSEDNebular`), and averaged over the distributions of HII region masses (or
   ionizing luminosities) and densities, weighted by the incident light (see the ``HII_Region_Cloudy_Tabulations`` module). It
   is interpolated linearly in wavelength, age, and metallicity, taking the values at the nearest tabulated point outside of
   the tabulated ranges---in particular, the transmission at the longest tabulated wavelength (approximately 3 μm) is used at
   all longer wavelengths. It is limited to be no greater than unity. If ``cloudyTableFileName`` is ``none`` the transmission
   is taken to be unity, so only hydrogen-ionizing light is removed. If the tabulation has an :math:`[\alpha/\mathrm{Fe}]` axis
   (see the ``HII_Region_Cloudy_Tabulations`` module) the transmission is also interpolated linearly in the
   :math:`[\alpha/\mathrm{Fe}]` of the stellar population (as passed to the ``multiplier`` method, and clamped to the tabulated
   range), which is measured relative to the zero point of the stellar population spectra, which should therefore match the
   stellar zero point of the tabulation (its ``stellarReference*`` attributes). If no :math:`[\alpha/\mathrm{Fe}]` is passed,
   :math:`[\alpha/\mathrm{Fe}]=0` is used. In older tabulations, including at present the default tabulation, the gas of the HII
   regions has a lower metallicity (by a factor of 0.80) than the stars whose light it transmits (see the
   ``HII_Region_Cloudy_Tabulations`` module).

   The light which does not escape is absorbed and re-emitted as nebular emission:
   :galacticus-class:`nodePropertyExtractorLuminosityEmissionLine` and :galacticus-class:`nodePropertyExtractorSEDNebular`
   weight their emission by exactly the fraction :math:`1-f_\mathrm{esc}(t)`. Applying this postprocessor to the stellar
   spectrum, with the same escape fraction (and HII region distributions and tabulation), therefore avoids counting that energy
   twice---once in the stellar continuum and again in the nebular emission---and in particular keeps it out of the light
   available to heat dust outside of the HII regions. Defining ``[hiiRegionEscapeFraction]``, and the other ``hiiRegion*``
   classes, at the top level of the parameter file ensures that all use the same objects.

   The transmission includes absorption by dust *within* the HII region, which is also part of the dust of the birth cloud
   in which the HII region is embedded. If attenuation by birth clouds (e.g. :galacticus-class:`dustAttenuationBirthCloud`)
   is applied to the same light, that dust would be counted twice. Setting ``couplingBirthCloud`` to ``true`` avoids this,
   by counting the dust of the HII region as part of the optical depth of the birth cloud. The light processed by the HII
   region then sees a birth cloud optical depth reduced by that of the HII region,

   .. math::

      \tau_\mathrm{BC}(\lambda) = [\tau_\mathrm{BC,0}(\mathrm{V}) - \tau_\mathrm{HII}(\mathrm{V},t,Z)] \frac{k(\lambda)}{k(\mathrm{V})},

   where :math:`\tau_\mathrm{BC,0}(\mathrm{V})` is the optical depth of the whole birth cloud, :math:`k(\lambda)/k(\mathrm{V})`
   is its extinction curve (given by the ``dustExtinctionCurve`` object of this class), and
   :math:`\tau_\mathrm{HII}(\mathrm{V},t,Z) = -\ln \langle T \rangle(\mathrm{V},t,Z)` (see the
   ``HII_Region_Cloudy_Tabulations`` module), while the light which escapes through holes in the HII region sees the full
   :math:`\tau_\mathrm{BC,0}`. The light leaving the birth cloud is then

   .. math::

      f_\mathrm{esc}(t) \mathrm{e}^{-\tau_\mathrm{BC,0}(\lambda)} + [1-f_\mathrm{esc}(t)] \langle T \rangle(\lambda,t,Z) \mathrm{e}^{-\tau_\mathrm{BC}(\lambda)} = M(\lambda,t,Z) \mathrm{e}^{-\tau_\mathrm{BC,0}(\lambda)},

   with

   .. math::

      M(\lambda,t,Z) = f_\mathrm{esc}(t) + [1-f_\mathrm{esc}(t)] \langle T \rangle(\lambda,t,Z) \exp\left[\tau_\mathrm{HII}(\mathrm{V},t,Z) \frac{k(\lambda)}{k(\mathrm{V})}\right].

   With coupling, this postprocessor therefore uses that multiplier (longward of the Lyman limit) for populations younger than
   the lifetime of birth clouds, ``timescaleBirthCloud``, leaving the attenuation by the whole birth cloud,
   :math:`\mathrm{e}^{-\tau_\mathrm{BC,0}(\lambda)}`, to the dust attenuation model. Older populations are not embedded in
   birth clouds, and their multiplier is unchanged. The lifetime and extinction curve must therefore match those of the birth
   clouds of the dust attenuation model: :galacticus-class:`nodePropertyExtractorDustAttenuation` and
   :galacticus-class:`nodePropertyExtractorSEDDustEmission` check this, and also report an error if this postprocessor is
   used without coupling alongside birth clouds, or with coupling but without them. Note that, with coupling, the stellar
   emission before attenuation by dust no longer includes the absorption by dust within HII regions (other than an
   approximately unit factor arising from any difference between the shapes of the extinction curve of the HII region dust in
   the Cloudy models and that of the birth clouds), as that absorption is part of the attenuation applied by the birth
   clouds.

   This factorization assumes that :math:`\tau_\mathrm{BC,0}(\mathrm{V}) \ge \tau_\mathrm{HII}(\mathrm{V},t,Z)`, that is,
   that the birth cloud contains at least the dust of its HII region. Since both scale with metallicity this normally holds by
   a wide margin (for the default birth cloud column, and the Cloudy 25 tabulation, :math:`\tau_\mathrm{HII}` is typically
   5--10% of :math:`\tau_\mathrm{BC,0}`). Where it does not hold (e.g. for gas of much lower metallicity than the stars),
   the light is attenuated by the optical depth of the birth cloud, :math:`\tau_\mathrm{BC,0}`, which is then less than
   that of the dust of the HII region alone.

   It is combined with other postprocessors, such as absorption by the intergalactic medium, through
   :galacticus-class:`stellarPopulationSpectraPostprocessorSequence`. It should not be combined with
   :galacticus-class:`stellarPopulationSpectraPostprocessorLycSuppress`, which removes all ionizing light whether or not
   it escapes. It should be applied to stellar spectra only, not to nebular emission.

   Its multiplier depends on age, but only as a factor applied at every age: no age is suppressed entirely. It
   therefore reports an unbounded age range and a sharp age window, which keeps it usable in the chains whose
   luminosities are differenced to isolate a range of ages---as dust attenuation by birth clouds requires---and that
   differencing remains exact, **provided that it appears in every chain being differenced** (both ``default`` and
   ``recent``, for example). If it is included in only one of them, light is mis-apportioned between the age bins.
   </description>
   <runTimeFileDependencies paths="cloudyTableFileName"/>
  </stellarPopulationSpectraPostprocessor>
  !!]
  type, extends(stellarPopulationSpectraPostprocessorClass) :: stellarPopulationSpectraPostprocessorHIIRegionAbsorption
     !!{RST
     A stellar population spectra postprocessor which removes light absorbed within HII regions.
     !!}
     private
     class           (hiiRegionLuminosityFunctionClass ), pointer                         :: hiiRegionLuminosityFunction_  => null()
     class           (hiiRegionMassFunctionClass       ), pointer                         :: hiiRegionMassFunction_        => null()
     class           (hiiRegionDensityDistributionClass), pointer                         :: hiiRegionDensityDistribution_ => null()
     class           (hiiRegionEscapeFractionClass     ), pointer                         :: hiiRegionEscapeFraction_      => null()
     class           (dustExtinctionCurveClass         ), pointer                         :: dustExtinctionCurve_          => null()
     type            (varying_string                   )                                  :: cloudyTableFileName                    , url
     logical                                                                              :: includeTransmission                    , couplingBirthCloud
     double precision                                                                     :: timescaleBirthCloud
     double precision                                   , allocatable, dimension(:      ) :: ages                                   , metallicities     , &
          &                                                                                  wavelengths                            , alphaToIron
     double precision                                   , allocatable, dimension(:,:,:  ) :: transmissionV
     double precision                                   , allocatable, dimension(:,:,:,:) :: transmission
     ! Hashes of the tabulated ages, metallicities, and wavelengths (and of the ages and metallicities of the V-band
     ! transmission), used to determine if interpolators built for these axes can be reused (see the
     ! `HII_Region_Cloudy_Tabulations` module).
     character       (len=32                           )                                  :: hashAxes                               , hashAxesV
   contains
     final     ::                           hiiRegionAbsorptionDestructor
     procedure :: multiplier             => hiiRegionAbsorptionMultiplier
     procedure :: isRedshiftDependent    => hiiRegionAbsorptionIsRedshiftDependent
     procedure :: isMetallicityDependent => hiiRegionAbsorptionIsMetallicityDependent
     procedure :: isAlphaToIronDependent => hiiRegionAbsorptionIsAlphaToIronDependent
     procedure :: ageWindowIsSharp       => hiiRegionAbsorptionAgeWindowIsSharp
     procedure :: hiiRegionDustCoupling  => hiiRegionAbsorptionHIIRegionDustCoupling
  end type stellarPopulationSpectraPostprocessorHIIRegionAbsorption

  interface stellarPopulationSpectraPostprocessorHIIRegionAbsorption
     !!{RST
     Constructors for the :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption` stellar population
     spectra postprocessor class.
     !!}
     module procedure hiiRegionAbsorptionConstructorParameters
     module procedure hiiRegionAbsorptionConstructorInternal
  end interface stellarPopulationSpectraPostprocessorHIIRegionAbsorption

contains

  function hiiRegionAbsorptionConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption` stellar population
    spectra postprocessor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type            (stellarPopulationSpectraPostprocessorHIIRegionAbsorption)                :: self
    type            (inputParameters                                         ), intent(inout) :: parameters
    class           (hiiRegionLuminosityFunctionClass                        ), pointer       :: hiiRegionLuminosityFunction_
    class           (hiiRegionMassFunctionClass                              ), pointer       :: hiiRegionMassFunction_
    class           (hiiRegionDensityDistributionClass                       ), pointer       :: hiiRegionDensityDistribution_
    class           (hiiRegionEscapeFractionClass                            ), pointer       :: hiiRegionEscapeFraction_
    class           (dustExtinctionCurveClass                                ), pointer       :: dustExtinctionCurve_
    type            (varying_string                                          )                :: cloudyTableFileName          , url
    logical                                                                                   :: couplingBirthCloud
    double precision                                                                          :: timescaleBirthCloud

    !![
    <inputParameter docformat="rst">
      <name>cloudyTableFileName</name>
      <defaultValue>var_str('%DATADYNAMICPATH%/hiiRegions/emissionLineLuminosities_Cloudy25_BC2003_highResolution_imfChabrier.hdf5')</defaultValue>
      <source>parameters</source>
      <description>
      The file of Cloudy HII region models (including the transmission of the incident continuum) to use. If ``none``, the
      transmission is taken to be unity.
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
      <name>couplingBirthCloud</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      If true, absorption by dust within HII regions is counted as part of the optical depth of the birth clouds in which they
      are embedded, as described for this class. This requires that the dust attenuation applied to the light include birth
      clouds with lifetime ``timescaleBirthCloud`` and the same ``dustExtinctionCurve``.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>timescaleBirthCloud</name>
      <defaultValue>1.0d-2</defaultValue>
      <defaultSource>:cite:t:`charlot_simple_2000`</defaultSource>
      <source>parameters</source>
      <description>
      The lifetime of stellar birth clouds, in Gyr, used if ``couplingBirthCloud`` is true. It must match that of the birth
      clouds of the dust attenuation model.
      </description>
    </inputParameter>
    <objectBuilder class="hiiRegionLuminosityFunction"  name="hiiRegionLuminosityFunction_"  source="parameters"/>
    <objectBuilder class="hiiRegionMassFunction"        name="hiiRegionMassFunction_"        source="parameters"/>
    <objectBuilder class="hiiRegionDensityDistribution" name="hiiRegionDensityDistribution_" source="parameters"/>
    <objectBuilder class="hiiRegionEscapeFraction"      name="hiiRegionEscapeFraction_"      source="parameters"/>
    !!]
    nullify(dustExtinctionCurve_)
    if (couplingBirthCloud) then
       !![
       <objectBuilder class="dustExtinctionCurve" name="dustExtinctionCurve_" source="parameters"/>
       !!]
    end if
    self=stellarPopulationSpectraPostprocessorHIIRegionAbsorption(cloudyTableFileName,url,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_,timescaleBirthCloud,dustExtinctionCurve_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="hiiRegionLuminosityFunction_" />
    <objectDestructor name="hiiRegionMassFunction_"       />
    <objectDestructor name="hiiRegionDensityDistribution_"/>
    <objectDestructor name="hiiRegionEscapeFraction_"     />
    !!]
    if (associated(dustExtinctionCurve_)) then
       !![
       <objectDestructor name="dustExtinctionCurve_"/>
       !!]
    end if
    return
  end function hiiRegionAbsorptionConstructorParameters

  function hiiRegionAbsorptionConstructorInternal(cloudyTableFileName,url,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_,timescaleBirthCloud,dustExtinctionCurve_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption` stellar
    population spectra postprocessor class. If ``dustExtinctionCurve_`` is given, absorption by dust within HII regions is
    counted as part of the optical depth of birth clouds with that extinction curve and lifetime ``timescaleBirthCloud`` (see
    the description of this class).
    !!}
    use :: Dust_Extinction_Curves       , only : wavelengthVBand
    use :: Error                        , only : Error_Report
    use :: HII_Region_Cloudy_Tabulations, only : hiiRegionCloudyTableLocate, hiiRegionCloudyContinuumTabulate, hiiRegionCloudyTableHashAxes, hiiRegionCloudyTransmissionV
    use :: ISO_Varying_String           , only : operator(/=)
    implicit none
    type            (stellarPopulationSpectraPostprocessorHIIRegionAbsorption)                                  :: self
    type            (varying_string                                          ), intent(in   )                   :: cloudyTableFileName          , url
    class           (hiiRegionLuminosityFunctionClass                        ), intent(in   ), target           :: hiiRegionLuminosityFunction_
    class           (hiiRegionMassFunctionClass                              ), intent(in   ), target           :: hiiRegionMassFunction_
    class           (hiiRegionDensityDistributionClass                       ), intent(in   ), target           :: hiiRegionDensityDistribution_
    class           (hiiRegionEscapeFractionClass                            ), intent(in   ), target           :: hiiRegionEscapeFraction_
    double precision                                                          , intent(in   )        , optional :: timescaleBirthCloud
    class           (dustExtinctionCurveClass                                ), intent(in   ), target, optional :: dustExtinctionCurve_
    type            (varying_string                                          )                                  :: pathFile
    !![
    <constructorAssign variables="cloudyTableFileName, url, *hiiRegionLuminosityFunction_, *hiiRegionMassFunction_, *hiiRegionDensityDistribution_, *hiiRegionEscapeFraction_, *dustExtinctionCurve_"/>
    !!]

    self%includeTransmission=cloudyTableFileName /= 'none'
    self%couplingBirthCloud =present(dustExtinctionCurve_)
    self%timescaleBirthCloud=1.0d-2
    if (present(timescaleBirthCloud)) self%timescaleBirthCloud=timescaleBirthCloud
    if (self%couplingBirthCloud .and. .not.self%includeTransmission)                                                                &
         & call Error_Report('coupling to birth clouds requires the transmission through HII regions - set [cloudyTableFileName]'// &
         &                   {introspection:location}                                                                               &
         &                  )
    if (self%includeTransmission) then
       ! Locate the tabulation, downloading it if we do not already have it.
       pathFile=hiiRegionCloudyTableLocate(self%cloudyTableFileName,self%url)
       ! Read the transmission, averaged over the population of HII regions.
       call hiiRegionCloudyContinuumTabulate(pathFile,'transmission',.true.,self%hiiRegionLuminosityFunction_,self%hiiRegionMassFunction_,self%hiiRegionDensityDistribution_,self%hiiRegionEscapeFraction_,self%ages,self%metallicities,self%wavelengths,self%alphaToIron,self%transmission)
       ! Limit the transmission to be no greater than unity (Cloudy can return values very slightly in excess of unity).
       self%transmission=min(self%transmission,1.0d0)
       self%hashAxes    =hiiRegionCloudyTableHashAxes(self%ages,self%metallicities,self%wavelengths,self%alphaToIron)
       ! Find the transmission in the V-band, needed for coupling to birth clouds.
       if (self%couplingBirthCloud) then
          self%transmissionV=hiiRegionCloudyTransmissionV(self%wavelengths,self%transmission)
          self%hashAxesV    =hiiRegionCloudyTableHashAxes(self%ages,self%metallicities,[wavelengthVBand],self%alphaToIron)
       else
          self%hashAxesV    =''
       end if
    else
       self   %hashAxes     =''
       self   %hashAxesV    =''
    end if
    return
  end function hiiRegionAbsorptionConstructorInternal

  subroutine hiiRegionAbsorptionDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption` stellar population
    spectra postprocessor class.
    !!}
    implicit none
    type(stellarPopulationSpectraPostprocessorHIIRegionAbsorption), intent(inout) :: self

    !![
    <objectDestructor name="self%hiiRegionLuminosityFunction_" />
    <objectDestructor name="self%hiiRegionMassFunction_"       />
    <objectDestructor name="self%hiiRegionDensityDistribution_"/>
    <objectDestructor name="self%hiiRegionEscapeFraction_"     />
    <objectDestructor name="self%dustExtinctionCurve_"         />
    !!]
    return
  end subroutine hiiRegionAbsorptionDestructor

  double precision function hiiRegionAbsorptionMultiplier(self,wavelength,age,metallicity,redshift,alphaToIron) result(multiplier)
    !!{RST
    Return the fraction of the light at the given ``wavelength`` (in Å) from a population of the given ``age`` (in Gyr),
    ``metallicity`` (by mass), and :math:`[\alpha/\mathrm{Fe}]`, ``alphaToIron`` (zero if not given), which escapes its HII
    regions: the escape fraction shortward of the Lyman limit and, longward of
    it, the escape fraction plus the transmitted fraction of the light which does not escape. With coupling to birth clouds the
    transmitted fraction of populations younger than the lifetime of birth clouds is multiplied by
    :math:`\exp[\tau_\mathrm{HII}(\mathrm{V}) k(\lambda)/k(\mathrm{V})]` (see the description of this class).
    !!}
    use :: HII_Region_Cloudy_Tabulations   , only : hiiRegionCloudyTableInterpolate          , hiiRegionCloudyDepthOpticalV
    use :: Numerical_Constants_Astronomical, only : metallicitySolar
    use :: Numerical_Constants_Atomic      , only : lymanSeriesLimitWavelengthHydrogen_atomic
    implicit none
    class           (stellarPopulationSpectraPostprocessorHIIRegionAbsorption), intent(inout)           :: self
    double precision                                                          , intent(in   )           :: wavelength    , age         , &
         &                                                                                                 metallicity   , redshift
    double precision                                                          , intent(in   ), optional :: alphaToIron
    double precision                                                                                    :: escapeFraction, transmission, &
         &                                                                                                 depthOpticalV
    !$GLC attributes unused :: redshift
    !![
    <optionalArgument name="alphaToIron" defaultsTo="0.0d0" />
    !!]

    escapeFraction=self%hiiRegionEscapeFraction_%escapeFraction(age)
    if (wavelength < lymanSeriesLimitWavelengthHydrogen_atomic) then
       multiplier=escapeFraction
    else if (.not.self%includeTransmission .or. escapeFraction >= 1.0d0) then
       multiplier=1.0d0
    else
       transmission    =hiiRegionCloudyTableInterpolate(self%hashAxes ,self%ages,self%metallicities,self%wavelengths,self%alphaToIron,self%transmission ,age,metallicity/metallicitySolar,wavelength,alphaToIron_)
       if (self%couplingBirthCloud .and. age < self%timescaleBirthCloud) then
          depthOpticalV=hiiRegionCloudyDepthOpticalV   (self%hashAxesV,self%ages,self%metallicities                 ,self%alphaToIron,self%transmissionV,age,metallicity/metallicitySolar           ,alphaToIron_)
          transmission =+transmission                                                   &
               &        *exp(                                                           &
               &             +depthOpticalV                                             &
               &             *self%dustExtinctionCurve_%attenuationRelative(wavelength) &
               &            )
       end if
       multiplier  =+       escapeFraction               &
            &       +(1.0d0-escapeFraction)*transmission
    end if
    return
  end function hiiRegionAbsorptionMultiplier

  logical function hiiRegionAbsorptionIsRedshiftDependent(self) result(isRedshiftDependent)
    !!{RST
    Return false: absorption within HII regions does not depend on the redshift of the source.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorHIIRegionAbsorption), intent(inout) :: self
    !$GLC attributes unused :: self

    isRedshiftDependent=.false.
    return
  end function hiiRegionAbsorptionIsRedshiftDependent

  logical function hiiRegionAbsorptionIsMetallicityDependent(self) result(isMetallicityDependent)
    !!{RST
    Return true if the transmission through HII regions (which depends on metallicity) is included.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorHIIRegionAbsorption), intent(inout) :: self

    isMetallicityDependent=self%includeTransmission
    return
  end function hiiRegionAbsorptionIsMetallicityDependent

  logical function hiiRegionAbsorptionIsAlphaToIronDependent(self) result(isAlphaToIronDependent)
    !!{RST
    Return true if the transmission through HII regions is included, and is tabulated in :math:`[\alpha/\mathrm{Fe}]`.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorHIIRegionAbsorption), intent(inout) :: self

    isAlphaToIronDependent=.false.
    if (self%includeTransmission) isAlphaToIronDependent=size(self%alphaToIron) > 1
    return
  end function hiiRegionAbsorptionIsAlphaToIronDependent

  logical function hiiRegionAbsorptionAgeWindowIsSharp(self) result(ageWindowIsSharp)
    !!{RST
    Return true. The multiplier depends on age, but as a factor applied at every age rather than as a window which
    tapers: it suppresses no age entirely, and so differencing two chains which both include it isolates a range of
    ages exactly. Differencing is not exact if only one of the chains includes it---see the description of this class.
    !!}
    implicit none
    class(stellarPopulationSpectraPostprocessorHIIRegionAbsorption), intent(inout) :: self
    !$GLC attributes unused :: self

    ageWindowIsSharp=.true.
    return
  end function hiiRegionAbsorptionAgeWindowIsSharp

  function hiiRegionAbsorptionHIIRegionDustCoupling(self,timescale,descriptorExtinctionCurve) result(coupling)
    !!{RST
    Return how absorption by dust within HII regions is accounted for: not at all if the transmission is not included, as part
    of the optical depth of birth clouds if coupled to them, and otherwise in addition to any attenuation by birth clouds.
    !!}
    use :: Dust_Attenuation_Descriptors, only : enumerationHiiRegionDustCouplingType, hiiRegionDustCouplingNone, hiiRegionDustCouplingUncoupled, &
         &                                      hiiRegionDustCouplingCoupled
    use :: ISO_Varying_String          , only : assignment(=)
    implicit none
    type            (enumerationHiiRegionDustCouplingType                    )                :: coupling
    class           (stellarPopulationSpectraPostprocessorHIIRegionAbsorption), intent(inout) :: self
    double precision                                                          , intent(  out) :: timescale
    type            (varying_string                                          ), intent(  out) :: descriptorExtinctionCurve

    timescale                =0.0d0
    descriptorExtinctionCurve=''
    if      (.not.self%includeTransmission) then
       coupling                 =hiiRegionDustCouplingNone
    else if (     self%couplingBirthCloud ) then
       coupling                 =hiiRegionDustCouplingCoupled
       timescale                =self                     %timescaleBirthCloud
       descriptorExtinctionCurve=self%dustExtinctionCurve_%hashedDescriptor  ()
    else
       coupling                 =hiiRegionDustCouplingUncoupled
    end if
    return
  end function hiiRegionAbsorptionHIIRegionDustCoupling
