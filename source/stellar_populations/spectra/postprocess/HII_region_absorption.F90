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
   is taken to be unity, so only hydrogen-ionizing light is removed.

   The light which does not escape is absorbed and re-emitted as nebular emission:
   :galacticus-class:`nodePropertyExtractorLuminosityEmissionLine` and :galacticus-class:`nodePropertyExtractorSEDNebular`
   weight their emission by exactly the fraction :math:`1-f_\mathrm{esc}(t)`. Applying this postprocessor to the stellar
   spectrum, with the same escape fraction (and HII region distributions and tabulation), therefore avoids counting that energy
   twice---once in the stellar continuum and again in the nebular emission---and in particular keeps it out of the light
   available to heat dust outside of the HII regions. Defining ``[hiiRegionEscapeFraction]``, and the other ``hiiRegion*``
   classes, at the top level of the parameter file ensures that all use the same objects.

   The transmission includes absorption by dust *within* the HII region. Any birth cloud attenuation applied to the same light
   (e.g. by :galacticus-class:`nodePropertyExtractorDustAttenuation`) should therefore describe only the dust outside of the HII
   region, or that dust will be counted twice. Reducing the birth cloud optical depth by that of the HII region is not yet done
   automatically.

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
     class           (hiiRegionLuminosityFunctionClass ), pointer                       :: hiiRegionLuminosityFunction_  => null()
     class           (hiiRegionMassFunctionClass       ), pointer                       :: hiiRegionMassFunction_        => null()
     class           (hiiRegionDensityDistributionClass), pointer                       :: hiiRegionDensityDistribution_ => null()
     class           (hiiRegionEscapeFractionClass     ), pointer                       :: hiiRegionEscapeFraction_      => null()
     type            (varying_string                   )                                :: cloudyTableFileName                    , url
     logical                                                                            :: includeTransmission
     double precision                                   , allocatable, dimension(:    ) :: ages                                   , metallicities, &
          &                                                                                wavelengths
     double precision                                   , allocatable, dimension(:,:,:) :: transmission
     ! A hash of the tabulated ages, metallicities, and wavelengths, used to determine if interpolators built for these axes can
     ! be reused (see the `HII_Region_Cloudy_Tabulations` module).
     character       (len=32                           )                                :: hashAxes
   contains
     final     ::                           hiiRegionAbsorptionDestructor
     procedure :: multiplier             => hiiRegionAbsorptionMultiplier
     procedure :: isRedshiftDependent    => hiiRegionAbsorptionIsRedshiftDependent
     procedure :: isMetallicityDependent => hiiRegionAbsorptionIsMetallicityDependent
     procedure :: ageWindowIsSharp       => hiiRegionAbsorptionAgeWindowIsSharp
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
    type (stellarPopulationSpectraPostprocessorHIIRegionAbsorption)                :: self
    type (inputParameters                                         ), intent(inout) :: parameters
    class(hiiRegionLuminosityFunctionClass                        ), pointer       :: hiiRegionLuminosityFunction_
    class(hiiRegionMassFunctionClass                              ), pointer       :: hiiRegionMassFunction_
    class(hiiRegionDensityDistributionClass                       ), pointer       :: hiiRegionDensityDistribution_
    class(hiiRegionEscapeFractionClass                            ), pointer       :: hiiRegionEscapeFraction_
    type (varying_string                                          )                :: cloudyTableFileName          , url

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
    <objectBuilder class="hiiRegionLuminosityFunction"  name="hiiRegionLuminosityFunction_"  source="parameters"/>
    <objectBuilder class="hiiRegionMassFunction"        name="hiiRegionMassFunction_"        source="parameters"/>
    <objectBuilder class="hiiRegionDensityDistribution" name="hiiRegionDensityDistribution_" source="parameters"/>
    <objectBuilder class="hiiRegionEscapeFraction"      name="hiiRegionEscapeFraction_"      source="parameters"/>
    !!]
    self=stellarPopulationSpectraPostprocessorHIIRegionAbsorption(cloudyTableFileName,url,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="hiiRegionLuminosityFunction_" />
    <objectDestructor name="hiiRegionMassFunction_"       />
    <objectDestructor name="hiiRegionDensityDistribution_"/>
    <objectDestructor name="hiiRegionEscapeFraction_"     />
    !!]
    return
  end function hiiRegionAbsorptionConstructorParameters

  function hiiRegionAbsorptionConstructorInternal(cloudyTableFileName,url,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption` stellar
    population spectra postprocessor class.
    !!}
    use :: HII_Region_Cloudy_Tabulations, only : hiiRegionCloudyTableLocate, hiiRegionCloudyContinuumTabulate, hiiRegionCloudyTableHashAxes
    use :: ISO_Varying_String           , only : operator(/=)
    implicit none
    type (stellarPopulationSpectraPostprocessorHIIRegionAbsorption)                        :: self
    type (varying_string                                          ), intent(in   )         :: cloudyTableFileName          , url
    class(hiiRegionLuminosityFunctionClass                        ), intent(in   ), target :: hiiRegionLuminosityFunction_
    class(hiiRegionMassFunctionClass                              ), intent(in   ), target :: hiiRegionMassFunction_
    class(hiiRegionDensityDistributionClass                       ), intent(in   ), target :: hiiRegionDensityDistribution_
    class(hiiRegionEscapeFractionClass                            ), intent(in   ), target :: hiiRegionEscapeFraction_
    type (varying_string                                          )                        :: pathFile
    !![
    <constructorAssign variables="cloudyTableFileName, url, *hiiRegionLuminosityFunction_, *hiiRegionMassFunction_, *hiiRegionDensityDistribution_, *hiiRegionEscapeFraction_"/>
    !!]

    self%includeTransmission=cloudyTableFileName /= 'none'
    if (self%includeTransmission) then
       ! Locate the tabulation, downloading it if we do not already have it.
       pathFile=hiiRegionCloudyTableLocate(self%cloudyTableFileName,self%url)
       ! Read the transmission, averaged over the population of HII regions.
       call hiiRegionCloudyContinuumTabulate(pathFile,'transmission',.true.,self%hiiRegionLuminosityFunction_,self%hiiRegionMassFunction_,self%hiiRegionDensityDistribution_,self%hiiRegionEscapeFraction_,self%ages,self%metallicities,self%wavelengths,self%transmission)
       ! Limit the transmission to be no greater than unity (Cloudy can return values very slightly in excess of unity).
       self%transmission=min(self%transmission,1.0d0)
       self%hashAxes    =hiiRegionCloudyTableHashAxes(self%ages,self%metallicities,self%wavelengths)
    else
       self%hashAxes    =''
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
    !!]
    return
  end subroutine hiiRegionAbsorptionDestructor

  double precision function hiiRegionAbsorptionMultiplier(self,wavelength,age,metallicity,redshift) result(multiplier)
    !!{RST
    Return the fraction of the light at the given ``wavelength`` (in Å) from a population of the given ``age`` (in Gyr) and
    ``metallicity`` (by mass) which escapes its HII regions: the escape fraction shortward of the Lyman limit and, longward of
    it, the escape fraction plus the transmitted fraction of the light which does not escape.
    !!}
    use :: HII_Region_Cloudy_Tabulations   , only : hiiRegionCloudyTableInterpolate
    use :: Numerical_Constants_Astronomical, only : metallicitySolar
    use :: Numerical_Constants_Atomic      , only : lymanSeriesLimitWavelengthHydrogen_atomic
    implicit none
    class           (stellarPopulationSpectraPostprocessorHIIRegionAbsorption), intent(inout) :: self
    double precision                                                          , intent(in   ) :: wavelength    , age         , &
         &                                                                                       metallicity   , redshift
    double precision                                                                          :: escapeFraction, transmission
    !$GLC attributes unused :: redshift

    escapeFraction=self%hiiRegionEscapeFraction_%escapeFraction(age)
    if (wavelength < lymanSeriesLimitWavelengthHydrogen_atomic) then
       multiplier=escapeFraction
    else if (.not.self%includeTransmission .or. escapeFraction >= 1.0d0) then
       multiplier=1.0d0
    else
       transmission=hiiRegionCloudyTableInterpolate(self%hashAxes,self%ages,self%metallicities,self%wavelengths,self%transmission,age,metallicity/metallicitySolar,wavelength)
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
