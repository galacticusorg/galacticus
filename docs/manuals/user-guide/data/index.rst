Datasets
========

Some additional datasets, which are too large to be stored as part of the Galacticus repository on GitHub, are made available
through Zenodo, in the `Galacticus Datasets <https://zenodo.org/communities/galacticus>`_ community. Galacticus downloads
most of these automatically when they are needed.

Stellar population spectra
--------------------------

Tabulations of simple stellar population spectra as a function of age and metallicity (and, for some, of
:math:`[\alpha/\mathrm{Fe}]`), derived from a variety of published sources. See :doc:`simple-stellar-population-datasets`.

Dust
----

Tabulations of dust attenuation in galaxies, from radiative transfer models. See :doc:`dust-compendium-datasets`.

AGN dusty torus models
----------------------

* `CLUMPY <https://doi.org/10.5281/zenodo.23420867>`__: the CLUMPY clumpy torus models of :cite:t:`nenkova_agn_2008-1` and
  :cite:t:`nenkova_agn_2008` (version 201410, :math:`\tau_\mathrm{V}`-averaged), averaged over orientation. Used by the
  :galacticus-class:`dustEmissionSpectrumAGNTorusCLUMPY` class.
* `SKIRTOR <https://doi.org/10.5281/zenodo.23424967>`__: the SKIRTOR two-phase torus models of :cite:t:`stalevski_3d_2012`
  and :cite:t:`stalevski_dust_2016` (version 2016-7-18). Used by the :galacticus-class:`dustEmissionSpectrumAGNTorusSKIRTOR`
  and :galacticus-class:`dustAttenuationAGNTorusSKIRTOR` classes.

These models are redistributed with the permission of their authors.

HII region models
-----------------

* `Cloudy 25 HII region models <https://doi.org/10.5281/zenodo.25021731>`__: photoionization models of HII regions,
  computed with Cloudy (version 25.00) for the :cite:t:`bruzual_stellar_2003` simple stellar populations with a Chabrier
  initial mass function. They tabulate emission line luminosities, the nebular continuum, and the fraction of starlight
  transmitted through the HII region. Used by the :galacticus-class:`nodePropertyExtractorSEDNebular` and
  :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption` classes.

SDSS survey geometry
--------------------

Copies of files defining the footprint of the Sloan Digital Sky Survey, whose original sources are no longer available:

* `SDSS DR7.2 large-scale structure random catalog <https://doi.org/10.5281/zenodo.10257229>`__: random points in the
  footprint of the NYU-VAGC, originally created by Michael Blanton. Used by the
  :galacticus-class:`surveyGeometryLiWhite2009SDSS` class.
* `SDSS DR7 survey mask polygon file <https://doi.org/10.5281/zenodo.10998446>`__: the survey mask, as a polygon file for
  the Mangle software, originally created by Molly Swanson. Used by the :galacticus-class:`surveyGeometryBernardi2013SDSS`
  class.

.. toctree::
   :maxdepth: 1

   merger-tree-file-format
   simple-stellar-population-datasets
   dust-compendium-datasets
