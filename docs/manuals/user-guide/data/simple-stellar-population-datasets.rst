Simple Stellar Population Datasets
==================================

This page provides links to several datasets containing tabulations of stellar population spectra as a function of age and metallicity (and, for some, of :math:`[\alpha/\mathrm{Fe}]`). All files are in the preferred format used by Galacticus, and have been derived from a variety of published sources.

Bruzual & Charlot (2003)
------------------------

Models from `Bruzual & Charlot (2003; MNRAS; 344; 1000) <http://adsabs.harvard.edu/abs/2003MNRAS.344.1000B>`_. Data was downloaded from `http://www.bruzual.org/bc03/Original_version_2003/ <http://www.bruzual.org/bc03/Original_version_2003/>`_.

`Download from Zenodo <https://doi.org/10.5281/zenodo.6338452>`__

* ``SSP_Spectra_BC2003_lowResolution_imfChabrier.hdf5``: Low-resolution, `Chabrier <http://adsabs.harvard.edu/abs/2001ApJ...554.1274C>`_ IMF;
* ``SSP_Spectra_BC2003_lowResolution_imfSalpeter.hdf5``: Low-resolution, `Salpeter <http://adsabs.harvard.edu/abs/1955ApJ...121..161S>`_ IMF;
* ``SSP_Spectra_BC2003_highResolution_imfChabrier.hdf5``: High-resolution, `Chabrier <http://adsabs.harvard.edu/abs/2001ApJ...554.1274C>`_ IMF;
* ``SSP_Spectra_BC2003_highResolution_imfSalpeter.hdf5``: High-resolution, `Salpeter <http://adsabs.harvard.edu/abs/1955ApJ...121..161S>`_ IMF;

BPASS
-----

v2.0.0
~~~~~~

The BPASS models of `Eldridge & Stanway (2012, MNRAS, 419, 479) <http://adsabs.harvard.edu/abs/2012MNRAS.419..479E>`_; `Eldridge, Langer & Tout (2011, MNRAS, 414, 3501) <http://adsabs.harvard.edu/abs/2011MNRAS.414.3501E>`_; `Eldridge & Stanway (2009, MNRAS, 400, 1019) <http://adsabs.harvard.edu/abs/2009MNRAS.400.1019E>`_; `Eldridge, Izzard & Tout (2008, MNRAS, 384, 1109) <http://adsabs.harvard.edu/abs/2008MNRAS.384.1109E>`_. Data was downloaded from the now defunct Google drive link ``https://drive.google.com/open?id=0B7vqPPPgOdtIfjUtb3RsV2JUOTFFX29WV1FZNURPMHAxTEtZQjhJOGtyNXZUTTNVSzFZazQ``.

`Download from Zenodo <https://doi.org/10.5281/zenodo.6338458>`__

* ``SSP_Spectra_BPASS_binary.hdf5``

  + Canonical BPASS IMF
  + Includes binary stars
  + Uses v2.0 of BPASS

* ``SSP_Spectra_BPASS_single.hdf5``

  + Canonical BPASS IMF
  + Does not include binary stars
  + Use v2.0 of BPASS

v2.2.1
~~~~~~

The BPASS models of `Eldridge, Stanway et al. (2017) <https://ui.adsabs.harvard.edu/abs/2017PASA...34...58E>`_ and `Stanway & Eldridge et al. (2018) <https://ui.adsabs.harvard.edu/abs/2018MNRAS.479...75S>`_. Data was downloaded from `https://drive.google.com/drive/folders/1BS2w9hpdaJeul6-YtZum--F4gxWIPYXl?usp=sharing <https://drive.google.com/drive/folders/1BS2w9hpdaJeul6-YtZum--F4gxWIPYXl?usp=sharing>`_.

`Download from Zenodo <https://doi.org/10.5281/zenodo.6338460>`__

* ``SSP_Spectra_BPASSv2.2.1_bin-imf100_100.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.00 from 0.5M\ :sub:`☉`\  to 100M\ :sub:`☉`\ )
  + Includes binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_bin-imf100_300.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.00 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Includes binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_bin-imf135_100.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 100M\ :sub:`☉`\ )
  + Includes binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_bin-imf135_300.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Includes binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_bin-imf135all_100.hdf5``

  + Power law IMF (α=-2.35 from 0.1M\ :sub:`☉`\  to 100M\ :sub:`☉`\ )
  + Includes binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_bin-imf170_100.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.70 from 0.5M\ :sub:`☉`\  to 100M\ :sub:`☉`\ )
  + Includes binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_bin-imf170_300.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.70 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Includes binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_bin-imf_chab100.hdf5``

  + Chabrier IMF (α=-2.00; maximum mass 100M\ :sub:`☉`\ )
  + Includes binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_bin-imf_chab300.hdf5``

  + Chabrier IMF (α=-2.00; maximum mass 300M\ :sub:`☉`\ )
  + Includes binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_sin-imf100_100.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.00 from 0.5M\ :sub:`☉`\  to 100M\ :sub:`☉`\ )
  + Does not include binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_sin-imf100_300.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.00 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Does not include binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_sin-imf135_100.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 100M\ :sub:`☉`\ )
  + Does not include binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_sin-imf135_300.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Does not include binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_sin-imf135all_100.hdf5``

  + Power law IMF (α=-2.35 from 0.1M\ :sub:`☉`\  to 100M\ :sub:`☉`\ )
  + Does not include binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_sin-imf170_100.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.70 from 0.5M\ :sub:`☉`\  to 100M\ :sub:`☉`\ )
  + Does not include binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_sin-imf170_300.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.70 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Does not include binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_sin-imf_chab100.hdf5``

  + Chabrier IMF (α=-2.00; maximum mass 100M\ :sub:`☉`\ )
  + Does not include binary stars
  + Uses v2.2.1 of BPASS

* ``SSP_Spectra_BPASSv2.2.1_sin-imf_chab300.hdf5``

  + Chabrier IMF (α=-2.00; maximum mass 300M\ :sub:`☉`\ )
  + Does not include binary stars
  + Uses v2.2.1 of BPASS

v2.3
~~~~

The BPASS models of `Eldridge, Stanway et al. (2017) <https://ui.adsabs.harvard.edu/abs/2017PASA...34...58E>`_, `Stanway & Eldridge et al. (2018) <https://ui.adsabs.harvard.edu/abs/2018MNRAS.479...75S>`_ and `Byrne et al. (2022, MNRAS, 512, 5329) <https://ui.adsabs.harvard.edu/abs/2022MNRAS.512.5329B/abstract>`_. Data was downloaded from `here <https://livewarwickac-my.sharepoint.com/:f:/g/personal/phsjaq_live_warwick_ac_uk/EljEErGiiqdMhfY7LVJqUnUBrX2f_rXh89I4lPxvc7LKnQ?e=l9qt5p>`_.

`Download from Zenodo <https://doi.org/10.5281/zenodo.6383329>`__

* ``SSP_Spectra_BPASSv2.3_sin-imf135_300-alpha-02.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Does not include binary stars
  + α-element enhancement of Δlog\ :sub:`10`\ (α/Fe)=-0.2
  + Uses v2.3 of BPASS

* ``SSP_Spectra_BPASSv2.3_sin-imf135_300-alpha+00.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Does not include binary stars
  + α-element enhancement of Δlog\ :sub:`10`\ (α/Fe)=+0.0
  + Uses v2.3 of BPASS

* ``SSP_Spectra_BPASSv2.3_sin-imf135_300-alpha+02.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Does not include binary stars
  + α-element enhancement of Δlog\ :sub:`10`\ (α/Fe)=+0.2
  + Uses v2.3 of BPASS

* ``SSP_Spectra_BPASSv2.3_sin-imf135_300-alpha+04.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Does not include binary stars
  + α-element enhancement of Δlog\ :sub:`10`\ (α/Fe)=+0.4
  + Uses v2.3 of BPASS

* ``SSP_Spectra_BPASSv2.3_sin-imf135_300-alpha+06.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Does not include binary stars
  + α-element enhancement of Δlog\ :sub:`10`\ (α/Fe)=+0.6
  + Uses v2.3 of BPASS

* ``SSP_Spectra_BPASSv2.3_bin-imf135_300-alpha-02.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Includes binary stars
  + α-element enhancement of Δlog\ :sub:`10`\ (α/Fe)=-0.2
  + Uses v2.3 of BPASS

* ``SSP_Spectra_BPASSv2.3_bin-imf135_300-alpha+00.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Includes binary stars
  + α-element enhancement of Δlog\ :sub:`10`\ (α/Fe)=+0.0
  + Uses v2.3 of BPASS

* ``SSP_Spectra_BPASSv2.3_bin-imf135_300-alpha+02.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Includes binary stars
  + α-element enhancement of Δlog\ :sub:`10`\ (α/Fe)=+0.2
  + Uses v2.3 of BPASS

* ``SSP_Spectra_BPASSv2.3_bin-imf135_300-alpha+04.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Includes binary stars
  + α-element enhancement of Δlog\ :sub:`10`\ (α/Fe)=+0.4
  + Uses v2.3 of BPASS

* ``SSP_Spectra_BPASSv2.3_bin-imf135_300-alpha+06.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Includes binary stars
  + α-element enhancement of Δlog\ :sub:`10`\ (α/Fe)=+0.6
  + Uses v2.3 of BPASS

Tabulated in [α/Fe]
^^^^^^^^^^^^^^^^^^^

The same spectra, with the five :math:`[\alpha/\mathrm{Fe}]` values of each IMF and binary choice merged into one file, in which the spectra are tabulated as a function of :math:`[\alpha/\mathrm{Fe}]` as well as of age and metallicity. Galacticus interpolates these spectra in the :math:`[\alpha/\mathrm{Fe}]` of each stellar population, found from its abundances. The axis is defined as :math:`[\alpha/\mathrm{Fe}]=\log_{10}(\sum M_\alpha/M_\mathrm{Fe})-\log_{10}(\sum M_\alpha/M_\mathrm{Fe})_\mathrm{ref}`, with abundances by mass, summed over the α elements of the C3K atmospheres used by BPASS v2.3 (O, Ne, Mg, Si, S, Ar, Ca, Ti), relative to the photospheric abundances of `Asplund et al. (2009, ARA&A, 47, 481) <https://ui.adsabs.harvard.edu/abs/2009ARA%26A..47..481A>`_. The files were made with ``scripts/ssps/mergeAlphaToIronSSPs.py``.

`Download from Zenodo <https://doi.org/10.5281/zenodo.25298592>`__

* ``SSP_Spectra_BPASSv2.3_bin-imf135_300-alphaToIron.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Includes binary stars
  + Tabulated at :math:`[\alpha/\mathrm{Fe}]=-0.2`, +0.0, +0.2, +0.4 and +0.6
  + Uses v2.3 of BPASS

* ``SSP_Spectra_BPASSv2.3_sin-imf135_300-alphaToIron.hdf5``

  + Broken power law IMF (α=-1.30 from 0.1M\ :sub:`☉`\ -0.5M\ :sub:`☉`\ , α=-2.35 from 0.5M\ :sub:`☉`\  to 300M\ :sub:`☉`\ )
  + Does not include binary stars
  + Tabulated at :math:`[\alpha/\mathrm{Fe}]=-0.2`, +0.0, +0.2, +0.4 and +0.6
  + Uses v2.3 of BPASS

Conroy et al. (2010)
--------------------

Models from `Conroy & Gunn (2010; ascl:1010.043) <http://adsabs.harvard.edu/abs/2010ascl.soft10043C>`_.

`Download from Zenodo <https://doi.org/10.5281/zenodo.6338461>`__

* ``SSP_Spectra_Conroy-et-al_v2.5_imfChabrier.hdf5``

  + Computed with v2.5 of FSPS
  + `Chabrier IMF <http://adsabs.harvard.edu/abs/2001ApJ...554.1274C>`_

* ``SSP_Spectra_Conroy-et-al_v2.5_imfKroupa.hdf5``

  + Computed with v2.5 of FSPS
  + `Kroupa IMF <http://adsabs.harvard.edu/abs/2001MNRAS.322..231K>`_

* ``SSP_Spectra_Conroy-et-al_v2.5_imfSalpeter.hdf5``

  + Computed with v2.5 of FSPS
  + `Salpeter IMF <http://adsabs.harvard.edu/abs/1955ApJ...121..161S>`_

* ``SSP_Conroy-et-al_v3.2_imfChabrier.hdf5``

  + Computed with v3.2 of FSPS
  + `Chabrier IMF <http://adsabs.harvard.edu/abs/2001ApJ...554.1274C>`_

Maraston
--------

Models from `Maraston (2005, MNRAS, 362, 799) <http://adsabs.harvard.edu/abs/2005MNRAS.362..799M>`_; `Maraston (1998, MNRAS, 300, 872) <http://adsabs.harvard.edu/abs/1998MNRAS.300..872M>`_. Data downloaded from http://www.icg.port.ac.uk/~maraston/Claudia's_Stellar_Population_Model.html (now available from `http://web.archive.org/web/20220121155147/http://www.icg.port.ac.uk/~maraston/Claudia's_Stellar_Population_Model.html <http://web.archive.org/web/20220121155147/http://www.icg.port.ac.uk/~maraston/Claudia's_Stellar_Population_Model.html>`_).

`Download from Zenodo <https://doi.org/10.5281/zenodo.6338464>`__

* ``SSP_Spectra_Maraston_hbMorphologyRed_imfKroupa.hdf5``

  + `Kroupa IMF <http://adsabs.harvard.edu/abs/2001MNRAS.322..231K>`_
  + "Red" horizontal branch morphology

* ``SSP_Spectra_Maraston_hbMorphologyRed_imfSalpeter.hdf5``

  + `Salpeter IMF <http://adsabs.harvard.edu/abs/1955ApJ...121..161S>`_
  + "Red" horizontal branch morphology

* ``SSP_Spectra_Maraston_hbMorphologyBlue_imfKroupa.hdf5``

  + `Kroupa IMF <http://adsabs.harvard.edu/abs/2001MNRAS.322..231K>`_
  + "Blue" horizontal branch morphology

* ``SSP_Spectra_Maraston_hbMorphologyBlue_imfSalpeter.hdf5``

  + `Salpeter IMF <http://adsabs.harvard.edu/abs/1955ApJ...121..161S>`_
  + "Blue" horizontal branch morphology

Venkatesan
----------

Models from `Venkatesan et al. (2003; ApJ; 584; 621) <http://adsabs.harvard.edu/abs/2003ApJ...584..621V>`_.

`Download from Zenodo <https://doi.org/10.5281/zenodo.6338389>`__

* ``SSP_Spectra_Venkatesan_PopIII_m10:140.hdf5``

  + `Salpeter IMF <http://adsabs.harvard.edu/abs/1955ApJ...121..161S>`_ from 10-140M\ :sub:`☉`\

* ``SSP_Spectra_Venkatesan_PopIII_m1:100.hdf5``

  + `Salpeter IMF <http://adsabs.harvard.edu/abs/1955ApJ...121..161S>`_ from 1-100M\ :sub:`☉`\
