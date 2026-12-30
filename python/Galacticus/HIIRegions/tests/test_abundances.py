"""Tests for the gas-phase abundances used in Cloudy models of HII regions.

These check that an [α/Fe] adjustment (as used for tables with an [α/Fe] axis; see
https://github.com/galacticusorg/galacticus/issues/1571) does what the table convention requires: total metallicity is
conserved, [α/Fe] changes by exactly the requested amount, the α elements move together relative to the other metals, C and
N fall with Fe, He is unchanged, and [α/Fe] = 0 reproduces the abundances found without the adjustment. They also check the
metallicity of the reference pattern, which is needed to put the gas at the absolute metallicity of the stars.

Andrew Benson, Claude (17-December-2026)
"""

import numpy as np
import pytest

from Galacticus.HIIRegions.abundances import (
    abundancesReferenceGutkin2016,
    addAtomicData,
    adjustAbundances,
    alphaElements,
    alphaToIronReference,
    metallicityMassFraction,
    ratioAlphaToIron,
)

# Standard atomic weights. The tests need only plausible values, so that they do not depend on the datasets repository.
ATOMIC_MASSES = {
    "H" :  1.008, "He":  4.0026, "Li":  6.94 , "Be":  9.0122, "B" : 10.81 , "C" : 12.011, "N" : 14.007, "O" : 15.999,
    "F" : 18.998, "Ne": 20.180 , "Na": 22.990, "Mg": 24.305 , "Al": 26.982, "Si": 28.085, "P" : 30.974, "S" : 32.06 ,
    "Cl": 35.45 , "Ar": 39.948 , "K" : 39.098, "Ca": 40.078 , "Sc": 44.956, "Ti": 47.867, "V" : 50.942, "Cr": 51.996,
    "Mn": 54.938, "Fe": 55.845 , "Co": 58.933, "Ni": 58.693 , "Cu": 63.546, "Zn": 65.38
}

DUST_TO_METALS = 0.4


@pytest.fixture
def reference():
    abundances = abundancesReferenceGutkin2016()
    for element in abundances:
        abundances[element]['atomicMass'] = ATOMIC_MASSES[element]
        abundances[element]['name'      ] = element
    return abundances


def massFractions(abundances):
    masses = {element: abundances[element]['abundanceByMass'] for element in abundances}
    total  = sum(masses.values())
    return {element: mass/total for element, mass in masses.items()}


def metallicityOf(abundances):
    fractions = massFractions(abundances)
    return sum(fraction for element, fraction in fractions.items() if abundances[element]['atomicNumber'] > 2)


@pytest.mark.parametrize("metallicity", [0.01, 0.3, 1.0, 2.0])
def test_zero_reproduces_unadjusted(reference, metallicity):
    boostDefault, abundancesDefault = adjustAbundances(reference, metallicity, DUST_TO_METALS, abundanceAdjust=["S:0.2"])
    boostZero   , abundancesZero    = adjustAbundances(reference, metallicity, DUST_TO_METALS, abundanceAdjust=["S:0.2"], alphaToIron=0.0)
    assert boostZero == boostDefault
    for element in reference:
        assert abundancesZero[element]['logAbundanceByNumber'] == abundancesDefault[element]['logAbundanceByNumber']
        assert abundancesZero[element]['undepletedFraction'  ] == abundancesDefault[element]['undepletedFraction'  ]


@pytest.mark.parametrize("metallicity", [0.01, 0.3, 1.0, 2.0])
@pytest.mark.parametrize("alphaToIron", [-0.2, 0.2, 0.6])
def test_alpha_shift(reference, metallicity, alphaToIron):
    _          , abundancesZero = adjustAbundances(reference, metallicity, DUST_TO_METALS)
    boostAlpha , abundancesAlpha = adjustAbundances(reference, metallicity, DUST_TO_METALS, alphaToIron=alphaToIron)
    boostZero  , _               = adjustAbundances(reference, metallicity, DUST_TO_METALS)
    # Total metallicity is conserved (and so is the dust-to-metals boost, which depends only on it).
    assert metallicityOf(abundancesAlpha) == pytest.approx(metallicityOf(abundancesZero), rel=1.0e-12)
    assert boostAlpha                     == pytest.approx(boostZero                    , abs=1.0e-12)
    # [α/Fe] changes by exactly the requested amount.
    assert ratioAlphaToIron(abundancesAlpha, alphaToIronReference(abundancesZero)) == pytest.approx(alphaToIron, abs=1.0e-12)
    # Every α element moves by the same amount relative to every other metal; the other metals keep their relative abundances
    # (so that C and N fall with Fe); He (which depends on the total metallicity only) and H are unchanged.
    shift = {element: abundancesAlpha[element]['logAbundanceByNumber']-abundancesZero[element]['logAbundanceByNumber'] for element in reference}
    for element in reference:
        if reference[element]['atomicNumber'] <= 2:
            assert shift[element] == pytest.approx(0.0, abs=1.0e-12)
        elif element in alphaElements:
            assert shift[element]-shift['Fe'] == pytest.approx(alphaToIron, abs=1.0e-12)
        else:
            assert shift[element]-shift['Fe'] == pytest.approx(0.0        , abs=1.0e-12)
    # Depletion is unchanged.
    for element in reference:
        assert abundancesAlpha[element]['undepletedFraction'] == abundancesZero[element]['undepletedFraction']


def test_alpha_shift_matches_abundance_adjust_alpha(reference):
    # `abundanceAdjustAlpha` and `alphaToIron` are the same adjustment.
    _, abundancesAdjust = adjustAbundances(reference, 0.5, DUST_TO_METALS, abundanceAdjustAlpha=0.3)
    _, abundancesAlpha  = adjustAbundances(reference, 0.5, DUST_TO_METALS, alphaToIron         =0.3)
    for element in reference:
        assert abundancesAlpha[element]['logAbundanceByNumber'] == abundancesAdjust[element]['logAbundanceByNumber']


def test_alpha_shift_with_abundance_adjust_alpha_is_an_error(reference):
    with pytest.raises(ValueError):
        adjustAbundances(reference, 1.0, DUST_TO_METALS, abundanceAdjustAlpha=0.2, alphaToIron=0.2)


def test_bad_abundance_adjustment_is_an_error(reference):
    with pytest.raises(ValueError):
        adjustAbundances(reference, 1.0, DUST_TO_METALS, abundanceAdjust=["S=0.2"])


def test_reference_is_metallicity_independent(reference):
    # The zero point of [α/Fe] is the same at all metallicities, since C and N (which vary with O/H) are not α elements.
    _, abundancesLow  = adjustAbundances(reference, 0.01, DUST_TO_METALS)
    _, abundancesHigh = adjustAbundances(reference, 2.00, DUST_TO_METALS)
    assert ratioAlphaToIron(abundancesHigh, alphaToIronReference(abundancesLow)) == pytest.approx(0.0, abs=1.0e-12)


def test_add_atomic_data(tmp_path):
    fileName = tmp_path/"Atomic_Data.xml"
    fileName.write_text(
        "<atomicData>\n"
        "  <element><name>Hydrogen</name><shortLabel>H</shortLabel><atomicMass>1.008</atomicMass></element>\n"
        "  <element><name>Sulfur</name><shortLabel>S</shortLabel><atomicMass>32.06</atomicMass></element>\n"
        "  <element><name>Uranium</name><shortLabel>U</shortLabel><atomicMass>238.03</atomicMass></element>\n"
        "</atomicData>\n"
    )
    abundances = abundancesReferenceGutkin2016()
    addAtomicData(abundances, str(fileName))
    assert abundances['H']['atomicMass'] == 1.008
    assert abundances['H']['name'      ] == "Hydrogen"
    # Cloudy uses the British spelling.
    assert abundances['S']['name'      ] == "Sulphur"
    assert 'U' not in abundances


def test_metallicity_of_reference(reference):
    # The reference pattern of Gutkin, Charlot & Bruzual (2016), as encoded here, has a metallicity of 0.01508 (Gutkin et al.
    # quote 0.01524 for the present-day Solar metallicity). The value depends slightly on the atomic masses.
    assert metallicityMassFraction(reference) == pytest.approx(0.01508, rel=2.0e-3)


@pytest.mark.parametrize("metallicityAbsolute", [1.0e-4, 0.0188, 0.04])
@pytest.mark.parametrize("alphaToIron", [0.0, 0.4])
def test_absolute_metallicity(reference, metallicityAbsolute, alphaToIron):
    # Scaling the metallicity relative to the reference pattern by the metallicity of that pattern gives gas of the requested
    # absolute metallicity, as needed to match the gas to the stars in tables of emission lines from stellar populations.
    _, abundances = adjustAbundances(reference, metallicityAbsolute/metallicityMassFraction(reference), DUST_TO_METALS, alphaToIron=alphaToIron)
    assert metallicityOf          (abundances) == pytest.approx(metallicityAbsolute, rel=1.0e-12)
    assert metallicityMassFraction(abundances) == pytest.approx(metallicityAbsolute, rel=1.0e-12)


@pytest.mark.parametrize("metallicity", [0.01, 1.0, 2.0])
def test_metallicity_relative_to_reference(reference, metallicity):
    # The metallicities of tabulations are relative to this mass fraction of metals, which is not that of Asplund et al. or Allen.
    assert metallicityMassFraction(reference) == pytest.approx(0.01508, abs=1.0e-5)
    _, abundances = adjustAbundances(reference, metallicity, DUST_TO_METALS)
    assert metallicityOf(abundances) == pytest.approx(metallicity*metallicityMassFraction(reference), rel=1.0e-6)
