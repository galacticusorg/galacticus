"""Gas-phase abundances for Cloudy models of HII regions.

Provides the reference abundance pattern and depletion model of Gutkin, Charlot & Bruzual (2016;
https://ui.adsabs.harvard.edu/abs/2016MNRAS.462.1757G), and its adjustment to a given metallicity, dust-to-metals ratio, and
[α/Fe], as used by `scripts/ssps/createEmissionLinesTable.py`.

[α/Fe] follows the convention of the BPASS v2.3 simple stellar populations (Byrne et al. 2022;
https://ui.adsabs.harvard.edu/abs/2022MNRAS.512.5329B), whose α-enhanced C3K atmospheres scale all of the α elements (O, Ne,
Mg, Si, S, Ar, Ca, Ti) uniformly at fixed total metallicity, so that the other metals (Fe, C, N, ...) fall to compensate. For
the gas, the zero point is the Gutkin et al. (2016) pattern (see https://github.com/galacticusorg/galacticus/issues/1571).

Andrew Benson (21-April-2025; moved here from `createEmissionLinesTable.py`, and [α/Fe] added, by Claude, 17-December-2026)
"""

import copy
import re

import numpy as np
import lxml.etree as ET

__all__ = [
    'alphaElements',
    'abundancesReferenceGutkin2016',
    'addAtomicData',
    'adjustAbundances',
    'metallicityMassFraction',
    'alphaToIronReference',
    'ratioAlphaToIron',
]

# Define the set of α-elements (i.e. those whose most abundant isotopes are built from integer numbers of α-particles). These are
# the elements whose abundances are shifted together by an [α/Fe] adjustment (and by the `--abundanceAdjustAlpha` option of
# `createEmissionLinesTable.py`). This matches the set of α elements enhanced in the C3K atmospheres used by the BPASS v2.3
# simple stellar populations.
alphaElements = ["O", "Ne", "Mg", "Si", "S", "Ar", "Ca", "Ti"]


def adjustAbundanceNitrogen(abundances, metallicity):
    # Adjust the abundance of nitrogen following the model of Gutkin, Charlot & Bruzual (2016;
    # https://ui.adsabs.harvard.edu/abs/2016MNRAS.462.1757G; eqn. 11).
    logOH                                   = abundances['O']['logAbundanceByNumber']
    OH                                      = 10.0**logOH
    NH                                      = 0.41*OH*(10.0**(-1.6)+10.0**(2.33+logOH))
    logNH                                   = np.log10(NH)
    abundances['N']['logAbundanceByNumber'] = logNH


def adjustAbundanceCarbon(abundances, metallicity):
    # Adjust the abundance of carbon following the model of Gutkin, Charlot & Bruzual (2016;
    # https://ui.adsabs.harvard.edu/abs/2016MNRAS.462.1757G).
    logOH                                   = abundances['O']['logAbundanceByNumber']
    abundances['C']['logAbundanceByNumber'] = np.log10(0.44)+logOH


def adjustAbundanceHelium(abundances, metallicity):
    # Adjust the abundance of helium following the model of Gutkin, Charlot & Bruzual (2016;
    # https://ui.adsabs.harvard.edu/abs/2016MNRAS.462.1757G; eqn. 12).
    massFractionHe                           = 0.2485+1.7756*metallicity
    massFractionH                            = 1.0-massFractionHe-metallicity
    HeH                                      = +(massFractionHe/abundances['He']['atomicMass'])/(massFractionH/abundances['H']['atomicMass'])
    logHeH                                   = np.log10(HeH)
    abundances['He']['logAbundanceByNumber'] = logHeH


# Reference abundances (by number, relative to hydrogen) and undepleted fractions. These are from Gutkin, Charlot & Bruzual
# (2016; https://ui.adsabs.harvard.edu/abs/2016MNRAS.462.1757G).
_referenceGutkin2016 = (
    # label, Z  , log(n/n_H), undepleted fraction, adjustment
    ("H" ,  1,   0.00, 1.000, None                   ),
    ("He",  2,  -1.01, 1.000, adjustAbundanceHelium  ),
    ("Li",  3, -10.99, 0.160, None                   ),
    ("Be",  4, -10.63, 0.600, None                   ),
    ("B" ,  5,  -9.47, 0.130, None                   ),
    ("C" ,  6,  -3.53, 0.500, adjustAbundanceCarbon  ),
    ("N" ,  7,  -4.32, 1.000, adjustAbundanceNitrogen),
    ("O" ,  8,  -3.17, 0.700, None                   ),
    ("F" ,  9,  -7.47, 0.300, None                   ),
    ("Ne", 10,  -4.01, 1.000, None                   ),
    ("Na", 11,  -5.70, 0.250, None                   ),
    ("Mg", 12,  -4.45, 0.200, None                   ),
    ("Al", 13,  -5.56, 0.020, None                   ),
    ("Si", 14,  -4.48, 0.100, None                   ),
    ("P" , 15,  -6.57, 0.250, None                   ),
    ("S" , 16,  -4.87, 1.000, None                   ),
    ("Cl", 17,  -6.53, 0.500, None                   ),
    ("Ar", 18,  -5.63, 1.000, None                   ),
    ("K" , 19,  -6.92, 0.300, None                   ),
    ("Ca", 20,  -5.67, 0.003, None                   ),
    ("Sc", 21,  -8.86, 0.005, None                   ),
    ("Ti", 22,  -7.01, 0.008, None                   ),
    ("V" , 23,  -8.03, 0.006, None                   ),
    ("Cr", 24,  -6.36, 0.006, None                   ),
    ("Mn", 25,  -6.64, 0.050, None                   ),
    ("Fe", 26,  -4.51, 0.010, None                   ),
    ("Co", 27,  -7.11, 0.010, None                   ),
    ("Ni", 28,  -5.78, 0.040, None                   ),
    ("Cu", 29,  -7.82, 0.100, None                   ),
    ("Zn", 30,  -7.43, 0.250, None                   ),
)


def abundancesReferenceGutkin2016():
    """Return the reference abundances and depletion model of Gutkin, Charlot & Bruzual (2016).

    The result is a dictionary keyed by element label. Each entry has an `atomicNumber`, a `logAbundanceByNumber` (relative to
    hydrogen), an `undepletedFraction`, and, for He, C and N, an `adjustAbundance` function which sets the abundance of that
    element as a function of metallicity. Atomic masses and names must be added (see `addAtomicData`) before the abundances
    can be adjusted.
    """
    abundances = {}
    for label, atomicNumber, logAbundanceByNumber, undepletedFraction, adjustAbundance in _referenceGutkin2016:
        abundances[label] = {
            "atomicNumber"        : atomicNumber,
            "logAbundanceByNumber": logAbundanceByNumber,
            "undepletedFraction"  : undepletedFraction
        }
        if adjustAbundance is not None:
            abundances[label]['adjustAbundance'] = adjustAbundance
    return abundances


def addAtomicData(abundances, atomicDataFileName):
    """Add the atomic mass and name of each element to `abundances`, reading them from Galacticus' atomic data file
    (`static/abundances/Atomic_Data.xml` in the datasets repository)."""
    atomicData = ET.parse(atomicDataFileName)
    for element in atomicData.findall('./element'):
        elementName = element.find('./name'      )
        shortLabel  = element.find('./shortLabel')
        atomicMass  = element.find('./atomicMass')
        if shortLabel is not None and shortLabel.text in abundances:
            # Cloudy uses British spelling (presumably because it originated at Cambridge) - so correct for that here so that we
            # can use the correct names when generating a Cloudy script.
            nameBritish = "Sulphur" if elementName.text == "Sulfur" else elementName.text
            # Store the name and atomic mass for this element.
            abundances[shortLabel.text]['atomicMass'] = float(atomicMass.text)
            abundances[shortLabel.text]['name'      ] = nameBritish


def metallicityMassFraction(abundances):
    """Return the metallicity (the mass fraction of elements heavier than helium) of `abundances`.

    Atomic masses must have been added (see `addAtomicData`). For the reference pattern of Gutkin, Charlot & Bruzual (2016)
    this is 0.01508, which differs from the Solar metallicity of 0.0188 to which Galacticus refers the metallicities of
    stellar populations (and so the metallicity axis of tabulations of their emission lines).
    """
    elements         = sorted(abundances,key=lambda x: abundances[x]['atomicNumber'])
    isMetal          = np.array(list(map(lambda x: abundances[x]['atomicNumber'] > 2,elements)))
    abundancesByMass = np.array(list(map(lambda x: abundances[x]['atomicMass']*10.0**abundances[x]['logAbundanceByNumber'],elements)))
    return np.sum(abundancesByMass[isMetal])/np.sum(abundancesByMass)


def adjustAbundances(abundancesReference, metallicity, dustToMetalsRatio, abundanceAdjust=(), abundanceAdjustAlpha=0.0, alphaToIron=0.0):
    """Return abundances adjusted to the given metallicity, dust-to-metals ratio, and [α/Fe].

    Copies and modifies the reference abundances to create abundances suitable for the given metallicity (linear, relative to
    that of the reference abundances), and dust-to-metals ratio. The steps are:

    1. all metals are scaled with the metallicity;
    2. the abundances of He, C and N are set by their `adjustAbundance` functions (C and N follow O/H, before any α shift);
    3. any per-element shifts given in `abundanceAdjust` (strings such as `S:0.2`, in dex) are applied;
    4. the α elements (`alphaElements`) are all shifted by `abundanceAdjustAlpha+alphaToIron` dex;
    5. all metals are renormalized to restore the total metallicity.

    Since all metals are renormalized by the same factor, [α/Fe] (and the ratio of the summed α elements to any other metal) is
    changed by exactly `alphaToIron` dex relative to the abundances found with `alphaToIron=0`, and the relative abundances of
    the non-α metals are unchanged. `abundanceAdjustAlpha` and `alphaToIron` do the same thing: the first is a fixed offset,
    applied to a whole table, while the second is the value of [α/Fe] at a point on a tabulated [α/Fe] axis. Using both together
    would count the same enhancement twice, so it is an error.

    Returns a tuple of the logarithm of the factor by which Cloudy's Orion grain abundance must be boosted to give the requested
    dust-to-metals ratio, and the adjusted abundances (each with an added `abundanceByMass`, relative to hydrogen by number).
    """
    if abundanceAdjustAlpha != 0.0 and alphaToIron != 0.0:
        raise ValueError("`abundanceAdjustAlpha` and `alphaToIron` can not be used together")
    # Make a copy.
    abundances = copy.deepcopy(abundancesReference)
    # Determine metallicity and dust-to-metals ratio for reference abundances.
    elements                 = sorted(abundancesReference,key=lambda x: abundancesReference[x]['atomicNumber'])
    isMetal                  = list(map(lambda x: abundances[x]['atomicNumber'] >  2,elements))
    isNotMetal               = list(map(lambda x: abundances[x]['atomicNumber'] <= 2,elements))
    abundancesByMass         = np.array(list(map(lambda x: abundancesReference[x]['atomicMass']*10.0**abundancesReference[x]['logAbundanceByNumber']                                                   ,elements)))
    dustByMass               = np.array(list(map(lambda x: abundancesReference[x]['atomicMass']*10.0**abundancesReference[x]['logAbundanceByNumber']*(1.0-abundancesReference[x]['undepletedFraction']),elements)))
    metallicityReference     = np.sum(abundancesByMass[isMetal])/np.sum(abundancesByMass         )
    dustMetalsRatioReference = np.sum(dustByMass      [isMetal])/np.sum(abundancesByMass[isMetal])
    # Adjust abundance of all metals with the overall metallicity.
    for element in elements:
        if abundances[element]['atomicNumber'] <= 2:
            continue
        abundances[element]['logAbundanceByNumber'] += np.log10(metallicity)
    # Apply any custom adjustments to individual elements.
    for element in elements:
        if 'adjustAbundance' in abundances[element]:
            abundances[element]['adjustAbundance'](abundances,metallicity*metallicityReference)
    # Apply any adjustments from the command line.
    for adjustment in abundanceAdjust:
        match = re.match(r'([A-Za-z]+):([\+\-\.0-9]+)',adjustment)
        if match:
            element =       match.group(1)
            shift   = float(match.group(2))
            abundances[element]['logAbundanceByNumber'] += shift
        else:
            raise ValueError(f'can not parse abundance adjustment: {adjustment}')
    # Apply any shift to the abundances of all α-elements. Like the per-element adjustments above, this is applied prior to the
    # renormalization that holds the total metallicity fixed, so it shifts the α-elements relative to the other metals (i.e. it
    # changes [α/Fe]) at fixed total metallicity. It is applied after the C and N abundances are set from O/H, so that C and N
    # fall with Fe, as in the C3K atmospheres of the BPASS v2.3 simple stellar populations.
    shiftAlpha = abundanceAdjustAlpha+alphaToIron
    if shiftAlpha != 0.0:
        for element in alphaElements:
            abundances[element]['logAbundanceByNumber'] += shiftAlpha
    # Renormalize to keep the total metallicity fixed.
    abundancesByMassNew   = np.array(list(map(lambda x: abundances[x]['atomicMass']*10.0**abundances[x]['logAbundanceByNumber'],elements)))
    renormalizationFactor = metallicity*metallicityReference/(1.0-metallicity*metallicityReference)*np.sum(abundancesByMassNew[isNotMetal])/np.sum(abundancesByMassNew[isMetal])
    for element in elements:
        # Skip non-metals.
        if abundances[element]['atomicNumber'] <= 2:
            continue
        # Renormalize.
        abundances[element]['logAbundanceByNumber'] += np.log10(renormalizationFactor)
    # Adjust depletion factors. Here we linearly interpolate between the reference depletion fractions, f☉, and dust-to-metals
    # ratio ξ☉, and the limiting cases of (f,ξ)=(0,0) and (f,ξ)=(1,1) as per Gutkin, Charlot & Bruzual (2016;
    # https://ui.adsabs.harvard.edu/abs/2016MNRAS.462.1757G; §2.3.2).
    for element in elements:
        depletionFractionReference = 1.0-abundancesReference[element]['undepletedFraction']
        if dustToMetalsRatio < dustMetalsRatioReference:
            depletionFraction = depletionFractionReference*dustToMetalsRatio/dustMetalsRatioReference
        else:
            depletionFraction = depletionFractionReference+(dustToMetalsRatio-dustMetalsRatioReference)/(1.0-dustMetalsRatioReference)*(1.0-depletionFractionReference)
        undepletedFraction = 1.0-depletionFraction
        abundances[element]['undepletedFraction'] = undepletedFraction
    # Compute the correction to the grain abundances (relative to Cloudy's default Orion grains) required to get our desired
    # dust-to-metals ratio.
    dustToGasRatioCloudy         = 5.396e-03; # This is the dust-to-gas ratio for Cloudy's default Orion grains.
    abundancesByMassFinal        = np.array(list(map(lambda x: abundances[x]['atomicMass']*10.0**abundances[x]['logAbundanceByNumber'],elements)))
    i                            = -1
    for element in elements:
        i = i+1
        abundances[element]['abundanceByMass'] = abundancesByMassFinal[i]
    metallicityFinal             = np.sum(abundancesByMassFinal[isMetal])/np.sum(abundancesByMassFinal)
    dustToMetalsRatioCloudy      = dustToGasRatioCloudy/metallicityFinal
    dustToMetalsBoostLogarithmic = np.log10(dustToMetalsRatio/dustToMetalsRatioCloudy)
    # Return the modified set of abundances.
    return (dustToMetalsBoostLogarithmic,abundances)


def alphaToIronReference(abundances):
    """Return the reference abundances which define the zero point of [α/Fe] for the given (adjusted) abundances.

    Returns a tuple of the list of α elements, an array of their abundances by mass relative to hydrogen, and the abundance by
    mass of iron relative to hydrogen. This is the form in which the zero point is recorded in tabulations with an [α/Fe] axis
    (the `alphaElements`, `referenceElements` and `referenceAbundances` attributes of their `alphaToIron` dataset), matching
    that used for the stellar population spectra.
    """
    massHydrogen    = abundances['H']['atomicMass']*10.0**abundances['H']['logAbundanceByNumber']
    abundancesAlpha = np.array([abundances[element]['atomicMass']*10.0**abundances[element]['logAbundanceByNumber']/massHydrogen for element in alphaElements])
    abundanceIron   =           abundances['Fe'   ]['atomicMass']*10.0**abundances['Fe'   ]['logAbundanceByNumber']/massHydrogen
    return (list(alphaElements), abundancesAlpha, abundanceIron)


def ratioAlphaToIron(abundances, reference):
    """Return [α/Fe] (in dex) of the given abundances relative to the given reference (as returned by `alphaToIronReference`)."""
    _, abundancesAlpha     , abundanceIron      = alphaToIronReference(abundances)
    _, abundancesAlphaZero , abundanceIronZero  = reference
    return np.log10(np.sum(abundancesAlpha)/abundanceIron)-np.log10(np.sum(abundancesAlphaZero)/abundanceIronZero)
