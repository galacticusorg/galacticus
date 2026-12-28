#!/usr/bin/env python3
"""Check AGN narrow-line-region emission line luminosities against an independent calculation.

The AGN emission line extractor (nodePropertyExtractorLuminosityEmissionLineAGN) finds the ionizing photon rate, Q, of each AGN
from its bolometric luminosity and the Feltre, Gutkin & Charlot (2016) spectrum. It then finds the Strömgren radius, r, and
ionization parameter, U = Q/(4π r² n c), and interpolates a Cloudy table of the energy radiated by a unit area of cloud into
4π sr, T(α,Z,U,n). The line luminosity is that of the whole sphere, L = 4π r² T. Since 4π r² = Q/(U n c) this is
L = Q T/(U n c), whatever the radius.

The model here uses a tiny volume filling factor, which makes U fall below the smallest tabulated value for every AGN. The
extractor then evaluates the table at that smallest U, U₀, and scales it by U/U₀, so that L = Q T(α,Z,U₀,n)/(U₀ n c). This test
computes Q from the output black hole accretion rates and radiative efficiencies, and T by interpolating the table directly (in
metallicity and spectral index; the density used is a table node), and compares the result with the model's luminosities.
The metallicities of the table are relative to the mass fraction of metals of the abundances with which it was made, not to the Solar
metallicity used elsewhere in Galacticus, so the two are matched here using the mass fraction of metals.
It does so for each spectral index tabulated, which checks that the extractor reads the table at the spectral index requested.

Andrew Benson
"""

import os
import subprocess
import sys
import numpy as np
import h5py
from lxml import etree

# Spectral indices to test: each node of the table's spectral index axis, and one value between nodes. That axis is descending in
# the bundled tables, so these also check that the extractor reads (and interpolates) the table at the spectral index requested.
spectralIndices = [-1.2, -1.4, -1.55, -1.7, -2.0]
densityHydrogen = 1.0e3
lineNames = ["balmerAlpha6565", "balmerBeta4863", "oxygenIII5008"]
tableFileName = "hiiRegions/emissionLineLuminosities:AGN:dustMetalsRatio0.4:factorMorphology2.0:abundanceAdjustS:0.2.hdf5"

# Physical constants (as used by Galacticus, from GSL).
speedLight = 2.99792458e8  # m/s
plancksConstant = 6.62606896e-34  # J s
massSolar = 1.98892e30  # kg
gigaYear = 3.15581497635456e16  # s
rydberg = 2.17987197e-18  # J
massElectron = 9.10938188e-31  # kg
massHydrogenAtom = 1.00794 * 1.660538782e-27  # kg

execPath = os.environ["GALACTICUS_EXEC_PATH"]
dataPath = os.environ["GALACTICUS_DATA_PATH"]
os.makedirs(os.path.join(execPath, "testSuite", "outputs"), exist_ok=True)

# Read the table.
with h5py.File(os.path.join(dataPath, "static", tableFileName), "r") as table:
    tableSpectralIndex = table["spectralIndex"][:]
    tableMetallicity = table["metallicity"][:]
    # The mass fraction of metals to which the metallicities of the table are relative. The default is that of the abundances of
    # Gutkin, Charlot & Bruzual (2016).
    metallicityReference = table["metallicity"].attrs.get("metallicityReference", 0.015082007)
    tableIonizationParameter = table["ionizationParameter"][:]
    tableDensityHydrogen = table["densityHydrogen"][:]
    tableLines = {name: table["lines"][name][:] for name in lineNames}  # Indexed as [density, U, metallicity, spectral index].
indexDensity = np.flatnonzero(np.isclose(tableDensityHydrogen, densityHydrogen, rtol=1.0e-6, atol=0.0))
if len(indexDensity) != 1:
    print("FAILED: density is not a node of the table")
    sys.exit(0)
indexDensity = indexDensity[0]


def frequencyFromWavelengthMicrons(wavelength):
    return speedLight / (wavelength * 1.0e-6)


frequency0p001 = frequencyFromWavelengthMicrons(0.001)
frequency0p250 = frequencyFromWavelengthMicrons(0.250)
frequency10p00 = frequencyFromWavelengthMicrons(10.000)
frequencyLymanLimit = rydberg / plancksConstant * (1.0 - massElectron / massHydrogenAtom)


def ionizingPhotonsPerUnitLuminosity(alpha):
    # Feltre, Gutkin & Charlot (2016) equation 5: S_ν ∝ ν^α (0.001-0.25 μm), ν^-0.5 (0.25-10 μm), ν² (>10 μm), continuous.
    amplitudeMiddle = frequency0p250 ** (alpha + 0.5)
    amplitudeLow = amplitudeMiddle * frequency10p00 ** (-2.5)
    integralLow = amplitudeLow * frequency10p00**3 / 3.0
    integralMiddle = amplitudeMiddle * (frequency0p250**0.5 - frequency10p00**0.5) / 0.5
    integralHigh = (frequency0p001 ** (alpha + 1.0) - frequency0p250 ** (alpha + 1.0)) / (alpha + 1.0)
    luminosity = integralLow + integralMiddle + integralHigh
    # Photons: ∫ S_ν/(hν) dν from the Lyman limit to 0.001 μm, all within the ν^α segment.
    photons = (frequency0p001**alpha - frequencyLymanLimit**alpha) / alpha / plancksConstant
    return photons / luminosity


status = True
for alpha in spectralIndices:
    # Find the table entries bracketing this spectral index, and their weights for linear interpolation in spectral index.
    order = np.argsort(tableSpectralIndex)
    spectralIndexSorted = tableSpectralIndex[order]
    if alpha < spectralIndexSorted[0] or alpha > spectralIndexSorted[-1]:
        print(f"FAILED: spectral index {alpha} is outside the table")
        sys.exit(0)
    i = min(np.searchsorted(spectralIndexSorted, alpha, side="right") - 1, len(spectralIndexSorted) - 2)
    weightUpper = (alpha - spectralIndexSorted[i]) / (spectralIndexSorted[i + 1] - spectralIndexSorted[i])
    indicesAlpha = [order[i], order[i + 1]]
    weightsAlpha = [1.0 - weightUpper, weightUpper]
    # Build the parameter file from the quick test model.
    label = f"emissionLinesAGN_alpha{abs(alpha):.2f}"
    parameters = etree.parse(os.path.join(execPath, "parameters", "quickTest.xml"))
    root = parameters.getroot()
    for element in root.findall("outputFileName") + root.findall("nodePropertyExtractor") + root.findall("outputTimes"):
        root.remove(element)
    # Use more trees, and several output times, so that there are enough accreting black holes to test.
    root.find("mergerTreeBuildMasses/treesPerDecade").set("value", "20")
    outputTimes = etree.SubElement(root, "outputTimes", value="list")
    etree.SubElement(outputTimes, "redshifts", value="0.0 1.0 2.0 3.0")
    etree.SubElement(root, "outputFileName", value=f"testSuite/outputs/{label}.hdf5")
    extractors = etree.SubElement(root, "nodePropertyExtractor", value="multi")
    etree.SubElement(extractors, "nodePropertyExtractor", value="massAccretionRateBlackHoles")
    etree.SubElement(extractors, "nodePropertyExtractor", value="radiativeEfficiencyBlackHoles")
    agn = etree.SubElement(extractors, "nodePropertyExtractor", value="luminosityEmissionLineAGN")
    etree.SubElement(agn, "cloudyTableFileName", value="%DATASTATICPATH%/" + tableFileName)
    etree.SubElement(agn, "lineNames", value=" ".join(lineNames))
    etree.SubElement(agn, "densityHydrogen", value=f"{densityHydrogen:.6e}")
    etree.SubElement(agn, "indexSpectralShortWavelength", value=f"{alpha:.6f}")
    etree.SubElement(agn, "factorFillingVolume", value="1.0e-15")
    parameterFileName = os.path.join("testSuite", "outputs", f"{label}.xml")
    parameters.write(os.path.join(execPath, parameterFileName))
    # Run the model.
    logFileName = os.path.join(execPath, "testSuite", "outputs", f"{label}.log")
    with open(logFileName, "w") as logFile:
        run = subprocess.run(["./Galacticus.exe", parameterFileName], cwd=execPath, stdout=logFile, stderr=subprocess.STDOUT)
    if run.returncode != 0:
        print(f"FAILED: model run for spectral index {alpha} (see {logFileName})")
        status = False
        continue
    rateAccretion = []
    efficiency = []
    massGas = []
    massMetals = []
    luminosities = {name: [] for name in lineNames}
    with h5py.File(os.path.join(execPath, "testSuite", "outputs", f"{label}.hdf5"), "r") as model:
        for output in model["Outputs"].values():
            nodes = output["nodeData"]
            # Black hole properties are output per black hole: use the first (central) black hole of each node, as does the
            # emission line extractor.
            rateAccretion.append(np.array([x[0] if len(x) > 0 else 0.0 for x in nodes["massAccretionRateBlackHoles"][:]]))
            efficiency.append(np.array([x[0] if len(x) > 0 else 0.0 for x in nodes["radiativeEfficiencyBlackHoles"][:]]))
            massGas.append(nodes["diskMassGas"][:] + nodes["spheroidMassGas"][:])
            massMetals.append(nodes["diskAbundancesGasMetals"][:] + nodes["spheroidAbundancesGasMetals"][:])
            for name in lineNames:
                luminosities[name].append(nodes["luminosityEmissionLineAGN:" + name][:])
    rateAccretion = np.concatenate(rateAccretion)
    efficiency = np.concatenate(efficiency)
    massGas = np.concatenate(massGas)
    massMetals = np.concatenate(massMetals)
    luminosities = {name: np.concatenate(luminosities[name]) for name in lineNames}
    # Select AGN that are emitting, in galaxies with enough gas that their metallicity is defined.
    luminosityBolometric = rateAccretion * massSolar / gigaYear * efficiency * speedLight**2  # W
    select = (luminosityBolometric > 0.0) & (massGas > 1.0e6)
    if np.count_nonzero(select) < 10:
        print(f"FAILED: too few AGN ({np.count_nonzero(select)}) to test for spectral index {alpha}")
        status = False
        continue
    rateIonizingPhotons = luminosityBolometric[select] * ionizingPhotonsPerUnitLuminosity(alpha)  # s⁻¹
    # Gas with non-positive metal mass (which roundoff can make slightly negative) has zero metallicity, as in the model, which
    # the clamping below takes to the lowest metallicity in the table.
    with np.errstate(divide="ignore"):
        metallicityLogarithmic = np.log10(np.maximum(massMetals[select], 0.0) / massGas[select] / metallicityReference)
    # The table is interpolated linearly in log metallicity, clamped at its ends, at the smallest ionization parameter.
    logTableMetallicity = np.log10(tableMetallicity)
    metallicityLogarithmic = np.clip(metallicityLogarithmic, logTableMetallicity[0], logTableMetallicity[-1])
    ionizationParameterMinimum = tableIonizationParameter[0]
    for name in lineNames:
        emission = sum(
            weight * np.interp(metallicityLogarithmic, logTableMetallicity, tableLines[name][indexDensity, 0, :, index])
            for index, weight in zip(indicesAlpha, weightsAlpha)
        )  # erg cm⁻² s⁻¹
        luminosityExpected = rateIonizingPhotons * emission / (ionizationParameterMinimum * densityHydrogen * speedLight * 1.0e2)  # erg s⁻¹
        ratio = luminosities[name][select] / luminosityExpected
        if np.all(np.abs(ratio - 1.0) < 1.0e-3):
            print(f"SUCCESS: {name} luminosity for spectral index {alpha} (ratio to expected {ratio.min():.6f}-{ratio.max():.6f}, {len(ratio)} AGN)")
        else:
            print(f"FAILED: {name} luminosity for spectral index {alpha} (ratio to expected {ratio.min():.6f}-{ratio.max():.6f}, {len(ratio)} AGN)")
            status = False
sys.exit(0)
