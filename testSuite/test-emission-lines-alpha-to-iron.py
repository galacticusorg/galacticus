#!/usr/bin/env python3
"""Test the use of Cloudy tabulations with an [α/Fe] axis by the emission line and nebular continuum extractors.

Synthetic tabulations of HII regions (line luminosities, and a nebular continuum) and of AGN narrow line regions (made from the
bundled AGN tabulation) are made in three forms:

* "base"   : with no [α/Fe] axis (file format 1);
* "flat"   : with an [α/Fe] axis (file format 2) along which the luminosities do not vary;
* "scaled" : with an [α/Fe] axis along which the luminosities are those of the base tabulation scaled by 1+s[α/Fe].

The gas zero point of [α/Fe] of the tabulations is that of the stellar population spectra with iron raised by 0.15 dex, so that
using the stellar, rather than the gas, zero point for the gas would be detected. The model of
testSuite/parameters/luminosityFunctionHalpha.xml is run, tracking O, Mg, and Fe with non-instantaneous recycling (so that the
[α/Fe] of the gas evolves), with stellar population spectra tabulated in [α/Fe] (but independent of it), and with the HII region
(`luminosityEmissionLine`), nebular continuum (`SEDNebular`), and AGN (`luminosityEmissionLineAGN`) extractors, as follows:

* "BaseTracked"     : base tabulations, star formation histories tracking [α/Fe];
* "FlatTracked"     : flat tabulations, star formation histories tracking [α/Fe];
* "ScaledTracked"   : scaled tabulations, star formation histories tracking [α/Fe];
* "ScaledUntracked" : scaled tabulations, star formation histories not tracking [α/Fe].

The following are checked:

* The flat tabulations give the same luminosities as the base tabulations (to rounding errors).
* With tracking, each bin of the star formation history contributes its luminosity in the base tabulation times
  1+s⟨[α/Fe]⟩ (with the mean clamped to the tabulated range), so the ratio of the luminosity of each component to that in the
  "BaseTracked" model must lie between the smallest and largest such factor among the bins of its history, and must differ
  from unity in some galaxies.
* Without tracking, the [α/Fe] of the gas of each component (relative to the gas zero point of the tabulation) is used for all
  of its stars, so the ratio of the luminosity of each component to that in the "BaseTracked" model must equal 1+s[α/Fe]
  (clamped to the tabulated range), as computed here from the output gas abundances. A message must report this.
* The AGN line luminosities must always be those of the base tabulation times 1+s[α/Fe] of the gas of the disk plus spheroid.

Andrew Benson, Claude (17-December-2026)
"""
import os
import subprocess
import sys

import h5py
import lxml.etree as etree
import numpy as np

# This script runs with the working directory set to testSuite/, while the model is run from the repository root.
parameterFileBase = "parameters/luminosityFunctionHalpha.xml"
pathOutputs       = "outputs/emissionLinesAlphaToIron"
# Tabulated [α/Fe] of the stellar population spectra, and of the Cloudy tabulations.
alphaToIronSpectra = [-0.2, 0.0, 0.3]
alphaToIronTables  = [-0.5, 0.0, 0.5, 1.0]
# Slope of the scaling of luminosities with [α/Fe].
slope              = 0.5
# Offset (in dex) of the iron abundance of the gas zero point from that of the stellar population spectra.
offsetIron         = 0.15
# Elements tracked.
elementsTracked    = ["O", "Mg", "Fe"]
# Lines of the synthetic HII region tabulation, and the wavelengths (in Å) of the continuum used to define them.
linesHII           = {"lineA": 4860.0, "lineB": 6560.0}
linesAGN           = ["balmerAlpha6565", "oxygenIII5008"]
# Range of wavelengths (in Å) of the nebular continuum SED.
wavelengthMinimum  = 3000.0
wavelengthMaximum  = 7000.0
# Tolerances on relative differences. Where luminosities should be identical up to the ordering of operations a tight tolerance
# is used. Where the expected ratio is computed here from the output gas abundances it is limited by the precision of those.
toleranceIdentical = 1.0e-10
toleranceRatio     = 1.0e-8
# Minimum number of galaxies with emission for the comparisons to be sensitive. Few spheroids contain young stars (spheroids form
# stars only in bursts), so fewer are required for them---the code paths differ from those of disks only in the choice of
# component.
countMinimum       = {"disk": 10, "spheroid": 1}

os.makedirs(pathOutputs, exist_ok=True)
pathData = os.environ.get("GALACTICUS_DATA_PATH")
if pathData is None:
    print("FAILED: GALACTICUS_DATA_PATH is not set, so the source tabulations can not be found")
    sys.exit(0)


def makeSpectra():
    """Make a format 2 stellar population spectra file whose spectra do not depend on [α/Fe]. Returns its [α/Fe] reference."""
    source = pathData+"/static/stellarPopulations/SSP_Spectra_BC2003_lowResolution_imfSalpeter.hdf5"
    inputs = []
    for alpha in alphaToIronSpectra:
        inputs += ["--input", str(alpha), source]
    fileName = pathOutputs+"/spectra.hdf5"
    status   = subprocess.run([sys.executable, "../scripts/ssps/mergeAlphaToIronSSPs.py", fileName]+inputs, stdout=subprocess.DEVNULL)
    if status.returncode != 0:
        print("FAILED: construction of the stellar population spectra file")
        sys.exit(0)
    with h5py.File(fileName, "r") as spectra:
        dataset = spectra["alphaToIron"]
        return {name: dataset.attrs[name] for name in ("alphaElements", "referenceElements", "referenceAbundances", "referenceSource", "referenceCitation")}


def writeAxis(table, referenceStellar, index):
    """Write the [α/Fe] axis, and its gas and stellar zero points, to a tabulation."""
    table.attrs["fileFormat"] = np.int64(2)
    dataset = table.create_dataset("alphaToIron", data=np.array(alphaToIronTables))
    dataset.attrs["index"              ] = np.int32(index)
    dataset.attrs["alphaElements"      ] = referenceStellar["alphaElements"]
    dataset.attrs["referenceElements"  ] = referenceStellar["referenceElements"]
    abundances                           = np.array(referenceStellar["referenceAbundances"], dtype=float)
    abundances[-1]                      *= 10.0**offsetIron
    dataset.attrs["referenceAbundances"] = abundances
    for name in ("alphaElements", "referenceElements", "referenceAbundances", "referenceSource", "referenceCitation"):
        dataset.attrs["stellar"+name[0].upper()+name[1:]] = referenceStellar[name]


def factors(form):
    """Return the factors by which luminosities are scaled at each tabulated [α/Fe]."""
    return np.ones(len(alphaToIronTables)) if form == "flat" else 1.0+slope*np.array(alphaToIronTables)


def makeTableHII(form, referenceStellar):
    """Make a synthetic tabulation of HII region line and continuum emission, tabulated by ionizing luminosity."""
    generator     = np.random.default_rng(42)
    ages          = np.array([0.0, 1.0e-3, 2.0e-3, 4.0e-3, 7.0e-3, 1.0e-2, 3.0e-2, 1.0e-1, 1.0, 14.0])
    metallicity   = np.array([0.01, 0.1, 0.4, 1.0, 2.5])
    normalization = np.logspace(48.0, 52.0, 5)
    density       = np.logspace(1.0, 3.0, 3)
    wavelength    = np.geomspace(912.0, 30000.0, 100)
    # Construct the continuum in canonical (age, metallicity, normalization, density, wavelength) Fortran order.
    ageFactor     = np.exp(-ages/5.0e-3)+1.0e-4
    luminosity    = (
        1.0e20
        *ageFactor[:, None, None, None, None]
        *(normalization/normalization[0])[None, None, :, None, None]
        *(1.0+0.1*np.log10(density))[None, None, None, :, None]
        *(wavelength/5000.0)[None, None, None, None, :]**(0.2*np.log10(metallicity+0.1))[None, :, None, None, None]
        *generator.uniform(0.8, 1.2, size=(ages.size, metallicity.size, normalization.size, density.size, wavelength.size))
    )
    # Convert to C order (wavelength first).
    luminosityC   = np.transpose(luminosity)
    ionizing      = np.transpose(1.0e46*ageFactor[:, None]*(1.0+0.1*metallicity[None, :]))
    fileName      = pathOutputs+"/tableHII_"+form+".hdf5"
    with h5py.File(fileName, "w") as table:
        for index, (name, values) in enumerate((("age", ages), ("metallicity", metallicity), ("ionizingLuminosityHydrogen", normalization), ("densityHydrogen", density))):
            dataset = table.create_dataset(name, data=values)
            dataset.attrs["index"] = np.int32(index)
        continuum = table.create_group("continuum")
        continuum.create_dataset("wavelength", data=wavelength)
        lines     = table.create_group("lines")
        if form == "base":
            table    .create_dataset("ionizingLuminosityHydrogenNormalized", data=ionizing   )
            continuum.create_dataset("luminosity"                          , data=luminosityC)
        else:
            writeAxis(table, referenceStellar, 4)
            # In C order [α/Fe] is the first index of the line luminosities and the ionizing luminosity per unit mass, and the
            # second (after wavelength) of the continuum. The ionizing luminosity per unit mass does not depend on [α/Fe], so that
            # luminosities scale exactly with the factors.
            table    .create_dataset("ionizingLuminosityHydrogenNormalized", data=np.stack([ionizing for f in factors(form)], axis=0))
            continuum.create_dataset("luminosity"                          , data=np.stack([f*luminosityC for f in factors(form)], axis=1))
        for name, wavelengthLine in linesHII.items():
            j    = int(np.argmin(np.abs(wavelength-wavelengthLine)))
            data = luminosityC[j, ...]
            if form != "base":
                data = np.stack([f*data for f in factors(form)], axis=0)
            dataset = lines.create_dataset(name, data=data)
            dataset.attrs["wavelength"] = wavelength[j]
    return fileName


def makeTableAGN(form, referenceStellar):
    """Make a tabulation of AGN line emission from the bundled tabulation."""
    source   = pathData+"/static/hiiRegions/emissionLineLuminosities_AGN.hdf5"
    fileName = pathOutputs+"/tableAGN_"+form+".hdf5"
    if not os.path.exists(source):
        print(f"FAILED: the AGN tabulation '{source}' does not exist")
        sys.exit(0)
    with h5py.File(source, "r") as tableIn, h5py.File(fileName, "w") as tableOut:
        for name in tableIn:
            if name != "lines":
                tableIn.copy(name, tableOut)
        lines = tableOut.create_group("lines")
        for name in tableIn["lines"]:
            data = tableIn["lines"][name][...]
            if form != "base":
                data = np.stack([f*data for f in factors(form)], axis=0)
            dataset = lines.create_dataset(name, data=data)
            for attribute, value in tableIn["lines"][name].attrs.items():
                dataset.attrs[attribute] = value
        if form != "base":
            writeAxis(tableOut, referenceStellar, 4)
    return fileName


def run(label, tableHII, tableAGN, track):
    """Run the model, returning its node data and log."""
    parameters = etree.parse(parameterFileBase)
    root       = parameters.getroot()
    for name in ("mergerTreeOutputter", "outputAnalysis", "outputTimes", "outputFileName", "nodePropertyExtractor", "elementsToTrack", "stellarPopulationProperties", "stellarPopulationSpectra"):
        for element in root.findall(name):
            root.remove(element)
    etree.SubElement(root, "mergerTreeOutputter", value="standard")
    outputTimes = etree.SubElement(root, "outputTimes", value="list")
    etree.SubElement(outputTimes, "redshifts", value="0.1")
    fileNameOutput = os.path.join("testSuite", pathOutputs, f"model{label}.hdf5")
    etree.SubElement(root, "outputFileName"  , value=fileNameOutput             )
    etree.SubElement(root, "elementsToTrack" , value=" ".join(elementsTracked)  )
    properties = etree.SubElement(root, "stellarPopulationProperties", value="noninstantaneous")
    etree.SubElement(properties, "countHistoryTimes", value="100")
    spectra    = etree.SubElement(root, "stellarPopulationSpectra"   , value="file"            )
    etree.SubElement(spectra   , "fileName"         , value="testSuite/"+pathOutputs+"/spectra.hdf5")
    history    = root.find("starFormationHistory")
    if track:
        etree.SubElement(history, "trackAlphaToIron", value="true")
    root.find("mergerTreeBuildMasses/treesPerDecade").set("value", "25")
    extractors = etree.SubElement(root, "nodePropertyExtractor", value="multi")
    etree.SubElement(extractors, "nodePropertyExtractor", value="nodeIndices")
    for component in ("disk", "spheroid"):
        extractor = etree.SubElement(extractors, "nodePropertyExtractor", value="luminosityEmissionLine")
        etree.SubElement(extractor, "cloudyTableFileName", value="testSuite/"+tableHII   )
        etree.SubElement(extractor, "lineNames"          , value=" ".join(linesHII)      )
        etree.SubElement(extractor, "component"          , value=component               )
        extractor = etree.SubElement(extractors, "nodePropertyExtractor", value="SEDNebular")
        etree.SubElement(extractor, "cloudyTableFileName", value="testSuite/"+tableHII   )
        etree.SubElement(extractor, "url"                , value="none"                  )
        etree.SubElement(extractor, "component"          , value=component               )
        etree.SubElement(extractor, "wavelengthMinimum"  , value=f"{wavelengthMinimum:.1f}")
        etree.SubElement(extractor, "wavelengthMaximum"  , value=f"{wavelengthMaximum:.1f}")
        extractor = etree.SubElement(extractors, "nodePropertyExtractor", value="starFormationHistory")
        etree.SubElement(extractor, "component"          , value=component               )
    extractor = etree.SubElement(extractors, "nodePropertyExtractor", value="luminosityEmissionLineAGN")
    etree.SubElement(extractor, "cloudyTableFileName", value="testSuite/"+tableAGN)
    etree.SubElement(extractor, "lineNames"          , value=" ".join(linesAGN)   )
    parameterFile = os.path.join(pathOutputs, f"model{label}.xml")
    parameters.write(parameterFile)
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/{parameterFile}", shell=True, capture_output=True)
    log    = status.stdout.decode()+status.stderr.decode()
    with open(os.path.join(pathOutputs, f"model{label}.log"), "w") as logFile:
        logFile.write(log)
    if status.returncode != 0 or not os.path.exists(os.path.join("..", fileNameOutput)):
        print(f"FAILED: model run '{label}' failed")
        print(log[-3000:])
        sys.exit(0)
    print(f"SUCCESS: model run '{label}'")
    # Read the node data, sorted by tree and node index (trees are output in an order which depends on the threads).
    data = {}
    with h5py.File(os.path.join("..", fileNameOutput), "r") as model:
        output    = model["Outputs/Output1"]
        nodes     = output["nodeData"]
        treeIndex = np.zeros(nodes["nodeIndex"].shape, dtype=np.int64)
        for index, start, count in zip(output["mergerTreeIndex"][:], output["mergerTreeStartIndex"][:], output["mergerTreeCount"][:]):
            treeIndex[start:start+count] = index
        order = np.lexsort((nodes["nodeIndex"][:], treeIndex))
        for name in nodes.keys():
            # Datasets which are not per-node (e.g. the wavelengths of SEDs) are left unsorted.
            data[name] = nodes[name][...][order] if nodes[name].shape[0] == order.size else nodes[name][...]
        data["treeIndex"] = treeIndex[order]
    return data, log


def histories(values):
    """Convert star formation histories, each stored as one array (over times) per metallicity bin, to a list of 2D arrays."""
    return [np.stack(list(history)) if history.size > 0 else np.zeros((0, 0)) for history in values]


def alphaToIronGas(data, components, reference):
    """Compute [α/Fe] of the gas of the given components, relative to the reference, as does `abundances%ratioAlphaToIron()`."""
    alphaElements = [element.decode() if isinstance(element, bytes) else element for element in reference["alphaElements"]]
    abundances    = np.array(reference["referenceAbundances"], dtype=float)
    alphaTracked  = [element for element in alphaElements if element in elementsTracked]
    alphaRatioReference = sum(abundances[alphaElements.index(element)] for element in alphaTracked)/abundances[-1]
    massAlpha = sum(np.maximum(sum(data[component+"AbundancesGas"+element] for component in components), 0.0) for element in alphaTracked)
    massIron  =     np.maximum(sum(data[component+"AbundancesGasFe"]        for component in components), 0.0)
    ratio     = np.zeros(massAlpha.shape)
    both      = (massAlpha > 0.0) & (massIron > 0.0)
    ratio[both] = np.log10(massAlpha[both]/massIron[both]/alphaRatioReference)
    ratio[(massAlpha >  0.0) & (massIron <= 0.0)] = +1.0
    ratio[(massAlpha <= 0.0) & (massIron >  0.0)] = -1.0
    return np.clip(ratio, -1.0, +1.0)


def namesComponent(data, component):
    """Return the names of the HII region line and nebular continuum datasets of a component."""
    names  = [f"luminosityEmissionLine{component[0].upper()+component[1:]}:{line}" for line in linesHII]
    names += [name for name in data if name.startswith(component+"NebularSED") and not name.endswith("Columns") and not name.endswith("ColumnValues")]
    return names


def compareIdentical(label, data, dataBase):
    """Check that luminosities are the same as those of the base model."""
    names = namesComponent(data, "disk")+namesComponent(data, "spheroid")+[f"luminosityEmissionLineAGN:{line}" for line in linesAGN]
    for name in names:
        if name not in data or name not in dataBase:
            print(f"FAILED: [{label}] '{name}' is missing from the output")
            continue
        scale      = np.maximum(np.abs(dataBase[name]), np.finfo(float).tiny)
        difference = np.max(np.abs(data[name]-dataBase[name])/scale) if data[name].size > 0 else 0.0
        if difference > toleranceIdentical:
            print(f"FAILED: [{label}] '{name}' differs from that of the base tabulation (maximum relative difference {difference:.3e})")
        else:
            print(f"SUCCESS: [{label}] '{name}' agrees with that of the base tabulation (maximum relative difference {difference:.3e})")


def compareTracked(label, data, dataBase):
    """Check that luminosity ratios lie between the extreme factors of the bins of each history, and differ from unity."""
    for component in ("disk", "spheroid"):
        masses = histories(data[component+"StarFormationHistoryMass"          ])
        sums   = histories(data[component+"StarFormationHistoryMassAlphaToIron"])
        for name in namesComponent(data, component):
            values     = data    [name]
            valuesBase = dataBase[name]
            countGalaxies = countViolations = countDiffering = 0
            for i in range(len(masses)):
                if masses[i].size == 0:
                    continue
                selection = masses[i] > 0.0
                if not np.any(selection):
                    continue
                means          = sums[i][selection]/masses[i][selection]
                factorsBins    = 1.0+slope*np.clip(means, alphaToIronTables[0], alphaToIronTables[-1])
                emitting       = valuesBase[i] > 0.0
                if not np.any(emitting):
                    continue
                countGalaxies += 1
                ratio          = np.atleast_1d(values[i])[np.atleast_1d(emitting)]/np.atleast_1d(valuesBase[i])[np.atleast_1d(emitting)]
                if np.any(ratio < np.min(factorsBins)*(1.0-1.0e-6)) or np.any(ratio > np.max(factorsBins)*(1.0+1.0e-6)):
                    countViolations += 1
                if np.any(np.abs(ratio-1.0) > 1.0e-3):
                    countDiffering  += 1
            if countGalaxies < countMinimum[component]:
                print(f"FAILED: [{label}] only {countGalaxies} galaxies have emission in '{name}', too few for the check to be sensitive")
            elif countViolations > 0:
                print(f"FAILED: [{label}] '{name}' is inconsistent with the [α/Fe] of the star formation history in {countViolations} of {countGalaxies} galaxies")
            elif countDiffering == 0:
                print(f"FAILED: [{label}] '{name}' does not depend on [α/Fe] in any galaxy, so the check is not sensitive")
            else:
                print(f"SUCCESS: [{label}] '{name}' is consistent with the [α/Fe] of the star formation history in {countGalaxies} galaxies ({countDiffering} affected by [α/Fe])")


def compareGas(label, name, values, valuesBase, alphaToIron):
    """Check that luminosity ratios equal 1+s[α/Fe] (clamped to the tabulated range) for the given gas [α/Fe]."""
    factor   = 1.0+slope*np.clip(alphaToIron, alphaToIronTables[0], alphaToIronTables[-1])
    if values.ndim > 1:
        factor = factor[:, None]
    emitting = valuesBase > 0.0
    count    = int(np.count_nonzero(np.any(emitting.reshape(emitting.shape[0], -1), axis=1)))
    expected = np.broadcast_to(factor, values.shape)[emitting]
    ratio    = values[emitting]/valuesBase[emitting]
    if count < countMinimum["spheroid" if "spheroid" in name.lower() else "disk"]:
        print(f"FAILED: [{label}] only {count} galaxies have emission in '{name}', too few for the check to be sensitive")
        return
    difference = np.max(np.abs(ratio/expected-1.0))
    if difference > toleranceRatio:
        print(f"FAILED: [{label}] '{name}' is inconsistent with the [α/Fe] of the gas (maximum relative difference {difference:.3e})")
    elif np.max(np.abs(expected-1.0)) < 1.0e-3:
        print(f"FAILED: [{label}] '{name}' does not depend on [α/Fe] in any galaxy, so the check is not sensitive")
    else:
        print(f"SUCCESS: [{label}] '{name}' is consistent with the [α/Fe] of the gas in {count} galaxies (maximum relative difference {difference:.3e}; [α/Fe] from {np.min(alphaToIron):+.3f} to {np.max(alphaToIron):+.3f})")


# Construct the stellar population spectra and the tabulations.
referenceStellar = makeSpectra()
referenceGas     = dict(referenceStellar)
referenceGas["referenceAbundances"]      = np.array(referenceStellar["referenceAbundances"], dtype=float)
referenceGas["referenceAbundances"][-1] *= 10.0**offsetIron
tablesHII = {form: makeTableHII(form, referenceStellar) for form in ("base", "flat", "scaled")}
tablesAGN = {form: makeTableAGN(form, referenceStellar) for form in ("base", "flat", "scaled")}
# Run the models.
models = {}
logs   = {}
for label, form, track in (("BaseTracked", "base", True), ("FlatTracked", "flat", True), ("ScaledTracked", "scaled", True), ("ScaledUntracked", "scaled", False)):
    models[label], logs[label] = run(label, tablesHII[form], tablesAGN[form], track)
# All models must evolve the same galaxies.
for label in models:
    if not (np.array_equal(models[label]["treeIndex"], models["BaseTracked"]["treeIndex"]) and np.array_equal(models[label]["nodeIndex"], models["BaseTracked"]["nodeIndex"])):
        print(f"FAILED: the galaxies of the {label} model differ from those of the BaseTracked model")
        sys.exit(0)
# Flat tabulations must reproduce the base tabulations.
compareIdentical("FlatTracked", models["FlatTracked"], models["BaseTracked"])
# Tracked [α/Fe].
compareTracked("ScaledTracked", models["ScaledTracked"], models["BaseTracked"])
# Untracked [α/Fe]: the gas of each component is used.
for component in ("disk", "spheroid"):
    alphaToIron = alphaToIronGas(models["ScaledUntracked"], [component], referenceGas)
    for name in namesComponent(models["ScaledUntracked"], component):
        compareGas("ScaledUntracked", name, models["ScaledUntracked"][name], models["BaseTracked"][name], alphaToIron)
if "the star formation history does not track [α/Fe] — the [α/Fe] of the gas" in logs["ScaledUntracked"]:
    print("SUCCESS: [ScaledUntracked] use of the [α/Fe] of the gas was reported")
else:
    print("FAILED: [ScaledUntracked] use of the [α/Fe] of the gas was not reported")
# AGN lines use the gas of the disk plus spheroid, whether or not [α/Fe] is tracked by star formation histories.
for label in ("ScaledTracked", "ScaledUntracked"):
    alphaToIron = alphaToIronGas(models[label], ["disk", "spheroid"], referenceGas)
    for line in linesAGN:
        name = f"luminosityEmissionLineAGN:{line}"
        compareGas(label, name, models[label][name], models["BaseTracked"][name], alphaToIron)
sys.exit(0)
