#!/usr/bin/env python3
"""Test the normalization, table ordering and gas-free behavior of the emission line property extractors.

The model of testSuite/parameters/luminosityFunctionHalpha.xml is run twice, with its outputs written by the standard
outputter, and with the HII region (`luminosityEmissionLine`) and AGN narrow line region (`luminosityEmissionLineAGN`)
emission line extractors. The two runs differ in two ways, neither of which should change any line luminosity:

* The minimum mass of the HII region mass function (`rosolowsky2021`) is 10³ M☉ in the first run, and 10² M☉ in the
  second. With a star formation efficiency of 0.03 these give minimum stellar masses of 30 M☉ and 3 M☉, both below the
  lowest stellar mass bin of the tabulated HII region models (whose lower edge is 56 M☉). The HII region population within
  the range of the table therefore has the same distribution of masses in both runs---only the fraction of HII regions
  outside of the table differs---so the mean line luminosity per unit stellar mass of HII regions within the range of the
  table is the same. HII regions outside the range of the table are assumed to emit with that same mean line luminosity
  per unit mass, so the line luminosities should be identical. (Before November 2026 the line luminosity per unit mass was
  divided by the fraction of HII regions within the range of the table, making the lines of the second run about 6 times
  brighter than those of the first.)
* The second run uses copies of the HII region and AGN emission line tables with their dimensions stored in a different
  (cyclically permuted) order, with the `index` attributes of their axes changed to match. The order in which the
  dimensions are stored must not matter. (Before November 2026 the AGN table was reordered with the inverse of the
  required permutation, which is correct only for permutations which are their own inverse, such as that of the bundled
  table.)

A third run, identical to the first except that cooling is switched off, checks that hosts with no gas have no AGN narrow
line emission. With no cooling no galaxy acquires any gas, but the black hole seeds of halos which have a CGM still accrete
from it, so this run has many gas-free hosts with accreting black holes, and the check is sensitive. (Before December 2026
this check used the first run, in which hosts with no gas but an accreting black hole are rare---only those whose gas
happens to have been exhausted at the output time---so a small change in galaxy evolution could leave none.)

Each run uses its own, initially empty, dynamic data directory. This prevents the second run from reading the emission line
luminosity templates tabulated by the first, and ensures that both runs evolve exactly the same galaxies (a run which reads
tabulations from the dynamic data cache can differ at the 10⁻⁹ level from one which computes them, which is enough to
change the merger trees built).

Andrew Benson, Claude
"""
import os
import shutil
import subprocess
import sys

import h5py
import lxml.etree as etree
import numpy as np

# This script runs with the working directory set to testSuite/, while the model is run from the repository root.
parameterFileBase = "parameters/luminosityFunctionHalpha.xml"
pathOutputs       = "outputs/emissionLineExtractors"
linesHII          = "balmerAlpha6565 balmerBeta4863 oxygenIII5008"
linesAGN          = "balmerAlpha6565 balmerBeta4863 oxygenIII5008"
tableHIIName      = "emissionLineLuminosities:sspSSP:BC2003:IMF:Chabrier:dustMetalsRatio0.4:factorMorphology2.0:abundanceAdjustS:0.2.hdf5"
tableAGNName      = "emissionLineLuminosities_AGN.hdf5"
# Tolerance on the relative difference between line luminosities in the two runs. The luminosities are computed from the
# same galaxies, so are expected to agree to rounding errors in the normalization of the HII region mass function.
toleranceRelative = 1.0e-6
# Gas mass below which the AGN extractor treats the host as having no gas (in M☉).
massGasMinimum    = 1.0e-6
# Minimum number of galaxies with HII region and AGN line emission for the comparisons to be sensitive.
countMinimum      = 10

if os.path.exists(pathOutputs):
    shutil.rmtree(pathOutputs)
os.makedirs(pathOutputs)

# Make copies of the HII region and AGN emission line tables with their dimensions in a different order.
pathData = os.environ.get("GALACTICUS_DATA_PATH")
if pathData is None:
    print("FAILED: GALACTICUS_DATA_PATH is not set, so the emission line tables can not be found")
    sys.exit(0)


def permuteTable(fileNameIn, fileNameOut, axes):
    """Copy an emission line table, storing the dimensions of its line luminosity arrays in a different order."""
    if not os.path.exists(fileNameIn):
        print(f"FAILED: the emission line table '{fileNameIn}' does not exist")
        sys.exit(0)
    with h5py.File(fileNameIn, "r") as tableIn, h5py.File(fileNameOut, "w") as tableOut:
        # The "index" attribute of each axis gives its dimension (counting from zero) in Fortran order. The arrays read by
        # h5py are in C order, so Fortran dimension f is h5py axis (3-f). The new h5py axis a holds the old h5py axis
        # order[a].
        order = (1, 2, 3, 0)
        if sorted(order) != [0, 1, 2, 3] or all(order[order[a]] == a for a in range(4)):
            print("FAILED: the permutation of the emission line tables must not be its own inverse, for the check to be sensitive")
            sys.exit(0)
        for name, value in tableIn.attrs.items():
            tableOut.attrs[name] = value
        # Copy all datasets other than the line luminosities unchanged. (Those without an "index" attribute, such as the
        # normalized ionizing luminosities of the HII region table, have a fixed ordering of their dimensions.)
        for name in tableIn.keys():
            if name != "lines":
                tableIn.copy(name, tableOut)
        for axis in axes:
            indexOld = int(tableIn[axis].attrs["index"])
            tableOut[axis].attrs["index"] = np.int32(3 - order.index(3 - indexOld))
        linesOut = tableOut.create_group("lines")
        for name, dataset in tableIn["lines"].items():
            linesOut.create_dataset(name, data=np.transpose(dataset[...], order))
            for nameAttribute, value in dataset.attrs.items():
                linesOut[name].attrs[nameAttribute] = value


fileNameTableHIIPermuted = os.path.join(pathOutputs, "emissionLineLuminositiesHIIPermuted.hdf5")
fileNameTableAGNPermuted = os.path.join(pathOutputs, "emissionLineLuminositiesAGNPermuted.hdf5")
permuteTable(
    os.path.join(pathData, "static", "hiiRegions", tableHIIName),
    fileNameTableHIIPermuted,
    ("age", "metallicity", "massStellar", "densityHydrogen")
)
permuteTable(
    os.path.join(pathData, "static", "hiiRegions", tableAGNName),
    fileNameTableAGNPermuted,
    ("densityHydrogen", "ionizationParameter", "metallicity", "spectralIndex")
)

def run(label, massMinimum, fileNameTableHII, fileNameTableAGN, cooling=True):
    """Run the model, returning its node data."""
    parameters = etree.parse(parameterFileBase)
    root       = parameters.getroot()
    # Write node data with the standard outputter at a single output, rather than accumulating output analyses.
    for name in ("mergerTreeOutputter", "outputAnalysis", "outputTimes", "outputFileName", "nodePropertyExtractor"):
        for element in root.findall(name):
            root.remove(element)
    etree.SubElement(root, "mergerTreeOutputter", value="standard")
    outputTimes = etree.SubElement(root, "outputTimes", value="list")
    etree.SubElement(outputTimes, "redshifts", value="0.1")
    fileNameOutput = os.path.join("testSuite", pathOutputs, f"{label}.hdf5")
    etree.SubElement(root, "outputFileName", value=fileNameOutput)
    # Build more trees, so that enough galaxies have line emission for the comparisons to be sensitive.
    root.find("mergerTreeBuildMasses/treesPerDecade").set("value", "20")
    # More strongly accreting black holes (as in test-luminosity-function-Halpha-Sobral.py), so that more galaxies have AGN
    # line emission.
    accretion = root.find("blackHoleAccretionRate")
    accretion.find("bondiHoyleAccretionEnhancementSpheroid").set("value", "500.0")
    accretion.find("bondiHoyleAccretionEnhancementCGM"     ).set("value", "600.0")
    accretion.find("bondiHoyleAccretionHotModeOnly"        ).set("value", "false")
    # Set the minimum mass of the HII region mass function.
    massFunction = root.find("hiiRegionMassFunction")
    massFunction.find("massMinimum").set("value", f"{massMinimum:.1e}")
    # Optionally switch off cooling, so that no galaxy acquires any gas.
    if not cooling:
        coolingRate = root.find("coolingRate")
        for child in list(coolingRate):
            coolingRate.remove(child)
        coolingRate.set("value", "zero")
    # Add the emission line extractors, and those of the node indices and black hole accretion rates. (Galaxy gas masses are
    # output by the components themselves.)
    extractors = etree.SubElement(root, "nodePropertyExtractor", value="multi")
    etree.SubElement(extractors, "nodePropertyExtractor", value="nodeIndices"                )
    etree.SubElement(extractors, "nodePropertyExtractor", value="massAccretionRateBlackHoles")
    extractor  = etree.SubElement(extractors, "nodePropertyExtractor", value="luminosityEmissionLine")
    etree.SubElement(extractor, "cloudyTableFileName", value=fileNameTableHII)
    etree.SubElement(extractor, "lineNames"          , value=linesHII )
    etree.SubElement(extractor, "component"          , value="all"    )
    extractor  = etree.SubElement(extractors, "nodePropertyExtractor", value="luminosityEmissionLineAGN")
    etree.SubElement(extractor, "cloudyTableFileName", value=fileNameTableAGN)
    etree.SubElement(extractor, "lineNames"          , value=linesAGN        )
    parameterFile = os.path.join(pathOutputs, f"{label}.xml")
    parameters.write(parameterFile)
    # Use an empty dynamic data directory for this run.
    pathDynamic = os.path.abspath(os.path.join(pathOutputs, f"dynamic_{label}"))
    os.makedirs(pathDynamic)
    environment = dict(os.environ, GALACTICUS_DYNAMIC_DATA_PATH=pathDynamic + "/")
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/{parameterFile}", shell=True, capture_output=True, env=environment)
    log    = status.stdout.decode() + status.stderr.decode()
    if status.returncode != 0 or not os.path.exists(os.path.join("..", fileNameOutput)):
        print(f"FAILED: model run '{label}' failed")
        print(log[-3000:])
        sys.exit(0)
    print(f"SUCCESS: model run '{label}'")
    data = {}
    with h5py.File(os.path.join("..", fileNameOutput), "r") as model:
        output = model["Outputs/Output1"]
        nodes  = output["nodeData"]
        try:
            for name in ("nodeIndex", "diskMassGas", "spheroidMassGas"):
                data[name] = nodes[name][:]
            # Trees are evolved in parallel, so may be output in a different order in each run. Label each node with the index of
            # its tree, so that nodes can be matched between runs.
            data["treeIndex"] = np.repeat(output["mergerTreeIndex"][:], output["mergerTreeCount"][:])
            data["rateAccretionBlackHole"] = np.array([np.sum(rates) for rates in nodes["massAccretionRateBlackHoles"][:]])
            for line in linesHII.split():
                data["HII:" + line] = nodes["luminosityEmissionLineTotal:" + line][:]
            for line in linesAGN.split():
                data["AGN:" + line] = nodes["luminosityEmissionLineAGN:" + line][:]
        except KeyError as error:
            print(f"FAILED: expected dataset missing from the output of model run '{label}': {error}")
            sys.exit(0)
    # Sort nodes by tree and node index.
    order = np.lexsort((data["nodeIndex"], data["treeIndex"]))
    return {name: values[order] for name, values in data.items()}


modelA = run("modelA", 1.0e3, "%DATASTATICPATH%/hiiRegions/" + tableHIIName, "%DATASTATICPATH%/hiiRegions/" + tableAGNName)
modelB = run("modelB", 1.0e2, "testSuite/" + fileNameTableHIIPermuted     , "testSuite/" + fileNameTableAGNPermuted      )
if not (np.array_equal(modelA["treeIndex"], modelB["treeIndex"]) and np.array_equal(modelA["nodeIndex"], modelB["nodeIndex"])):
    print("FAILED: the two model runs did not evolve the same galaxies")
    sys.exit(0)


def compare(kind, lines):
    """Check that line luminosities agree between the two runs."""
    for line in lines.split():
        luminosityA = modelA[f"{kind}:{line}"]
        luminosityB = modelB[f"{kind}:{line}"]
        emitting    = luminosityA > 0.0
        count       = int(np.count_nonzero(emitting))
        if count < countMinimum:
            print(f"FAILED: only {count} galaxies have {kind} {line} emission, too few for the check to be sensitive")
            continue
        if np.any(luminosityB[~emitting] != 0.0):
            print(f"FAILED: {kind} {line} emission is present in the second run only, in some galaxies")
            continue
        ratio = luminosityB[emitting] / luminosityA[emitting]
        if np.max(np.abs(ratio - 1.0)) > toleranceRelative:
            print(f"FAILED: {kind} {line} luminosities differ between the two runs (ratio {np.min(ratio):.6f} to {np.max(ratio):.6f}, in {count} galaxies)")
        else:
            print(f"SUCCESS: {kind} {line} luminosities agree between the two runs in {count} galaxies (ratio {np.min(ratio):.9f} to {np.max(ratio):.9f})")


# HII region line luminosities must not depend on the fraction of HII regions outside the range of the table, or on the order
# of dimensions in the table.
compare("HII", linesHII)
# AGN line luminosities must not depend on the order of dimensions in the table.
compare("AGN", linesAGN)

# Hosts with no gas must have no AGN narrow line emission. This is checked in a run with no cooling, in which all hosts are
# gas-free.
modelC       = run("modelC", 1.0e3, "%DATASTATICPATH%/hiiRegions/" + tableHIIName, "%DATASTATICPATH%/hiiRegions/" + tableAGNName, cooling=False)
gasFree      = modelC["diskMassGas"] + modelC["spheroidMassGas"] <= massGasMinimum
gasFreeAGN   = gasFree & (modelC["rateAccretionBlackHole"] > 0.0)
countGasFree = int(np.count_nonzero(gasFreeAGN))
if countGasFree < countMinimum:
    print(f"FAILED: only {countGasFree} gas-free hosts have accreting black holes, too few for the check of AGN emission from gas-free hosts to be sensitive")
else:
    emittingGasFree = np.zeros(gasFree.size, dtype=bool)
    for line in linesAGN.split():
        emittingGasFree |= gasFree & (modelC["AGN:" + line] > 0.0)
    countEmitting = int(np.count_nonzero(emittingGasFree))
    if countEmitting > 0:
        print(f"FAILED: {countEmitting} gas-free hosts have AGN narrow line emission ({countGasFree} gas-free hosts have accreting black holes)")
    else:
        print(f"SUCCESS: none of the {countGasFree} gas-free hosts with accreting black holes has AGN narrow line emission")
sys.exit(0)
