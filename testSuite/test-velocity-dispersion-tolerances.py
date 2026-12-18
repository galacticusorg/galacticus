#!/usr/bin/env python3
"""Check that the velocityDispersion node property extractor applies its integration tolerances and its
[integrationFailureIsFatal] option to every direction which it computes by integration.

The [toleranceRelative] and [integrationFailureIsFatal] parameters were once applied only to the lineOfSight direction. The
lineOfSightInteriorAverage and lambdaR directions used hard-coded tolerances, and their integrations passed no status, so a
failed integration aborted even if [integrationFailureIsFatal] was false. Here the quickTest model is run with each of these
two directions:

* with the default tolerances, and with tolerances ten times tighter - the results must change (but only slightly);
* with an unachievable tolerance, and [integrationFailureIsFatal]=true - the model must abort, reporting an integral failure
  for that direction;
* with an unachievable tolerance, and [integrationFailureIsFatal]=false - the model must complete.

Andrew Benson (16-December-2026)
"""

import os
import subprocess
import sys

import h5py
import numpy as np
from lxml import etree

os.makedirs("outputs", exist_ok=True)

# Radius specifiers for the two directions tested.
specifiers = {
    "interiorAverage": "stellarMassFraction{0.5}:all:galactic:lineOfSightInteriorAverage:1.0",
    "lambdaR"        : "stellarMassFraction{0.5}:spheroid:stellar:lambdaR:1.0",
}
# The tolerance parameter used by each direction.
toleranceParameter = {
    "interiorAverage": "toleranceRelative",
    "lambdaR"        : "toleranceRelativeLambdaR",
}
# Tighter (by a factor of ten than the defaults), but achievable, tolerances for each direction.
toleranceTight = {
    "interiorAverage": "1.0e-4",
    "lambdaR"        : "1.0e-3",
}
# A relative tolerance which can not be achieved.
toleranceUnachievable = "1.0e-15"
failures = []


def check(condition, description):
    print(("SUCCESS: " if condition else "FAILED: ") + description)
    if not condition:
        failures.append(description)


def runModel(name, direction, tolerance=None, failureIsFatal=None):
    """Run the model with the given settings. Return the run status, and the log file name."""
    parameters = etree.parse("../parameters/quickTest.xml")
    root = parameters.getroot()
    masses = root.find("mergerTreeBuildMasses")
    masses.getparent().replace(
        masses,
        etree.fromstring('<mergerTreeBuildMasses value="fixedMass"><massTree value="1.0e12 3.0e12"/><treeCount value="1 1"/></mergerTreeBuildMasses>')
    )
    for element in root.findall("outputFileName") + root.findall("mergerTreeMassResolution") + root.findall("nodePropertyExtractor"):
        root.remove(element)
    etree.SubElement(root, "mergerTreeMassResolution", value="fixed").append(etree.Element("massResolution", value="1.0e10"))
    etree.SubElement(root, "outputFileName", value="testSuite/outputs/velocityDispersionTolerances_" + name + ".hdf5")
    extractor = etree.SubElement(etree.SubElement(root, "nodePropertyExtractor", value="multi"), "nodePropertyExtractor", value="velocityDispersion")
    etree.SubElement(extractor, "radiusSpecifiers", value=specifiers[direction])
    if tolerance is not None:
        etree.SubElement(extractor, toleranceParameter[direction], value=tolerance)
    if failureIsFatal is not None:
        etree.SubElement(extractor, "integrationFailureIsFatal", value=failureIsFatal)
    parameterFileName = "outputs/velocityDispersionTolerances_" + name + ".xml"
    parameters.write(parameterFileName)
    logFileName = "outputs/velocityDispersionTolerances_" + name + ".log"
    print("Running model '" + name + "'...")
    with open(logFileName, "w") as logFile:
        status = subprocess.run("cd ..; ./Galacticus.exe testSuite/" + parameterFileName, shell=True, stdout=logFile,
                                stderr=subprocess.STDOUT)
    print("...done (" + str(status.returncode) + ")")
    return status.returncode, logFileName


def readDispersions(name):
    with h5py.File("outputs/velocityDispersionTolerances_" + name + ".hdf5", "r") as model:
        nodes = model["Outputs/Output1/nodeData"]
        massStellar = nodes["diskMassStellar"][:] + nodes["spheroidMassStellar"][:]
        dispersion = nodes["velocityDispersion"][:].flatten()
    # Only galaxies with stars have a defined half-mass radius.
    return dispersion[massStellar > 0.0]


for direction in specifiers:
    # Default and tight tolerances.
    statusDefault, logDefault = runModel(direction + "Default", direction)
    statusTight, logTight = runModel(direction + "Tight", direction, tolerance=toleranceTight[direction])
    check(statusDefault == 0, direction + ": model with default tolerances completes (see " + logDefault + ")")
    check(statusTight == 0, direction + ": model with tight tolerances completes (see " + logTight + ")")
    if statusDefault == 0 and statusTight == 0:
        dispersionDefault = readDispersions(direction + "Default")
        dispersionTight = readDispersions(direction + "Tight")
        nonZero = (dispersionDefault != 0.0) & (dispersionTight != 0.0)
        check(np.count_nonzero(nonZero) > 0, direction + ": model has galaxies with non-zero results (" + str(np.count_nonzero(nonZero)) + " found)")
        if np.count_nonzero(nonZero) > 0:
            difference = np.max(np.abs(dispersionTight[nonZero] / dispersionDefault[nonZero] - 1.0))
            check(difference > 0.0, direction + ": the tolerance changes the results (maximum relative change " + f"{difference:.3e})")
            check(difference < 1.0e-1, direction + ": the tolerance changes the results only slightly (maximum relative change " + f"{difference:.3e})")
    # Unachievable tolerance with integration failure fatal.
    statusFatal, logFatal = runModel(direction + "Fatal", direction, tolerance=toleranceUnachievable, failureIsFatal="true")
    with open(logFatal) as logFile:
        reported = (direction if direction == "lambdaR" else "line-of-sight interior average") + " velocity dispersion integral failure" in logFile.read()
    check(statusFatal != 0 and reported,
          direction + ": model with an unachievable tolerance aborts with an integral failure when failure is fatal (see " + logFatal + ")")
    # Unachievable tolerance with integration failure not fatal.
    statusTolerated, logTolerated = runModel(direction + "Tolerated", direction, tolerance=toleranceUnachievable, failureIsFatal="false")
    check(statusTolerated == 0,
          direction + ": model with an unachievable tolerance completes when failure is not fatal (see " + logTolerated + ")")

# Always exit with status 0 - failure is signaled by "FAILED" in the output above.
sys.exit(0)
