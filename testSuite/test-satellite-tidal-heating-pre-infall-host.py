#!/usr/bin/env python3
import sys
import os
import subprocess
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Test that the tidal heating of a satellite before infall is computed in the tidal field of the halo into which it will fall.
# Andrew Benson (05-December-2026)
#
# With pre-infall heating enabled (`satelliteTidalHeating` with `applyPreInfall=true`), a node that is not yet a satellite is
# heated by the halo on the host branch at the same time. The heating operator integrates the tidal tensor in the field of that
# host. The `gnedin1999` heating rate must use the same host for the instantaneous tidal tensor. If it instead used the node that
# the satellite will merge with as returned by `mergesWith()` (which, for a node with no merge target, is its own parent) the
# heating of a primary progenitor would be computed in the field of its own descendant.
#
# The model has a static 10^12 Msun host and a 10^8 Msun satellite branch, 3 -> 4, which falls into the host. It is run twice,
# with the mass of node 4 (the descendant of node 3) set to 10^8 and to 4x10^8 Msun. While node 3 evolves before infall its
# tidal heating must not depend on the mass of node 4. (The orbit depends on that mass only through the reduced mass, at the
# 10^-4 level.) Computed in the field of node 4, the heating of node 3 differs by a factor of 3.25 between the two runs.

# Relative difference in tidal heating above which the two runs are considered to differ.
toleranceRelative = 1.0e-2
# Index of the satellite node evolved before infall, and of its descendant.
indexSatellite    = 3
indexDescendant   = 4
massesDescendant  = {"light": "1.0e8", "heavy": "4.0e8"}

os.makedirs("outputs", exist_ok=True)

# Construct parameter and tree files for the two descendant masses.
for label, mass in massesDescendant.items():
    tree = ET.parse("parameters/satelliteTidalHeatingPreInfallHostTree.xml")
    for node in tree.getroot().findall("node"):
        if int(node.find("index").text) == indexDescendant:
            node.find("basic/mass").text = mass
            node.find("satellite/boundMass").text = mass
    tree.write("outputs/satelliteTidalHeatingPreInfallHostTree_" + label + ".xml")
    parameters = ET.parse("parameters/satelliteTidalHeatingPreInfallHost.xml")
    root       = parameters.getroot()
    root.find("mergerTreeConstructor/fileName").set("value", "testSuite/outputs/satelliteTidalHeatingPreInfallHostTree_" + label + ".xml")
    root.find("outputFileName").set("value", "testSuite/outputs/satelliteTidalHeatingPreInfallHost_" + label + ".hdf5")
    parameters.write("outputs/satelliteTidalHeatingPreInfallHost_" + label + ".xml")

# Run the models.
for label in massesDescendant:
    outputFile = "outputs/satelliteTidalHeatingPreInfallHost_" + label + ".hdf5"
    if os.path.exists(outputFile):
        os.remove(outputFile)
    status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/satelliteTidalHeatingPreInfallHost_" + label + ".xml", shell=True)
    if status.returncode != 0:
        print("FAILED: pre-infall tidal heating model ('" + label + "' descendant) failed to run")
        sys.exit(0)
    if not os.path.exists(outputFile):
        print("FAILED: pre-infall tidal heating model ('" + label + "' descendant) produced no output file")
        sys.exit(0)

def readHeating(fileName):
    # Read the tidal heating of the satellite node in each output, keyed by output name.
    heating = {}
    with h5py.File(fileName, "r") as model:
        for outputName, output in model["Outputs"].items():
            nodeData = output["nodeData"]
            indices  = nodeData["nodeIndex"][:]
            if indexSatellite in indices:
                heating[outputName] = nodeData["satelliteTidalHeatingNormalized"][list(indices).index(indexSatellite)]
    return heating

results     = {label: readHeating("outputs/satelliteTidalHeatingPreInfallHost_" + label + ".hdf5") for label in massesDescendant}
outputNames = sorted(results["light"].keys(), key=lambda name: int(name[len("Output"):]))
if len(outputNames) != 2 or sorted(results["heavy"].keys()) != sorted(outputNames):
    print(f"FAILED: expected node {indexSatellite} in two outputs of each model")
    sys.exit(0)

success = True
for outputName in outputNames:
    heatingLight = results["light"][outputName]
    heatingHeavy = results["heavy"][outputName]
    # Check that the satellite is heated, so that the test exercises the heating rate.
    if not heatingLight > 0.0:
        print(f"FAILED: node {indexSatellite} is not heated before infall in {outputName} ({heatingLight:.6e})")
        success = False
        continue
    difference = abs(heatingHeavy-heatingLight)/heatingLight
    print(f"node {indexSatellite} {outputName} tidal heating: {heatingLight:.12e} (light descendant) {heatingHeavy:.12e} (heavy descendant); relative difference {difference:.3e}")
    if not np.isfinite(difference) or difference > toleranceRelative:
        print(f"FAILED: pre-infall tidal heating of node {indexSatellite} in {outputName} depends on the mass of its descendant")
        success = False

if success:
    print("SUCCESS: pre-infall tidal heating is computed in the tidal field of the host, independent of the satellite's descendant")
