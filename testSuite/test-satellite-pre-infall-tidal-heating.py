#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Check that pre-infall tidal evolution of halos off the main branch accumulates across promotions along a branch.
#
# With pre-infall orbits tracked (`trackPreInfallOrbit`) and tidal heating applied before infall (`applyPreInfall`), the
# normalized tidal heating of an isolated halo off the main branch evolves at the rate given by the tidal heating rate class,
# which is non-negative (`gnedin1999`, used here, limits it to be so). The normalized tidal heating can therefore never
# decrease along a branch. Until December 2026 the (never evolved) satellite component of the parent replaced the evolved
# component of the progenitor at each promotion, so that the tidal heating, bound mass, and integrated tidal tensor accumulated
# before infall were discarded, and the tidal heating returned to zero at every promotion.

# Ensure output directory exists.
subprocess.run("mkdir -p outputs", shell=True)

# Build the parameter file from the pre-infall evolution regression model, with outputs at many redshifts, and with the index of
# each branch tip recorded so that a branch can be followed across outputs (a node's own index changes as it is promoted).
tree = ET.parse("regressions/preInfallEvolutionNotOnMainBranch.xml")
root = tree.getroot()
root.find("outputFileName").set("value", "testSuite/outputs/satellitePreInfallTidalHeating.hdf5")
redshifts = " ".join(f"{z:.2f}" for z in np.arange(0.0, 3.01, 0.05))
root.find("outputTimes").find("redshifts").set("value", redshifts)
ET.SubElement(root.find("nodeOperator"         ), "nodeOperator"         , value="indexBranchTip")
ET.SubElement(root.find("nodePropertyExtractor"), "nodePropertyExtractor", value="indexBranchTip")
tree.write("outputs/satellitePreInfallTidalHeating.xml")

# Run the model.
with open("outputs/satellitePreInfallTidalHeating.log", "w") as logFile:
    status = subprocess.run(
        "cd ..; ./Galacticus.exe testSuite/outputs/satellitePreInfallTidalHeating.xml",
        shell=True, stdout=logFile, stderr=subprocess.STDOUT
    )
if status.returncode != 0:
    print("FAILED: model run (pre-infall tidal heating)")
    sys.exit(0)
print("SUCCESS: model run (pre-infall tidal heating)")

# Collect the normalized tidal heating of each isolated branch at each output.
histories = {}
with h5py.File("outputs/satellitePreInfallTidalHeating.hdf5", "r") as model:
    for outputName, output in model["Outputs"].items():
        time       = output.attrs["outputTime"]
        nodeData   = output["nodeData"]
        isIsolated = nodeData["nodeIsIsolated"                 ][:]
        indexTip   = nodeData["nodeIndexBranchTip"             ][:]
        nodeIndex  = nodeData["nodeIndex"                      ][:]
        heating    = nodeData["satelliteTidalHeatingNormalized"][:]
        for i in np.where(isIsolated == 1)[0]:
            histories.setdefault(indexTip[i], []).append((time, heating[i], nodeIndex[i]))

# Check that the normalized tidal heating never decreases along a branch. Count the pairs of consecutive outputs across which
# the branch was promoted (its node index changed): these are the pairs that test the transfer of the satellite component.
countChecked  = 0
countPromoted = 0
countFailed   = 0
toleranceRelative = 1.0e-3
for indexTip, history in histories.items():
    history.sort()
    for (time1, heating1, index1), (time2, heating2, index2) in zip(history[:-1], history[1:]):
        countChecked += 1
        if index2 != index1 and heating1 > 0.0:
            countPromoted += 1
        if heating2 < heating1*(1.0-toleranceRelative):
            countFailed += 1
            if countFailed <= 10:
                print(f"   branch {indexTip}: node {index1} -> {index2}; t = {time1:.3f} -> {time2:.3f} Gyr; normalized tidal heating = {heating1:.4e} -> {heating2:.4e}")
print(f"Checked {countChecked} pairs of consecutive outputs ({countPromoted} spanning a promotion of a heated halo); {countFailed} with decreasing tidal heating")
if countPromoted == 0:
    print("FAILED: no heated halo was promoted between outputs, so the test checks nothing")
elif countFailed > 0:
    print("FAILED: pre-infall tidal heating decreases along a branch")
else:
    print("SUCCESS: pre-infall tidal heating never decreases along a branch")
sys.exit(0)
