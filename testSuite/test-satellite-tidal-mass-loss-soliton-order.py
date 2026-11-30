#!/usr/bin/env python3
import sys
import os
import subprocess
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Test that tidal mass loss from soliton-only satellites does not depend on the order in which node operators are listed.
# Andrew Benson (25-November-2026)
#
# In the soliton-only state the solitonMassCore and solitonDensityCore meta-properties of a satellite are derived quantities: the
# dark matter profile sets them from the evolved (unscattered) core mass whenever it constructs the satellite's mass
# distribution. The satelliteTidalMassLossSoliton operator, and the du2018 tidal stripping model that it uses for the core, must
# therefore not rely on those meta-properties having been set earlier in the same evaluation by some other operator (such as
# satelliteOrbit, which constructs the satellite's mass distribution). If they did, then with the tidal mass loss operator listed
# before the satellite orbit operator they would see values left over from an earlier state of the satellite, and the evolution
# would differ from that with the operators in the opposite order.
#
# The model (a satellite stripped to its soliton immediately, with a satellite of its own orbiting within its core, so that both
# are in the soliton-only state) is run with the tidal mass loss operator after, and then before, the satellite orbit operator.
# The evolved core masses and bound masses of the satellites must agree between the two runs.
#
# The test also checks that, in the soliton-only state, the bound mass decays at the same fractional rate as the core mass, so
# that the ratio of the two is constant and the bound mass remains positive. The bound mass of satellite 203 is set in the tree
# file to be much less than the total mass of its soliton. Scaling the rate of loss of core mass by the ratio of total to core
# soliton masses (which assumes that the bound mass equals that total) drives its bound mass negative by the final output.

# Relative difference above which the two runs are considered to differ. Without the fix, the differences are 10^-8 or more.
toleranceRelative      = 1.0e-12
# Fractional change in the ratio of bound mass to core mass between the first and last outputs above which the two are considered
# not to decay at the same fractional rate. Changes of order 10^-7 arise from the tolerance of the ODE solver. With the bound
# mass rate scaled from the core mass rate, the ratio changes by more than 100%.
toleranceRatio         = 1.0e-5

# Soliton status value for the soliton-only state (see source/dark_matter_profiles_DMO/soliton_status.F90).
statusSolitonOnly = 2
satellites        = [203, 204]
properties        = ["solitonMassCoreNormal", "solitonMassCore", "solitonDensityCore", "satelliteBoundMass"]

os.makedirs("outputs", exist_ok=True)

# Construct parameter files for the two operator orders.
orders = ["after", "before"]
for order in orders:
    tree      = ET.parse("parameters/satelliteTidalMassLossSolitonOrder.xml")
    root      = tree.getroot()
    operators = root.find("nodeOperator")
    if order == "before":
        names      = [operator.get("value") for operator in operators.findall("nodeOperator")]
        massLoss   = operators.findall("nodeOperator")[names.index("satelliteTidalMassLossSoliton")]
        operators.remove(massLoss)
        names      = [operator.get("value") for operator in operators.findall("nodeOperator")]
        operators.insert(names.index("satelliteOrbit"), massLoss)
    root.find("outputFileName").set("value", "testSuite/outputs/satelliteTidalMassLossSolitonOrder_" + order + ".hdf5")
    tree.write("outputs/satelliteTidalMassLossSolitonOrder_" + order + ".xml")

# Run the models.
for order in orders:
    outputFile = "outputs/satelliteTidalMassLossSolitonOrder_" + order + ".hdf5"
    if os.path.exists(outputFile):
        os.remove(outputFile)
    status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/satelliteTidalMassLossSolitonOrder_" + order + ".xml", shell=True)
    if status.returncode != 0:
        print("FAILED: soliton tidal mass loss model (operator order '" + order + "') failed to run")
        sys.exit(0)
    if not os.path.exists(outputFile):
        print("FAILED: soliton tidal mass loss model (operator order '" + order + "') produced no output file")
        sys.exit(0)

def readOutputs(fileName):
    # Read the soliton status and the properties of each node in each output, keyed by output name and then node index.
    data = {}
    with h5py.File(fileName, "r") as model:
        for outputName, output in model["Outputs"].items():
            nodeData = output["nodeData"]
            data[outputName] = {
                int(index): {name: nodeData[name][i] for name in ["solitonStatus"]+properties}
                for i, index in enumerate(nodeData["nodeIndex"][:])
            }
    return data

results     = {order: readOutputs("outputs/satelliteTidalMassLossSolitonOrder_" + order + ".hdf5") for order in orders}
outputNames = sorted(results["after"].keys(), key=lambda name: int(name[len("Output"):]))
if len(outputNames) != 3:
    print(f"FAILED: expected three outputs, found {len(outputNames)}")
    sys.exit(0)

success = True
for outputName in outputNames:
    for index in satellites:
        if any(index not in results[order][outputName] for order in orders):
            print(f"FAILED: satellite {index} is missing from {outputName}")
            success = False
            continue
        # Check that the satellite is in the soliton-only state, so that the test exercises that state.
        status = int(results["after"][outputName][index]["solitonStatus"])
        if status != statusSolitonOnly:
            print(f"FAILED: satellite {index} has soliton status {status} in {outputName}, but should be soliton-only ({statusSolitonOnly})")
            success = False
            continue
        for name in properties:
            valueAfter  = results["after" ][outputName][index][name]
            valueBefore = results["before"][outputName][index][name]
            difference  = abs(valueBefore-valueAfter)/abs(valueAfter)
            print(f"satellite {index} {outputName} {name}: {valueAfter:.12e} (after) {valueBefore:.12e} (before); relative difference {difference:.3e}")
            if not np.isfinite(difference) or difference > toleranceRelative:
                print(f"FAILED: {name} of satellite {index} in {outputName} depends on the order of node operators")
                success = False

# Check that the bound mass remains positive, and decays at the same fractional rate as the core mass.
for index in satellites:
    if any(index not in results["after"][outputName] for outputName in outputNames):
        continue
    for outputName in outputNames:
        massBound = results["after"][outputName][index]["satelliteBoundMass"]
        if not massBound > 0.0:
            print(f"FAILED: bound mass of satellite {index} in {outputName} is not positive ({massBound:.6e})")
            success = False
    ratio  = [results["after"][outputName][index]["satelliteBoundMass"]/results["after"][outputName][index]["solitonMassCoreNormal"] for outputName in outputNames]
    change = abs(ratio[-1]/ratio[0]-1.0)
    print(f"satellite {index}: ratio of bound mass to core mass {ratio[0]:.12e} (first output) {ratio[-1]:.12e} (last output); fractional change {change:.3e}")
    if not np.isfinite(change) or change > toleranceRatio:
        print(f"FAILED: the bound mass of satellite {index} does not decay at the same fractional rate as its core mass")
        success = False

if success:
    print("SUCCESS: tidal mass loss from soliton-only satellites is independent of the order of node operators, and the bound mass decays with the core mass")
