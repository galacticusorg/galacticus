#!/usr/bin/env python3
import sys
import os
import subprocess
import xml.etree.ElementTree as ET

# Test that destruction of a satellite by stripping of its solitonic core fails with an error, rather than hanging, if the
# satelliteDestruction timestepper is not included.
# Andrew Benson (05-December-2026)
#
# The satelliteTidalMassLossSoliton node operator triggers destruction of a satellite (once its core mass falls below a fraction of
# that at the start of core stripping) only by setting its destruction time. The satellite is then removed by the
# satelliteDestruction timestepper. Without that timestepper the destruction criterion stays satisfied, the destruction interrupt is
# triggered again each time the satellite is evolved, and the tree evolver loops forever. The operator must instead report an error
# explaining that the timestepper is required (as the massThreshold satellite destruction operator does).
#
# The soliton tidal mass loss model of testSuite/parameters/satelliteTidalMassLossSolitonOrder.xml is run with the destruction
# fraction set close to unity, so that destruction is triggered at once: first with the satelliteDestruction timestepper added,
# which must run to completion, and then without it, which must stop with the error (and not run until the time limit).

# Time limit (in seconds) for each model. Each model takes well under a second to run.
timeLimit        = 300
# Error message which must be reported in the absence of the satelliteDestruction timestepper.
messageExpected  = "satellite was previously triggered for destruction - but still exists"

os.makedirs("outputs", exist_ok=True)

# Construct parameter files with and without the satelliteDestruction timestepper.
variants = ["withTimestepper", "withoutTimestepper"]
for variant in variants:
    tree      = ET.parse("parameters/satelliteTidalMassLossSolitonOrder.xml")
    root      = tree.getroot()
    operators = root.find("nodeOperator")
    massLoss  = [operator for operator in operators.findall("nodeOperator") if operator.get("value") == "satelliteTidalMassLossSoliton"][0]
    ET.SubElement(massLoss, "fractionMassCoreDestruction").set("value", "0.999999")
    if variant == "withTimestepper":
        ET.SubElement(root.find("mergerTreeEvolveTimestep"), "mergerTreeEvolveTimestep").set("value", "satelliteDestruction")
    root.find("outputFileName").set("value", "testSuite/outputs/satelliteTidalMassLossSolitonDestruction_" + variant + ".hdf5")
    tree.write("outputs/satelliteTidalMassLossSolitonDestruction_" + variant + ".xml")

# Run the models, capturing their output to log files.
status = {}
for variant in variants:
    with open("outputs/satelliteTidalMassLossSolitonDestruction_" + variant + ".log", "w") as log:
        try:
            run             = subprocess.run("cd ..; exec ./Galacticus.exe testSuite/outputs/satelliteTidalMassLossSolitonDestruction_" + variant + ".xml", shell=True, stdout=log, stderr=subprocess.STDOUT, timeout=timeLimit)
            status[variant] = run.returncode
        except subprocess.TimeoutExpired:
            status[variant] = None

success = True
# With the timestepper the model must run to completion.
if status["withTimestepper"] is None:
    print(f"FAILED: model with the satelliteDestruction timestepper did not finish within {timeLimit} s")
    success = False
elif status["withTimestepper"] != 0:
    print("FAILED: model with the satelliteDestruction timestepper failed to run (see testSuite/outputs/satelliteTidalMassLossSolitonDestruction_withTimestepper.log)")
    success = False
else:
    print("model with the satelliteDestruction timestepper ran to completion")
# Without the timestepper the model must stop with the expected error.
with open("outputs/satelliteTidalMassLossSolitonDestruction_withoutTimestepper.log") as log:
    reported = messageExpected in log.read()
if status["withoutTimestepper"] is None:
    print(f"FAILED: model without the satelliteDestruction timestepper did not finish within {timeLimit} s - soliton destruction loops forever")
    success = False
elif status["withoutTimestepper"] == 0 or not reported:
    print("FAILED: model without the satelliteDestruction timestepper did not stop with an error explaining that the timestepper is required")
    success = False
else:
    print("model without the satelliteDestruction timestepper stopped with an error explaining that the timestepper is required")

if success:
    print("SUCCESS: soliton core destruction without the satelliteDestruction timestepper reports an error rather than hanging")
