#!/usr/bin/env python3
"""Check the map of a model (scripts/parameters/parametersGraph.py) against
what a run of that model recorded that it built.

Runs quickTest.xml, then compares, with
scripts/parameters/parametersGraphCheck.py, the objects in its map with those
recorded in the Parameters group of its output: every object recorded must be
in the map, at the same place in the parameter tree and with the same
implementation, and each must be a class default in the map if and only if the
run marked it defaulted. As a check that the comparison does detect a
difference, the map of the same file with the virialOrbit object removed must
be reported to disagree.

Andrew Benson (30-November-2026)
"""

import json
import os
import subprocess
import sys

from lxml import etree

outputDirectory = "outputs/parametersGraphCheck"
os.makedirs(outputDirectory, exist_ok=True)
outputFile = os.path.abspath(os.path.join(outputDirectory, "quickTest.hdf5"))
parameterFile = os.path.abspath(os.path.join(outputDirectory, "quickTest.xml"))
reducedFile = os.path.abspath(os.path.join(outputDirectory, "quickTestReduced.xml"))
catalogFile = os.path.abspath(os.path.join(outputDirectory, "parameters.catalog.json"))

# Write the model with an output file of its own.
tree = etree.parse("../parameters/quickTest.xml")
root = tree.getroot()
for element in root.findall("outputFileName"):
    root.remove(element)
etree.SubElement(root, "outputFileName").set("value", outputFile)
tree.write(parameterFile)
# The same model with one object removed, whose map must disagree with the run.
for element in root.findall("virialOrbit"):
    root.remove(element)
tree.write(reducedFile)

if os.path.exists(outputFile):
    os.remove(outputFile)
status = subprocess.run(f"cd ..; ./Galacticus.exe {parameterFile}", shell=True)
if status.returncode != 0 or not os.path.exists(outputFile):
    print(f"FAILED: quickTest.xml did not run (return code {status.returncode})")
    sys.exit(0)


def check(parameters, name):
    """Compare the map of `parameters` with the run, returning the result, or
    None if the comparison could not be made."""
    resultFile = os.path.join(outputDirectory, name + ".json")
    catalog = f"--catalog {catalogFile}" if os.path.exists(catalogFile) else ""
    status = subprocess.run(
        f"cd ..; ./scripts/parameters/parametersGraphCheck.py {parameters} {outputFile} {catalog} "
        f"--json testSuite/{resultFile}",
        shell=True)
    if status.returncode != 0 or not os.path.exists(resultFile):
        print(f"FAILED: parametersGraphCheck.py did not run for {name} (return code {status.returncode})")
        return None
    with open(resultFile) as handle:
        return json.load(handle)


# Build the parameter catalog once, for both comparisons.
status = subprocess.run(
    "cd ..; python3 -c \"import json, sys; sys.path.insert(0, 'python'); "
    "from Galacticus.Parameters.catalog import build_catalog; "
    f"json.dump(build_catalog('source', log=lambda message: None), open('{catalogFile}', 'w'))\"",
    shell=True)
if status.returncode != 0:
    print("FAILED: the parameter catalog could not be built")
    sys.exit(0)

# The map of the model which was run must agree with the run.
result = check(parameterFile, "quickTest")
if result is None:
    sys.exit(0)
disagreements = {kind: result[kind] for kind in ("missing", "extra", "origin", "unusedRecorded") if result[kind]}
if disagreements:
    for kind, objects in disagreements.items():
        for item in objects:
            print(f"FAILED: map and run disagree ({kind}): {item}")
elif result["matched"] == 0:
    print("FAILED: no objects were matched between the map and the run")
else:
    print(f"SUCCESS: map of quickTest.xml agrees with the run ({result['matched']} objects)")

# The map of the model with an object removed must disagree with the run.
result = check(reducedFile, "quickTestReduced")
if result is None:
    sys.exit(0)
if any("virialOrbit[benson2005]" in item for item in result["origin"]):
    print("SUCCESS: a difference between the map and the run is detected")
else:
    print("FAILED: removing virialOrbit from the map was not detected as a difference from the run")
sys.exit(0)
