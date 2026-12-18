#!/usr/bin/env python3
"""Check that star formation and stellar feedback operate in a ``verySimple`` spheroid.

The ``starFormationSpheroids`` and ``stellarFeedbackSpheroids`` node operators skip spheroids that are not physically
plausible. Before December 2026 that test included a minimum angular momentum, but the ``verySimple`` spheroid has no
angular momentum property (its getter returns zero), so such spheroids never formed stars and never drove outflows,
whatever their gas content.

The model is the ``finalTimeBeforeOutputTime`` regression model (which uses a ``verySimple`` spheroid) modified so that
spheroids acquire gas and that all stars must form in spheroids:

* disk star formation is switched off;
* ``simple`` merger mass movements send gas to the spheroid in mergers;
* halo spins are included (the ``fixed`` galactic structure solver sets radii proportional to the spin, so without spin
  every spheroid has zero radius, and fails the radius test).

The test requires that disks contain no stars, that some spheroids contain gas, and that every spheroid containing gas
has formed stars. It then runs the same model without the ``stellarFeedbackSpheroids`` operator, and requires that
feedback reduces the total baryonic mass of spheroids.

Andrew Benson, Claude
"""
import os
import subprocess
import sys
import xml.etree.ElementTree as ET

import h5py
import numpy as np

# Minimum fractional reduction in total spheroid baryonic mass required from stellar feedback.
FEEDBACK_REDUCTION_MINIMUM = 1.0e-2


def buildParameters(fileName, outputFileName, feedback):
    """Build a parameter file from the regression model, optionally omitting spheroid stellar feedback."""
    tree       = ET.parse("regressions/finalTimeBeforeOutputTime.xml")
    parameters = tree.getroot()
    parameters.find("outputFileName").set("value", outputFileName)
    # Switch off disk star formation, and add halo spin operators after the dark matter profile operator.
    operators  = parameters.find("nodeOperator")
    for operator in operators.findall("nodeOperator"):
        if operator.get("value") == "starFormationDisks" or (not feedback and operator.get("value") == "stellarFeedbackSpheroids"):
            operators.remove(operator)
    index = [operator.get("value") for operator in operators.findall("nodeOperator")].index("darkMatterProfileInitialize")
    spinRandom = ET.Element("nodeOperator", value="haloAngularMomentumRandom")
    ET.SubElement(spinRandom, "factorReset", value="2.0")
    operators.insert(index+1, spinRandom)
    operators.insert(index+2, ET.Element("nodeOperator", value="haloAngularMomentumInterpolate"))
    parameters.find("componentSpin").set("value", "scalar")
    # Use merger mass movements which send gas to the spheroid.
    movements = parameters.find("mergerMassMovements")
    movements.set("value", "simple")
    ET.SubElement(movements, "destinationGasMinorMerger", value="spheroid")
    ET.SubElement(movements, "massRatioMajorMerger"     , value="0.1"     )
    tree.write(fileName)


def runModel(name, feedback):
    """Run the model, returning the masses of stars and gas at the output, or None on failure."""
    fileNameParameters = f"outputs/spheroidVerySimpleStarFormation{name}.xml"
    fileNameOutput     = f"outputs/spheroidVerySimpleStarFormation{name}.hdf5"
    buildParameters(fileNameParameters, "testSuite/"+fileNameOutput, feedback)
    with open(f"outputs/spheroidVerySimpleStarFormation{name}.log", "w") as log:
        status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/{fileNameParameters}", stdout=log, stderr=log, shell=True)
    if status.returncode != 0 or not os.path.exists(fileNameOutput):
        print(f"FAILED: model run ({name}) failed")
        return None
    with h5py.File(fileNameOutput, "r") as model:
        nodes = model["Outputs/Output1/nodeData"]
        return {property: nodes[property][:] for property in ("diskMassStellar", "spheroidMassGas", "spheroidMassStellar")}


os.makedirs("outputs", exist_ok=True)
withFeedback = runModel("Feedback", feedback=True)
if withFeedback is None:
    sys.exit(0)

# Check star formation.
if np.any(withFeedback["diskMassStellar"] > 0.0):
    print("FAILED: disks formed stars, but disk star formation is switched off")
hasGas   = withFeedback["spheroidMassGas"    ] > 0.0
hasStars = withFeedback["spheroidMassStellar"] > 0.0
print(f"Spheroids with gas: {np.count_nonzero(hasGas)}; of which with stars: {np.count_nonzero(hasGas & hasStars)}; "
      f"total spheroid stellar mass: {np.sum(withFeedback['spheroidMassStellar']):.4e} M☉")
if np.count_nonzero(hasGas) == 0:
    print("FAILED: no spheroids contain gas, so star formation in spheroids is not tested")
elif np.all(hasStars[hasGas]):
    print("SUCCESS: all spheroids containing gas have formed stars")
else:
    print("FAILED: some spheroids containing gas have formed no stars")

# Check stellar feedback.
withoutFeedback = runModel("NoFeedback", feedback=False)
if withoutFeedback is None:
    sys.exit(0)
massWith    = np.sum(withFeedback   ["spheroidMassGas"]+withFeedback   ["spheroidMassStellar"])
massWithout = np.sum(withoutFeedback["spheroidMassGas"]+withoutFeedback["spheroidMassStellar"])
print(f"Total spheroid baryonic mass with feedback: {massWith:.4e} M☉; without: {massWithout:.4e} M☉")
if massWith < (1.0-FEEDBACK_REDUCTION_MINIMUM)*massWithout:
    print("SUCCESS: stellar feedback reduces the baryonic mass of spheroids")
else:
    print("FAILED: stellar feedback does not reduce the baryonic mass of spheroids")
sys.exit(0)
