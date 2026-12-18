#!/usr/bin/env python3
"""Check that the radiative efficiency output for a black hole of zero mass is zero.

The accretion disk models are undefined for a black hole of zero mass (its Eddington accretion rate and gravitational radius
are zero), so `nodeOperatorBlackHolesAccretion` grows such a black hole at the full accretion rate, with zero radiative and jet
efficiencies. The `radiativeEfficiencyBlackHoles` property extractor must report the efficiency used in the evolution, so it
must also give zero for these black holes. (It used to report the accretion disk's efficiency for them regardless.)

The `blackHoleZeroMassAccretion` regression model, in which black holes are seeded with zero mass and accrete in proportion to
the spheroid star formation rate (which does not depend on black hole mass), is run with black hole masses and radiative
efficiencies output. (A black hole is created, with zero mass, in the host of each galaxy merger, and grows only while the host's
spheroid forms stars, so some remain of zero mass.) More trees are run than in the regression, so that the output contains
black holes of zero mass. Black holes of zero mass must have zero radiative efficiency, and those of non-zero mass a positive
one.

Andrew Benson, Claude
"""
import os
import subprocess
import sys

import h5py
import numpy as np

pathOutputDirectory = os.path.abspath("outputs/blackHoleRadiativeEfficiencyZeroMass")
os.makedirs(pathOutputDirectory, exist_ok=True)
fileParameters = os.path.join(pathOutputDirectory, "blackHoleRadiativeEfficiencyZeroMass.xml")
fileOutput     = os.path.join(pathOutputDirectory, "blackHoleRadiativeEfficiencyZeroMass.hdf5")
fileLog        = os.path.join(pathOutputDirectory, "blackHoleRadiativeEfficiencyZeroMass.log")

# Construct the parameter file from the regression model, with the required properties output.
with open("regressions/blackHoleZeroMassAccretion.xml") as fileIn:
    parameters = fileIn.read()
parameters = parameters.replace("testSuite/outputs/regressions/blackHoleZeroMassAccretion.hdf5", fileOutput)
parameters = parameters.replace('<treesPerDecade value="2"/>', '<treesPerDecade value="20"/>')
parameters = parameters.replace(
    "</parameters>",
    """  <nodePropertyExtractor value="multi">
    <nodePropertyExtractor value="nodeIndices"/>
    <nodePropertyExtractor value="massBlackHoles"/>
    <nodePropertyExtractor value="radiativeEfficiencyBlackHoles"/>
  </nodePropertyExtractor>
</parameters>"""
)
with open(fileParameters, "w") as fileOut:
    fileOut.write(parameters)

# Run the model.
with open(fileLog, "w") as log:
    status = subprocess.run(f"cd ..; ./Galacticus.exe {fileParameters}", shell=True, stdout=log, stderr=subprocess.STDOUT)
if status.returncode != 0 or not os.path.exists(fileOutput):
    print(f"FAILED: model did not complete (return code {status.returncode}); see {fileLog}")
    # Always exit with status 0 - failure is signaled by "FAILED" in the output above.
    sys.exit(0)

# Gather the masses and radiative efficiencies of all black holes at all outputs.
masses       = []
efficiencies = []
with h5py.File(fileOutput, "r") as model:
    for output in model["Outputs"].values():
        nodes = output["nodeData"]
        for mass, efficiency in zip(nodes["massBlackHoles"][:], nodes["radiativeEfficiencyBlackHoles"][:]):
            masses      .extend(np.atleast_1d(mass      ))
            efficiencies.extend(np.atleast_1d(efficiency))
masses       = np.array(masses      )
efficiencies = np.array(efficiencies)
zeroMass     = masses <= 0.0

failed = False
print(f"   {np.count_nonzero(zeroMass)} black holes of zero mass, {np.count_nonzero(~zeroMass)} of non-zero mass")
if np.count_nonzero(zeroMass) == 0 or np.count_nonzero(~zeroMass) == 0:
    print("FAILED: the model must contain black holes of both zero and non-zero mass for this test to be sensitive")
    failed = True
else:
    if np.any(efficiencies[zeroMass] != 0.0):
        countNonZero = np.count_nonzero(efficiencies[zeroMass] != 0.0)
        print(f"FAILED: {countNonZero} black holes of zero mass have non-zero radiative efficiency (e.g. {efficiencies[zeroMass][efficiencies[zeroMass] != 0.0][0]})")
        failed = True
    else:
        print("SUCCESS: black holes of zero mass have zero radiative efficiency")
    if np.any(~(efficiencies[~zeroMass] > 0.0)):
        print("FAILED: some black holes of non-zero mass have a radiative efficiency which is not positive")
        failed = True
    else:
        print("SUCCESS: black holes of non-zero mass have positive radiative efficiency")

# Always exit with status 0 - failure is signaled by "FAILED" in the output above.
if failed:
    print("FAILED: black hole radiative efficiency for zero-mass black holes")
    sys.exit(0)
print("SUCCESS: black hole radiative efficiency for zero-mass black holes")
