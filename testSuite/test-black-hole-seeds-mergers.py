#!/usr/bin/env python3
"""Check that a satellite merger does not prevent a black hole seed from forming in its host.

With interrupt-driven black hole seeding (here the Vergara et al. (2023) seeds, which form a seed when the nuclear star
cluster collapses) a seed is placed in a node only if that node has no black hole component. A satellite merger with zero
initial black hole separation (the default) used to create the host's central black hole component before checking
whether the satellite brought any black hole with it. A satellite with no black hole therefore left the host with a
massless black hole component, which blocked the seeding of that host forever. This test runs the nuclear star cluster
test model, and checks that no galaxy holds black holes all of zero mass while its own nuclear star cluster never formed
a seed. Before this was fixed (December 2026) one of the seven galaxies in this model was in that state at z=0, while
with the fix its nuclear star cluster collapses to form a seed of 4.4×10⁴ M☉.

Andrew Benson, Claude
"""
import os
import subprocess
import sys

import h5py
import numpy as np
from lxml import etree

# This script runs with the working directory set to testSuite/, while the model is run from the repository root.
parameterFileBase = "testSuite/parameters/test-nuclear-star-cluster.xml"
parameterFile     = "testSuite/outputs/blackHoleSeedsMergers.xml"
outputFile        = "testSuite/outputs/blackHoleSeedsMergers.hdf5"
outputPath        = os.path.join("..", outputFile)

os.makedirs("outputs", exist_ok=True)
if os.path.exists(outputPath):
    os.remove(outputPath)

# Build the parameter file: the nuclear star cluster test model, with its output redirected and the masses of all black
# holes in each galaxy added to the output.
parameters = etree.parse(os.path.join("..", parameterFileBase))
root       = parameters.getroot()
root.find("outputFileName").set("value", outputFile)
extractors = root.find("nodePropertyExtractor")
etree.SubElement(extractors, "nodePropertyExtractor", value="massBlackHoles")
parameters.write(os.path.join("..", parameterFile))

status = subprocess.run(f"cd ..; ./Galacticus.exe {parameterFile}", shell=True, capture_output=True)
log = status.stdout.decode() + status.stderr.decode()
if status.returncode != 0 or not os.path.exists(outputPath):
    print("FAILED: the black hole seeds mergers model did not run")
    print(log[-2000:])
    sys.exit(0)
print("SUCCESS: model run")

with h5py.File(outputPath, "r") as f:
    try:
        nodes             = f["Outputs/Output1/nodeData"]
        # Black hole masses are output as one list per galaxy, with one entry per black hole.
        massesBlackHoles  = nodes["massBlackHoles"   ][:]
        massSeedFormed    = nodes["blackHoleSeedMass"][:]
    except KeyError as e:
        print(f"FAILED: expected dataset missing from the output: {e}")
        sys.exit(0)
countBlackHoles = np.array([len(masses)                                for masses in massesBlackHoles])
allMassless     = np.array([len(masses) > 0 and np.all(masses <= 0.0) for masses in massesBlackHoles])
if np.count_nonzero(massSeedFormed > 0.0) == 0:
    print("FAILED: no black hole seed formed in the model, so the check is not sensitive")
    sys.exit(0)
countBlocked = int(np.count_nonzero(allMassless & (massSeedFormed <= 0.0)))
if countBlocked > 0:
    print(f"FAILED: {countBlocked} of {countBlackHoles.size} galaxies hold only massless black holes, and their nuclear star clusters never formed a seed")
else:
    print(f"SUCCESS: no galaxy holds only massless black holes without having formed a seed ({np.count_nonzero(countBlackHoles > 0)} of {countBlackHoles.size} galaxies have black holes)")
sys.exit(0)
