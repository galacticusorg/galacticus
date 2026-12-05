#!/usr/bin/env python3
"""Check that a satellite merger does not prevent a black hole seed from forming in its host.

With interrupt-driven black hole seeding (here the Vergara et al. (2023) seeds, which form a seed when the nuclear star
cluster collapses) a seed is placed in a node only if that node has no black hole component. A satellite merger (with zero
initial black hole separation, the default, for the standard black hole component; always, for the simple component) used
to create the host's black hole component before checking whether the satellite brought any black hole with it. A
satellite with no black hole therefore left the host with a massless black hole component, which blocked the seeding of
that host forever. This test runs the nuclear star cluster test model, once with each of the standard and simple black
hole components, and checks that no galaxy holds black holes all of zero mass while its own nuclear star cluster never
formed a seed. Before this was fixed (December 2026) one of the seven galaxies in this model was in that state at z=0 with
either component, while with the fix its nuclear star cluster collapses to form a seed of 4.4×10⁴ M☉.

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

os.makedirs("outputs", exist_ok=True)

for component in ("standard", "simple"):
    parameterFile = f"testSuite/outputs/blackHoleSeedsMergers_{component}.xml"
    outputFile    = f"testSuite/outputs/blackHoleSeedsMergers_{component}.hdf5"
    outputPath    = os.path.join("..", outputFile)
    if os.path.exists(outputPath):
        os.remove(outputPath)
    # Build the parameter file: the nuclear star cluster test model, with the chosen black hole component, its output
    # redirected, and the masses of all black holes in each galaxy added to the output.
    parameters = etree.parse(os.path.join("..", parameterFileBase))
    root       = parameters.getroot()
    root.find("componentBlackHole").set("value", component)
    root.find("outputFileName"    ).set("value", outputFile)
    extractors = root.find("nodePropertyExtractor")
    etree.SubElement(extractors, "nodePropertyExtractor", value="massBlackHoles")
    parameters.write(os.path.join("..", parameterFile))
    # Run the model.
    status = subprocess.run(f"cd ..; ./Galacticus.exe {parameterFile}", shell=True, capture_output=True)
    log = status.stdout.decode() + status.stderr.decode()
    if status.returncode != 0 or not os.path.exists(outputPath):
        print(f"FAILED: the black hole seeds mergers model ({component} black holes) did not run")
        print(log[-2000:])
        continue
    print(f"SUCCESS: model run ({component} black holes)")
    # Read the black hole masses and seed masses.
    with h5py.File(outputPath, "r") as f:
        try:
            nodes            = f["Outputs/Output1/nodeData"]
            # Black hole masses are output as one list per galaxy, with one entry per black hole.
            massesBlackHoles = nodes["massBlackHoles"   ][:]
            massSeedFormed   = nodes["blackHoleSeedMass"][:]
        except KeyError as e:
            print(f"FAILED: expected dataset missing from the output ({component} black holes): {e}")
            continue
    countBlackHoles = np.array([len(masses)                                for masses in massesBlackHoles])
    allMassless     = np.array([len(masses) > 0 and np.all(masses <= 0.0) for masses in massesBlackHoles])
    if np.count_nonzero(massSeedFormed > 0.0) == 0:
        print(f"FAILED: no black hole seed formed in the model ({component} black holes), so the check is not sensitive")
        continue
    countBlocked = int(np.count_nonzero(allMassless & (massSeedFormed <= 0.0)))
    if countBlocked > 0:
        print(f"FAILED: {countBlocked} of {countBlackHoles.size} galaxies hold only massless black holes, and their nuclear star clusters never formed a seed ({component} black holes)")
    else:
        print(f"SUCCESS: no galaxy holds only massless black holes without having formed a seed ({np.count_nonzero(countBlackHoles > 0)} of {countBlackHoles.size} galaxies have black holes; {component} black holes)")
sys.exit(0)
