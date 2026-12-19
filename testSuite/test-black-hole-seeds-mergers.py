#!/usr/bin/env python3
"""Check that a satellite merger does not prevent a black hole seed from forming in its host.

With interrupt-driven black hole seeding (here the Vergara et al. (2023) seeds, which form a seed when the nuclear star
cluster collapses) a seed is placed in a node only if that node has no black hole component. A satellite merger (with zero
initial black hole separation, the default, for the standard black hole component; always, for the simple component) used
to create the host's black hole component before checking whether the satellite brought any black hole with it. A
satellite with no black hole therefore left the host with a massless black hole component, which blocked the seeding of
that host forever.

This test uses the physics of the nuclear star cluster test model, with each of the standard and simple black hole
components, but applies it to a merger tree specified by hand, in which a single satellite merges with its host as soon as it
becomes a subhalo, before either has formed a black hole. (A tree built at random is not suitable: whether any galaxy in it is
affected changes whenever the model does.) The host must have no black hole just after the merger, and must form a seed of its
own later. Before this was fixed (December 2026) the host instead held a massless black hole at all times after the merger.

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
treeFile          = "testSuite/parameters/blackHoleSeedsMergersTree.xml"
# Output redshifts: the first is after the merger (at a time of 1.5 Gyr, z≅4), but before the host forms a seed.
redshifts         = "2.0 1.0 0.5 0.1"
countOutputs      = len(redshifts.split())


def replace(root, name, value, **parameters):
    """Set the value of a top-level parameter, and replace all of its subparameters with those given."""
    element = root.find(name)
    element.set("value", value)
    for child in list(element):
        element.remove(child)
    for nameChild, valueChild in parameters.items():
        etree.SubElement(element, nameChild, value=valueChild)


os.makedirs("outputs", exist_ok=True)

for component in ("standard", "simple"):
    label         = f"{component} black holes"
    parameterFile = f"testSuite/outputs/blackHoleSeedsMergers_{component}.xml"
    outputFile    = f"testSuite/outputs/blackHoleSeedsMergers_{component}.hdf5"
    outputPath    = os.path.join("..", outputFile)
    if os.path.exists(outputPath):
        os.remove(outputPath)
    # Build the parameter file: the nuclear star cluster test model, with the chosen black hole component, applied to our
    # merger tree, with satellites merging immediately, and the masses of all black holes in each galaxy added to the output.
    parameters = etree.parse(os.path.join("..", parameterFileBase))
    root       = parameters.getroot()
    replace(root, "componentBlackHole"        , component                           )
    replace(root, "mergerTreeConstructor"     , "fullySpecified", fileName =treeFile )
    replace(root, "satelliteMergingTimescales", "zero"                              )
    replace(root, "outputTimes"               , "list"          , redshifts=redshifts)
    replace(root, "outputFileName"            , outputFile                          )
    etree.SubElement(root.find("nodePropertyExtractor"), "nodePropertyExtractor", value="massBlackHoles")
    parameters.write(os.path.join("..", parameterFile))
    # Run the model.
    status = subprocess.run(f"cd ..; ./Galacticus.exe {parameterFile}", shell=True, capture_output=True)
    log = status.stdout.decode() + status.stderr.decode()
    if status.returncode != 0 or not os.path.exists(outputPath):
        print(f"FAILED: the black hole seeds mergers model ({label}) did not run")
        print(log[-2000:])
        continue
    print(f"SUCCESS: model run ({label})")
    # Read the black hole masses and seed masses at each output.
    massesBlackHoles = []
    massesSeed       = []
    with h5py.File(outputPath, "r") as f:
        try:
            for i in range(1, countOutputs+1):
                nodes = f[f"Outputs/Output{i}/nodeData"]
                # Black hole masses are output as one list per galaxy, with one entry per black hole.
                massesBlackHoles.append(nodes["massBlackHoles"   ][:])
                massesSeed      .append(nodes["blackHoleSeedMass"][:])
        except KeyError as e:
            print(f"FAILED: expected dataset missing from the output ({label}): {e}")
            continue
    # Check that the model is in the state that this test requires: the satellite has merged by the first output (so that only the
    # host remains), at which time no seed has formed.
    if any(len(masses) != 1 for masses in massesSeed):
        print(f"FAILED: the satellite did not merge with its host before the first output ({label}), so the check is not sensitive")
        continue
    if massesSeed[0][0] > 0.0:
        print(f"FAILED: the host formed a seed before the first output ({label}), so the check is not sensitive")
        continue
    # The host must not hold a massless black hole at any output.
    countMassless = sum(int(np.any(masses[0] <= 0.0)) for masses in massesBlackHoles)
    if countMassless > 0:
        print(f"FAILED: the host holds a massless black hole at {countMassless} of {countOutputs} outputs ({label})")
    else:
        print(f"SUCCESS: the host never holds a massless black hole ({label})")
    # The host must form its own seed after the merger.
    massFinal = np.sum(massesBlackHoles[-1][0])
    if massesSeed[-1][0] > 0.0 and massFinal > 0.0:
        print(f"SUCCESS: the host formed a seed of {massesSeed[-1][0]:.3e} M☉ after the merger, and its final black hole mass is {massFinal:.3e} M☉ ({label})")
    else:
        print(f"FAILED: the host did not form a black hole seed after the merger ({label})")
sys.exit(0)
