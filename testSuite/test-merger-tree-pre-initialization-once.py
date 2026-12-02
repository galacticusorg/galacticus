#!/usr/bin/env python3
"""Check that merger tree pre-initialization operators are applied only once to trees built through the filter constructor.

The `filter` merger tree constructor (used by `parameters/reference/mergerTrees.xml`) applies the pre-initialization
operators, and node tree initialization, to each tree before filtering it, and marks the tree as initialized. The evolve task
once applied the pre-initialization operators again regardless, so every one of them was applied twice to such trees. For
`scaleWeight`, which multiplies the weight of each tree by a factor, that doubled the effect.

This runs `parameters/quickTest.xml` three times:

    reference: no merger tree operator
    direct   : a scaleWeight operator (factor 2)
    filtered : the same, but with the tree constructor wrapped in a filter constructor (whose filter passes every tree)

and checks that the tree weights of the direct and filtered runs are equal, and are twice those of the reference run.

Andrew Benson, with assistance from Claude.
"""
import os
import subprocess
import sys

import h5py
import lxml.etree as etree
import numpy as np

parameterFile = "parameters/quickTest.xml"
scaleFactor   = 2.0
os.makedirs("outputs", exist_ok=True)


def run(label, scale, filtered):
    """Run the model, returning the weight of every tree, ordered by tree index."""
    parameters = etree.parse(os.path.join("..", parameterFile))
    root       = parameters.getroot()
    if scale:
        operator = etree.SubElement(root, "mergerTreeOperator", value="scaleWeight")
        etree.SubElement(operator, "scaleFactor", value=str(scaleFactor))
    if filtered:
        constructor = root.find("mergerTreeConstructor")
        index       = list(root).index(constructor)
        root.remove(constructor)
        wrapper     = etree.Element("mergerTreeConstructor", value="filter")
        wrapper.append(constructor)
        root.insert(index, wrapper)
    outputFile = f"testSuite/outputs/mergerTreePreInitializationOnce_{label}.hdf5"
    for element in root.findall("outputFileName"):
        root.remove(element)
    etree.SubElement(root, "outputFileName", value=outputFile)
    parameterPath = os.path.join("outputs", f"mergerTreePreInitializationOnce_{label}.xml")
    parameters.write(parameterPath, pretty_print=True)
    outputPath = os.path.join("..", outputFile)
    if os.path.exists(outputPath):
        os.remove(outputPath)
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/{parameterPath}", shell=True, capture_output=True)
    if status.returncode != 0 or not os.path.exists(outputPath):
        log = status.stdout.decode(errors="replace") + status.stderr.decode(errors="replace")
        print(f"FAILED: the model did not run for case '{label}':")
        print(log[-2000:])
        return None
    with h5py.File(outputPath, "r") as f:
        output = f["Outputs/Output1"]
        order  = np.argsort(output["mergerTreeIndex"][:])
        return output["mergerTreeWeight"][:][order]


weightsReference = run("reference", scale=False, filtered=False)
weightsDirect    = run("direct"   , scale=True , filtered=False)
weightsFiltered  = run("filtered" , scale=True , filtered=True )
if weightsReference is None or weightsDirect is None or weightsFiltered is None:
    sys.exit(0)
if weightsReference.size == 0 or weightsReference.shape != weightsDirect.shape or weightsReference.shape != weightsFiltered.shape:
    print(f"FAILED: the runs output different (or no) trees ({weightsReference.size}, {weightsDirect.size},"
          f" {weightsFiltered.size}), so their weights can not be compared")
    sys.exit(0)

if not np.allclose(weightsDirect, scaleFactor * weightsReference, rtol=1.0e-12, atol=0.0):
    print("FAILED: the scaleWeight operator does not scale the tree weights by its factor")
else:
    print(f"SUCCESS: the scaleWeight operator scales the tree weights by its factor ({scaleFactor})")
if not np.allclose(weightsFiltered, weightsDirect, rtol=1.0e-12, atol=0.0):
    ratio = float(np.median(weightsFiltered / weightsDirect))
    print(f"FAILED: trees built through the filter constructor have weights {ratio:.6g} times those of trees built directly"
          " (pre-initialization operators were applied more than once)")
else:
    print("SUCCESS: trees built through the filter constructor have the same weights as trees built directly")

sys.exit(0)
