#!/usr/bin/env python3
"""Check that the fixedMass merger tree masses class converts a mass within a radius to a halo mass deterministically when node
operators draw random numbers.

To convert a mass within [radiusTree] to a halo mass, fixedMass finds the root of a function which initializes a temporary node
with a trial halo mass (by calling the node operators) and evaluates the mass enclosed within that radius. The prompt cusp node
operator draws a random deviate (to scatter the cusp amplitude) each time it initializes a node, and the random number sequence
used to be started only once, before the first conversion. So each evaluation of the root function used a different cusp
amplitude - the function was not a deterministic function of the trial mass, and two identical masses were converted to halo
masses differing by ~10⁻⁵ relative (many times the root finding tolerance of 10⁻⁶). Here a mass is listed twice, with identical
radii, and the two halo masses must agree. They are required to agree to 10⁻⁹ rather than exactly, as iterative solvers in the
node operators start from the state left in the temporary node by the previous conversion.

Andrew Benson
"""

import os
import sys
import subprocess
import h5py
import numpy as np
from lxml import etree

# Ensure output directory exists.
os.makedirs("outputs",exist_ok=True)

# Build the parameter file from the prompt cusp test model (which includes scatter in the cusp amplitude), converting a mass
# listed twice, within the same radius.
parameters = etree.parse("parameters/testPromptCuspNFW.xml")
root       = parameters.getroot()
masses     = root.find("mergerTreeBuildMasses")
masses.getparent().replace(
    masses,
    etree.fromstring('<mergerTreeBuildMasses value="fixedMass"><massTree value="1.0e12 1.0e12"/><radiusTree value="0.2 0.2"/><treeCount value="1 1"/></mergerTreeBuildMasses>')
)
for element in root.findall("outputFileName")+root.findall("mergerTreeMassResolution"):
    root.remove(element)
# A coarse mass resolution keeps the trees small - only the halo masses are of interest here.
etree.SubElement(root,"mergerTreeMassResolution",value="fixed").append(etree.Element("massResolution",value="1.0e11"))
etree.SubElement(root,"outputFileName",value="testSuite/outputs/fixedMassDeterministicRoot.hdf5")
parameterFileName = "outputs/fixedMassDeterministicRoot.xml"
parameters.write(parameterFileName)

# Run the model.
logFileName = "outputs/fixedMassDeterministicRoot.log"
with open(logFileName,"w") as logFile:
    status = subprocess.run(
        "cd ..; export OMP_NUM_THREADS=1; ./Galacticus.exe testSuite/"+parameterFileName,
        shell=True, stdout=logFile, stderr=subprocess.STDOUT
    )
if status.returncode != 0:
    print("FAILED: model failed to run (see "+logFileName+")")
    sys.exit(0)

# Read the halo mass of each tree. At the final output (z=0), the only isolated node in each tree is its base node.
with h5py.File("outputs/fixedMassDeterministicRoot.hdf5","r") as model:
    nodes     = model["Outputs/Output1/nodeData"]
    isolated  = nodes["nodeIsIsolated" ][:] == 1
    massHalo  = nodes["basicMass"      ][:][isolated]
    indexTree = nodes["mergerTreeIndex"][:][isolated]

# Check the halo masses.
if len(massHalo) != 2 or len(np.unique(indexTree)) != 2:
    print("FAILED: expected one isolated node in each of two trees, but found "+str(len(massHalo))+" in trees "+str(indexTree))
elif abs(massHalo[0]-massHalo[1]) > 1.0e-9*massHalo[0]:
    print("FAILED: identical masses within identical radii were converted to different halo masses: "+str(massHalo))
else:
    print("SUCCESS: identical masses within identical radii were converted to the same halo mass")
