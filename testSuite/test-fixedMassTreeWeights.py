#!/usr/bin/env python3
"""Check that the fixedMass merger tree masses class gives each tree the correct weight whatever the order of the masses in
[massTree], and when a mass is listed more than once.

The output masses used to be sorted while their mass intervals were built in the input order of [massTree], and intervals were
truncated against the previous input entry. So masses not listed in ascending order received each other's intervals, inverted,
giving negative tree weights, and a mass listed twice received two half-width intervals, halving its total weight. Here the
quickTest model is run with masses listed in ascending and in descending order (both for masses far apart, and for masses close
enough that their intervals overlap and are truncated), and with one mass listed twice and given a tree count of two. The tree
weights must be positive and independent of the order, and the duplicated entry must give the same total weight as the tree
count.

Andrew Benson
"""

import os
import subprocess
import h5py
import numpy as np
from lxml import etree

# Ensure output directory exists.
os.makedirs("outputs",exist_ok=True)

# Define the cases: masses, and tree counts.
cases = {
    "ascending" : ("3.0e11 1.52e12", "1 1"),
    "descending": ("1.52e12 3.0e11", "1 1"),
    "duplicated": ("1.0e12 1.0e12" , "1 1"),
    "count"     : ("1.0e12"        , "2"  ),
    # Two masses close enough that their intervals overlap, and so are truncated against each other.
    "overlapAscending" : ("1.0e12 1.05e12", "1 2"),
    "overlapDescending": ("1.05e12 1.0e12", "2 1"),
}

# Run the models and read the tree weights.
weights  = {}
failures = []
for name, (massTree, treeCount) in cases.items():
    parameters = etree.parse("../parameters/quickTest.xml")
    root       = parameters.getroot()
    masses     = root.find("mergerTreeBuildMasses")
    masses.getparent().replace(
        masses,
        etree.fromstring('<mergerTreeBuildMasses value="fixedMass"><massTree value="'+massTree+'"/><treeCount value="'+treeCount+'"/></mergerTreeBuildMasses>')
    )
    for element in root.findall("outputFileName")+root.findall("mergerTreeMassResolution"):
        root.remove(element)
    # A coarse mass resolution keeps the trees small - only the tree weights are of interest here.
    etree.SubElement(root,"mergerTreeMassResolution",value="fixed").append(etree.Element("massResolution",value="1.0e11"))
    etree.SubElement(root,"outputFileName",value="testSuite/outputs/fixedMassTreeWeights_"+name+".hdf5")
    parameterFileName = "outputs/fixedMassTreeWeights_"+name+".xml"
    parameters.write(parameterFileName)
    logFileName = "outputs/fixedMassTreeWeights_"+name+".log"
    with open(logFileName,"w") as logFile:
        status = subprocess.run(
            "cd ..; export OMP_NUM_THREADS=1; ./Galacticus.exe testSuite/"+parameterFileName,
            shell=True, stdout=logFile, stderr=subprocess.STDOUT
        )
    if status.returncode != 0:
        failures.append("model '"+name+"' failed (see "+logFileName+")")
        continue
    with h5py.File("outputs/fixedMassTreeWeights_"+name+".hdf5","r") as model:
        weights[name] = np.sort(model["Outputs/Output1/mergerTreeWeight"][:])

# Check the weights.
if not failures:
    for name, weight in weights.items():
        if np.any(weight <= 0.0):
            failures.append("non-positive tree weights for masses in "+name+" order: "+str(weight))
    if not np.allclose(weights["descending"],weights["ascending"],rtol=1.0e-6,atol=0.0):
        failures.append("tree weights depend on the order of the masses: "+str(weights["descending"])+" (descending) vs. "+str(weights["ascending"])+" (ascending)")
    if not np.allclose(weights["overlapDescending"],weights["overlapAscending"],rtol=1.0e-6,atol=0.0):
        failures.append("tree weights of masses with overlapping intervals depend on the order of the masses: "+str(weights["overlapDescending"])+" (descending) vs. "+str(weights["overlapAscending"])+" (ascending)")
    if not np.isclose(np.sum(weights["duplicated"]),np.sum(weights["count"]),rtol=1.0e-6,atol=0.0):
        failures.append("a duplicated mass gives total weight "+str(np.sum(weights["duplicated"]))+", but a tree count of two gives "+str(np.sum(weights["count"])))
if failures:
    print("FAILED: fixedMass tree weights are wrong: "+"; ".join(failures))
else:
    print("SUCCESS: fixedMass tree weights are positive, independent of mass order, and correct for duplicated masses")
