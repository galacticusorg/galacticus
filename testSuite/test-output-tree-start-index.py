#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Test the per-tree bookkeeping written by the standard merger tree outputter. The model outputs no component properties, so
# that the only node properties are those of a mass profile property extractor - a rank-1 array per node, stored as a rank-2
# dataset in which nodes are appended along the second dimension. For each output, the blocks of node data given by
# `mergerTreeStartIndex` and `mergerTreeCount` must tile the node data exactly (as trees are output in contiguous blocks), and
# `mergerTreeWeight` must carry a `units` attribute.
# Andrew Benson (04-December-2026)

# Make output directory.
subprocess.run("mkdir -p outputs/", shell=True)

# Construct the parameter file from the quick test model.
parameters = ET.parse("../parameters/quickTest.xml")
root       = parameters.getroot()
outputter  = root.find("mergerTreeOutputter")
ET.SubElement(outputter,"outputComponentProperties").set("value","false")
extractor  = ET.SubElement(root,"nodePropertyExtractor")
extractor.set("value","massProfile")
ET.SubElement(extractor,"radiusSpecifiers").set("value","virialRadius:all:all:0.1 virialRadius:all:all:0.5 virialRadius:all:all:1.0")
outputTimes = ET.SubElement(root,"outputTimes")
outputTimes.set("value","list")
ET.SubElement(outputTimes,"redshifts").set("value","1.0 0.0")
outputFileName = root.find("outputFileName")
if outputFileName is None:
    outputFileName = ET.SubElement(root,"outputFileName")
outputFileName.set("value","testSuite/outputs/outputTreeStartIndex.hdf5")
parameters.write("outputs/outputTreeStartIndex.xml")

# Run the model.
status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/outputTreeStartIndex.xml > testSuite/outputs/outputTreeStartIndex.log 2>&1", shell=True)
if status.returncode != 0:
    print("FAILED: output tree start index model failed to run")
    subprocess.run("tail -n 50 outputs/outputTreeStartIndex.log", shell=True)
    sys.exit(0)
print("SUCCESS: output tree start index model run")

with h5py.File("outputs/outputTreeStartIndex.hdf5", "r") as model:
    outputs = model["Outputs"]
    for outputName in sorted(outputs.keys()):
        output   = outputs[outputName]
        nodeData = output["nodeData"]
        # The extractor also writes a `massProfileColumns` dataset naming the columns - node data are only in rank-2 datasets.
        names    = [name for name in nodeData.keys() if nodeData[name].ndim == 2]
        if len(names) == 0:
            print(f"FAILED: {outputName}: expected rank-2 node data datasets, found {list(nodeData.keys())}")
            continue
        countNodes = nodeData[names[0]].shape[0]
        treeStart  = output["mergerTreeStartIndex"][:]
        treeCount  = output["mergerTreeCount"     ][:]
        # Blocks of trees which have nodes at this output, ordered by their start index, must tile the node data exactly.
        selected   = treeCount > 0
        order      = np.argsort(treeStart[selected])
        start      = treeStart[selected][order]
        end        = start+treeCount[selected][order]
        if len(start) > 0 and start[0] == 0 and np.all(start[1:] == end[:-1]) and end[-1] == countNodes:
            print(f"SUCCESS: {outputName}: tree start indices and counts tile the {countNodes} nodes output")
        else:
            print(f"FAILED: {outputName}: tree start indices {treeStart} and counts {treeCount} do not tile the {countNodes} nodes output")
        # Check that units are given for the tree weights.
        weight = output["mergerTreeWeight"]
        if "units" in weight.attrs:
            print(f"SUCCESS: {outputName}: units are given for mergerTreeWeight")
        else:
            print(f"FAILED: {outputName}: no units are given for mergerTreeWeight")
sys.exit(0)
