#!/usr/bin/env python3
"""
Test that pruning of branches which are not well-ordered in time during merger tree building leaves every node with a unique
ID. When a primary progenitor is pruned, a clone of its parent is inserted in its place; that clone must be given a unique ID
of its own, rather than sharing that of its parent. Both the "cole2000" and "cole2000Parallel" builders are tested.
"""
import os
import re
import subprocess
import sys
import h5py
import numpy as np

os.makedirs("outputs/test-merger-tree-build-well-ordering-prune", exist_ok=True)

# Construct the parameter file for the parallel builder from that for the serial builder.
with open("parameters/mergerTreeBuildWellOrderingPrune.xml") as fileSerial:
    parameters = fileSerial.read()
parameters = re.sub(r'<mergerTreeBuilder value="cole2000">', '<mergerTreeBuilder value="cole2000Parallel">', parameters)
parameters = re.sub(r'testSuite/outputs/mergerTreeBuildWellOrderingPrune\.hdf5', 'testSuite/outputs/mergerTreeBuildWellOrderingPruneParallel.hdf5', parameters)
with open("outputs/test-merger-tree-build-well-ordering-prune/parallel.xml", "w") as fileParallel:
    fileParallel.write(parameters)

models = [
    ("cole2000"        , "testSuite/parameters/mergerTreeBuildWellOrderingPrune.xml"                       , "outputs/mergerTreeBuildWellOrderingPrune.hdf5"        ),
    ("cole2000Parallel", "testSuite/outputs/test-merger-tree-build-well-ordering-prune/parallel.xml", "outputs/mergerTreeBuildWellOrderingPruneParallel.hdf5"),
]

for builder, fileParameters, fileOutput in models:
    status = subprocess.run("cd ..; ./Galacticus.exe "+fileParameters, shell=True)
    if status.returncode != 0:
        print(f"FAILED: model using the '{builder}' builder failed to run")
        continue
    with h5py.File(fileOutput, "r") as model:
        if "mergerTreeStructures" not in model:
            print(f"FAILED: model using the '{builder}' builder wrote no merger tree structures")
            continue
        structures      = model["mergerTreeStructures"]
        countTrees      = len(structures)
        countDuplicated = 0
        countClones     = 0
        uniqueIDs       = []
        for treeName in structures:
            # A clone inserted in place of a pruned primary progenitor keeps the index of its parent.
            countClones     += np.count_nonzero(structures[treeName]["nodeIndex"][:] == structures[treeName]["parentIndex"][:])
            uniqueIDsTree    = structures[treeName]["nodeUniqueID"][:]
            countDuplicated += len(uniqueIDsTree)-len(np.unique(uniqueIDsTree))
            uniqueIDs.append(uniqueIDsTree)
        uniqueIDs = np.concatenate(uniqueIDs)
        countDuplicatedAll = len(uniqueIDs)-len(np.unique(uniqueIDs))
    if countClones == 0:
        print(f"FAILED: no branches were pruned when building trees with the '{builder}' builder, so the test is not exercised")
        continue
    print(f"SUCCESS: {countClones} pruned primary progenitors were replaced by clones of their parents in trees built by the '{builder}' builder")
    if countDuplicated == 0 and countDuplicatedAll == 0:
        print(f"SUCCESS: all node unique IDs are distinct in {countTrees} trees built by the '{builder}' builder")
    else:
        print(f"FAILED: {countDuplicated} duplicated node unique IDs within trees ({countDuplicatedAll} across all trees) built by the '{builder}' builder")

sys.exit(0)
