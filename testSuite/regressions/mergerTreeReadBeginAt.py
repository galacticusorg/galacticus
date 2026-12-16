#!/usr/bin/env python3
import os
import subprocess
import sys
import h5py
import numpy as np

# Check that reading merger trees from a given forest ([beginAt]) processes each forest from that one onward exactly once when
# running with several OpenMP threads (each of which works with its own copy of the tree constructor), and that a [beginAt]
# forest which does not exist is reported as an error rather than silently skipping every forest.
# Andrew Benson, Claude (12-December-2026)

fileTrees      = "testSuite/data/mergerTrees/millenniumTestTreesGLC.hdf5"
fileParameters = "testSuite/regressions/mergerTreeReadBeginAt.xml"
fileOutput     = "testSuite/outputs/regressions/mergerTreeReadBeginAt.hdf5"
beginAt        = 7000124000000
os.makedirs("testSuite/outputs/regressions", exist_ok=True)

# Find the forests that should be processed: those from the [beginAt] forest onward, in file order.
with h5py.File(fileTrees, "r") as trees:
    indicesForest = trees["treeIndex/treeIndex"][:]
expected = indicesForest[np.nonzero(indicesForest == beginAt)[0][0]:]

# Run the model with several threads.
environment                    = os.environ.copy()
environment["OMP_NUM_THREADS"] = "4"
status = subprocess.run(["./Galacticus.exe", fileParameters], env=environment)
if status.returncode != 0:
    print("FAILED: mergerTreeReadBeginAt: model failed to complete")
    sys.exit(0)

# Check that each expected forest was processed exactly once.
with h5py.File(fileOutput, "r") as model:
    processed = model["Outputs/Output1/mergerTreeIndex"][:]
indices, counts = np.unique(processed, return_counts=True)
if not np.array_equal(indices, np.sort(expected)) or np.any(counts != 1):
    print("FAILED: mergerTreeReadBeginAt: expected each of forests "+str(expected.tolist())+" once, but found "+str(dict(zip(indices.tolist(), counts.tolist()))))
    sys.exit(0)

# Run again, with a [beginAt] forest that does not exist in the file - this should be reported as an error.
fileParametersMissing = "testSuite/outputs/regressions/mergerTreeReadBeginAtMissing.xml"
with open(fileParameters) as fileIn:
    parameters = fileIn.read()
parameters = parameters.replace('<beginAt value="'+str(beginAt)+'"/>','<beginAt value="123456789"/>')
parameters = parameters.replace(fileOutput,"testSuite/outputs/regressions/mergerTreeReadBeginAtMissing.hdf5")
with open(fileParametersMissing, "w") as fileOut:
    fileOut.write(parameters)
status = subprocess.run(["./Galacticus.exe", fileParametersMissing], env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
if status.returncode == 0 or "beginAt" not in status.stdout:
    print("FAILED: mergerTreeReadBeginAt: a [beginAt] forest absent from the file was not reported as an error")
    sys.exit(0)

print("SUCCESS: mergerTreeReadBeginAt")
