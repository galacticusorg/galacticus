#!/usr/bin/env python3
import os
import subprocess
import sys
import h5py
import numpy as np

# Run Galacticus models with and without parallelism in tree building, and check that the parallel builder assigns a unique
# index to every node.
# Andrew Benson (ported to Python); node-index check added by Claude (5-December-2026)

# Ensure output directory exists.
subprocess.run("mkdir -p outputs", shell=True)

# Run models.
status = subprocess.run("export OMP_NUM_THREADS=1; cd ..; ./Galacticus.exe testSuite/parameters/parallelTreeBuildSerial.xml", shell=True)
if status.returncode != 0:
    print("FAILED: failed to run serial model")
    sys.exit(0)

status = subprocess.run("export OMP_NUM_THREADS=4; cd ..; ./Galacticus.exe testSuite/parameters/parallelTreeBuildParallel.xml", shell=True)
if status.returncode != 0:
    print("FAILED: failed to run parallel model")
    sys.exit(0)

# The export operator appends to an existing file, so remove any exported trees left by a previous run.
if os.path.exists("outputs/parallelTreeBuildIndicesExported.hdf5"):
    os.remove("outputs/parallelTreeBuildIndicesExported.hdf5")
status = subprocess.run("export OMP_NUM_THREADS=4; cd ..; ./Galacticus.exe testSuite/parameters/parallelTreeBuildIndices.xml", shell=True)
if status.returncode != 0:
    print("FAILED: failed to run parallel model for node indices")
    sys.exit(0)

# Read model data.
data = {}
for modelName in ("parallelTreeBuildSerial", "parallelTreeBuildParallel"):
    with h5py.File(f"outputs/{modelName}.hdf5", "r") as model:
        analysis = model["conditionalMassFunction"]
        data[modelName] = {
            "conditionalMassFunction":      analysis["conditionalMassFunction"][:],
            "conditionalMassFunctionError": analysis["conditionalMassFunctionError"][:],
        }

# Compare results.
serialFlat   = data["parallelTreeBuildSerial"]["conditionalMassFunction"].flat[:]
parallelFlat = data["parallelTreeBuildParallel"]["conditionalMassFunction"].flat[:]
errorFlat    = data["parallelTreeBuildSerial"]["conditionalMassFunctionError"].flat[:]
selection    = np.where(serialFlat > 0.0)[0]
errorNormalized = np.abs(parallelFlat[selection] - serialFlat[selection]) / errorFlat[selection]
status_str   = "FAILED" if np.any(errorNormalized > 4.0) else "SUCCESS"
print(f"{status_str}: parallel tree build")
if status_str == "FAILED":
    print("Conditional mass function:")
    print(f"\t  Serial build: {serialFlat[selection]}")
    print(f"\tParallel build: {parallelFlat[selection]}")
    print(f"\t   Uncertainty: {errorFlat[selection]}")

# Check that node indices are unique within each tree built in parallel. Several tasks build branches of the same tree
# concurrently, and all take node indices from a shared counter.
with h5py.File("outputs/parallelTreeBuildIndicesExported.hdf5", "r") as trees:
    nodeIndex      = trees["forestHalos/nodeIndex"    ][:]
    nodeFirst      = trees["forestIndex/firstNode"    ][:]
    nodeCount      = trees["forestIndex/numberOfNodes"][:]
countDuplicates = 0
for first, count in zip(nodeFirst, nodeCount):
    indices          = nodeIndex[first:first+count]
    countDuplicates += len(indices)-len(np.unique(indices))
if countDuplicates > 0:
    print(f"FAILED: parallel tree build gave {countDuplicates} duplicate node indices among {nodeCount.sum()} nodes")
else:
    print(f"SUCCESS: parallel tree build gave unique node indices for all {nodeCount.sum()} nodes")
