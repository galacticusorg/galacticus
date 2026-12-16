#!/usr/bin/env python3
import os
import subprocess
import sys
import h5py
import numpy as np
from scipy.stats import chi2

# Run Galacticus models with and without parallelism in tree building, and check that the parallel builder assigns a unique
# index to every node.
# Andrew Benson (ported to Python); node-index check added by Claude (5-December-2026); conditional mass function comparison
# changed to a chi-squared test by Claude (11-December-2026)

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

# Compare results. The parallel build is not reproducible from run to run, so each run compares a new sample with the serial
# build, and the comparison must allow for chance differences. A chi-squared test over all bins is used, rather than a limit on
# the worst bin: it is sensitive to a systematic difference across the bins, the kind a fault in the parallel builder would cause,
# and is far less likely to fail by chance. (A limit of 4 sigma on the worst of the 57 bins failed in 5 of 29 runs of correct
# code.) The difference is normalized by the uncertainty in the serial build alone: both builds use the same random number seed, so
# they are correlated, and in 29 runs chi-squared had a mean of 44, and a maximum of 57, for 57 bins. The test fails if
# chi-squared exceeds the value that a chi-squared distribution with one degree of freedom per bin exceeds with probability 1e-3.
serialFlat   = data["parallelTreeBuildSerial"]["conditionalMassFunction"].flat[:]
parallelFlat = data["parallelTreeBuildParallel"]["conditionalMassFunction"].flat[:]
errorFlat    = data["parallelTreeBuildSerial"]["conditionalMassFunctionError"].flat[:]
selection    = np.where(serialFlat > 0.0)[0]
errorNormalized  = (parallelFlat[selection] - serialFlat[selection]) / errorFlat[selection]
chiSquared       = np.sum(errorNormalized**2)
chiSquaredLimit  = chi2.isf(1.0e-3, len(selection))
status_str   = "FAILED" if chiSquared > chiSquaredLimit else "SUCCESS"
print(f"{status_str}: parallel tree build (chi-squared {chiSquared:.1f} for {len(selection)} bins; limit {chiSquaredLimit:.1f})")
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

# Check that a state stored by the parallel builder can be restored when more threads are in use than when it was stored. The
# builder keeps a copy of some objects for each thread, which are stored with the state, so these must be created afresh for the
# larger number of threads.
subprocess.run("rm -f outputs/parallelTreeBuildState*", shell=True)
status = subprocess.run("export OMP_NUM_THREADS=2; cd ..; ./Galacticus.exe testSuite/parameters/parallelTreeBuildStateStore.xml", shell=True)
if status.returncode != 0:
    print("FAILED: failed to run parallel model for state store")
    sys.exit(0)
status = subprocess.run("export OMP_NUM_THREADS=4; cd ..; ./Galacticus.exe testSuite/parameters/parallelTreeBuildStateRetrieve.xml", shell=True)
if status.returncode != 0:
    print("FAILED: failed to restore the state of a parallel model with more threads than when it was stored")
else:
    print("SUCCESS: restored the state of a parallel model with more threads than when it was stored")

# Check that the stored state of a GSL random number generator is refused if the type of generator has changed. The default type
# ("mt19937") and "mt19937_1999" have states of the same size, so are distinguished only by name.
status = subprocess.run(
    "export OMP_NUM_THREADS=2 GSL_RNG_TYPE=mt19937_1999; cd ..; ./Galacticus.exe testSuite/parameters/parallelTreeBuildStateRetrieve.xml",
    shell=True, capture_output=True, text=True
)
if status.returncode != 0 and "the stored state of the GSL random number generator is for type" in status.stdout+status.stderr:
    print("SUCCESS: state of a GSL random number generator of a different type was refused")
else:
    print("FAILED: state of a GSL random number generator of a different type was not refused")
