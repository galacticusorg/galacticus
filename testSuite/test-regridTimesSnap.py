#!/usr/bin/env python3
"""Check that the regridTimes merger tree operator snaps a node to a grid time only if it is closer to that time than its
parent and all of its children.

The parent test used to be overwritten by the test against the primary child, and secondary children were never tested. So a
node could be snapped to a grid time even when its parent, or a secondary child, was closer to it. The closer node then refused
to snap (its neighbor being exactly on the grid), leaving a child later than its parent. The model here reads a small
fully-specified tree containing both cases, snaps it, writes the snapped node times to the output file, and then validates the
tree structure (which reports a fatal error if any node is later than its parent). The node times are then checked against
those expected.

Andrew Benson
"""

import os
import subprocess
import h5py
import numpy as np

# Ensure output directory exists.
os.makedirs("outputs",exist_ok=True)

# Run the model.
logFileName="outputs/regridTimesSnap.log"
with open(logFileName,"w") as logFile:
    status = subprocess.run(
        "cd ..; export OMP_NUM_THREADS=1; ./Galacticus.exe testSuite/parameters/regridTimesSnap.xml",
        shell=True, stdout=logFile, stderr=subprocess.STDOUT
    )
log=open(logFileName).read()
if "later than its parent" in log:
    print("FAILED: regridTimes snapped a node past its parent (see "+logFileName+")")
elif status.returncode != 0:
    print("FAILED: model run failed (see "+logFileName+")")
else:
    # Expected node times after snapping: nodes 2 and 10 are snapped to the grid time of 10 Gyr, while nodes 3, 7, and 9 keep
    # their original times.
    timesExpected = {2: 10.0, 3: 9.97, 7: 10.02, 9: 10.015, 10: 10.0}
    with h5py.File("outputs/regridTimesSnap.hdf5","r") as model:
        structures = model["mergerTreeStructures"]
        tree       = structures[list(structures.keys())[0]]
        indices    = tree["nodeIndex"][:]
        times      = tree["time"     ][:]
    failures = []
    for index, timeExpected in timesExpected.items():
        match = np.nonzero(indices == index)[0]
        if len(match) != 1:
            failures.append("node "+str(index)+" not found once in the output structure")
        elif not np.isclose(times[match[0]],timeExpected,rtol=1.0e-9,atol=0.0):
            failures.append("node "+str(index)+" has time "+str(times[match[0]])+" Gyr, expected "+str(timeExpected)+" Gyr")
    if failures:
        print("FAILED: regridTimes snapped the wrong nodes: "+"; ".join(failures))
    else:
        print("SUCCESS: regridTimes snapped only the nodes closest to the grid time")
