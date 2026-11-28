#!/usr/bin/env python3
"""Check that the regridTimes merger tree operator snaps a node to a grid time only if it is closer to that time than both
its parent and its child.

The parent test used to be overwritten by the child test, so a node could be snapped to a grid time even when its parent was
closer to it. The parent then refused to snap (its child being exactly on the grid), and was left earlier than its child. The
model here reads a small fully-specified tree containing such a pair, snaps it, and then validates the tree structure, which
reports a fatal error if any node is later than its parent.

Andrew Benson
"""

import os
import subprocess

# Ensure output directory exists.
os.makedirs("outputs",exist_ok=True)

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
    print("SUCCESS: regridTimes snapped only the node closest to the grid time")
