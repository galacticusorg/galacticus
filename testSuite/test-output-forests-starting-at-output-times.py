#!/usr/bin/env python3
"""Check that forests which begin exactly at an output time are included in that output.

A forest whose earliest node lies exactly at an output time is evolved to that output, so that all halos existing at that
time are output (even though they hold no galaxies). This test builds two forests: one of mass 10^12 Msun, which is resolved,
and one of mass 10^10 Msun, which is below the mass resolution of 3x10^10 Msun and so consists of a single node at z=0, the
final output time. Both forests must appear in the z=0 output. Previously the single-node forest was silently dropped, because
the adjustment which includes such forests did not apply to the final output time.

Andrew Benson
"""

import os
import subprocess
import sys

import h5py
import numpy as np

os.makedirs("outputs", exist_ok=True)

changeFileName = "outputs/test-output-forests-starting-at-output-times.changes.xml"
outputFileName = "outputs/test-output-forests-starting-at-output-times.hdf5"
with open(changeFileName, "w") as changeFile:
    changeFile.write("""<?xml version="1.0" encoding="UTF-8"?>
<changes>
  <change type="replace" path="mergerTreeBuildMasses">
    <mergerTreeBuildMasses value="union">
      <mergerTreeBuildMasses value="fixedMass">
        <massTree value="1.0e10"/>
        <treeCount value="1"/>
      </mergerTreeBuildMasses>
      <mergerTreeBuildMasses value="fixedMass">
        <massTree value="1.0e12"/>
        <treeCount value="1"/>
      </mergerTreeBuildMasses>
    </mergerTreeBuildMasses>
  </change>
  <change type="replaceOrAppend" path="mergerTreeMassResolution">
    <mergerTreeMassResolution value="fixed">
      <massResolution value="3.0e10"/>
    </mergerTreeMassResolution>
  </change>
  <change type="replaceOrAppend" path="outputTimes">
    <outputTimes value="list">
      <redshifts value="1.0 0.0"/>
    </outputTimes>
  </change>
  <change type="replaceOrAppend" path="outputFileName">
    <outputFileName value="testSuite/outputs/test-output-forests-starting-at-output-times.hdf5"/>
  </change>
</changes>
""")
if os.path.exists(outputFileName):
    os.remove(outputFileName)
status = subprocess.run(f"cd ..; ./Galacticus.exe parameters/quickTest.xml testSuite/{changeFileName}", shell=True)
if status.returncode != 0 or not os.path.exists(outputFileName):
    print(f"FAILED: model run failed (return code {status.returncode})")
    sys.exit(0)

# Find the z=0 output, which is the one at the latest time.
with h5py.File(outputFileName, "r") as file:
    outputs   = file["Outputs"]
    nameFinal = max(outputs.keys(), key=lambda name: outputs[name].attrs["outputTime"])
    output    = outputs[nameFinal]
    if "mergerTreeIndex" not in output:
        print("FAILED: the final output contains no forests")
        sys.exit(0)
    countNodes = output["mergerTreeCount"][:]
    masses     = output["nodeData/basicMass"][:]
    isolated   = output["nodeData/nodeIsIsolated"][:]
massesBase = np.sort(masses[isolated == 1])

failed = False
if len(countNodes) != 2:
    print(f"FAILED: expected 2 forests in the final output, but found {len(countNodes)}")
    failed = True
if not np.any(np.isclose(massesBase, 1.0e10, rtol=1.0e-3)):
    print("FAILED: the single-node forest of mass 10^10 Msun (below the resolution, so beginning at the final output) was not output")
    failed = True
if not np.any(np.isclose(massesBase, 1.0e12, rtol=1.0e-3)):
    print("FAILED: the resolved forest of mass 10^12 Msun was not output")
    failed = True
if not failed:
    print("SUCCESS: forests beginning at the final output time are output")
sys.exit(0)
