#!/usr/bin/env python3
import os
import subprocess
import sys
import h5py
import numpy as np

# Check that satellites with preset merger times (read from N-body merger trees) merge at their preset merger time, and not
# before it. The merger tree evolver used to keep the end-of-timestep task set by the timestepper (which, for the satellite
# timestepper, merges the satellite with its target) even when some later criterion (e.g. not allowing a satellite to evolve
# too far ahead of its host) cut the timestep short. Satellites were then merged before reaching their merger time.
#
# Preset merger times are the times of nodes in the N-body merger trees, i.e. snapshot times (the parameter file sets a zero
# sub-resolution merging time, so no time is added to them). The model is first run with outputs at every snapshot, to obtain
# the snapshot times exactly as computed by Galacticus. It is then run with a single output (so that output times do not limit
# timesteps), recording each galaxy-galaxy merger in a galaxy merger tree. The time of each satellite immediately prior to
# merging must be a snapshot time. (Early mergers which happen to occur at a snapshot time are not detected.)
# Andrew Benson (12-December-2026)

fileTrees      = "testSuite/data/mergerTrees/millenniumTestTreesGLC.hdf5"
fileParameters = "testSuite/regressions/satellitePresetMergeTime.xml"
fileOutput     = "testSuite/outputs/regressions/satellitePresetMergeTime.hdf5"
os.makedirs("testSuite/outputs/regressions", exist_ok=True)

# Construct a parameter file with outputs at every snapshot.
with h5py.File(fileTrees, "r") as trees:
    redshifts = np.unique(trees["haloTrees/redshift"][:])[::-1]
fileParametersSnapshots = "testSuite/outputs/regressions/satellitePresetMergeTimeSnapshots.xml"
fileOutputSnapshots     = "testSuite/outputs/regressions/satellitePresetMergeTimeSnapshots.hdf5"
with open(fileParameters) as fileIn:
    parameters = fileIn.read()
parameters = parameters.replace('<redshifts value="0.0"/>', '<redshifts value="'+" ".join([repr(float(redshift)) for redshift in redshifts])+'"/>')
parameters = parameters.replace(fileOutput, fileOutputSnapshots)
with open(fileParametersSnapshots, "w") as fileOut:
    fileOut.write(parameters)

# Run both models.
for fileParametersRun in [ fileParametersSnapshots, fileParameters ]:
    status = subprocess.run(["./Galacticus.exe", fileParametersRun])
    if status.returncode != 0:
        print("FAILED: satellitePresetMergeTime: model '"+fileParametersRun+"' failed to complete")
        sys.exit(0)

# Read the snapshot times.
with h5py.File(fileOutputSnapshots, "r") as model:
    timesSnapshot = np.array(sorted([model["Outputs"][output].attrs["outputTime"] for output in model["Outputs"]]))
if len(timesSnapshot) != len(redshifts):
    print("FAILED: satellitePresetMergeTime: expected "+str(len(redshifts))+" snapshot outputs, but found "+str(len(timesSnapshot)))
    sys.exit(0)

# Find the time of each satellite immediately prior to merging. Each node carries the records of every galaxy that merged into
# it: per branch (one galaxy until it merges), a branch index and a count of samples; samples (times) concatenated over
# branches; and, per merger, the branches of the central and satellite.
timesMerge = []
with h5py.File(fileOutput, "r") as model:
    nodes = model["Outputs/Output1/nodeData"]
    for row in range(nodes["galaxyMergerTreeCount"].shape[0]):
        counts  = nodes["galaxyMergerTreeCount"    ][row]
        indices = nodes["galaxyMergerTreeNodeIndex"][row]
        times   = nodes["galaxyMergerTreeTime"     ][row]
        end     = np.cumsum(counts)
        start   = end-counts
        branch  = {int(index): times[s:e] for index, s, e in zip(indices, start, end)}
        for satellite in nodes["galaxyMergerTreeMergeSatelliteIndex"][row]:
            timesMerge.append(branch[int(satellite)][-1])
timesMerge = np.array(timesMerge)
if len(timesMerge) < 100:
    print("FAILED: satellitePresetMergeTime: expected many mergers, but found "+str(len(timesMerge)))
    sys.exit(0)

# Check that every merger happens at a snapshot time.
offset      = np.min(np.abs(timesMerge[:,np.newaxis]-timesSnapshot[np.newaxis,:]),axis=1)
offSnapshot = offset > 1.0e-9*timesMerge
if np.any(offSnapshot):
    print("FAILED: satellitePresetMergeTime: "+str(np.count_nonzero(offSnapshot))+" of "+str(len(timesMerge))+" satellites merged at a time other than their preset merger time (offsets from the nearest snapshot time: "+", ".join(["%.4f Gyr" % x for x in offset[offSnapshot]])+")")
    sys.exit(0)

print("SUCCESS: satellitePresetMergeTime: all "+str(len(timesMerge))+" satellites merged at their preset merger time")
