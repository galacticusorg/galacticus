#!/usr/bin/env python3
"""Test the velocities assigned to orphan satellites by the satelliteOrphanDistributionTraceDarkMatter class.

The nodeOperator positionOrphans assigns each orphan satellite the velocity of its host plus a random isotropic velocity
whose 1-D dispersion is that returned by satelliteOrphanDistributionTraceDarkMatter%velocityDispersion() - the virial
velocity of the host halo. This method once returned the virial velocity of the orphan's own halo instead, so orphans were
given velocity dispersions too small by the ratio of virial velocities.

A model with built merger trees is run (built trees have no position histories, so every satellite is an orphan). For
each satellite, Δv = v_satellite - v_host is drawn from a normal distribution with 1-D dispersion σ, so

  S = < |Δv|² / (3 V_vir,host²) >

is 1 if σ = V_vir,host (satellites that became satellites at the output time, and so have taken no evolution step as
orphans, are excluded), with a standard error of sqrt(2/(3 N)) for N satellites. (If σ were the orphan's own virial velocity
S would instead be the mean of (V_vir,satellite/V_vir,host)², about 0.05 in this model.)

Andrew Benson (28-November-2026)
"""

import subprocess
import sys

import h5py
import numpy as np

subprocess.run("mkdir -p outputs", shell=True)
failures = []


def check(condition, description):
    print(("SUCCESS: " if condition else "FAILED: ") + description)
    if not condition:
        failures.append(description)


print("Running model...")
with open("outputs/orphanVelocityDispersion.log", "w") as log:
    status = subprocess.run("cd ..; ./Galacticus.exe testSuite/parameters/orphanVelocityDispersion.xml", stdout=log,
                            stderr=log, shell=True)
print(f"...done ({status.returncode})")
if status.returncode != 0:
    subprocess.run("tail -n 30 outputs/orphanVelocityDispersion.log", shell=True)
    print("FAILED: model did not complete")
    # Always exit with status 0 - failure is signaled by "FAILED" in the output above.
    sys.exit(0)

model = h5py.File("outputs/orphanVelocityDispersion.hdf5", "r")
output = model["Outputs/Output1"]
nodes = output["nodeData"]
indexNode = nodes["nodeIndex"][:]
indexParent = nodes["parentIndex"][:]
isIsolated = nodes["nodeIsIsolated"][:]
velocity = np.stack([nodes["positionVelocity" + axis][:] for axis in "XYZ"], axis=1)
velocityVirial = nodes["darkMatterOnlyVelocityVirial"][:]
timeLastIsolated = nodes["basicTimeLastIsolated"][:]
timeOutput = output.attrs["outputTime"]
# Pair each satellite with its host (node indices are unique only within a tree).
velocityOffsetSquared = []
velocityVirialHost = []
for start, count in zip(output["mergerTreeStartIndex"][:], output["mergerTreeCount"][:]):
    rows = np.arange(start, start + count)
    rowOfIndex = {indexNode[row]: row for row in rows}
    for row in rows:
        if isIsolated[row] == 0 and timeLastIsolated[row] < timeOutput:
            rowHost = rowOfIndex[indexParent[row]]
            velocityOffsetSquared.append(np.sum((velocity[row] - velocity[rowHost]) ** 2))
            velocityVirialHost.append(velocityVirial[rowHost])
velocityOffsetSquared = np.array(velocityOffsetSquared)
velocityVirialHost = np.array(velocityVirialHost)
countSatellites = len(velocityOffsetSquared)
check(countSatellites >= 100, f"model contains enough orphan satellites ({countSatellites} found)")
if countSatellites > 0:
    statistic = np.mean(velocityOffsetSquared / (3.0 * velocityVirialHost ** 2))
    error = np.sqrt(2.0 / (3.0 * countSatellites))
    check(np.all(velocityOffsetSquared > 0.0), "orphans are given velocities relative to their hosts")
    check(abs(statistic - 1.0) < 5.0 * error,
          f"orphan velocity dispersion matches the host virial velocity (<|Δv|²/3V²> = {statistic:.3f} ± {error:.3f})")

# Always exit with status 0 - failure is signaled by "FAILED" in the output above.
sys.exit(0)
