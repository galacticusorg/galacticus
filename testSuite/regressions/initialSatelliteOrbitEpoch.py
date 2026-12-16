#!/usr/bin/env python3
import os
import subprocess
import sys
import h5py
import numpy as np

# Check that the preset orbit of an initial satellite (a subhalo with no progenitor, present in the first snapshot in which it
# appears in the tree) is computed relative to its host at the same epoch, not relative to the host's progenitor at the earlier
# snapshot.
# Andrew Benson, Claude (12-December-2026)
#
# A tree is constructed with a host halo at two snapshots (a=0.5 and a=1.0) that moves by 5 Mpc between them, and a subhalo
# that first appears at a=1.0, 100 kpc from the host and on a bound orbit which crosses the host's virial radius. Relative to
# the host's progenitor (5.1 Mpc away) the orbit is unbound. The model sets [presetOrbitsSetAll]=false and
# [presetOrbitsAssertAllSet]=true, so it fails during tree construction ("virial orbit could not be set") if the orbit is
# computed against the wrong host node.

fileTree       = "testSuite/outputs/regressions/initialSatelliteOrbitEpoch.hdf5"
fileParameters = "testSuite/regressions/initialSatelliteOrbitEpoch.xml"
os.makedirs("testSuite/outputs/regressions", exist_ok=True)

# Construct the tree. Units are Mpc, Msun and km/s, with no scale factor or Hubble constant dependence. Velocities include the
# Hubble flow, and positions are not periodic.
nodeIndex       = np.array([1    , 2    , 3    ], dtype=np.int64)
descendantIndex = np.array([2    , -1   , -1   ], dtype=np.int64)
hostIndex       = np.array([1    , 2    , 2    ], dtype=np.int64)
expansionFactor = np.array([0.5  , 1.0  , 1.0  ])
nodeMass        = np.array([5.0e11, 1.0e12, 1.0e10])
position        = np.array([[10.0, 10.0, 10.0], [15.0, 10.0, 10.0], [15.1, 10.0, 10.0]])
velocity        = np.array([[ 0.0,  0.0,  0.0], [ 0.0,  0.0,  0.0], [-200.0, 150.0, 0.0]])
with h5py.File(fileTree, "w") as tree:
    tree.attrs["formatVersion"] = 2
    cosmology = tree.create_group("cosmology")
    cosmology.attrs["HubbleParam"] = 0.73
    cosmology.attrs["OmegaMatter"] = 0.25
    cosmology.attrs["OmegaLambda"] = 0.75
    cosmology.attrs["OmegaBaryon"] = 0.045
    units = tree.create_group("units")
    for quantity, unitsInSI in (("mass", 1.98892e30), ("length", 3.08568e22), ("time", 3.15581e16), ("velocity", 1.0e3)):
        units.attrs[quantity+"UnitsInSI"          ] = unitsInSI
        units.attrs[quantity+"ScaleFactorExponent"] = 0
        units.attrs[quantity+"HubbleExponent"     ] = 0
    halos = tree.create_group("forestHalos")
    halos.attrs["forestsAreSelfContained"    ] = 1
    halos.attrs["haloMassesIncludeSubhalos"  ] = 1
    halos.attrs["treesHaveSubhalos"          ] = 1
    halos.attrs["velocitiesIncludeHubbleFlow"] = 1
    halos.attrs["positionsArePeriodic"       ] = 0
    halos.create_dataset("nodeIndex"      , data=nodeIndex      )
    halos.create_dataset("descendantIndex", data=descendantIndex)
    halos.create_dataset("hostIndex"      , data=hostIndex      )
    halos.create_dataset("expansionFactor", data=expansionFactor)
    halos.create_dataset("nodeMass"       , data=nodeMass       )
    halos.create_dataset("position"       , data=position       )
    halos.create_dataset("velocity"       , data=velocity       )
    index = tree.create_group("forestIndex")
    index.create_dataset("forestIndex"  , data=np.array([1], dtype=np.int64))
    index.create_dataset("firstNode"    , data=np.array([0], dtype=np.int64))
    index.create_dataset("numberOfNodes", data=np.array([3], dtype=np.int64))

# Run the model.
status = subprocess.run(["./Galacticus.exe", fileParameters], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
if status.returncode != 0:
    if "virial orbit could not be set" in status.stdout:
        print("FAILED: initialSatelliteOrbitEpoch: the initial satellite's orbit was computed relative to the wrong host node")
    else:
        print("FAILED: initialSatelliteOrbitEpoch: model failed to complete:")
        print(status.stdout)
    sys.exit(0)
print("SUCCESS: initialSatelliteOrbitEpoch")
