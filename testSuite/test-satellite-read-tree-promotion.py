#!/usr/bin/env python3
"""Test that the bound mass and orbit of an infalling halo are retained for merger trees read from file.

The tree (expansion factors, and masses of the infalling branch, in brackets) is:

    [0.4]  10 (isolated; 1e10 Msun)    1 (isolated)
            |                          |
    [0.5]  11 (isolated; 3e10 Msun)    2
            |                          |
    [0.6]  12 (isolated; 1e11 Msun)    3
            |                          |
    [0.7]  13 (subhalo of 4)           4
            |                          |
    [1.0]  14 (subhalo of 5)           5

When merging times are preset, the merger tree reader gives a satellite component to the infalling halo (12) and to all of its
primary progenitors (10 and 11). Only that of the infalling halo holds the preset orbit, and the bound mass in each is that of its
own halo. At each promotion along the branch the component of the parent must therefore replace that of the progenitor. Previously,
the component of the earliest progenitor was kept, such that the satellite had the bound mass of that progenitor, and a randomly
chosen orbit in place of the preset one.

Two models are run, with and without preset orbits. Orbits are not evolved, so a satellite keeps the properties it had at infall. In
both models the bound mass must be that of the infalling halo. With preset orbits, the position and velocity must be those of the
infalling halo relative to its host. (Without them the orbit is chosen at random, so is not checked.)

Andrew Benson, Claude
"""
import os
import subprocess
import sys

import h5py
import numpy as np

fileParametersBase = "testSuite/parameters/satelliteReadTreePromotion.xml"
fileTree           = "testSuite/outputs/satelliteReadTreePromotionTree.hdf5"
os.makedirs("outputs", exist_ok=True)

# Properties of the infalling halo: index, mass [Msun], and physical position [Mpc] and velocity [km/s, including Hubble flow]
# relative to its host.
indexInfall    = 12
massInfall     = 1.0e11
positionInfall = np.array([  0.24,  -0.16,   0.08])
velocityInfall = np.array([-62.7 , 113.9 , -32.0 ])

# Nodes: (index, host, descendant, expansion factor, mass [Msun], position [physical Mpc], velocity [km/s, including Hubble flow]).
positionHost      = np.array([ 10.0 , 10.0 , 10.0])
velocityHost      = np.array([  0.0 ,  0.0 ,  0.0])
offsetSatellite   = np.array([  0.10,  0.08,  0.0])
velocitySatellite = np.array([-40.0 , 60.0 ,  0.0])
nodes = [
    ( 1         ,  1,  2, 0.4, 1.0e12    , positionHost                   , velocityHost      ),
    ( 2         ,  2,  3, 0.5, 1.2e12    , positionHost                   , velocityHost      ),
    ( 3         ,  3,  4, 0.6, 1.4e12    , positionHost                   , velocityHost      ),
    ( 4         ,  4,  5, 0.7, 1.7e12    , positionHost                   , velocityHost      ),
    ( 5         ,  5, -1, 1.0, 2.0e12    , positionHost                   , velocityHost      ),
    (10         , 10, 11, 0.4, 1.0e10    , positionHost+3.0*positionInfall, 0.5*velocityInfall),
    (11         , 11, 12, 0.5, 3.0e10    , positionHost+2.0*positionInfall, 0.5*velocityInfall),
    (indexInfall, 12, 13, 0.6, massInfall, positionHost+    positionInfall,     velocityInfall),
    (13         ,  4, 14, 0.7, 1.0e11    , positionHost+offsetSatellite   , velocitySatellite ),
    (14         ,  5, -1, 1.0, 8.0e10    , positionHost+offsetSatellite   , velocitySatellite ),
]

# Write the merger tree file.
with h5py.File(os.path.join("..", fileTree), "w") as tree:
    tree.attrs["formatVersion"] = 2
    cosmology = tree.create_group("cosmology")
    cosmology.attrs["HubbleParam"] = 0.6774
    cosmology.attrs["OmegaMatter"] = 0.3089
    cosmology.attrs["OmegaLambda"] = 0.6911
    cosmology.attrs["OmegaBaryon"] = 0.0462
    cosmology.attrs["sigma_8"    ] = 0.8147
    units = tree.create_group("units")
    for quantity, valueSI in (("mass", 1.98892e30), ("length", 3.08568e22), ("time", 3.15581e16), ("velocity", 1.0e3)):
        units.attrs[f"{quantity}UnitsInSI"          ] = valueSI
        units.attrs[f"{quantity}HubbleExponent"     ] = 0
        units.attrs[f"{quantity}ScaleFactorExponent"] = 0
    forestHalos = tree.create_group("forestHalos")
    forestHalos.attrs["forestsAreSelfContained"    ] = 1
    forestHalos.attrs["treesHaveSubhalos"          ] = 1
    forestHalos.attrs["haloMassesIncludeSubhalos"  ] = 1
    forestHalos.attrs["positionsArePeriodic"       ] = 0
    forestHalos.attrs["velocitiesIncludeHubbleFlow"] = 1
    forestHalos.create_dataset("nodeIndex"      , data=np.array([node[0] for node in nodes], dtype="i8"))
    forestHalos.create_dataset("hostIndex"      , data=np.array([node[1] for node in nodes], dtype="i8"))
    forestHalos.create_dataset("descendantIndex", data=np.array([node[2] for node in nodes], dtype="i8"))
    forestHalos.create_dataset("expansionFactor", data=np.array([node[3] for node in nodes]))
    forestHalos.create_dataset("nodeMass"       , data=np.array([node[4] for node in nodes]))
    forestHalos.create_dataset("position"       , data=np.array([node[5] for node in nodes]))
    forestHalos.create_dataset("velocity"       , data=np.array([node[6] for node in nodes]))
    forestHalos.create_dataset("scaleRadius"    , data=np.full(len(nodes), 0.01))
    forestIndex = tree.create_group("forestIndex")
    forestIndex.create_dataset("forestIndex"  , data=np.array([1         ], dtype="i8"))
    forestIndex.create_dataset("firstNode"    , data=np.array([0         ], dtype="i8"))
    forestIndex.create_dataset("numberOfNodes", data=np.array([len(nodes)], dtype="i8"))

with open(os.path.join("..", fileParametersBase)) as fileBase:
    parametersBase = fileBase.read()

for orbitsPreset in (True, False):
    label          = "preset orbits" if orbitsPreset else "random orbits"
    suffix         = "Preset"        if orbitsPreset else "Random"
    fileParameters = f"testSuite/outputs/satelliteReadTreePromotion{suffix}.xml"
    fileModel      = f"testSuite/outputs/satelliteReadTreePromotion{suffix}.hdf5"
    fileLog        = f"testSuite/outputs/satelliteReadTreePromotion{suffix}.log"
    # Build the parameter file for this model.
    parameters = parametersBase.replace("testSuite/outputs/satelliteReadTreePromotion.hdf5", fileModel)
    if not orbitsPreset:
        parameters = parameters.replace('<presetOrbits value="true"/>', '<presetOrbits value="false"/>')
    with open(os.path.join("..", fileParameters), "w") as fileOut:
        fileOut.write(parameters)
    # Run the model.
    if os.path.exists(os.path.join("..", fileModel)):
        os.remove(os.path.join("..", fileModel))
    with open(os.path.join("..", fileLog), "w") as log:
        status = subprocess.run(f"cd ..; ./Galacticus.exe {fileParameters}", shell=True, stdout=log, stderr=subprocess.STDOUT)
    if status.returncode != 0 or not os.path.exists(os.path.join("..", fileModel)):
        print(f"FAILED: model did not complete ({label}; return code {status.returncode})")
        with open(os.path.join("..", fileLog)) as log:
            print(log.read())
        continue
    # Check the properties of the satellite at each output.
    with h5py.File(os.path.join("..", fileModel), "r") as model:
        for nameOutput, output in sorted(model["Outputs"].items()):
            description = f"{label}, {nameOutput}"
            nodeData    = output["nodeData"]
            selected    = (nodeData["nodeIndex"][:] == indexInfall) & (nodeData["nodeIsIsolated"][:] == 0)
            if np.count_nonzero(selected) != 1:
                print(f"FAILED: the satellite was not found ({description}), so the check is not sensitive")
                continue
            massBound = nodeData["satelliteBoundMass"][selected][0]
            position  = np.array([nodeData[f"satellitePosition{axis}"][selected][0] for axis in "XYZ"])
            velocity  = np.array([nodeData[f"satelliteVelocity{axis}"][selected][0] for axis in "XYZ"])
            if np.isclose(massBound, massInfall, rtol=1.0e-3):
                print(f"SUCCESS: the satellite has the bound mass of the infalling halo ({description})")
            else:
                print(f"FAILED: the satellite has a bound mass of {massBound:.3e} Msun, not the {massInfall:.3e} Msun of the infalling halo ({description})")
            if not orbitsPreset:
                continue
            if np.allclose(position, positionInfall, atol=1.0e-3) and np.allclose(velocity, velocityInfall, atol=1.0):
                print(f"SUCCESS: the satellite has the preset position and velocity ({description})")
            else:
                print(f"FAILED: the satellite has position {position} Mpc and velocity {velocity} km/s, not the preset {positionInfall} Mpc and {velocityInfall} km/s ({description})")
sys.exit(0)
