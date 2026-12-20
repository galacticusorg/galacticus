#!/usr/bin/env python3
"""Test that orbits can be tracked before infall for merger trees, read from file, with initial satellites and promoted subhalos.

Two merger trees are used, each with the same host (nodes 1 to 5, one at each expansion factor):

  * "initial satellite": a subhalo (20) with no progenitor appears in the host at an expansion factor of 0.5, and survives to the
    final time. It has no orbit before infall. Previously, computing one gave a floating point exception.

  * "subhalo promotion": an isolated halo (30) becomes a subhalo of the host at an expansion factor of 0.5, is an isolated halo (32)
    again at 0.6, and is once more a subhalo of the host from 0.7 to the final time. A subhalo has no satellite component by the time
    that the `satelliteOrbit` node operator acts on its promotion to an isolated halo. Previously, this gave a fatal error.

Each model is run with pre-infall orbits tracked (`trackPreInfallOrbit`), with and without `initializeOnly`. It must run to
completion, with the halo isolated, or a satellite, at each output as expected, having the bound mass of that halo, and a position
which is non-zero. (Positions are not otherwise checked, since orbits are chosen at random.)

Andrew Benson, Claude
"""
import os
import subprocess
import sys

import h5py
import numpy as np

# Nodes: (index, host, descendant, expansion factor, mass [Msun], position [physical Mpc], velocity [km/s, including Hubble flow]).
positionHost = np.array([10.0, 10.0, 10.0])
atRest       = np.zeros(3)
inHost       = (positionHost+np.array([0.10,  0.08, 0.00]), np.array([-40.0,  60.0,   0.0]))
nearHost     = (positionHost+np.array([0.24, -0.16, 0.08]), np.array([-62.7, 113.9, -32.0]))
farFromHost  = (positionHost+np.array([0.48, -0.32, 0.16]), np.array([-31.4,  57.0, -16.0]))
nodesHost    = [
    ( 1, 1,  2, 0.4, 1.0e12, positionHost, atRest),
    ( 2, 2,  3, 0.5, 1.2e12, positionHost, atRest),
    ( 3, 3,  4, 0.6, 1.4e12, positionHost, atRest),
    ( 4, 4,  5, 0.7, 1.7e12, positionHost, atRest),
    ( 5, 5, -1, 1.0, 2.0e12, positionHost, atRest),
]
# For each model, the nodes of the second branch, and the state expected at each output, as a dictionary keyed by expansion factor
# and giving the index of the halo (None if it should not exist), whether it is a satellite, and its bound mass [Msun].
models = {
    "initialSatellite": {
        "label"   : "initial satellite",
        "nodes"   : [
            (20,  2, 21, 0.5, 5.0e10, *inHost     ),
            (21,  3, 22, 0.6, 5.0e10, *inHost     ),
            (22,  4, 23, 0.7, 5.0e10, *inHost     ),
            (23,  5, -1, 1.0, 5.0e10, *inHost     ),
        ],
        "expected": {0.45: None, 0.55: (20, True, 5.0e10), 0.65: (20, True , 5.0e10), 0.75: (20, True, 5.0e10)},
    },
    "subhaloPromotion": {
        "label"   : "subhalo promotion",
        "nodes"   : [
            (30, 30, 31, 0.4, 1.0e11, *farFromHost),
            (31,  2, 32, 0.5, 1.0e11, *inHost     ),
            (32, 32, 33, 0.6, 1.1e11, *nearHost   ),
            (33,  4, 34, 0.7, 1.1e11, *inHost     ),
            (34,  5, -1, 1.0, 1.0e11, *inHost     ),
        ],
        "expected": {0.45: (30, False, 1.0e11), 0.55: (30, True, 1.0e11), 0.65: (32, False, 1.1e11), 0.75: (32, True, 1.1e11)},
    },
}


def treeWrite(fileName, nodes):
    """Write a merger tree file containing the given nodes, using the cosmology of the parameter file."""
    with h5py.File(fileName, "w") as tree:
        tree.attrs["formatVersion"] = 2
        cosmology = tree.create_group("cosmology")
        cosmology.attrs["HubbleParam"] = 0.6736
        cosmology.attrs["OmegaMatter"] = 0.3153
        cosmology.attrs["OmegaLambda"] = 0.6847
        cosmology.attrs["OmegaBaryon"] = 0.0493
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


def modelRun(name, model, initializeOnly):
    """Run a model and check its output."""
    value    = "true" if initializeOnly else "false"
    label    = f"{model['label']}, initializeOnly={value}"
    fileRoot = f"testSuite/outputs/satellitePreInfallReadTrees_{name}_{value}"
    fileTree = f"testSuite/outputs/satellitePreInfallReadTrees_{name}_tree.hdf5"
    expected = model["expected"]
    redshifts = " ".join(f"{1.0/expansionFactor-1.0:.6f}" for expansionFactor in expected)
    treeWrite(os.path.join("..", fileTree), nodesHost+model["nodes"])
    # Use the parameters of the pre-infall bound mass test, but read our tree from file.
    with open(os.path.join("..", f"{fileRoot}.changes.xml"), "w") as fileChanges:
        fileChanges.write(f"""<?xml version="1.0" encoding="UTF-8"?>
<changes>
  <change type="replace" path="mergerTreeConstructor">
    <mergerTreeConstructor value="read">
      <fileNames value="{fileTree}"/>
      <presetMergerTimes value="false"/>
      <presetMergerNodes value="false"/>
      <presetOrbits value="false"/>
      <presetSubhaloMasses value="false"/>
      <presetSubhaloIndices value="false"/>
      <presetAngularMomenta value="false"/>
      <scaleRadiiFailureIsFatal value="false"/>
    </mergerTreeConstructor>
  </change>
  <change type="append" path="">
    <componentPosition value="cartesian"/>
  </change>
  <change type="append" path="">
    <mergerTreeEvolver value="standard">
      <allTreesExistAtFinalTime value="false"/>
    </mergerTreeEvolver>
  </change>
  <change type="update" path="nodeOperator/nodeOperator[@value='satelliteOrbit']/initializeOnly" value="{value}"/>
  <change type="replace" path="outputTimes">
    <outputTimes value="list">
      <redshifts value="{redshifts}"/>
    </outputTimes>
  </change>
  <change type="update" path="outputFileName" value="{fileRoot}.hdf5"/>
</changes>
""")
    fileModel = os.path.join("..", f"{fileRoot}.hdf5")
    if os.path.exists(fileModel):
        os.remove(fileModel)
    with open(os.path.join("..", f"{fileRoot}.log"), "w") as log:
        status = subprocess.run(
            f"cd ..; ./Galacticus.exe testSuite/parameters/satellitePreInfallBoundMass.xml {fileRoot}.changes.xml",
            shell=True, stdout=log, stderr=subprocess.STDOUT
        )
    if status.returncode != 0 or not os.path.exists(fileModel):
        print(f"FAILED: model did not complete ({label}; return code {status.returncode})")
        with open(os.path.join("..", f"{fileRoot}.log")) as log:
            print(log.read())
        return
    print(f"SUCCESS: model ran to completion ({label})")
    # Check the state of the halo at each output.
    indicesHost = [node[0] for node in nodesHost]
    with h5py.File(fileModel, "r") as file:
        outputs = sorted(file["Outputs"].values(), key=lambda output: output.attrs["outputTime"])
        if len(outputs) != len(expected):
            print(f"FAILED: expected {len(expected)} outputs, but found {len(outputs)} ({label})")
            return
        for output, (expansionFactor, stateExpected) in zip(outputs, expected.items()):
            description = f"{label}, expansion factor {expansionFactor:.2f}"
            nodeData    = output["nodeData"]
            selected    = np.nonzero(~np.isin(nodeData["nodeIndex"][:], indicesHost))[0]
            if stateExpected is None:
                if len(selected) == 0:
                    print(f"SUCCESS: the halo does not yet exist ({description})")
                else:
                    print(f"FAILED: the halo should not yet exist ({description})")
                continue
            if len(selected) != 1:
                print(f"FAILED: expected one halo other than the host, but found {len(selected)} ({description})")
                continue
            i        = selected[0]
            state    = (int(nodeData["nodeIndex"][i]), bool(nodeData["nodeIsIsolated"][i] == 0), float(nodeData["satelliteBoundMass"][i]))
            position = np.array([nodeData[f"satellitePosition{axis}"][i] for axis in "XYZ"])
            if state[0:2] != stateExpected[0:2] or not np.isclose(state[2], stateExpected[2], rtol=1.0e-3):
                print(f"FAILED: (index, is satellite, bound mass) is {state}, but should be {stateExpected} ({description})")
            elif not np.all(np.isfinite(position)) or not np.any(position != 0.0):
                print(f"FAILED: the halo has no valid position relative to its host: {position} Mpc ({description})")
            else:
                print(f"SUCCESS: the halo has the expected state ({description})")


os.makedirs("outputs", exist_ok=True)
for name, model in models.items():
    for initializeOnly in (False, True):
        modelRun(name, model, initializeOnly)
sys.exit(0)
