#!/usr/bin/env python3
"""Test that the subresolution merging time of a subhalo read from a merger tree file is computed using the host at the time the
subhalo was last seen, not the host at the time of infall.

The tree (expansion factors in brackets) is:

    [0.40]  X0 (isolated)
             |
    [0.45]  X1 (subhalo of H1)        H1 (isolated, no progenitors)
             |                         |
    [0.50]  X2 (subhalo of H2)        H2 (isolated)
               \\                       |
    [0.55]      +--------------------> H3 (isolated)
                                       |
    [0.75]                            H4
                                       |
    [1.00]                            H5

The subhalo branch X0 -> X1 -> X2 is last seen at X2, and then merges into H3. Since H1 has no progenitors, and its only progenitor
in the built tree (X0) descends into a subhalo, a clone of H1 is inserted as its primary progenitor. The subresolution orbit of the
satellite must be computed relative to H2 (the primary progenitor of H3), next to which X2 sits, giving a short merging time, such
that the satellite has merged by the final time. Previously, the orbit was computed relative to the clone of H1 - the host at the
time of infall - which is far from X2, giving a long merging time, such that the satellite survived to the final time.

Andrew Benson, Claude
"""

import os
import subprocess
import sys

import h5py
import numpy as np

os.makedirs("outputs", exist_ok=True)
fileNameTree    = "outputs/test-merger-tree-read-subresolution-host_in.hdf5"
fileNameChanges = "outputs/test-merger-tree-read-subresolution-host.changes.xml"
fileNameModel   = "outputs/test-merger-tree-read-subresolution-host.hdf5"
fileNameLog     = "outputs/test-merger-tree-read-subresolution-host.log"

# Nodes: (index, host, descendant, expansion factor, position [comoving Mpc/h], velocity [km/s], mass [Msun/h]).
positionHost1    = np.array([10.0, 10.0, 10.0])
positionHost2    = np.array([10.4, 10.0, 10.0])
offsetSatellite  = np.array([ 0.0,  0.02, 0.0])
velocitySatellite= np.array([60.0,  0.0 , 0.0])
indexSatellite   = 1
nodes = [
    (indexSatellite,  1, 11, 0.40, positionHost1-np.array([0.3, 0.0, 0.0]), np.zeros(3)      , 5.0e10),
    (10            , 10, 20, 0.45, positionHost1                          , np.zeros(3)      , 1.0e12),
    (11            , 10, 21, 0.45, positionHost1-np.array([0.1, 0.0, 0.0]), velocitySatellite, 5.0e10),
    (20            , 20, 30, 0.50, positionHost2                          , np.zeros(3)      , 1.1e12),
    (21            , 20, 30, 0.50, positionHost2+offsetSatellite          , velocitySatellite, 5.0e10),
    (30            , 30, 40, 0.55, positionHost2                          , np.zeros(3)      , 1.2e12),
    (40            , 40, 50, 0.75, positionHost2                          , np.zeros(3)      , 1.3e12),
    (50            , 50, -1, 1.00, positionHost2                          , np.zeros(3)      , 1.4e12),
]

# Write the merger tree file.
with h5py.File(fileNameTree, "w") as tree:
    tree.attrs["formatVersion"] = 2
    cosmology = tree.create_group("cosmology")
    cosmology.attrs["HubbleParam"       ] = 0.702
    cosmology.attrs["Omega0"            ] = 0.2725
    cosmology.attrs["OmegaLambda"       ] = 0.7275
    cosmology.attrs["OmegaBaryon"       ] = 0.0455
    cosmology.attrs["sigma_8"           ] = 0.807
    cosmology.attrs["powerSpectrumIndex"] = 0.961
    cosmology.attrs["transferFunction"  ] = b"CAMB"
    units = tree.create_group("units")
    for quantity, valueSI, exponentHubble, exponentScaleFactor in (
        ("mass"    , 1.98892e30 , -1, 0),
        ("length"  , 3.08568e22 , -1, 1),
        ("time"    , 3.15576e16 ,  0, 0),
        ("velocity", 1.0e3      ,  0, 0),
    ):
        units.attrs[f"{quantity}UnitsInSI"          ] = valueSI
        units.attrs[f"{quantity}HubbleExponent"     ] = exponentHubble
        units.attrs[f"{quantity}ScaleFactorExponent"] = exponentScaleFactor
    forestHalos = tree.create_group("forestHalos")
    forestHalos.attrs["forestsAreSelfContained"    ] = 1
    forestHalos.attrs["treesHaveSubhalos"          ] = 1
    forestHalos.attrs["haloMassesIncludeSubhalos"  ] = 0
    forestHalos.attrs["positionsArePeriodic"       ] = 0
    forestHalos.attrs["velocitiesIncludeHubbleFlow"] = 0
    forestHalos.create_dataset("nodeIndex"      , data=np.array([node[0] for node in nodes], dtype="i8"))
    forestHalos.create_dataset("hostIndex"      , data=np.array([node[1] for node in nodes], dtype="i8"))
    forestHalos.create_dataset("descendantIndex", data=np.array([node[2] for node in nodes], dtype="i8"))
    forestHalos.create_dataset("expansionFactor", data=np.array([node[3] for node in nodes]))
    forestHalos.create_dataset("position"       , data=np.array([node[4] for node in nodes]))
    forestHalos.create_dataset("velocity"       , data=np.array([node[5] for node in nodes]))
    forestHalos.create_dataset("nodeMass"       , data=np.array([node[6] for node in nodes]))
    forestHalos.create_dataset("scaleRadius"    , data=np.full(len(nodes), 0.01))
    forestIndex = tree.create_group("forestIndex")
    forestIndex.create_dataset("forestIndex"  , data=np.array([1         ], dtype="i8"))
    forestIndex.create_dataset("firstNode"    , data=np.array([0         ], dtype="i8"))
    forestIndex.create_dataset("numberOfNodes", data=np.array([len(nodes)], dtype="i8"))

# Run the model, reading the tree, and presetting positions and merging times (including subresolution merging times). Scale
# radii are also preset, as the subresolution merging time calculation (performed while the tree is being built) needs the host's
# density profile. The node operator which assigns merging times to satellites is removed, so that the preset merging times are
# used.
with open(fileNameChanges, "w") as fileChanges:
    fileChanges.write(f"""<?xml version="1.0" encoding="UTF-8"?>
<changes>
  <change type="replaceOrAppend" path="mergerTreeConstructor">
    <mergerTreeConstructor value="read">
      <fileNames value="testSuite/{fileNameTree}"/>
      <presetPositions value="true"/>
      <presetMergerTimes value="true"/>
      <presetMergerNodes value="true"/>
      <presetOrbits value="true"/>
      <presetOrbitsSetAll value="true"/>
      <presetSubhaloMasses value="false"/>
      <presetSubhaloIndices value="false"/>
      <presetAngularMomenta value="false"/>
      <presetScaleRadii value="true"/>
      <satelliteMergingTimescalesSubresolution value="boylanKolchin2008"/>
    </mergerTreeConstructor>
  </change>
  <change type="update" path="componentSatellite" value="preset"/>
  <change type="remove" path="nodeOperator/nodeOperator[@value='satelliteMergingTime']"/>
  <change type="replaceOrAppend" path="componentPosition"><componentPosition value="cartesian"/></change>
  <change type="replaceOrAppend" path="outputFileName">
    <outputFileName value="testSuite/{fileNameModel}"/>
  </change>
</changes>
""")
if os.path.exists(fileNameModel):
    os.remove(fileNameModel)
with open(fileNameLog, "w") as fileLog:
    status = subprocess.run(
        f"cd ..; ./Galacticus.exe parameters/quickTest.xml testSuite/{fileNameChanges}",
        shell=True,
        stdout=fileLog,
        stderr=subprocess.STDOUT,
    )
if status.returncode != 0 or not os.path.exists(fileNameModel):
    print(f"FAILED: model run failed (return code {status.returncode}; see testSuite/{fileNameLog})")
    sys.exit(0)

# The satellite (indexed by its pre-infall isolated node) must have merged before the final output.
with h5py.File(fileNameModel, "r") as model:
    outputs   = model["Outputs"]
    nameFinal = max(outputs.keys(), key=lambda name: outputs[name].attrs["outputExpansionFactor"])
    nodeIndex = outputs[nameFinal]["nodeData/nodeIndex"][:]
if indexSatellite in nodeIndex:
    print(
        "FAILED: satellite survived to the final time - its subresolution merging time was computed relative to the host at"
        " infall rather than the host when last seen"
    )
else:
    print("SUCCESS: subresolution merging time is computed relative to the host when the subhalo was last seen")
sys.exit(0)
