#!/usr/bin/env python3
import subprocess
import sys
import os
import h5py
import numpy as np

# Test the mass-change threshold of the "assemblyHistoryHeuristics" node operator. Changes in halo mass between a primary
# progenitor and its parent smaller than [sigmaThreshold] times the uncertainty in the mass difference are accepted as
# physical. For masses M₁ and M₂ with fractional errors σ and correlation coefficient C, that uncertainty is
#   √(σ²M₁² + σ²M₂² - 2 C σ² M₁ M₂).
# The test uses a "powerLaw" N-body halo mass error model with a constant fractional error (σ=0.1) and a constant
# correlation (C=0.9), with [sigmaThreshold]=5 and an [exponentGrowth] small enough that every change of mass exceeding
# the threshold is judged unphysical. Each tree has a single branch, with the child at z=1, its parent at z=0.5 and the
# root (with the same mass as the parent) at z=0. The label of each child is checked at an output at z=1, before it is
# promoted into its parent. The label of each root is checked at an output at z=0: since the parent-to-root step is
# physical, the root must inherit the status of the child through the two promotions (an unphysical child must not be
# made good by promotion into a good parent). The trees differ in the mass of the parent:
#   tree 1: M₂/M₁=1.4 - the change in mass (0.40×10¹² M☉) exceeds 5σ=0.33×10¹² M☉, so the halo must be flagged. Omitting the
#           factor of 2 on the covariance term gives 5σ=0.65×10¹² M☉, and the halo is not flagged;
#   tree 2: M₂/M₁=1.1 - the change in mass (0.10×10¹² M☉) is below 5σ=0.24×10¹² M☉, so the halo must not be flagged;
#   tree 3: M₂/M₁=2.0 - the change in mass (1.00×10¹² M☉) exceeds 5σ=0.48×10¹² M☉, so the halo must be flagged.
# Andrew Benson (16-December-2026)

def treesWrite(fileName, trees):
    # Write a minimal Galacticus-format merger tree file. `trees` is a list of trees, each a list of (index, descendant, host,
    # mass, redshift).
    nodes = [node for tree in trees for node in tree]
    file = h5py.File(fileName, "w")
    file.attrs['formatVersion'] = 2
    cosmology = file.create_group('cosmology')
    cosmology.attrs['HubbleParam'       ] = 0.7
    cosmology.attrs['OmegaMatter'       ] = 0.3
    cosmology.attrs['OmegaLambda'       ] = 0.7
    cosmology.attrs['OmegaBaryon'       ] = 0.04
    cosmology.attrs['sigma_8'           ] = 0.93
    cosmology.attrs['powerSpectrumIndex'] = 1.0
    cosmology.attrs['transferFunction'  ] = b'BBKS'
    units = file.create_group('units')
    units.attrs['massUnitsInSI'          ] = 1.98892e30
    units.attrs['massHubbleExponent'     ] = 0
    units.attrs['massScaleFactorExponent'] = 0
    forestHalos = file.create_group('forestHalos')
    forestHalos.attrs['forestsAreSelfContained'    ] = 1
    forestHalos.attrs['treesHaveSubhalos'          ] = 0
    forestHalos.attrs['haloMassesIncludeSubhalos'  ] = 0
    forestHalos.attrs['positionsArePeriodic'       ] = 0
    forestHalos.attrs['velocitiesIncludeHubbleFlow'] = 0
    data = np.array(nodes, dtype=[('nodeIndex', 'i8'), ('descendantIndex', 'i8'), ('hostIndex', 'i8'), ('nodeMass', 'f8'), ('redshift', 'f8')])
    for name in data.dtype.names:
        forestHalos.create_dataset(name, data=data[name])
    counts      = np.array([len(tree) for tree in trees], dtype='i8')
    forestIndex = file.create_group('forestIndex')
    forestIndex.create_dataset('forestIndex'  , data=np.arange(1, len(trees)+1, dtype='i8'))
    forestIndex.create_dataset('firstNode'    , data=np.cumsum(counts)-counts           )
    forestIndex.create_dataset('numberOfNodes', data=counts                             )
    file.close()

# Define the trees: (parent mass ratio, whether the halo must be flagged as unphysical).
massChild = 1.0e12
cases     = [(1.4, True), (1.1, False), (2.0, True)]
trees     = []
for i, (ratio, flagged) in enumerate(cases):
    base = 100*(i+1)
    trees.append([
        (base+1, base+2, base+1, massChild      , 1.0),
        (base+2, base+3, base+2, massChild*ratio, 0.5),
        (base+3, -1    , base+3, massChild*ratio, 0.0),
    ])

# Create the input tree file.
os.makedirs("outputs", exist_ok=True)
treesWrite("outputs/assemblyHistoryHeuristics_in.hdf5", trees)

# Run the model.
with open("outputs/assemblyHistoryHeuristics.log", "w") as log:
    status = subprocess.run("cd ..; ./Galacticus.exe testSuite/parameters/assemblyHistoryHeuristics.xml", stdout=log, stderr=subprocess.STDOUT, shell=True)
if status.returncode != 0:
    print("FAILED: assemblyHistoryHeuristics: model run failed")
    subprocess.run("cat outputs/assemblyHistoryHeuristics.log", shell=True)
    sys.exit(0)

# Read the labels of the children, output at z=1, and of the roots, output at z=0.
nodeIndex = {}
isGood    = {}
with h5py.File("outputs/assemblyHistoryHeuristics.hdf5", "r") as model:
    for output, redshift in (("Output1", "1"), ("Output2", "0")):
        if output not in model["Outputs"]:
            print(f"FAILED: assemblyHistoryHeuristics: output at z={redshift} ({output}) is missing")
            sys.exit(0)
        nodes = model["Outputs/"+output+"/nodeData"]
        if "nodeLabelNodeAssemblyIsGood" not in nodes:
            print("FAILED: assemblyHistoryHeuristics: label not output (found: "+", ".join([name for name in nodes.keys() if name.startswith("nodeLabel")])+")")
            sys.exit(0)
        nodeIndex[redshift] = nodes["nodeIndex"                  ][:]
        isGood   [redshift] = nodes["nodeLabelNodeAssemblyIsGood"][:]

# Check each tree.
failures = []
for i, (ratio, flagged) in enumerate(cases):
    for redshift, offset, role in (("1", 1, "child"), ("0", 3, "root")):
        index     = 100*(i+1)+offset
        selection = nodeIndex[redshift] == index
        if np.count_nonzero(selection) != 1:
            failures.append(f"tree {i+1}: expected one node with index {index} at z={redshift}, found {np.count_nonzero(selection)}")
            continue
        flaggedModel = isGood[redshift][selection][0] == 0
        print(f"   tree {i+1}: M₂/M₁={ratio}: {role} at z={redshift} flagged as unphysical: {flaggedModel} (expected {flagged})")
        if flaggedModel != flagged:
            failures.append(f"tree {i+1} (M₂/M₁={ratio}): {role} at z={redshift} flagged as unphysical is {flaggedModel}, expected {flagged}")
if failures:
    print("FAILED: assemblyHistoryHeuristics: "+"; ".join(failures))
else:
    print("SUCCESS: assemblyHistoryHeuristics: mass changes are judged against the uncertainty in the mass difference, and unphysical status survives promotion")
sys.exit(0)
