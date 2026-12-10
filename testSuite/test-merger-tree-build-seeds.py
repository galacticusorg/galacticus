#!/usr/bin/env python3
import subprocess
import sys
import h5py
import numpy as np

# Test that the random numbers used by the "cole2000" merger tree builder follow the per-tree seed set by the "mergerTreeSeeds"
# class. The builder once re-seeded its copy of the tree's random number generator with the tree index (offset by the global seed),
# so that the trees built were the same whichever "mergerTreeSeeds" class was used (and, with "incremental" seeds, the build
# replayed the tree's own random number sequence). The builder now seeds its generator with a value drawn from the tree's
# generator, so trees built with "random" seeds must differ from those built with "incremental" seeds, while two runs with the same
# seeds must give identical trees.
# Andrew Benson, Claude (07-December-2026)

def runModel(label,seeds):
    """Run the model with the given merger tree seeds class, returning the sorted halo masses at the output, or None on failure."""
    print(f"   Running '{label}' model...")
    with open(f"outputs/test-merger-tree-build-seeds-{label}.xml","w") as changes:
        changes.write(f"""<?xml version="1.0" encoding="UTF-8"?>
<changes>
  <change type="update" path="mergerTreeSeeds" value="{seeds}"/>
  <change type="update" path="outputFileName"  value="testSuite/outputs/mergerTreeBuildSeeds-{label}.hdf5"/>
</changes>
""")
    with open(f"outputs/test-merger-tree-build-seeds-{label}.log","w") as log:
        status = subprocess.run(f"cd ..; export OMP_NUM_THREADS=1; ./Galacticus.exe testSuite/parameters/mergerTreeBuildSeeds.xml testSuite/outputs/test-merger-tree-build-seeds-{label}.xml",stdout=log,stderr=log,shell=True)
    if status.returncode != 0:
        print(f"FAILED: '{label}' model run:")
        subprocess.run(f"cat outputs/test-merger-tree-build-seeds-{label}.log",shell=True)
        return None
    status = subprocess.run(f"grep -q -i -e fatal -e aborted -e \"Galacticus experienced an error in the GSL library\" outputs/test-merger-tree-build-seeds-{label}.log",shell=True)
    if status.returncode == 0:
        print(f"FAILED: '{label}' model run (errors):")
        subprocess.run(f"cat outputs/test-merger-tree-build-seeds-{label}.log",shell=True)
        return None
    with h5py.File(f"outputs/mergerTreeBuildSeeds-{label}.hdf5","r") as model:
        mass = np.sort(model['Outputs/Output1/nodeData/basicMass'][:])
    print(f"   ...done ({len(mass)} halos)")
    return mass

subprocess.run("mkdir -p outputs",shell=True)
massIncremental       = runModel("incremental"      ,"incremental")
massIncrementalRepeat = runModel("incrementalRepeat","incremental")
massRandom            = runModel("random"           ,"random"     )
if massIncremental is None or massIncrementalRepeat is None or massRandom is None:
    sys.exit(0)

# The trees must have progenitors, or the comparisons below do not test the build.
if len(massIncremental) <= 20:
    print(f"FAILED: only {len(massIncremental)} halos were output, so the trees have too few progenitors for the test to discriminate")
    sys.exit(0)

# Two runs with the same seeds must build identical trees.
if np.array_equal(massIncremental,massIncrementalRepeat):
    print("SUCCESS: trees built in two runs with the same seeds are identical")
else:
    print("FAILED: trees built in two runs with the same seeds differ")

# Runs with different merger tree seeds classes must build different trees.
if np.array_equal(massIncremental,massRandom):
    print("FAILED: trees built with \"random\" and \"incremental\" merger tree seeds are identical: the per-tree seed does not reach the builder")
else:
    print("SUCCESS: trees built with \"random\" and \"incremental\" merger tree seeds differ")
sys.exit(0)
