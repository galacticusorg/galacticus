#!/usr/bin/env python3
import subprocess
import sys
import h5py
import re
import numpy as np

# Test postprocessing of forests containing more than one tree. The forest read from orbitOnZAxis.hdf5 has two isolated roots,
# so is built as two trees. Restoring the forest from the full-state file once gave only the first tree a random number
# generator, so outputting the second tree (which records its random number seed) dereferenced a null generator.
# Each tree's generator is now stored, and restored, along with the tree, so the seeds of the postprocessed trees must match those
# of the original run.
# Andrew Benson, Claude (28-November-2026)

def runModel(label,parameterFiles):
    """Run a model, returning True if it completed without errors."""
    print(f"   Running {label} model...")
    with open(f"outputs/test-postprocessing-multiTree-{label}.log","w") as log:
        status = subprocess.run("cd ..; export OMP_NUM_THREADS=1; ./Galacticus.exe "+" ".join(parameterFiles),stdout=log,stderr=log,shell=True)
    if status.returncode != 0:
        print(f"   ...done ({status})")
        print(f"FAILED: {label} model run:")
        subprocess.run(f"cat outputs/test-postprocessing-multiTree-{label}.log",shell=True)
        return False
    status = subprocess.run(f"grep -q -i -e fatal -e aborted -e \"task failed\" -e \"Galacticus experienced an error in the GSL library\" outputs/test-postprocessing-multiTree-{label}.log",shell=True)
    if status.returncode == 0:
        print(f"FAILED: {label} model run (errors):")
        subprocess.run(f"cat outputs/test-postprocessing-multiTree-{label}.log",shell=True)
        return False
    print("   ...done")
    return True

subprocess.run("mkdir -p outputs",shell=True)
if not runModel("original"     ,["testSuite/parameters/test-postprocessing-multiTree-original.xml"                                                     ]):
    sys.exit(0)
if not runModel("postprocessed",["testSuite/parameters/test-postprocessing-multiTree-original.xml","testSuite/parameters/test-postprocessing-multiTree-perform.xml"]):
    sys.exit(0)

# Compare the per-tree datasets, and the node indices, of the two models.
modelOriginal      = h5py.File('outputs/postprocessing-multiTree-original.hdf5'     ,'r')
modelPostprocessed = h5py.File('outputs/postprocessing-multiTree-postprocessed.hdf5','r')
countOutputs       = 0
for (outputName, outputOriginal) in modelOriginal['Outputs'].items():
    if not re.match(r'^Output(\d+)',outputName):
        continue
    countOutputs += 1
    if not outputName in modelPostprocessed['Outputs']:
        print(f"FAILED: output '{outputName}' is missing from the postprocessed model")
        sys.exit(0)
    outputPostprocessed = modelPostprocessed['Outputs'][outputName]
    # The forest must have been output as more than one tree, or this test does not exercise the restore of later trees.
    if len(outputOriginal['mergerTreeIndex'][:]) < 2:
        print(f"FAILED: original model output '{outputName}' has fewer than two trees, so the test is not discriminating")
        sys.exit(0)
    for datasetName in ( 'mergerTreeIndex', 'mergerTreeStartIndex', 'mergerTreeCount', 'mergerTreeSeed' ):
        valuesOriginal      = outputOriginal     [datasetName][:]
        valuesPostprocessed = outputPostprocessed[datasetName][:]
        if not np.array_equal(valuesOriginal,valuesPostprocessed):
            print(f"FAILED: dataset '{datasetName}' differs in output '{outputName}': original {valuesOriginal}, postprocessed {valuesPostprocessed}")
            sys.exit(0)
    if not np.array_equal(outputOriginal['nodeData/nodeIndex'][:],outputPostprocessed['nodeData/nodeIndex'][:]):
        print(f"FAILED: node indices differ in output '{outputName}'")
        sys.exit(0)
if countOutputs == 0:
    print("FAILED: no outputs found in the original model")
    sys.exit(0)

# Report success.
print("SUCCESS: postprocessing of multi-tree forests")
