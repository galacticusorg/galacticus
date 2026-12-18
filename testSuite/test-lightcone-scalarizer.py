#!/usr/bin/env python3
import sys
import os
import subprocess
import numpy as np
import h5py

# Test that a scalarized lightcone property matches the corresponding element of the unwrapped lightcone property. The lightcone
# property extractor adds an instance of each node for every lightcone replicant in which it appears, so the scalarizer must
# forward the request to add instances to the extractor that it wraps.
# Andrew Benson (17-December-2026)

# Construct the parameter file for the scalarized model. The parameter file is edited as text (rather than through an XML parser)
# so that its XInclude elements are left intact.
lightconeUnwrapped = """    <nodePropertyExtractor value="lightcone">
      <failIfNotInLightcone value="false"/>
    </nodePropertyExtractor>"""
lightconeScalarized = """    <nodePropertyExtractor value="scalarizer">
      <element value="1"/>
      <nodePropertyExtractor value="lightcone">
        <failIfNotInLightcone value="false"/>
      </nodePropertyExtractor>
    </nodePropertyExtractor>"""
with open("parameters/lightconeScalarizer.xml") as parametersFile:
    parametersUnwrapped = parametersFile.read()
if parametersUnwrapped.count(lightconeUnwrapped) != 1:
    print("FAILED: lightcone property extractor not found in parameter file")
    sys.exit(0)
parametersScalarized = parametersUnwrapped.replace(lightconeUnwrapped,lightconeScalarized).replace("lightconeScalarizer.hdf5","lightconeScalarizerScalarized.hdf5")
os.makedirs("outputs",exist_ok=True)
with open("outputs/lightconeScalarizerScalarized.xml","w") as parametersFile:
    parametersFile.write(parametersScalarized)

# Run both models.
for label, parameterFileName in ( ( "unwrapped" , "testSuite/parameters/lightconeScalarizer.xml"           ),
                                  ( "scalarized", "testSuite/outputs/lightconeScalarizerScalarized.xml" ) ):
    status = subprocess.run("cd ..; ./Galacticus.exe "+parameterFileName,shell=True)
    if status.returncode != 0:
        print("FAILED: model run ("+label+")")
        sys.exit(0)

# Compare the lightcone x-positions of the two models. Rows may be ordered differently, so compare the sorted (node index,
# position) pairs.
modelUnwrapped  = h5py.File("outputs/lightconeScalarizer.hdf5"          ,"r")
modelScalarized = h5py.File("outputs/lightconeScalarizerScalarized.hdf5","r")
for outputName in sorted(modelUnwrapped['Outputs'].keys()):
    nodeDataUnwrapped  = modelUnwrapped ['Outputs/'+outputName+'/nodeData']
    nodeDataScalarized = modelScalarized['Outputs/'+outputName+'/nodeData']
    nodeIndex          = nodeDataUnwrapped['nodeIndex'][:]
    # Check that nodes appear in more than one replicant - otherwise the test would not exercise the addition of instances.
    countReplicants    = np.unique(nodeIndex,return_counts=True)[1]
    if countReplicants.max() < 2:
        print("FAILED: ["+outputName+"] no node appears in more than one lightcone replicant")
        continue
    entriesUnwrapped   = sorted(zip(nodeDataUnwrapped ['nodeIndex'][:],nodeDataUnwrapped ['lightconePositionX'][:]))
    entriesScalarized  = sorted(zip(nodeDataScalarized['nodeIndex'][:],nodeDataScalarized['lightconePositionX'][:]))
    if entriesScalarized == entriesUnwrapped:
        print("SUCCESS: ["+outputName+"] scalarized lightcone position matches the unwrapped lightcone ("+str(len(entriesUnwrapped))+" entries; up to "+str(countReplicants.max())+" replicants per node)")
    else:
        print("FAILED: ["+outputName+"] scalarized lightcone position differs from the unwrapped lightcone ("+str(len(entriesScalarized))+" versus "+str(len(entriesUnwrapped))+" entries)")
modelUnwrapped .close()
modelScalarized.close()
