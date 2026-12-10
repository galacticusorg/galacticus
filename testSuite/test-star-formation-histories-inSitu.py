#!/usr/bin/env python3
import subprocess
import sys
import re
import h5py
import numpy as np

# Check internal self-consistency of in situ star formation histories.
# Andrew Benson (17-July-2024)

subprocess.run("mkdir -p outputs/test-star-formation-histories-inSitu",shell=True)

def runModel(label,fileParameters,fileLog):
    # Run a model and check for completion. Returns true on success.
    print("Running model ("+label+")...")
    log = open(fileLog,"w")
    status = subprocess.run("cd ..; ./Galacticus.exe "+fileParameters,stdout=log,stderr=log,shell=True)
    log.close()
    print("...done ("+str(status)+")")
    if status.returncode != 0:
        print("FAILED: model run ("+label+"):")
        subprocess.run("cat "+fileLog,shell=True)
        return False
    print("Checking for errors...")
    status = subprocess.run("grep -q -i -e fatal -e aborted -e \"Galacticus experienced an error in the GSL library\" "+fileLog,shell=True)
    print("...done ("+str(status)+")")
    if status.returncode == 0:
        print("FAILED: model run ("+label+") (errors):")
        subprocess.run("cat "+fileLog,shell=True)
        return False
    print("SUCCESS: model run ("+label+")")
    return True

def checkModel(label,fileModel):
    # Open the model and extract the recycled fraction.
    model             = h5py.File(fileModel,'r')
    outputs           = model['Outputs'                     ]
    stellarPopulation = model['Parameters/stellarPopulation']
    recycledFraction  = stellarPopulation.attrs['recycledFraction']
    # Count spheroids in which some stars did not form in situ.
    countSpheroidsExSitu = 0
    # Iterate over outputs to check that the star formation histories integrates to the expected total stellar mass.
    for output in outputs.keys():
        print(output+" ("+label+"):")
        # Get the nodeData group.
        nodes                            = outputs[output+"/nodeData"]
        # Read stellar masses and star formation histories.
        nodesMassStellarDisk             = nodes['diskMassStellar'                 ][:]
        nodesMassStellarSpheroid         = nodes['spheroidMassStellar'             ][:]
        sfhDiskStarFormationHistory      = nodes['diskStarFormationHistoryMass'    ][:]
        sfhSpheroidStarFormationHistory  = nodes['spheroidStarFormationHistoryMass'][:]
        # Sum star formation history masses over times and metallicities. For in-situ star formation histories the first half of the
        # columns correspond to the total star formation history.
        nodesSFHIntegratedDisk           = np.array(list(map(lambda x: np.sum(x)*(1.0-recycledFraction),list(map(lambda x: sum(x[:int(len(x)/2) ]),sfhDiskStarFormationHistory    )))))
        nodesSFHIntegratedSpheroid       = np.array(list(map(lambda x: np.sum(x)*(1.0-recycledFraction),list(map(lambda x: sum(x[:int(len(x)/2) ]),sfhSpheroidStarFormationHistory)))))
        # The second half correspond to the in-situ component.
        nodesSFHIntegratedDiskInSitu     = np.array(list(map(lambda x: np.sum(x)*(1.0-recycledFraction),list(map(lambda x: sum(x[-int(len(x)/2):]),sfhDiskStarFormationHistory    )))))
        nodesSFHIntegratedSpheroidInSitu = np.array(list(map(lambda x: np.sum(x)*(1.0-recycledFraction),list(map(lambda x: sum(x[-int(len(x)/2):]),sfhSpheroidStarFormationHistory)))))
        # Test accuracy of total star formation histories.
        tolerance      = 1.0e-3
        statusDisk     = "FAILED" if any(abs(nodesSFHIntegratedDisk    -nodesMassStellarDisk    ) > tolerance*nodesMassStellarDisk    ) else "SUCCESS"
        statusSpheroid = "FAILED" if any(abs(nodesSFHIntegratedSpheroid-nodesMassStellarSpheroid) > tolerance*nodesMassStellarSpheroid) else "SUCCESS"
        print(" -> "+statusDisk    +": total disk stellar mass"    )
        print(" -> "+statusSpheroid+": total spheroid stellar mass")
        # Test in-situ star formation histories.
        tolerance      = 1.0e-3
        statusDisk     = "FAILED" if any(nodesSFHIntegratedDiskInSitu     > nodesSFHIntegratedDisk    ) else "SUCCESS"
        statusSpheroid = "FAILED" if any(nodesSFHIntegratedSpheroidInSitu > nodesSFHIntegratedSpheroid) else "SUCCESS"
        print(" -> "+statusDisk    +": in-situ disk stellar mass"    )
        print(" -> "+statusSpheroid+": in-situ spheroid stellar mass")
        countSpheroidsExSitu += np.count_nonzero(nodesSFHIntegratedSpheroidInSitu < (1.0-tolerance)*nodesSFHIntegratedSpheroid)
    # Stars from merging satellites are added to spheroids in this model, so some spheroids must contain stars that did not form in
    # situ. If none do, the in situ histories of merging satellites are not being excluded.
    status = "FAILED" if countSpheroidsExSitu == 0 else "SUCCESS"
    print(status+": some spheroids contain stars that did not form in situ ("+label+"; "+str(countSpheroidsExSitu)+" found)")

# Run and check models with in situ histories built on each supported star formation history class.
models = [
    { "label": "adaptive"        , "parameters": "test-star-formation-histories-inSitu.xml"                 , "output": "galacticus.hdf5"                 },
    { "label": "metallicitySplit", "parameters": "test-star-formation-histories-inSitu-metallicitySplit.xml", "output": "galacticusMetallicitySplit.hdf5" }
]
for model in models:
    if runModel(model["label"],"testSuite/parameters/"+model["parameters"],"outputs/test-star-formation-histories-inSitu/galacticus"+model["label"]+".log"):
        checkModel(model["label"],"outputs/test-star-formation-histories-inSitu/"+model["output"])

# The "fixedAges" class keeps state in the node, so it must be refused as the base class for in situ star formation histories.
print("Running model (fixedAges)...")
# Use a lightcone model, as "fixedAges" requires, and wrap its star formation history in an "inSitu" history.
with open("parameters/test-luminosities-from-SFH-lightcone.xml") as fileIn:
    parameters = fileIn.read()
parameters = re.sub(r'(<starFormationHistory value="fixedAges">.*?</starFormationHistory>)',r'<starFormationHistory value="inSitu">\1</starFormationHistory>',parameters,count=1,flags=re.DOTALL)
# The modified parameter file is written one directory deeper than the original, so relative includes need an extra level.
parameters = parameters.replace('href="../../','href="../../../')
parameters = re.sub(r'<outputFileName value="[^"]*"/>','<outputFileName value="testSuite/outputs/test-star-formation-histories-inSitu/galacticusFixedAges.hdf5"/>',parameters)
with open("outputs/test-star-formation-histories-inSitu/fixedAges.xml","w") as fileOut:
    fileOut.write(parameters)
log = open("outputs/test-star-formation-histories-inSitu/galacticusFixedAges.log","w")
status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/test-star-formation-histories-inSitu/fixedAges.xml",stdout=log,stderr=log,shell=True)
log.close()
print("...done ("+str(status)+")")
status = subprocess.run("grep -q \"cannot be used as the base class for \\[inSitu\\]\" outputs/test-star-formation-histories-inSitu/galacticusFixedAges.log",shell=True)
if status.returncode == 0:
    print("SUCCESS: fixedAges refused as the base class")
else:
    print("FAILED: fixedAges not refused as the base class:")
    subprocess.run("cat outputs/test-star-formation-histories-inSitu/galacticusFixedAges.log",shell=True)
