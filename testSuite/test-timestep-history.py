#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Check that the "history" merger tree evolution timestep class writes its global history. The quick test model is run with the
# history timestep added (alongside the default timestep), with one and with four OpenMP threads. Each run must write the
# "globalHistory" group, with a total star formation rate equal to the sum of the disk and spheroid rates, and with the first
# history bin (placed after halos first exist in the model) filled. The density of nodes, which depends only on the merger trees,
# must agree between the two runs, as the history accumulated by each thread is added into the output file. (Other quantities
# depend on the order in which random numbers are drawn, and so on the number of threads.)
# Andrew Benson, Claude (19-November-2026)

subprocess.run("mkdir -p outputs",shell=True)
tree       = ET.parse("../parameters/quickTest.xml")
parameters = tree.getroot()
timestep   = ET.SubElement(parameters,"mergerTreeEvolveTimestep",{"value": "multi"   })
ET.SubElement(timestep,"mergerTreeEvolveTimestep",{"value": "standard"})
history    = ET.SubElement(timestep,"mergerTreeEvolveTimestep",{"value": "history" })
ET.SubElement(history,"timeBegin",{"value": "2.0"})
histories = {}
for threads in (1, 4):
    outputFileName = parameters.find("outputFileName")
    if outputFileName is None:
        outputFileName = ET.SubElement(parameters,"outputFileName")
    outputFileName.set("value",f"testSuite/outputs/timestepHistory{threads}.hdf5")
    tree.write(f"outputs/timestepHistory{threads}.xml")
    log    = open(f"outputs/timestepHistory{threads}.log","w")
    status = subprocess.run(f"cd ..; OMP_NUM_THREADS={threads} ./Galacticus.exe testSuite/outputs/timestepHistory{threads}.xml",stdout=log,stderr=log,shell=True)
    log.close()
    if status.returncode != 0 or subprocess.run(f"grep -q -i -e fatal -e aborted outputs/timestepHistory{threads}.log",shell=True).returncode == 0:
        print(f"FAILED: model run with {threads} thread(s):")
        subprocess.run(f"cat outputs/timestepHistory{threads}.log",shell=True)
        sys.exit(0)
    with h5py.File(f"outputs/timestepHistory{threads}.hdf5","r") as model:
        if "globalHistory" not in model:
            print(f"FAILED: no globalHistory group written with {threads} thread(s)")
            sys.exit(0)
        histories[threads] = {name: model["globalHistory"][name][:] for name in model["globalHistory"].keys()}
print("SUCCESS: models run, and globalHistory written")

failed = False
for threads, history in histories.items():
    if not np.allclose(history["rateStarFormation"],history["rateStarFormationDisk"]+history["rateStarFormationSpheroid"],rtol=1.0e-9,atol=0.0):
        print(f"FAILED: total star formation rate differs from the sum of disk and spheroid rates with {threads} thread(s)")
        failed = True
    if not history["densityNode"][0] > 0.0:
        print(f"FAILED: first history bin not filled with {threads} thread(s)")
        failed = True
    if not np.any(history["rateStarFormation"] > 0.0):
        print(f"FAILED: no star formation recorded with {threads} thread(s)")
        failed = True
if not np.allclose(histories[1]["densityNode"],histories[4]["densityNode"],rtol=1.0e-6,atol=0.0):
    print("FAILED: node density history differs between runs with 1 and 4 threads")
    failed = True
if not failed:
    print("SUCCESS: global history is consistent")
