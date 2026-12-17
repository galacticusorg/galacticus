#!/usr/bin/env python3
import os
import glob
import subprocess
import sys
import shutil
import h5py
import numpy as np
import xml.etree.ElementTree as ET

# Check that the CAMB and AxionCAMB interfaces can compute transfer functions at ten or more redshifts. Each interface stores
# its transfer functions in a file whose name depends on the cosmology but not on the redshift, and, when it must compute a
# transfer function at a new redshift, it recomputes those at every redshift already in that file too. (Previously, the number
# of redshifts was written to the CAMB/AxionCAMB parameter file with a single-digit format, so ten redshifts were written as
# "*", which CAMB and AxionCAMB failed to read, causing the run to abort.)
#
# Running each code at ten redshifts in turn would take about half an hour per code on four threads, as CAMB tabulates the
# transfer function to large wavenumbers. Instead, a model is run at z=0, then eight more redshifts are added to the resulting
# file (as copies of the z=0 transfer function: only the names of these datasets matter, as the codes recompute every redshift
# in the file), and a model is then run at a tenth redshift, which requires each code to compute transfer functions at ten
# redshifts. To ensure that the files start with no redshifts, and to leave no files behind, the dynamic data path is pointed
# at a temporary directory. The tools path is kept, so that the existing CAMB and AxionCAMB builds are used.
# Andrew Benson, Claude (05-December-2026)

subprocess.run("mkdir -p outputs",shell=True)
# Find the current tools path, following the same rules as Galacticus.
if "GALACTICUS_TOOLS_PATH" in os.environ:
    pathTools = os.environ["GALACTICUS_TOOLS_PATH"]
elif "GALACTICUS_DYNAMIC_DATA_PATH" in os.environ:
    pathTools = os.environ["GALACTICUS_DYNAMIC_DATA_PATH"]
elif "GALACTICUS_DATA_PATH" in os.environ:
    pathTools = os.path.join(os.environ["GALACTICUS_DATA_PATH"],"dynamic")
else:
    print("SKIPPED: GALACTICUS_DATA_PATH is not set")
    sys.exit(0)

redshiftsSeeded = [0.1*i for i in range(1,9)]
for code in ("CAMB","AxionCAMB"):
    dynamicPathTest = os.path.abspath(f"outputs/transferFunction{code}Redshifts")+"/"
    shutil.rmtree(dynamicPathTest,ignore_errors=True)
    os.makedirs(dynamicPathTest)
    environment = os.environ.copy()
    environment["GALACTICUS_TOOLS_PATH"       ] = pathTools
    environment["GALACTICUS_DYNAMIC_DATA_PATH"] = dynamicPathTest
    status = True
    for redshift in ("0.0","0.9"):
        if code == "CAMB":
            tree = ET.parse("parameters/powerSpectrumCDM.xml")
        else:
            tree = ET.parse("parameters/powerSpectrumAxionCAMB.xml")
        parameters = tree.getroot()
        # Use coarse sampling to keep the test fast.
        parameters.find("task/pointsPerDecade").set("value","10")
        transferFunction = parameters.find("transferFunction")
        for child in list(transferFunction):
            if child.tag in ("redshift","cambCountPerLogInterval","countPerLogInterval"):
                transferFunction.remove(child)
        ET.SubElement(transferFunction,"redshift",{"value": redshift})
        if code == "CAMB":
            ET.SubElement(transferFunction,"cambCountPerLogInterval",{"value": "5"})
        else:
            ET.SubElement(transferFunction,"countPerLogInterval"    ,{"value": "5"})
        name = f"transferFunction{code}Redshifts_z{redshift}"
        parameters.find("outputFileName").set("value",f"testSuite/outputs/{name}.hdf5")
        tree.write(f"outputs/{name}.xml")
        log = open(f"outputs/{name}.log","w")
        run = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/outputs/{name}.xml",stdout=log,stderr=log,shell=True,env=environment)
        log.close()
        if run.returncode != 0 or subprocess.run(f"grep -q -i -e fatal -e aborted outputs/{name}.log",shell=True).returncode == 0:
            print(f"FAILED: {code} model at redshift {redshift} failed to run:")
            subprocess.run(f"cat outputs/{name}.log",shell=True)
            status = False
            break
        if redshift == "0.0":
            # Add the further redshifts to the file of transfer functions.
            fileNames = glob.glob(os.path.join(dynamicPathTest,"largeScaleStructure","transfer_function_*.hdf5"))
            if len(fileNames) != 1:
                print(f"FAILED: expected one {code} transfer function file, found {len(fileNames)}")
                status = False
                break
            with h5py.File(fileNames[0],"r+") as transferFunctionFile:
                darkMatter = transferFunctionFile["darkMatter"]
                datasetNames = list(darkMatter.keys())
                if datasetNames != ["transferFunctionZ0.0000"]:
                    print(f"FAILED: unexpected datasets in the {code} transfer function file: {datasetNames}")
                    status = False
                    break
                for redshiftSeeded in redshiftsSeeded:
                    darkMatter.copy("transferFunctionZ0.0000",f"transferFunctionZ{redshiftSeeded:.4f}")
    if status:
        # Check that the file now holds transfer functions at all ten redshifts, and that those at the added redshifts were
        # recomputed (they are no longer copies of that at z=0), so that the code was given all ten redshifts.
        fileNames = glob.glob(os.path.join(dynamicPathTest,"largeScaleStructure","transfer_function_*.hdf5"))
        with h5py.File(fileNames[0],"r") as transferFunctionFile:
            darkMatter     = transferFunctionFile["darkMatter"]
            countRedshifts = len(darkMatter.keys())
            countCopies    = sum(1 for redshiftSeeded in redshiftsSeeded if np.array_equal(darkMatter[f"transferFunctionZ{redshiftSeeded:.4f}"][:],darkMatter["transferFunctionZ0.0000"][:]))
        if countRedshifts == len(redshiftsSeeded)+2 and countCopies == 0:
            print(f"SUCCESS: {code} transfer functions computed at {countRedshifts} redshifts")
        else:
            print(f"FAILED: {code} transfer function file holds {countRedshifts} redshifts (expected {len(redshiftsSeeded)+2}), of which {countCopies} added redshifts were not recomputed (expected 0)")
    shutil.rmtree(dynamicPathTest,ignore_errors=True)
