#!/usr/bin/env python3
import subprocess
import os
import sys
import shutil
import glob
import h5py
import numpy as np
import xml.etree.ElementTree as ET

# Test that CLASS transfer functions computed for more than one epoch are stored under the correct redshift labels. A model
# using the amplitudeScalar power spectrum normalizer (which requests the CLASS transfer function at z=0) and the CLASSCDM
# transfer function at z=99 is run, so that CLASS is run for both epochs together and both are stored in one file. The transfer
# function stored under the z=0 label must exceed that stored under the z=99 label on large scales (by the ratio of linear
# growth factors), and the transfer function stored under the z=99 label must match that from a run of CLASS for z=99 alone.
# Each model is run with its own, initially empty, dynamic data path, so that the CLASS files are created by these runs.
# Andrew Benson (03-December-2026)

toleranceRelative = 1.0e-3 # Relative tolerance for agreement of the z=99 transfer functions.
ratioMinimum      = 10.0   # Minimum ratio of the z=0 to z=99 transfer functions on large scales.

os.makedirs("outputs",exist_ok=True)

def runModel(label,pathParameters,pathDynamic):
    # Run a model with an empty dynamic data path, returning the CLASS transfer function file that it created.
    pathLog = os.path.abspath(f"outputs/CLASSMultiEpoch{label}.log")
    shutil.rmtree(pathDynamic,ignore_errors=True)
    os.makedirs(pathDynamic)
    environment = os.environ.copy()
    environment["GALACTICUS_DYNAMIC_DATA_PATH"] = pathDynamic
    with open(pathLog,"w") as log:
        status = subprocess.run(f"cd ..; ./Galacticus.exe {pathParameters}",stdout=log,stderr=log,shell=True,env=environment)
    if status.returncode != 0:
        print(f"FAILED: CLASS multi-epoch model run ({label}):")
        subprocess.run(f"cat {pathLog}",shell=True)
        return None
    status = subprocess.run(f"grep -q -i -e fatal -e aborted -e \"Galacticus experienced an error in the GSL library\" {pathLog}",shell=True)
    if status.returncode == 0:
        print(f"FAILED: CLASS multi-epoch model run ({label}; errors):")
        subprocess.run(f"cat {pathLog}",shell=True)
        return None
    files = glob.glob(os.path.join(pathDynamic,"largeScaleStructure","transfer_function_CLASS_*.hdf5"))
    if len(files) != 1:
        print(f"FAILED: CLASS multi-epoch model run ({label}): expected one CLASS transfer function file, found {len(files)}")
        return None
    print(f"SUCCESS: CLASS multi-epoch model run ({label})")
    return files[0]

def readTransferFunctions(fileName):
    # Read the wavenumbers and the dark matter transfer functions, keyed by their dataset names.
    with h5py.File(fileName,'r') as file:
        wavenumber        = file['wavenumber'][:]
        transferFunctions = {name: dataset[:] for name, dataset in file['darkMatter'].items()}
    return wavenumber, transferFunctions

# Run the model in which CLASS computes both epochs together.
pathParametersMulti = os.path.abspath("parameters/CLASSMultiEpoch.xml")
fileMulti           = runModel("Multi",pathParametersMulti,os.path.abspath("outputs/CLASSMultiEpochDynamicMulti"))

# Run a model in which CLASS computes only z=99: the same model, but normalized to σ₈, so that the CLASS transfer function is
# never requested at z=0.
parameters = ET.parse(pathParametersMulti)
root       = parameters.getroot()
normalizer = root.find("powerSpectrumNormalizer")
normalizer.set("value","sigma8")
for child in list(normalizer):
    normalizer.remove(child)
ET.SubElement(normalizer,"sigma_8").set("value","0.8")
root.find("outputFileName").set("value","testSuite/outputs/CLASSMultiEpochSingle.hdf5")
pathParametersSingle = os.path.abspath("outputs/CLASSMultiEpochSingle.xml")
parameters.write(pathParametersSingle)
fileSingle           = runModel("Single",pathParametersSingle,os.path.abspath("outputs/CLASSMultiEpochDynamicSingle"))

if fileMulti is not None and fileSingle is not None:
    wavenumberMulti , transferFunctionsMulti  = readTransferFunctions(fileMulti )
    wavenumberSingle, transferFunctionsSingle = readTransferFunctions(fileSingle)
    nameZ0  = "transferFunctionZ0.0000"
    nameZ99 = "transferFunctionZ99.0000"
    if sorted(transferFunctionsMulti.keys()) != sorted([nameZ0,nameZ99]):
        print(f"FAILED: multi-epoch CLASS file contains datasets {sorted(transferFunctionsMulti.keys())}, expected {sorted([nameZ0,nameZ99])}")
    elif nameZ99 not in transferFunctionsSingle:
        print(f"FAILED: single-epoch CLASS file contains datasets {sorted(transferFunctionsSingle.keys())}, expected {nameZ99}")
    else:
        # On large scales the transfer functions (which are not normalized) scale with the linear growth factor, so the z=0
        # transfer function must greatly exceed the z=99 one.
        ratio = transferFunctionsMulti[nameZ0][0]/transferFunctionsMulti[nameZ99][0]
        if ratio > ratioMinimum:
            print(f"SUCCESS: z=0 transfer function exceeds the z=99 transfer function on large scales (ratio {ratio:.3e})")
        else:
            print(f"FAILED: z=0 transfer function does not exceed the z=99 transfer function on large scales (ratio {ratio:.3e}; expected > {ratioMinimum})")
        # Compare the z=99 transfer functions over their common range of wavenumbers.
        wavenumberMaximum = min(wavenumberMulti[-1],wavenumberSingle[-1])
        select            = wavenumberSingle <= wavenumberMaximum
        transferMulti     = np.exp(np.interp(np.log(wavenumberSingle[select]),np.log(wavenumberMulti),np.log(transferFunctionsMulti[nameZ99])))
        difference        = np.max(np.abs(transferMulti/transferFunctionsSingle[nameZ99][select]-1.0))
        if difference < toleranceRelative:
            print(f"SUCCESS: z=99 transfer function from the multi-epoch CLASS run matches that from the single-epoch run (maximum relative difference {difference:.2e})")
        else:
            print(f"FAILED: z=99 transfer function from the multi-epoch CLASS run differs from that from the single-epoch run (maximum relative difference {difference:.2e}; tolerance {toleranceRelative:.1e})")

# Clean up the dynamic data paths.
for label in ("Multi","Single"):
    shutil.rmtree(os.path.abspath(f"outputs/CLASSMultiEpochDynamic{label}"),ignore_errors=True)
sys.exit(0)
