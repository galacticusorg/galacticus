#!/usr/bin/env python3
import os
import glob
import stat
import shutil
import subprocess
import sys
import h5py
import numpy as np
import xml.etree.ElementTree as ET

# Check that a fuzzy dark matter transfer function can be read from a file (the fileFuzzyDarkMatter transfer function class)
# in a directory which is not writable, and that no lock file is left beside it. A transfer function file supplied by the user
# is only read, so no lock is needed, and the directory holding it (a shared dataset directory, say) may not be writable.
# (Previously, the fileFuzzyDarkMatter class always locked the file, which creates a ".lock" file beside it, and aborted if that
# could not be created.) The lock file check makes the test meaningful even when run with permissions that allow writing to the
# read-only directory (e.g. as root).
# Andrew Benson, Claude (05-December-2026)

subprocess.run("mkdir -p outputs",shell=True)
pathReadOnly = "outputs/transferFunctionFileReadOnly"
if os.path.exists(pathReadOnly):
    os.chmod(pathReadOnly,stat.S_IRWXU)
    shutil.rmtree(pathReadOnly)
os.makedirs(pathReadOnly)

# Tabulate a transfer function: that of Bardeen et al. (1986) for CDM, multiplied by the fuzzy dark matter suppression of Hu,
# Barkana & Gruzinov (2000), for a cosmology matching that of the parameter file.
massFuzzy22    = 1.0
hubble         = 0.702
omegaMatter    = 0.2725
wavenumberFile = np.logspace(-5.0,3.0,801)
q              = wavenumberFile/(omegaMatter*hubble**2)
transferCDM    = np.log(1.0+2.34*q)/(2.34*q)*(1.0+3.89*q+(16.1*q)**2+(5.46*q)**3+(6.71*q)**4)**(-0.25)
x              = 1.61*massFuzzy22**(1.0/18.0)*wavenumberFile/(9.0*massFuzzy22**0.5)
fileName       = os.path.join(pathReadOnly,"transferFunctionFuzzyDarkMatter.hdf5")
with h5py.File(fileName,"w") as fileTransfer:
    fileTransfer.attrs["fileFormat"] = np.int32(2)
    parameters = fileTransfer.create_group("parameters")
    parameters.attrs["HubbleConstant"        ] = 70.2
    parameters.attrs["OmegaMatter"           ] = omegaMatter
    parameters.attrs["OmegaDarkEnergy"       ] = 0.7275
    parameters.attrs["OmegaBaryon"           ] = 0.0455
    parameters.attrs["temperatureCMB"        ] = 2.72548
    parameters.attrs["fuzzyDMMass"           ] = massFuzzy22*1.0e-25 # Mass in keV.
    parameters.attrs["fuzzyDMDensityFraction"] = 1.0
    extrapolation = fileTransfer.create_group("extrapolation/wavenumber")
    extrapolation.attrs["low" ] = np.bytes_("extrapolate")
    extrapolation.attrs["high"] = np.bytes_("extrapolate")
    fileTransfer.create_dataset("wavenumber"                        ,data=wavenumberFile                )
    fileTransfer.create_dataset("darkMatter/transferFunctionZ0.0000",data=transferCDM/(1.0+x**8))

# Make a parameter file which reads this transfer function.
tree       = ET.parse("parameters/powerSpectrumFuzzyDarkMatterFile.xml")
parameters = tree.getroot()
parameters.find("transferFunction/fileName").set("value",f"testSuite/{fileName}")
parameters.find("outputFileName").set("value","testSuite/outputs/transferFunctionFileReadOnly.hdf5")
tree.write("outputs/transferFunctionFileReadOnly.xml")

# Make the directory read-only, and run the model.
os.chmod(pathReadOnly,stat.S_IRUSR|stat.S_IXUSR|stat.S_IRGRP|stat.S_IXGRP|stat.S_IROTH|stat.S_IXOTH)
log = open("outputs/transferFunctionFileReadOnly.log","w")
run = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/transferFunctionFileReadOnly.xml",stdout=log,stderr=log,shell=True)
log.close()
os.chmod(pathReadOnly,stat.S_IRWXU)
filesLock = glob.glob(os.path.join(pathReadOnly,"*.lock"))
if run.returncode != 0 or subprocess.run("grep -q -i -e fatal -e aborted outputs/transferFunctionFileReadOnly.log",shell=True).returncode == 0:
    print("FAILED: model reading a fuzzy dark matter transfer function from a read-only directory failed to run:")
    subprocess.run("cat outputs/transferFunctionFileReadOnly.log",shell=True)
elif len(filesLock) > 0:
    print(f"FAILED: reading a fuzzy dark matter transfer function file left lock files: {filesLock}")
else:
    with h5py.File("outputs/transferFunctionFileReadOnly.hdf5","r") as galacticus:
        sigma = galacticus["Outputs/Output1/sigma"][:]
    if np.all(np.isfinite(sigma)) and np.all(sigma > 0.0):
        print("SUCCESS: fuzzy dark matter transfer function read from a read-only directory, with no lock file left")
    else:
        print("FAILED: model reading a fuzzy dark matter transfer function from a read-only directory gave invalid sigma(M)")
shutil.rmtree(pathReadOnly)
