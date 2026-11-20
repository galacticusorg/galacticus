#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Check that the halo mass function task can be run for very massive halos when the mass accretion history is that of Wechsler et
# al. (2002). That model finds a formation time for each halo from the time of collapse of a perturbation of a characteristic
# (smaller) mass. In a cosmological constant universe the linear growth factor is bounded, so for the most massive halos this
# perturbation never collapses. The time of collapse must then be reported as out of range (and the accretion rate given as
# indeterminate), rather than being sought at ever later times until the calculation fails (as it did with a floating point
# exception).
# Andrew Benson, Claude (20-November-2026)

subprocess.run("mkdir -p outputs",shell=True)
tree       = ET.parse("../parameters/quickTest.haloMassFunction.xml")
parameters = tree.getroot()
task       = parameters.find("task")
for child in list(task):
    task.remove(child)
task.set("value","haloMassFunction")
for name, value in (("massHaloMinimum","1.0e10"),("massHaloMaximum","1.0e16"),("pointsPerDecade","4")):
    ET.SubElement(task,name,{"value": value})
outputFileName = parameters.find("outputFileName")
if outputFileName is None:
    outputFileName = ET.SubElement(parameters,"outputFileName")
outputFileName.set("value","testSuite/outputs/haloMassFunctionMassiveHalos.hdf5")
tree.write("outputs/haloMassFunctionMassiveHalos.xml")
log    = open("outputs/haloMassFunctionMassiveHalos.log","w")
status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/haloMassFunctionMassiveHalos.xml",stdout=log,stderr=log,shell=True)
log.close()
if status.returncode != 0 or subprocess.run("grep -q -i -e fatal -e aborted -e \"floating point exception\" -e \"floating-point exception\" outputs/haloMassFunctionMassiveHalos.log",shell=True).returncode == 0:
    print("FAILED: model run:")
    subprocess.run("cat outputs/haloMassFunctionMassiveHalos.log",shell=True)
    sys.exit(0)
print("SUCCESS: model run")

# Halos up to 10^15 Msun form in the past, so must have positive, finite mass accretion rates.
failed = False
with h5py.File("outputs/haloMassFunctionMassiveHalos.hdf5","r") as model:
    for outputName, output in model["Outputs"].items():
        mass              = output["haloMass"             ][:]
        massAccretionRate = output["haloMassAccretionRate"][:]
        formed            = mass <= 1.0e15
        if not np.all(np.isfinite(massAccretionRate[formed]) & (massAccretionRate[formed] > 0.0)):
            print(f"FAILED: {outputName}: mass accretion rates of halos of mass up to 10^15 Msun are not all positive and finite")
            failed = True
        # The most massive halo (10^16 Msun) never forms, so its accretion rate must be the "indeterminate" value (-huge).
        if not massAccretionRate[np.argmax(mass)] < -1.0e300:
            print(f"FAILED: {outputName}: mass accretion rate of the 10^16 Msun halo is not indeterminate ({massAccretionRate[np.argmax(mass)]})")
            failed = True
if not failed:
    print("SUCCESS: mass accretion rates of halos of mass up to 10^15 Msun are positive and finite, and that of a 10^16 Msun halo (which never forms) is indeterminate")
