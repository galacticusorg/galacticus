#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Check that the AxionCAMB transfer function accounts for the curvature and the dark energy equation of state of the cosmology.
# Transfer functions are computed, using both AxionCAMB (with its fuzzy dark matter) and CLASS (with cold dark matter, as an
# independent reference), for a flat, cosmological constant cosmology; for a non-flat cosmology with the same matter density but
# less dark energy; and for dark energy with equation of state w=-0.8. On scales well above the fuzzy dark matter suppression
# scale (k <= 1/Mpc), the ratio of each transfer function to that of the flat, cosmological constant cosmology, as computed by
# AxionCAMB, must match that computed by CLASS: the median (over wavenumber) difference between the two must be less than a tenth
# of the median size of the effect. (Medians are used because AxionCAMB's tabulated transfer function has a small, localized
# defect around k=0.04/Mpc - its logarithmic slope jumps by about 0.1 over a few points, in every cosmology - which, falling at
# slightly different wavenumbers for each cosmology, gives differences from CLASS of a few times 10^-4 there; elsewhere the codes
# agree to about 10^-5.)
# Andrew Benson, Claude (19-November-2026)

subprocess.run("mkdir -p outputs",shell=True)
variants = {
    "flat"        : {},
    "curved"      : {"OmegaDarkEnergy": "0.60"},
    "darkEnergyW" : {"w0"             : "-0.8"},
}
transferFunctions = {}
for code in ("AxionCAMB","CLASS"):
    for label, changes in variants.items():
        tree       = ET.parse("parameters/powerSpectrumAxionCAMB.xml")
        parameters = tree.getroot()
        # Limit to large scales.
        task = parameters.find("task")
        task.find("wavenumberMinimum").set("value","1.0e-2")
        task.find("wavenumberMaximum").set("value","1.0e+0")
        if code == "CLASS":
            parameters.find("transferFunction"  ).set("value","CLASSCDM")
            darkMatterParticle = parameters.find("darkMatterParticle")
            for child in list(darkMatterParticle):
                darkMatterParticle.remove(child)
            darkMatterParticle.set("value","CDM")
        if "OmegaDarkEnergy" in changes:
            parameters.find("cosmologyParameters/OmegaDarkEnergy").set("value",changes["OmegaDarkEnergy"])
        if "w0" in changes:
            cosmologyFunctions = parameters.find("cosmologyFunctions")
            cosmologyFunctions.set("value","matterDarkEnergy")
            ET.SubElement(cosmologyFunctions,"darkEnergyEquationOfStateW0",{"value": changes["w0"]})
            ET.SubElement(cosmologyFunctions,"darkEnergyEquationOfStateW1",{"value": "0.0"        })
        name = f"transferFunction{code}_{label}"
        parameters.find("outputFileName").set("value",f"testSuite/outputs/{name}.hdf5")
        tree.write(f"outputs/{name}.xml")
        log    = open(f"outputs/{name}.log","w")
        status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/outputs/{name}.xml",stdout=log,stderr=log,shell=True)
        log.close()
        if status.returncode != 0 or subprocess.run(f"grep -q -i -e fatal -e aborted outputs/{name}.log",shell=True).returncode == 0:
            print(f"FAILED: {code} model '{label}' failed to run:")
            subprocess.run(f"cat outputs/{name}.log",shell=True)
            sys.exit(0)
        with h5py.File(f"outputs/{name}.hdf5","r") as model:
            transferFunctions[(code,label)] = model["Outputs/Output1/transferFunction"][:]
print("SUCCESS: models run")

for label in ("curved","darkEnergyW"):
    ratioAxionCAMB = transferFunctions[("AxionCAMB",label)]/transferFunctions[("AxionCAMB","flat")]
    ratioCLASS     = transferFunctions[("CLASS"    ,label)]/transferFunctions[("CLASS"    ,"flat")]
    effect         = np.median(np.abs(ratioCLASS-1.0))
    difference     = np.median(np.abs(ratioAxionCAMB-ratioCLASS))
    message        = f"transfer function ratio for the '{label}' cosmology: median difference between AxionCAMB and CLASS {difference:.3e}, median size of effect (CLASS) {effect:.3e}"
    if effect > 1.0e-4 and difference < 0.1*effect:
        print(f"SUCCESS: {message}")
    else:
        print(f"FAILED: {message}")
