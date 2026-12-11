#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Check that the AxionCAMB and CAMB transfer functions account for the curvature and the dark energy equation of state of the
# cosmology. Transfer functions are computed, using AxionCAMB (with its fuzzy dark matter), CAMB (with cold dark matter), and CLASS
# (with cold dark matter, as an independent reference), for a flat, cosmological constant cosmology; for a non-flat cosmology with
# the same matter density but less dark energy; and for dark energy with equation of state w=-0.8. On scales well above the fuzzy
# dark matter suppression scale (k <= 1/Mpc), the ratio of each transfer function to that of the flat, cosmological constant
# cosmology, as computed by AxionCAMB or CAMB, must match that computed by CLASS: the median (over wavenumber) difference between
# the two must be less than a tenth of the median size of the effect. (Medians are used because AxionCAMB's tabulated transfer function has a small, localized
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
for code in ("AxionCAMB","CAMB","CLASS"):
    for label, changes in variants.items():
        tree       = ET.parse("parameters/powerSpectrumAxionCAMB.xml")
        parameters = tree.getroot()
        # Limit to large scales.
        task = parameters.find("task")
        task.find("wavenumberMinimum").set("value","1.0e-2")
        task.find("wavenumberMaximum").set("value","1.0e+0")
        # Set the sampling of the transfer functions. Each is tabulated to wavenumbers far beyond those tested here, so the
        # sampling sets the cost of the test: 100 points per e-fold of wavenumber (as in powerSpectrumAxionCAMB.xml) takes more than six hours on
        # a CI runner. Each tabulation is also normalized to unity at its smallest wavenumber, and for w≠-1 the transfer function
        # still varies slightly near the horizon scale, so the effect of w depends at the 10^-3 level on where the tabulation starts.
        # With 20 points per e-fold AxionCAMB and CAMB start at 5×10^-5/Mpc, as for 100 per e-fold, and agree with CLASS (which starts
        # at about 7×10^-6/Mpc with its default sampling) to 1-2×10^-5 (with 10 per e-fold, interpolation between the coarser points
        # leaves CAMB only 1.4 times below the limit for the curved cosmology); with their default sampling they start at
        # about 10^-4/Mpc, and differ from CLASS by 1.2×10^-3, more than a tenth of the effect.
        transferFunction = parameters.find("transferFunction")
        for child in list(transferFunction):
            transferFunction.remove(child)
        if code == "AxionCAMB":
            ET.SubElement(transferFunction,"countPerLogInterval"    ,{"value": "20"})
        if code == "CAMB":
            transferFunction.set("value","CAMB")
            ET.SubElement(transferFunction,"cambCountPerLogInterval",{"value": "20"})
        if code == "CLASS":
            transferFunction.set("value","CLASSCDM")
        if code in ("CAMB","CLASS"):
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

for code in ("AxionCAMB","CAMB"):
    for label in ("curved","darkEnergyW"):
        ratio      = transferFunctions[(code   ,label)]/transferFunctions[(code   ,"flat")]
        ratioCLASS = transferFunctions[("CLASS",label)]/transferFunctions[("CLASS","flat")]
        effect     = np.median(np.abs(ratioCLASS-1.0))
        difference = np.median(np.abs(ratio-ratioCLASS))
        message    = f"transfer function ratio for the '{label}' cosmology: median difference between {code} and CLASS {difference:.3e}, median size of effect (CLASS) {effect:.3e}"
        if effect > 1.0e-4 and difference < 0.1*effect:
            print(f"SUCCESS: {message}")
        else:
            print(f"FAILED: {message}")
