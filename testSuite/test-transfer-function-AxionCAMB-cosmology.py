#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Check that the AxionCAMB transfer function accounts for the curvature and the dark energy equation of state of the cosmology.
# The AxionCAMB power spectrum model is run three times: for its flat, cosmological constant cosmology; for a non-flat cosmology
# with the same matter density but less dark energy; and with dark energy of equation of state w=-0.8. The shape of the transfer
# function (its ratio to that of the first cosmology, normalized at the largest scale - an overall normalization is removed when
# the power spectrum is normalized) must differ for the latter two. Shapes are compared where the transfer function exceeds 10^-3
# of its large-scale value, since beyond the axion cutoff it oscillates at tiny amplitudes, where fractional differences are large
# but meaningless.
# Andrew Benson, Claude (19-November-2026)

subprocess.run("mkdir -p outputs",shell=True)
variants = {
    "flat"        : {},
    "curved"      : {"OmegaDarkEnergy": "0.60"},
    "darkEnergyW" : {"w0"             : "-0.8"},
}
transferFunctions = {}
for label, changes in variants.items():
    tree       = ET.parse("parameters/powerSpectrumAxionCAMB.xml")
    parameters = tree.getroot()
    if "OmegaDarkEnergy" in changes:
        parameters.find("cosmologyParameters/OmegaDarkEnergy").set("value",changes["OmegaDarkEnergy"])
    if "w0" in changes:
        cosmologyFunctions = parameters.find("cosmologyFunctions")
        cosmologyFunctions.set("value","matterDarkEnergy")
        ET.SubElement(cosmologyFunctions,"darkEnergyEquationOfStateW0",{"value": changes["w0"]})
        ET.SubElement(cosmologyFunctions,"darkEnergyEquationOfStateW1",{"value": "0.0"        })
    parameters.find("outputFileName").set("value",f"testSuite/outputs/transferFunctionAxionCAMB_{label}.hdf5")
    tree.write(f"outputs/transferFunctionAxionCAMB_{label}.xml")
    log    = open(f"outputs/transferFunctionAxionCAMB_{label}.log","w")
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/outputs/transferFunctionAxionCAMB_{label}.xml",stdout=log,stderr=log,shell=True)
    log.close()
    if status.returncode != 0 or subprocess.run(f"grep -q -i -e fatal -e aborted outputs/transferFunctionAxionCAMB_{label}.log",shell=True).returncode == 0:
        print(f"FAILED: model '{label}' failed to run:")
        subprocess.run(f"cat outputs/transferFunctionAxionCAMB_{label}.log",shell=True)
        sys.exit(0)
    with h5py.File(f"outputs/transferFunctionAxionCAMB_{label}.hdf5","r") as model:
        transferFunctions[label] = model["Outputs/Output1/transferFunction"][:]
print("SUCCESS: models run")

significant = transferFunctions["flat"] > 1.0e-3*transferFunctions["flat"][0]
for label in ("curved","darkEnergyW"):
    ratio      = transferFunctions[label][significant]/transferFunctions["flat"][significant]
    difference = np.max(np.abs(ratio/ratio[0]-1.0))
    if difference > 1.0e-4:
        print(f"SUCCESS: shape of the transfer function for the '{label}' cosmology differs from that for the flat, cosmological constant cosmology (maximum fractional difference {difference:.3e})")
    else:
        print(f"FAILED: shape of the transfer function for the '{label}' cosmology is the same as that for the flat, cosmological constant cosmology (maximum fractional difference {difference:.3e})")
