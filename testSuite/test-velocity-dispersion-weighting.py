#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Check that the luminosity weighting given with a direction in the velocityDispersion property extractor
# (e.g. "lineOfSight{band}") is applied. Previously the tracer density used the weighting of the radius definition instead, so
# "lineOfSight{band}" gave the mass-weighted dispersion.
#
# The test relies on the line-of-sight Jeans integrals being linear in the tracer density, at fixed total potential. At a
# common radius, for a tracer made of disk and spheroid, the dispersion weighted by w_c is therefore
#   σ_w² = Σ_c w_c I_c σ_c² / Σ_c w_c I_c ,
# where I_c is the projected mass-weighted integral of component c, and σ_c its own dispersion. The disk fraction,
# f = I_d/(I_d+I_s), follows from the mass-weighted dispersion, σ_m² = f σ_d² + (1-f) σ_s². With w_c = L_c/M_c, the
# luminosity-weighted dispersion can be predicted from the model's own mass-weighted, disk and spheroid dispersions, and from
# the components' luminosity-to-mass ratios. Without the fix, the luminosity-weighted dispersion equals the mass-weighted one
# and misses the prediction by 2e-4 to 2e-2.
# Andrew Benson, Claude (16-December-2026)

band              = "Buser_V:observed:z0.0000"
radius            = "1.0e-4" # Mpc; any radius common to all four specifiers works.
toleranceRelative = 1.0e-5

# Construct the parameter file.
subprocess.run("mkdir -p outputs",shell=True)
ET.register_namespace("xi","http://www.w3.org/2001/XInclude")
tree       = ET.parse("parameters/checkpointingNoCheckpoints.xml")
parameters = tree.getroot()
parameters.find("outputFileName").set("value","testSuite/outputs/velocityDispersionWeighting.hdf5")
specifiers = [
    f"radius:all:stellar:lineOfSight:{radius}"         ,
    f"radius:all:stellar:lineOfSight{{{band}}}:{radius}",
    f"radius:disk:stellar:lineOfSight:{radius}"        ,
    f"radius:spheroid:stellar:lineOfSight:{radius}"
]
found = False
for extractor in parameters.iter("nodePropertyExtractor"):
    if extractor.get("value") == "velocityDispersion":
        extractor.find("radiusSpecifiers").set("value"," ".join(specifiers))
        ET.SubElement(extractor,"toleranceRelative"        ,{"value": "1.0e-6"})
        ET.SubElement(extractor,"integrationFailureIsFatal",{"value": "false" })
        found = True
if not found:
    print("FAILED: no velocityDispersion property extractor found in the parameter file")
    sys.exit(0)
tree.write("outputs/velocityDispersionWeighting.xml")

# Run the model.
log    = open("outputs/velocityDispersionWeighting.log","w")
status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/velocityDispersionWeighting.xml",stdout=log,stderr=log,shell=True)
log.close()
if status.returncode != 0 or subprocess.run("grep -q -i -e fatal -e aborted outputs/velocityDispersionWeighting.log",shell=True).returncode == 0:
    print("FAILED: model run:")
    subprocess.run("cat outputs/velocityDispersionWeighting.log",shell=True)
    sys.exit(0)
print("SUCCESS: model run")

# Read the dispersions and the component masses and luminosities.
with h5py.File("outputs/velocityDispersionWeighting.hdf5","r") as model:
    nodes              = model["Outputs/Output1/nodeData"]
    dispersion         = nodes["velocityDispersion"                       ][:]
    massDisk           = nodes["diskMassStellar"                          ][:]
    massSpheroid       = nodes["spheroidMassStellar"                      ][:]
    luminosityDisk     = nodes["diskLuminositiesStellar:"    +band][:]
    luminositySpheroid = nodes["spheroidLuminositiesStellar:"+band][:]

# Select galaxies with significant disk and spheroid, and for which all dispersions were computed.
massStellar = massDisk+massSpheroid
selected    = (massDisk > 0.05*massStellar) & (massSpheroid > 0.05*massStellar) & (massStellar > 1.0e6) & np.all(dispersion > 0.0,axis=1)
if np.count_nonzero(selected) == 0:
    print("FAILED: no galaxies with both disk and spheroid were found to test")
    sys.exit(0)

# Compare the luminosity-weighted dispersion with its prediction.
failed = False
for i in np.nonzero(selected)[0]:
    dispersionMass, dispersionLuminosity, dispersionDisk, dispersionSpheroid = dispersion[i]
    fractionDisk          = (dispersionMass**2-dispersionSpheroid**2)/(dispersionDisk**2-dispersionSpheroid**2)
    weightDisk            = luminosityDisk    [i]/massDisk    [i]
    weightSpheroid        = luminositySpheroid[i]/massSpheroid[i]
    fractionDiskWeighted  = weightDisk*fractionDisk/(weightDisk*fractionDisk+weightSpheroid*(1.0-fractionDisk))
    dispersionPredicted   = np.sqrt(fractionDiskWeighted*dispersionDisk**2+(1.0-fractionDiskWeighted)*dispersionSpheroid**2)
    errorRelative         = dispersionLuminosity/dispersionPredicted-1.0
    status                = "ok" if abs(errorRelative) < toleranceRelative else "error"
    print(f"   node {i:4d}: σ_mass = {dispersionMass:10.6f}, σ_luminosity = {dispersionLuminosity:10.6f}, predicted = {dispersionPredicted:10.6f} ({errorRelative:+10.3e}) [{status}]")
    if abs(errorRelative) >= toleranceRelative:
        failed = True
if failed:
    print("FAILED: luminosity-weighted velocity dispersion does not match the light-weighted combination of disk and spheroid")
else:
    print("SUCCESS: luminosity-weighted velocity dispersion matches the light-weighted combination of disk and spheroid")
