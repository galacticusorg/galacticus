#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Check that radii specified as "satelliteBoundMassFraction" resolve to the same radius in every node property extractor which
# accepts them. Such a radius is found by matching the bound mass of the satellite to the mass enclosed by its dark matter
# profile; when the cosmology includes baryons, only the fraction (Omega_M-Omega_b)/Omega_M of the bound mass is dark matter. The
# model of test-massProfileSatelliteBoundMass.py is run with a cosmology including baryons, and with several extractors given the
# same radius specifier, each also outputting its radii. Each must give the same radii as the massProfile extractor, and the mass
# enclosed by those radii (as given by massProfile) must be the dark matter fraction of the bound mass (as evolution is dark matter
# only, all enclosed mass is dark matter).
# Andrew Benson, Claude (19-November-2026)

subprocess.run("mkdir -p outputs",shell=True)
ET.register_namespace("xi","http://www.w3.org/2001/XInclude")
tree       = ET.parse("parameters/massProfileSatelliteBoundMass.xml")
parameters = tree.getroot()
# Switch to a cosmology which includes baryons.
for element in parameters:
    if element.tag.endswith("include") and "cosmologyDarkMatterOnly" in element.get("href"):
        element.set("href",element.get("href").replace("cosmologyDarkMatterOnly","cosmology"))
parameters.find("outputFileName").set("value","testSuite/outputs/satelliteBoundMassFractionRadii.hdf5")
# Add extractors, all using the same radius specifier.
extractors = parameters.find("nodePropertyExtractor")
specifier  = "satelliteBoundMassFraction{1.0e0}:all:all:1.0"
specifiers = {
    "rotationCurve"    : specifier,
    "densityProfile"   : specifier,
    "densityDMOProfile": "satelliteBoundMassFraction{1.0e0}:darkMatterOnly:dark:1.0",
    "projectedMass"    : specifier,
    "projectedDensity" : specifier,
    # The velocity dispersion extractor requires also a direction. Its kinematics can not be computed for the composite mass
    # distribution of all components, so the dark halo is used (the radius is resolved from the dark matter mass distribution
    # whatever the component).
    "velocityDispersion": "satelliteBoundMassFraction{1.0e0}:darkHalo:dark:radial:1.0"
}
for name, value in specifiers.items():
    extractor = ET.SubElement(extractors,"nodePropertyExtractor",{"value": name})
    ET.SubElement(extractor,"includeRadii"    ,{"value": "true"})
    ET.SubElement(extractor,"radiusSpecifiers",{"value": value })
tree.write("outputs/satelliteBoundMassFractionRadii.xml")

# Run the model.
log    = open("outputs/test-satellite-bound-mass-fraction-radii.log","w")
status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/satelliteBoundMassFractionRadii.xml",stdout=log,stderr=log,shell=True)
log.close()
if status.returncode != 0 or subprocess.run("grep -q -i -e fatal -e aborted outputs/test-satellite-bound-mass-fraction-radii.log",shell=True).returncode == 0:
    print("FAILED: model run:")
    subprocess.run("cat outputs/test-satellite-bound-mass-fraction-radii.log",shell=True)
    sys.exit(0)
print("SUCCESS: model run")

# Compare radii. Radii of 1.0e10 (`radiusLarge` in Galacticus) correspond to cases where the mass shell is unbound and has moved to
# infinity - these are ignored.
with h5py.File("outputs/satelliteBoundMassFractionRadii.hdf5","r") as model:
    nodes     = model["Outputs/Output1/nodeData"]
    reference = np.squeeze(nodes["massProfileRadius"][:])
    finite    = (reference > 0.0) & (reference < 1.0e10)
    if np.count_nonzero(finite) == 0:
        print("FAILED: no satellites with finite radii")
        sys.exit(0)
    # Check that the enclosed mass is the dark matter fraction of the bound mass.
    cosmology          = ET.parse("../parameters/reference/cosmology.xml").getroot().find("cosmologyParameters")
    OmegaMatter        = float(cosmology.find("OmegaMatter").get("value"))
    OmegaBaryon        = float(cosmology.find("OmegaBaryon").get("value"))
    fractionDarkMatter = (OmegaMatter-OmegaBaryon)/OmegaMatter
    ratio              = np.squeeze(nodes["massProfile"][:])[finite]/(fractionDarkMatter*nodes["satelliteBoundMass"][:][finite])
    if np.all(np.abs(ratio-1.0) < 1.0e-4):
        print(f"SUCCESS: mass enclosed by the radii is the dark matter fraction of the bound mass for {np.count_nonzero(finite)} satellites")
    else:
        print(f"FAILED: mass enclosed by the radii differs from the dark matter fraction of the bound mass for {np.count_nonzero(np.abs(ratio-1.0) >= 1.0e-4)} of {np.count_nonzero(finite)} satellites (maximum fractional difference {np.max(np.abs(ratio-1.0)):.3e})")
    for name in ("rotationCurve","densityProfile","densityDMOProfile","projectedMass","projectedDensity","velocityDispersion"):
        radii      = np.squeeze(nodes[name+"Radius"][:])
        difference = np.abs(radii[finite]/reference[finite]-1.0)
        if np.all(difference < 1.0e-6):
            print(f"SUCCESS: {name} radii match massProfile radii for {np.count_nonzero(finite)} satellites")
        else:
            print(f"FAILED: {name} radii differ from massProfile radii for {np.count_nonzero(difference >= 1.0e-6)} of {np.count_nonzero(finite)} satellites (maximum fractional difference {np.max(difference):.3e})")
