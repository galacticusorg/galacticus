#!/usr/bin/env python3
"""Check the two stellar half-mass radius extractors against independent calculations.

`radiusHalfMassStellar` is the radius of the sphere enclosing half of the stellar mass, while `radiusEffectiveStellar` is the
radius of the cylinder (the projected radius of the face-on galaxy) enclosing half of it. Analyses comparing with observed
sizes, which are projected (e.g. `galaxySizesSDSS`, `localGroupMassSizeRelation`), need the latter.

This script runs a small model in which galaxies have a razor-thin exponential disk and a Hernquist spheroid. For each galaxy it
finds both radii from the disk and spheroid masses and scale radii, and checks the extracted values against them. The mass of the
spheroid within a cylinder is found by integrating its density directly.

Andrew Benson, Claude
"""
import os
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

TOLERANCE = 1.0e-4  # Relative; the model finds radii with a relative tolerance of 1e-6.

# This script runs with the working directory set to testSuite/, while models are run from the repository root.
pathOutputs = os.path.abspath("outputs/stellarHalfMassRadii")
os.makedirs(pathOutputs, exist_ok=True)

# Build the parameter file: quickTest.xml, with more massive trees (to form spheroids), and a single output at z=0.
tree = ET.parse("../parameters/quickTest.xml")
root = tree.getroot()
for name in ("outputFileName", "outputTimes", "nodePropertyExtractor"):
    for element in root.findall(name):
        root.remove(element)
massesTree = root.find("mergerTreeBuildMasses")
massesTree.find("massTreeMinimum").set("value", "3.0e11")
massesTree.find("massTreeMaximum").set("value", "3.0e13")
massesTree.find("treesPerDecade" ).set("value", "6"     )
ET.SubElement(ET.SubElement(root, "outputTimes", value="list"), "redshifts", value="0.0")
extractors = ET.SubElement(root, "nodePropertyExtractor", value="multi")
for name in ("radiusHalfMassStellar", "radiusEffectiveStellar"):
    ET.SubElement(extractors, "nodePropertyExtractor", value=name)
fileModel = os.path.join(pathOutputs, "model.hdf5")
ET.SubElement(root, "outputFileName", value=fileModel)
fileParameters = os.path.join(pathOutputs, "stellarHalfMassRadii.xml")
tree.write(fileParameters)

status = subprocess.run(["./Galacticus.exe", fileParameters], cwd="..", capture_output=True)
log = status.stdout.decode()+status.stderr.decode()
with open(os.path.join(pathOutputs, "model.log"), "w") as fileLog:
    fileLog.write(log)
if status.returncode != 0:
    print("FAILED: model run failed (log in testSuite/outputs/stellarHalfMassRadii/model.log):")
    print(log[-1500:])
    sys.exit(0)

# Masses enclosed by spheres and cylinders, for unit mass and unit scale radius.
def massSphereDisk(x):
    # A razor-thin disk: the sphere encloses the same mass as the cylinder.
    return 1.0-(1.0+x)*np.exp(-x)

def massCylinderDisk(x):
    return 1.0-(1.0+x)*np.exp(-x)

def massSphereSpheroid(x):
    return x**2/(1.0+x)**2

def densitySpheroid(r):
    return 1.0/(2.0*np.pi*r*(1.0+r)**3)

def massCylinderSpheroid(x):
    # The sphere of radius x, plus the parts of the shells beyond it that lie within the cylinder. Shells of radius r > x are
    # integrated over u = x/r, from 0 to 1.
    if x <= 0.0:
        return 0.0
    def integrand(u):
        if u <= 0.0:
            return 0.0
        r = x/u
        return 4.0*np.pi*r**2*densitySpheroid(r)*(1.0-np.sqrt(1.0-u**2))*x/u**2
    massOutside = quad(integrand, 0.0, 1.0, limit=200, epsabs=1.0e-13, epsrel=1.0e-10)[0]
    return massSphereSpheroid(x)+massOutside

def radiusHalfMass(massDisk, radiusDisk, massSpheroid, radiusSpheroid, massDiskFunction, massSpheroidFunction):
    def massEnclosedExcess(r):
        mass = 0.0
        if massDisk     > 0.0:
            mass += massDisk    *massDiskFunction    (r/radiusDisk    )
        if massSpheroid > 0.0:
            mass += massSpheroid*massSpheroidFunction(r/radiusSpheroid)
        return mass-0.5*(massDisk+massSpheroid)
    radiusScale = max(radiusDisk if massDisk > 0.0 else 0.0, radiusSpheroid if massSpheroid > 0.0 else 0.0)
    return brentq(massEnclosedExcess, 1.0e-6*radiusScale, 1.0e3*radiusScale, xtol=1.0e-12*radiusScale, rtol=1.0e-10)

with h5py.File(fileModel, "r") as model:
    nodes = model["Outputs/Output1/nodeData"]
    massDisk           = nodes["diskMassStellar"       ][:]
    massSpheroid       = nodes["spheroidMassStellar"   ][:]
    radiusDisk         = nodes["diskRadius"            ][:]
    radiusSpheroid     = nodes["spheroidRadius"        ][:]
    radiusSphere       = nodes["radiusHalfMassStellar" ][:]
    radiusCylinder     = nodes["radiusEffectiveStellar"][:]

selected = np.where(massDisk+massSpheroid > 0.0)[0]
countSpheroidOnly = np.count_nonzero((massDisk[selected] == 0.0) & (massSpheroid[selected] > 0.0))
countMixed        = np.count_nonzero((massDisk[selected] >  0.0) & (massSpheroid[selected] > 0.0))
if countSpheroidOnly == 0 or countMixed == 0:
    print(f"FAILED: the model must contain both spheroid-only and disk+spheroid galaxies (found {countSpheroidOnly} and {countMixed})")
    sys.exit(0)

for label, radiusExtracted, functionDisk, functionSpheroid in (
        ("radiusHalfMassStellar (sphere)"   , radiusSphere  , massSphereDisk  , massSphereSpheroid  ),
        ("radiusEffectiveStellar (cylinder)", radiusCylinder, massCylinderDisk, massCylinderSpheroid),
):
    errorMaximum = 0.0
    for i in selected:
        radiusExpected = radiusHalfMass(massDisk[i], radiusDisk[i], massSpheroid[i], radiusSpheroid[i], functionDisk, functionSpheroid)
        errorMaximum   = max(errorMaximum, abs(radiusExtracted[i]/radiusExpected-1.0))
    if errorMaximum < TOLERANCE:
        print(f"SUCCESS: {label} agrees with the independent calculation for {len(selected)} galaxies (maximum relative error {errorMaximum:.1e})")
    else:
        print(f"FAILED: {label} differs from the independent calculation by up to {errorMaximum:.3g} (relative)")

# For a spheroid-only galaxy, the ratio of the radii is that of a Hernquist profile: R_e/r_½ = 1.8153/(1+√2).
spheroidOnly  = selected[(massDisk[selected] == 0.0) & (massSpheroid[selected] > 0.0)]
ratioExpected = brentq(lambda x: massCylinderSpheroid(x)-0.5, 0.1, 10.0, xtol=1.0e-12, rtol=1.0e-10)/(1.0+np.sqrt(2.0))
ratio         = radiusCylinder[spheroidOnly]/radiusSphere[spheroidOnly]
if np.all(np.abs(ratio/ratioExpected-1.0) < TOLERANCE):
    print(f"SUCCESS: for {len(spheroidOnly)} spheroid-only galaxies the projected radius is {ratioExpected:.4f} times the spherical one")
else:
    print(f"FAILED: for spheroid-only galaxies the ratio of projected to spherical radii ranges over {ratio.min():.4f}-{ratio.max():.4f} (expected {ratioExpected:.4f})")
sys.exit(0)
