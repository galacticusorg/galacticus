#!/usr/bin/env python3
"""Check the line-of-sight velocity dispersion averaged interior to a radius for a disk tracer.

The ``lineOfSightInteriorAverage`` direction of the ``velocityDispersion`` property extractor returns

    σ̄²(R) = ∫₀^{r_o} Ω(r) r² ρ(r) σ²(r) dr / ∫₀^{r_o} Ω(r) r² ρ(r) dr,

where Ω(r) is the solid angle of a spherical shell of radius r lying inside a cylinder of radius R, ρ(r) is the
spherically-averaged density of the tracer, and ρσ² is given by the spherical, isotropic Jeans equation,

    ρ(r) σ²(r) = ∫_r^{r_o} G M(<r′) ρ(r′) / r′² dr′,

with M(<r) the total enclosed mass, and r_o ten times the larger of R and the scale radius on which R is based (as for
the line-of-sight velocity dispersion at a point). Before December 2026 the integrands used the density on the polar axis
(rather than the spherical average), and the Jeans solution for the unweighted tracer, so that for a disk tracer the
result was dominated by the density within a few scale heights of the center.

Here the tracer is the stellar disk, whose spherically-averaged density (in the thin-disk approximation used by
Galacticus) is ρ(r) = Σ₀ exp(-r/R_d)/2r. The total enclosed mass is taken from the ``massProfile`` property extractor on a
fine grid of radii. The expected dispersion is computed here by direct numerical integration of the expressions above
(not using the integration by parts applied in Galacticus).

Andrew Benson, Claude
"""
import math
import os
import subprocess
import sys
import xml.etree.ElementTree as ET

import h5py
import numpy as np

# Gravitational constant in units of Mpc (km/s)² M☉⁻¹.
GRAVITATIONAL_CONSTANT = 4.30091727e-9
# Radii (in units of the disk scale length) at which the interior average is tested.
RADII_TEST             = (1.0, 3.0)
# Multiplier giving the outer radius of the integrals, matching that used by the property extractor.
RADIUS_OUTER_FACTOR    = 10.0
# Grid of radii (in units of the disk scale length) at which the total enclosed mass is output.
RADII_MASS             = np.logspace(-4.0, math.log10(1.01*RADIUS_OUTER_FACTOR*max(RADII_TEST)), 141)
# Minimum stellar disk mass for a galaxy to be tested.
MASS_DISK_MINIMUM      = 1.0e8
# Maximum permitted fractional error in the dispersion.
TOLERANCE              = 1.0e-2

# Build the parameter file from the quick test model, adding the required property extractors.
os.makedirs("outputs", exist_ok=True)
tree       = ET.parse("../parameters/quickTest.xml")
parameters = tree.getroot()
for element in parameters.findall("outputFileName")+parameters.findall("nodePropertyExtractor"):
    parameters.remove(element)
ET.SubElement(parameters, "outputFileName", value="testSuite/outputs/velocityDispersionInteriorAverage.hdf5")
# Build more trees, of masses which host substantial stellar disks.
masses = parameters.find("mergerTreeBuildMasses")
masses.find("massTreeMinimum").set("value", "1.0e11")
masses.find("treesPerDecade" ).set("value", "4"     )
extractor           = ET.SubElement(parameters, "nodePropertyExtractor", value="multi")
ET.SubElement(extractor, "nodePropertyExtractor", value="nodeIndices")
velocityDispersion  = ET.SubElement(extractor, "nodePropertyExtractor", value="velocityDispersion")
ET.SubElement(velocityDispersion, "radiusSpecifiers", value=" ".join(f"diskRadius:disk:stellar:lineOfSightInteriorAverage:{x}" for x in RADII_TEST))
ET.SubElement(velocityDispersion, "includeRadii"    , value="true")
massProfileDisk     = ET.SubElement(extractor, "nodePropertyExtractor", value="massProfile")
ET.SubElement(massProfileDisk   , "radiusSpecifiers", value=" ".join(f"diskRadius:all:all:{x:.8e}" for x in RADII_MASS)+" diskRadius:disk:stellar:1.0")
ET.SubElement(massProfileDisk   , "includeRadii"    , value="true")
tree.write("outputs/velocityDispersionInteriorAverage.xml")

with open("outputs/velocityDispersionInteriorAverage.log", "w") as log:
    status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/velocityDispersionInteriorAverage.xml", stdout=log, stderr=log, shell=True)
fileNameOutput = "outputs/velocityDispersionInteriorAverage.hdf5"
if status.returncode != 0 or not os.path.exists(fileNameOutput):
    print("FAILED: model run failed")
    sys.exit(0)

with h5py.File(fileNameOutput, "r") as model:
    nodes              = model["Outputs/Output1/nodeData"]
    isIsolated         = nodes["nodeIsIsolated"           ][:] == 1
    dispersion         = nodes["velocityDispersion"       ][:][isIsolated]
    radiusDispersion   = nodes["velocityDispersionRadius" ][:][isIsolated]
    massProfile        = nodes["massProfile"              ][:][isIsolated]
    radiusMassProfile  = nodes["massProfileRadius"        ][:][isIsolated]


def solidAngleInCylinder(r, radiusCylinder):
    """Solid angle of the spherical shell of radius r lying inside a cylinder of the given radius."""
    inside = r <= radiusCylinder
    return np.where(inside, 4.0*np.pi, 4.0*np.pi*(1.0-np.sqrt(np.clip(1.0-(radiusCylinder/r)**2, 0.0, None))))


countTested = 0
countFailed = 0
for i in range(len(dispersion)):
    # The disk scale length is the radius of the first specifier divided by its multiplier.
    radiusDisk = radiusDispersion[i, 0]/RADII_TEST[0]
    # Mass of the stellar disk, from the mass within one scale length, M(<R_d) = M_d (1-2/e).
    massDisk   = massProfile[i, -1]/(1.0-2.0/math.e)
    if radiusDisk <= 0.0 or massDisk < MASS_DISK_MINIMUM:
        continue
    countTested     += 1
    densitySurfaceCentral = massDisk/(2.0*np.pi*radiusDisk**2)
    radiiTotal            = radiusMassProfile[i, :-1]
    massTotal             = massProfile      [i, :-1]
    for j, multiplier in enumerate(RADII_TEST):
        radiusCylinder = multiplier*radiusDisk
        radiusOuter    = RADIUS_OUTER_FACTOR*max(radiusCylinder, radiusDisk)
        r              = np.logspace(math.log10(radiiTotal[0]), math.log10(radiusOuter), 20001)
        density        = 0.5*densitySurfaceCentral*np.exp(-r/radiusDisk)/r
        mass           = np.exp(np.interp(np.log(r), np.log(radiiTotal), np.log(massTotal)))
        # ρσ² from the Jeans equation, integrated inward from the outer radius.
        integrandJeans = GRAVITATIONAL_CONSTANT*mass*density/r**2
        pressure       = np.concatenate((np.cumsum((0.5*(integrandJeans[1:]+integrandJeans[:-1])*np.diff(r))[::-1])[::-1], [0.0]))
        weight         = solidAngleInCylinder(r, radiusCylinder)*r**2
        numerator      = np.trapezoid(weight*pressure, r)
        denominator    = np.trapezoid(weight*density , r)
        expected       = math.sqrt(numerator/denominator)
        actual         = dispersion[i, j]
        errorFractional = abs(actual/expected-1.0)
        label = (f"galaxy {i} (M_d = {massDisk:.3e} M☉, R_d = {radiusDisk*1.0e3:.3f} kpc) at R = {multiplier} R_d: "
                 f"σ̄ = {actual:.3f} km/s, expected {expected:.3f} km/s")
        if errorFractional > TOLERANCE:
            countFailed += 1
            print(f"FAILED: interior-average line-of-sight velocity dispersion is wrong for {label}")
        else:
            print(f"SUCCESS: interior-average line-of-sight velocity dispersion is correct for {label}")
if countTested < 2:
    print(f"FAILED: only {countTested} galaxies with stellar disks of mass at least {MASS_DISK_MINIMUM:.1e} M☉ were found")
sys.exit(0)
