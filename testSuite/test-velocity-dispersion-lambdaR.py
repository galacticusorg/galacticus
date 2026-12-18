#!/usr/bin/env python3
"""Check the λ_R statistic computed by the ``velocityDispersion`` property extractor.

The ``lambdaR`` direction models the galaxy as a rotating stellar disk (surface density Σ_d, rotation speed V_d, no
dispersion) plus a dispersion-supported stellar spheroid (projected surface density Σ_s, line-of-sight dispersion σ_s),
so that at projected radius R the measured mean velocity and dispersion are

    V(R)  = Σ_d V_d / (Σ_d+Σ_s),
    σ²(R) = [Σ_s σ_s² + Σ_s V² + Σ_d (V_d-V)²] / (Σ_d+Σ_s),

and

    λ_R = ∫₀^R 2πR′ Σ_d V_d dR′ / ∫₀^R 2πR′ (Σ_d+Σ_s) √(σ²+V²) dR′.

The spheroid terms are projections along the whole line of sight,

    Σ_s(R)    = 2 ∫_R^{r_o} ρ(r) r/√(r²-R²) dr,
    Σ_sσ_s²(R) = 2 ∫_R^{r_o} ρ(r)σ²(r) r/√(r²-R²) dr,

with ρσ² from the spherical, isotropic Jeans equation, ρ(r)σ²(r) = ∫_r^{r_o} G M(<r′) ρ(r′)/r′² dr′, M(<r) the total
enclosed mass, and r_o ten times the larger of R and the disk scale length (as in the property extractor). Before December
2026 the spheroid terms were integrated over only half of the line of sight, so that the spheroid was under-weighted by a
factor of two and λ_R was biased high.

Here a quick test model is run, outputting λ_R at one and two disk scale lengths, along with the spheroid density, the total
enclosed mass, and the rotation curve on fine grids of radii. λ_R is then recomputed independently from the expressions above
(integrating the Jeans equation directly, rather than by parts as in Galacticus) and compared to the model value.

The model treats the selected component as the dispersion-supported one, and always adds the stellar disk, so a ``lambdaR``
radius specifier must select the stellar spheroid. A second run checks that any other choice is rejected.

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
# Radii (in units of the disk scale length) at which λ_R is tested.
RADII_TEST             = (1.0, 2.0)
# Multiplier giving the outer radius of the line-of-sight integrals, matching that used by the property extractor.
RADIUS_OUTER_FACTOR    = 10.0
# Grid of radii (in units of the disk scale length) at which the spheroid density and total enclosed mass are output.
RADII_PROFILE          = np.logspace(-4.0, math.log10(1.01*RADIUS_OUTER_FACTOR*max(RADII_TEST)), 161)
# Grid of radii (in units of the disk scale length) at which the rotation curve is output.
RADII_ROTATION         = np.logspace(-4.0, math.log10(1.01*max(RADII_TEST)), 121)
# Minimum stellar disk mass for a galaxy to be tested.
MASS_DISK_MINIMUM      = 1.0e8
# Maximum permitted fractional error in λ_R.
TOLERANCE              = 1.0e-2
# Minimum fractional change in λ_R caused by halving the spheroid terms for a galaxy to count as discriminating.
CHANGE_DISCRIMINATING  = 3.0*TOLERANCE

# Build the parameter file from the quick test model, adding the required property extractors.
os.makedirs("outputs", exist_ok=True)
tree       = ET.parse("../parameters/quickTest.xml")
parameters = tree.getroot()
for element in parameters.findall("outputFileName")+parameters.findall("nodePropertyExtractor"):
    parameters.remove(element)
ET.SubElement(parameters, "outputFileName", value="testSuite/outputs/velocityDispersionLambdaR.hdf5")
# Build more trees, of masses which host substantial stellar disks and spheroids.
masses = parameters.find("mergerTreeBuildMasses")
masses.find("massTreeMinimum").set("value", "1.0e11")
masses.find("treesPerDecade" ).set("value", "4"     )
extractor          = ET.SubElement(parameters, "nodePropertyExtractor", value="multi")
ET.SubElement(extractor, "nodePropertyExtractor", value="nodeIndices")
velocityDispersion = ET.SubElement(extractor, "nodePropertyExtractor", value="velocityDispersion")
ET.SubElement(velocityDispersion, "radiusSpecifiers", value=" ".join(f"diskRadius:spheroid:stellar:lambdaR:{x}" for x in RADII_TEST))
ET.SubElement(velocityDispersion, "includeRadii"    , value="true")
massProfile        = ET.SubElement(extractor, "nodePropertyExtractor", value="massProfile")
ET.SubElement(massProfile       , "radiusSpecifiers", value=" ".join(f"diskRadius:all:all:{x:.8e}" for x in RADII_PROFILE)+" diskRadius:disk:stellar:1.0")
ET.SubElement(massProfile       , "includeRadii"    , value="true")
densityProfile     = ET.SubElement(extractor, "nodePropertyExtractor", value="densityProfile")
ET.SubElement(densityProfile    , "radiusSpecifiers", value=" ".join(f"diskRadius:spheroid:stellar:{x:.8e}" for x in RADII_PROFILE))
ET.SubElement(densityProfile    , "includeRadii"    , value="true")
rotationCurve      = ET.SubElement(extractor, "nodePropertyExtractor", value="rotationCurve")
ET.SubElement(rotationCurve     , "radiusSpecifiers", value=" ".join(f"diskRadius:all:all:{x:.8e}" for x in RADII_ROTATION))
ET.SubElement(rotationCurve     , "includeRadii"    , value="true")
tree.write("outputs/velocityDispersionLambdaR.xml")

with open("outputs/velocityDispersionLambdaR.log", "w") as log:
    status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/velocityDispersionLambdaR.xml", stdout=log, stderr=log, shell=True)
fileNameOutput = "outputs/velocityDispersionLambdaR.hdf5"
if status.returncode != 0 or not os.path.exists(fileNameOutput):
    print("FAILED: model run failed")
    sys.exit(0)

with h5py.File(fileNameOutput, "r") as model:
    nodes                 = model["Outputs/Output1/nodeData"]
    isIsolated            = nodes["nodeIsIsolated"           ][:] == 1
    lambdaR               = nodes["velocityDispersion"       ][:][isIsolated]
    radiusLambdaR         = nodes["velocityDispersionRadius" ][:][isIsolated]
    massEnclosed          = nodes["massProfile"              ][:][isIsolated]
    radiusMassEnclosed    = nodes["massProfileRadius"        ][:][isIsolated]
    densitySpheroid       = nodes["densityProfile"           ][:][isIsolated]
    radiusDensitySpheroid = nodes["densityProfileRadius"     ][:][isIsolated]
    velocityRotation      = nodes["rotationCurve"            ][:][isIsolated]
    radiusRotation        = nodes["rotationCurveRadius"      ][:][isIsolated]


def interpolateLogLog(x, xTable, yTable):
    """Interpolate in log-log space, returning zero where the tabulated values are zero."""
    positive = yTable > 0.0
    if np.count_nonzero(positive) < 2:
        return np.zeros_like(x)
    return np.exp(np.interp(np.log(x), np.log(xTable[positive]), np.log(yTable[positive]), right=-np.inf))


def lambdaRExpected(radius, radiusDisk, massDisk, radiiProfile, density, mass, radiiRotation, velocity, factorProjection):
    """Compute λ_R within the given radius. The spheroid projections are multiplied by `factorProjection` (2 for the full line
    of sight)."""
    radiusOuter = RADIUS_OUTER_FACTOR*max(radius, radiusDisk)
    # Pressure, ρσ², from the Jeans equation integrated inward from the outer radius.
    r              = np.logspace(math.log10(radiiProfile[0]), math.log10(radiusOuter), 20001)
    densityGrid    = interpolateLogLog(r, radiiProfile, density)
    massGrid       = interpolateLogLog(r, radiiProfile, mass   )
    integrandJeans = GRAVITATIONAL_CONSTANT*massGrid*densityGrid/r**2
    pressure       = np.concatenate((np.cumsum((0.5*(integrandJeans[1:]+integrandJeans[:-1])*np.diff(r))[::-1])[::-1], [0.0]))
    # Projected radii at which the λ_R integrands are evaluated.
    radiiProjected = np.logspace(math.log10(radiiRotation[0]), math.log10(radius), 401)
    integrand1     = np.zeros_like(radiiProjected)
    integrand2     = np.zeros_like(radiiProjected)
    for k, radiusProjected in enumerate(radiiProjected):
        # Project along the line of sight, using u=√(r²-R²) as the variable of integration to remove the singularity at r=R.
        lengthOuter  = math.sqrt(radiusOuter**2-radiusProjected**2)
        u            = np.concatenate(([0.0], np.logspace(math.log10(1.0e-4*radiusProjected), math.log10(lengthOuter), 4001)))
        rLineOfSight = np.sqrt(u**2+radiusProjected**2)
        densitySurfaceSpheroid  = factorProjection*np.trapezoid(np.interp(np.log(rLineOfSight), np.log(r), densityGrid), u)
        pressureSurfaceSpheroid = factorProjection*np.trapezoid(np.interp(np.log(rLineOfSight), np.log(r), pressure   ), u)
        densitySurfaceDisk      = massDisk/(2.0*np.pi*radiusDisk**2)*math.exp(-radiusProjected/radiusDisk)
        velocityDisk            = float(np.interp(math.log(radiusProjected), np.log(radiiRotation), velocity))
        densitySurfaceTotal     = densitySurfaceDisk+densitySurfaceSpheroid
        velocityMean            = densitySurfaceDisk*velocityDisk/densitySurfaceTotal
        dispersionSquared       = (
            +pressureSurfaceSpheroid
            +densitySurfaceSpheroid*velocityMean**2
            +densitySurfaceDisk    *(velocityDisk-velocityMean)**2
        )/densitySurfaceTotal
        integrand1[k] = 2.0*np.pi*radiusProjected*densitySurfaceTotal*math.sqrt(dispersionSquared+velocityMean**2)
        integrand2[k] = 2.0*np.pi*radiusProjected*densitySurfaceDisk *velocityDisk
    return np.trapezoid(integrand2, radiiProjected)/np.trapezoid(integrand1, radiiProjected)


countTested         = 0
countDiscriminating = 0
countFailed         = 0
for i in range(len(lambdaR)):
    # The disk scale length is the radius of the first specifier divided by its multiplier.
    radiusDisk = radiusLambdaR[i, 0]/RADII_TEST[0]
    # Mass of the stellar disk, from the mass within one scale length, M(<R_d) = M_d (1-2/e).
    massDisk   = massEnclosed[i, -1]/(1.0-2.0/math.e)
    # Only galaxies with both a disk and a spheroid require the full calculation (λ_R is 0 or 1 otherwise).
    if radiusDisk <= 0.0 or massDisk < MASS_DISK_MINIMUM or not np.any(densitySpheroid[i, :] > 0.0):
        continue
    countTested += 1
    for j, multiplier in enumerate(RADII_TEST):
        arguments  = (multiplier*radiusDisk, radiusDisk, massDisk, radiusDensitySpheroid[i, :], densitySpheroid[i, :], massEnclosed[i, :-1], radiusRotation[i, :], velocityRotation[i, :])
        expected   = lambdaRExpected(*arguments, factorProjection=2.0)
        halved     = lambdaRExpected(*arguments, factorProjection=1.0)
        actual     = lambdaR[i, j]
        if abs(halved/expected-1.0) > CHANGE_DISCRIMINATING:
            countDiscriminating += 1
        label = (f"galaxy {i} (M_d = {massDisk:.3e} M☉, R_d = {radiusDisk*1.0e3:.3f} kpc) within R = {multiplier} R_d: "
                 f"λ_R = {actual:.4f}, expected {expected:.4f} (with the spheroid projections halved: {halved:.4f})")
        if abs(actual/expected-1.0) > TOLERANCE:
            countFailed += 1
            print(f"FAILED: λ_R is wrong for {label}")
        else:
            print(f"SUCCESS: λ_R is correct for {label}")
if countTested < 2:
    print(f"FAILED: only {countTested} galaxies with stellar disks of mass at least {MASS_DISK_MINIMUM:.1e} M☉ and a spheroid were found")
if countDiscriminating < 2:
    print(f"FAILED: only {countDiscriminating} cases are sensitive to the spheroid projection, so the test can not discriminate")

# Check that a λ_R specifier which does not select the stellar spheroid is rejected.
velocityDispersion.find("radiusSpecifiers").set("value", "diskRadius:all:stellar:lambdaR:1.0")
parameters.find("outputFileName").set("value", "testSuite/outputs/velocityDispersionLambdaRRejected.hdf5")
tree.write("outputs/velocityDispersionLambdaRRejected.xml")
with open("outputs/velocityDispersionLambdaRRejected.log", "w") as log:
    status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/velocityDispersionLambdaRRejected.xml", stdout=log, stderr=log, shell=True)
with open("outputs/velocityDispersionLambdaRRejected.log") as log:
    logText = log.read()
if status.returncode != 0 and '"lambdaR" velocity dispersions require the "spheroid" component and "stellar" mass type' in logText:
    print("SUCCESS: a λ_R specifier which does not select the stellar spheroid is rejected")
else:
    print(f"FAILED: a λ_R specifier which does not select the stellar spheroid was not rejected (return code {status.returncode})")
sys.exit(0)
