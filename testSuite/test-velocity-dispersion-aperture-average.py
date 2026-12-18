#!/usr/bin/env python3
"""Test the aperture-averaged line-of-sight velocity dispersion (`lineOfSightInteriorAverage`) of the velocityDispersion
node property extractor.

The aperture average is a surface-density-weighted mean of the squared line-of-sight velocity dispersion, σ_los²(R), over
projected radii R within the aperture, so its square root must lie between the smallest and largest values of σ_los(R)
there. Its integrands once evaluated the tracer density and velocity dispersion at spherical coordinates (r,θ=0,φ=0) - on
the polar axis - instead of averaging over the sphere, as the `lineOfSight` dispersion does. For a disk tracer this gave
aperture averages up to three times smaller than σ_los anywhere in the aperture, and independent of the aperture size.

The quickTest model is run with σ_los output on a grid of projected radii, and aperture averages for apertures of one
and three stellar half-mass radii, for disk and spheroid stellar tracers. For each galaxy with stars in the tracer
component, the aperture averages must lie within the range of σ_los on the grid (widened slightly, as the grid samples
the range only approximately), and must not be the same for the two apertures.

Andrew Benson, Claude
"""
import os
import subprocess
import sys
import xml.etree.ElementTree as ET

import h5py
import numpy as np

# Projected radii (in units of the stellar half-mass radius) at which σ_los is output. The grid begins close to the center
# so that the range of σ_los within the aperture is sampled.
RADII_GRID = np.concatenate((np.geomspace(0.003, 0.1, 8), np.linspace(0.15, 3.0, 40)))
# Apertures (in units of the stellar half-mass radius).
APERTURES = (1.0, 3.0)
# Fractional widening of the σ_los range allowed for the finite sampling of the grid and for integration tolerances.
TOLERANCE_RANGE = 2.0e-2
# Minimum fractional difference required between aperture averages for the two apertures.
DIFFERENCE_MINIMUM = 1.0e-4

os.makedirs("outputs", exist_ok=True)

# Write a variant of the quickTest model which outputs line-of-sight velocity dispersions.
tree = ET.parse("../parameters/quickTest.xml")
root = tree.getroot()
specifiers = []
columns = {}
for component in ("disk", "spheroid"):
    columns[component] = {"grid": [], "aperture": []}
    for radius in RADII_GRID:
        columns[component]["grid"].append(len(specifiers))
        specifiers.append(f"stellarMassFraction{{0.5}}:{component}:stellar:lineOfSight:{radius:.6f}")
    for aperture in APERTURES:
        columns[component]["aperture"].append(len(specifiers))
        specifiers.append(f"stellarMassFraction{{0.5}}:{component}:stellar:lineOfSightInteriorAverage:{aperture:.6f}")
extractor = ET.SubElement(root, "nodePropertyExtractor", value="velocityDispersion")
ET.SubElement(extractor, "radiusSpecifiers", value=" ".join(specifiers))
ET.SubElement(root, "outputFileName", value="testSuite/outputs/velocityDispersionApertureAverage.hdf5")
tree.write("outputs/velocityDispersionApertureAverage.xml")

output = "outputs/velocityDispersionApertureAverage.hdf5"
if os.path.exists(output):
    os.remove(output)
with open("outputs/velocityDispersionApertureAverage.log", "w") as log:
    status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/velocityDispersionApertureAverage.xml", shell=True,
                            stdout=log, stderr=log)
if status.returncode != 0 or not os.path.exists(output):
    print("FAILED: the aperture-averaged velocity dispersion model did not run (see outputs/velocityDispersionApertureAverage.log)")
    sys.exit(0)

with h5py.File(output, "r") as f:
    try:
        outputs = f["Outputs"]
        nodes = outputs[sorted(outputs.keys())[-1]]["nodeData"]
        dispersions = nodes["velocityDispersion"][:]
        massStellar = {component: nodes[f"{component}MassStellar"][:] for component in ("disk", "spheroid")}
    except KeyError as e:
        print(f"FAILED: expected dataset missing from the model output: {e}")
        sys.exit(0)

for component in ("disk", "spheroid"):
    selected = np.nonzero(massStellar[component] > 0.0)[0]
    if selected.size == 0:
        print(f"FAILED: no galaxies have stars in the {component}")
        continue
    countFailed = 0
    countSame = 0
    worst = ""
    for i in selected:
        grid = dispersions[i, columns[component]["grid"]]
        averages = dispersions[i, columns[component]["aperture"]]
        for aperture, average in zip(APERTURES, averages):
            inAperture = grid[RADII_GRID <= aperture]
            low = inAperture.min()*(1.0-TOLERANCE_RANGE)
            high = inAperture.max()*(1.0+TOLERANCE_RANGE)
            if not low <= average <= high:
                countFailed += 1
                worst = f"node {i}, aperture {aperture}: average {average:.4f} km/s, but σ_los ranges from {inAperture.min():.4f} to {inAperture.max():.4f} km/s"
        if abs(averages[1]-averages[0]) < DIFFERENCE_MINIMUM*averages[0]:
            countSame += 1
    if countFailed > 0:
        print(f"FAILED: {countFailed} {component} aperture averages lie outside the range of σ_los in the aperture (e.g. {worst})")
    else:
        print(f"SUCCESS: {component} aperture averages of {selected.size} galaxies lie within the range of σ_los in the aperture")
    if countSame > 0:
        print(f"FAILED: {countSame} of {selected.size} {component} aperture averages do not depend on the aperture")
    else:
        print(f"SUCCESS: {component} aperture averages of {selected.size} galaxies depend on the aperture")
sys.exit(0)
