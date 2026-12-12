#!/usr/bin/env python3
"""Test that the Local Group mass-metallicity relation excludes satellites which have no stellar iron.

The `localGroupMassMetallicityRelation` analysis computes the mean [Fe/H] of satellites in bins of stellar mass. A satellite
with a stellar mass but no stellar iron has an undefined [Fe/H]: the solar-relative metallicity operator gives -huge() for
it, and its contribution to the covariance of the mean then overflows, stopping the run with a floating point exception.
The analysis now excludes such satellites with a high-pass filter on the stellar iron abundance, as the mass-size and
mass-velocity dispersion analyses exclude satellites with unrealistically small sizes and velocity dispersions.

This test runs a small Milky Way model (`validate_milkyWay.xml`, with the changes in `localGroupMetallicityNoIron.xml`) in
which no iron is ever made, because the metal yield is zero and the intergalactic medium is pristine. It checks that the
model has satellites with stellar masses in the range of the analysis and no stellar iron, that the run completes, and that
the analysis contains no model galaxies (all such satellites having been excluded) and a finite likelihood.

Andrew Benson, Claude
"""

import os
import subprocess
import sys

import h5py
import numpy as np

fileNameModel = "outputs/test-Local-Group-metallicity-no-iron.hdf5"

# The analysis bins are one dex wide, centered on log10(M*/Msun) = 3, 4, ..., 9.
massStellarMinimum = 10.0**2.5

# Create output path.
try:
    os.mkdir("outputs")
except FileExistsError:
    pass

# Run the model.
status = subprocess.run(
    "cd ..; ./Galacticus.exe testSuite/parameters/validate_milkyWay.xml testSuite/parameters/localGroupMetallicityNoIron.xml",
    shell=True,
)
if status.returncode != 0:
    print("FAILED: Local Group mass-metallicity relation model with no iron failed to run")
    sys.exit(0)
print("SUCCESS: Local Group mass-metallicity relation model with no iron ran")

if not os.path.exists(fileNameModel):
    print(f"FAILED: model output '{fileNameModel}' not found")
    sys.exit(0)

with h5py.File(fileNameModel, "r") as model:
    nodes = model["Outputs/Output1/nodeData"]
    isSatellite = nodes["nodeIsIsolated"][:] == 0
    massStellar = nodes["diskMassStellar"][:] + nodes["spheroidMassStellar"][:]
    massIron = nodes["diskAbundancesStellarFe"][:] + nodes["spheroidAbundancesStellarFe"][:]
    analysis = model["analyses/localGroupMassMetallicityRelation"]
    metallicityMean = analysis["metallicityMean"][:]
    metallicityMeanCovariance = analysis["metallicityMeanCovariance"][:]
    logLikelihood = analysis.attrs["logLikelihood"]

# The test exercises the exclusion only if the model has satellites, in the range of the analysis, with no stellar iron.
countNoIron = np.count_nonzero(isSatellite & (massStellar > massStellarMinimum) & (massIron <= 0.0))
countIron = np.count_nonzero(isSatellite & (massStellar > massStellarMinimum) & (massIron > 0.0))
if countNoIron == 0 or countIron > 0:
    print(
        f"FAILED: model should have satellites with no stellar iron, and none with iron (found {countNoIron} without, {countIron} with)"
    )
    sys.exit(0)
print(f"SUCCESS: model has {countNoIron} satellites with stellar mass above {massStellarMinimum:.3g} Msun and no stellar iron")

# All such satellites should have been excluded, leaving the analysis with no model galaxies.
if (
    np.all(np.isfinite(metallicityMean))
    and np.all(np.isfinite(metallicityMeanCovariance))
    and np.all(metallicityMean == 0.0)
    and np.all(metallicityMeanCovariance == 0.0)
    and np.isfinite(logLikelihood)
):
    print("SUCCESS: satellites with no stellar iron are excluded from the mass-metallicity relation")
else:
    print("FAILED: satellites with no stellar iron are not excluded from the mass-metallicity relation")
    print(f"   mean [Fe/H]       = {metallicityMean}")
    print(f"   variance          = {np.diag(metallicityMeanCovariance)}")
    print(f"   log-likelihood    = {logLikelihood}")
