#!/usr/bin/env python3
"""Check that the Eddington limit applies to the total black hole accretion rate.

`blackHoleAccretionRateStandard` limits the total accretion rate, Ṁ (summed over the spheroid, hot halo and nuclear star
cluster), such that the luminosity, ε(Ṁ) Ṁ c², does not exceed the Eddington luminosity, with the radiative efficiency, ε,
evaluated at the limited total rate. The model evolves a single isolated halo in which cold gas in the spheroid and in the
nuclear star cluster each, alone, would feed the black hole above the Eddington limit. The accretion disk is a switched
disk, with its radiative efficiency changing by a large factor close to the limited rate, so that the iterative solution
for the limited rate is exercised. The luminosity is checked to be at, and not above, the Eddington luminosity. Before
the limit was applied to the total (November 2026) each component was limited separately, giving more than twice the
Eddington luminosity in this model (2.34 at its maximum, with the master build of 2026-11-24).

Andrew Benson, Claude
"""
import os
import subprocess
import sys

import h5py
import numpy as np

# Eddington accretion rate per unit black hole mass, 4πG m_H/(σ_T c), in Gyr⁻¹ (CODATA 2018 constants; the Julian year).
GRAVITATIONAL_CONSTANT = 6.67430e-11
MASS_HYDROGEN_ATOM     = 1.6735575e-27
THOMSON_CROSS_SECTION  = 6.6524587321e-29
SPEED_LIGHT            = 2.99792458e8
GIGA_YEAR              = 3.15576e16
RATE_EDDINGTON_PER_MASS = 4.0 * np.pi * GRAVITATIONAL_CONSTANT * MASS_HYDROGEN_ATOM / THOMSON_CROSS_SECTION / SPEED_LIGHT * GIGA_YEAR
# Tolerance on the Eddington ratio. The limited rate is found to a relative tolerance of 10⁻⁶, and Galacticus' physical
# constants differ from those above by about 2×10⁻⁴. Limiting each component separately gives a ratio of up to 2.34.
TOLERANCE_RATIO        = 1.0e-3
# Minimum number of outputs at which the black hole must be at the Eddington limit, for the check to be sensitive.
COUNT_LIMITED_MINIMUM  = 10

# This script runs with the working directory set to testSuite/, while the model is run from the repository root.
parameterFile = "testSuite/parameters/blackHoleEddingtonLimit.xml"
outputFile    = "testSuite/outputs/blackHoleEddingtonLimit.hdf5"
outputPath    = os.path.join("..", outputFile)

os.makedirs("outputs", exist_ok=True)
if os.path.exists(outputPath):
    os.remove(outputPath)

status = subprocess.run(f"cd ..; ./Galacticus.exe {parameterFile}", shell=True, capture_output=True)
log = status.stdout.decode() + status.stderr.decode()
if status.returncode != 0 or not os.path.exists(outputPath):
    print("FAILED: the black hole Eddington limit model did not run")
    print(log[-2000:])
    sys.exit(0)
print("SUCCESS: model run")

# Read the black hole properties at each output.
massBlackHole = []
rateAccretion = []
efficiencyRad = []
with h5py.File(outputPath, "r") as f:
    try:
        for name in sorted(f["Outputs"].keys(), key=lambda s: int(s.replace("Output", ""))):
            nodes = f["Outputs"][name]["nodeData"]
            if nodes["nodeIndex"].shape[0] != 1:
                print(f"FAILED: expected one node in {name}, found {nodes['nodeIndex'].shape[0]}")
                sys.exit(0)
            # Black hole properties are output as one list per node, with one entry per black hole.
            rates = np.atleast_1d(nodes["massAccretionRateBlackHoles"][0])
            if rates.size != 1:
                print(f"FAILED: expected one black hole in {name}, found {rates.size}")
                sys.exit(0)
            massBlackHole.append(nodes["blackHoleMass"][0])
            rateAccretion.append(rates[0])
            efficiencyRad.append(np.atleast_1d(nodes["radiativeEfficiencyBlackHoles"][0])[0])
    except KeyError as e:
        print(f"FAILED: expected dataset missing from the output: {e}")
        sys.exit(0)
massBlackHole, rateAccretion, efficiencyRad = map(np.array, (massBlackHole, rateAccretion, efficiencyRad))

# The ratio of the luminosity to the Eddington luminosity.
ratioEddington = efficiencyRad * rateAccretion / (RATE_EDDINGTON_PER_MASS * massBlackHole)
countLimited   = int(np.count_nonzero(ratioEddington > 1.0 - TOLERANCE_RATIO))
if countLimited < COUNT_LIMITED_MINIMUM:
    print(f"FAILED: the black hole is at the Eddington limit at only {countLimited} of {ratioEddington.size} outputs, too few for the check to be sensitive (maximum Eddington ratio {np.max(ratioEddington):.4f})")
    sys.exit(0)
ratioMaximum = float(np.max(ratioEddington))
if ratioMaximum > 1.0 + TOLERANCE_RATIO:
    print(f"FAILED: the luminosity reaches {ratioMaximum:.4f} times the Eddington luminosity")
else:
    print(f"SUCCESS: the luminosity is at the Eddington limit at {countLimited} of {ratioEddington.size} outputs, and never exceeds it (maximum ratio {ratioMaximum:.6f})")
sys.exit(0)
