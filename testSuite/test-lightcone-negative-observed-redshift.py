#!/usr/bin/env python3
# Test that the lightcone node property extractor handles galaxies with negative observed redshift when computing observed
# (redshift-space) positions. The observer is placed 1 Mpc/h from a z=0 halo whose line-of-sight peculiar velocity (about -122
# km/s) exceeds the Hubble flow at that distance, so its observed redshift is negative. Previously this caused a fatal error
# ("cosmological time ... must be in the past") as the comoving distance was requested for a future epoch. The observed radial
# distance should instead be the (negative) comoving distance χ(z) = c ∫₀ᶻ dz′/H(z′), so that the galaxy is reflected through the
# observer along its line of sight.
import numpy as np
import h5py
import subprocess
import sys
import os
from scipy.integrate import quad

# Create output path.
try:
    os.mkdir("outputs")
except FileExistsError:
    pass

# Run the model.
status = subprocess.run("cd ..; ./Galacticus.exe testSuite/parameters/lightconeNegativeObservedRedshift.xml",shell=True)
if status.returncode != 0:
    print("FAILED: model failed to run")
    sys.exit(0)

# Read data.
model = h5py.File('outputs/lightconeNegativeObservedRedshift.hdf5','r')
nodes = model['Lightcone/Output1/nodeData']
position         = np.stack([nodes['lightconePosition'        +axis][:] for axis in ('X','Y','Z')],axis=1)
positionObserved = np.stack([nodes['lightconePositionObserved'+axis][:] for axis in ('X','Y','Z')],axis=1)
redshiftObserved = nodes['lightconeRedshiftObserved'][:]

# Cosmological parameters (matching the parameter file).
cosmology       = model['Parameters/cosmologyParameters'].attrs
HubbleConstant  = float(cosmology['HubbleConstant' ])
OmegaMatter     = float(cosmology['OmegaMatter'    ])
OmegaDarkEnergy = float(cosmology['OmegaDarkEnergy'])
OmegaCurvature  = 1.0-OmegaMatter-OmegaDarkEnergy
speedLight      = 2.99792458e5 # km/s

def distanceComoving(redshift):
    # Comoving distance (Mpc), c ∫₀ᶻ dz′/H(z′), valid for either sign of z.
    integrand = lambda z: 1.0/np.sqrt(OmegaMatter*(1.0+z)**3+OmegaCurvature*(1.0+z)**2+OmegaDarkEnergy)
    return speedLight/HubbleConstant*quad(integrand,0.0,redshift,epsabs=0.0,epsrel=1.0e-12)[0]

# We expect at least one galaxy with negative observed redshift.
negative = redshiftObserved < 0.0
if not np.any(negative):
    print("FAILED: no galaxy has negative observed redshift - test is not exercising the intended case")
    sys.exit(0)

success = True
for i in range(len(redshiftObserved)):
    distance               = np.linalg.norm(position[i])
    distanceObservedExpect = distanceComoving(redshiftObserved[i])
    positionObservedExpect = position[i]*distanceObservedExpect/distance
    # Observed positions must lie along the line of sight, at the expected signed comoving distance.
    if not np.allclose(positionObserved[i],positionObservedExpect,rtol=1.0e-6,atol=1.0e-9):
        print(f"FAILED: galaxy {i}: observed position {positionObserved[i]} differs from expected {positionObservedExpect} (z_obs = {redshiftObserved[i]:.3e})")
        success = False
    # Galaxies with negative observed redshift must be reflected through the observer.
    if redshiftObserved[i] < 0.0 and np.dot(positionObserved[i],position[i]) >= 0.0:
        print(f"FAILED: galaxy {i}: negative observed redshift but observed position is not reflected through the observer")
        success = False
if success:
    print(f"SUCCESS: observed positions are correct for {np.count_nonzero(negative)} galaxies with negative observed redshift (and {np.count_nonzero(~negative)} others)")
