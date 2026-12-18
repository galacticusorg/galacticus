#!/usr/bin/env python3
"""Check that the environmental overdensities of trees are drawn conditioned on the masses of their base halos.

In the excursion set picture the linear overdensity, δₑ, on the scale of the environment (of variance Sₑ) of a tree whose
base halo has mass Mₜ (of variance Sₜ > Sₑ) is distributed as

    p(δₑ|Mₜ) ∝ p_nc(δₑ) (Bₜ-δₑ) exp[-(Bₜ-δₑ)²/2(Sₜ-Sₑ)],

where p_nc(δₑ) ∝ exp(-δₑ²/2Sₑ) - exp(-(2Bₑ-δₑ)²/2Sₑ) for δₑ < Bₑ is the distribution of overdensities of trajectories which have
not crossed the collapse threshold, Bₑ, on any larger scale (Mo & White, 1996, MNRAS, 282, 347, eqn. 9), and the remaining
factors are the first crossing distribution of the threshold, Bₜ, for collapse of the base halo. Before December 2026 the
`normal` halo environment class drew δₑ from p_nc(δₑ) alone, independent of the tree mass, so trees of mass above M⋆ did not
preferentially occupy overdense environments.

The model builds 1000 trees at each of three masses below the environment mass of 3×10¹⁴ M☉, and one tree at that mass, which
gives Sₑ and Bₑ. Each halo's variance and collapse threshold are output by the `peakHeight` extractor. For each mass the
probability integral transforms, uᵢ = F(δₑ,ᵢ|Mₜ), computed here by numerical integration of the distribution above, must be
consistent with a uniform distribution under a Kolmogorov-Smirnov test. To show that the test is sensitive, the volume-weighted
distribution, p_nc(δₑ), must be rejected by the same test at the two highest masses.

Andrew Benson, Claude
"""
import math
import os
import subprocess
import sys

import h5py
import numpy as np

# Thresholds on √n D, where D is the Kolmogorov-Smirnov statistic. Under the null hypothesis √n D exceeds 1.95 with
# probability 0.001, and 2.5 with probability 10⁻⁵.
KS_ACCEPT_MAXIMUM = 1.95
KS_REJECT_MINIMUM = 2.5
# Buffer applied by the `normal` halo environment class below the collapse threshold on the scale of the environment.
BUFFER_THRESHOLD  = 1.0e-4
# Number of points used in tabulating the distributions, and the range (in units of √Sₑ) below zero which they span.
COUNT_TABLE       = 200001
RANGE_TABLE       = 7.0

# This script runs with the working directory set to testSuite/, while the model is run from the repository root.
os.makedirs("outputs", exist_ok=True)
status = subprocess.run("cd ..; ./Galacticus.exe testSuite/parameters/haloEnvironmentMassConditioned.xml", shell=True)
fileNameOutput = "outputs/haloEnvironmentMassConditioned.hdf5"
if status.returncode != 0 or not os.path.exists(fileNameOutput):
    print("FAILED: model run failed")
    sys.exit(0)

with h5py.File(fileNameOutput, "r") as model:
    nodes       = model["Outputs/Output1/nodeData"]
    isIsolated  = nodes["nodeIsIsolated"][:] == 1
    mass        = nodes["basicMass"                       ][:][isIsolated]
    overdensity = nodes["haloEnvironmentOverdensityLinear"][:][isIsolated]
    sigma       = nodes["haloSigma"                       ][:][isIsolated]
    threshold   = nodes["criticalOverdensityLastIsolated" ][:][isIsolated]

# Find the variance and collapse threshold on the scale of the environment from the most massive tree.
environment          = np.argmax(mass)
varianceEnvironment  = sigma    [environment]**2
thresholdEnvironment = threshold[environment]*(1.0-BUFFER_THRESHOLD)


def noCrossing(x):
    """The (unnormalized) distribution of overdensities for trajectories which have not crossed the threshold."""
    return np.exp(-0.5*x**2/varianceEnvironment)-np.exp(-0.5*(x-2.0*thresholdEnvironment)**2/varianceEnvironment)


def cumulative(x, density):
    """Return the normalized cumulative distribution of the given density by trapezoidal integration."""
    cdf = np.concatenate(([0.0], np.cumsum(0.5*(density[1:]+density[:-1])*np.diff(x))))
    return cdf/cdf[-1]


def statisticKS(u):
    """Return √n D for the Kolmogorov-Smirnov test of the given values against a uniform distribution."""
    u = np.sort(u)
    n = len(u)
    d = max(np.max(np.arange(1, n+1)/n-u), np.max(u-np.arange(0, n)/n))
    return math.sqrt(n)*d


for massTree in (1.0e12, 3.0e13, 1.0e14):
    select = np.abs(mass/massTree-1.0) < 1.0e-3
    count  = int(np.count_nonzero(select))
    if count < 500:
        print(f"FAILED: only {count} trees of mass {massTree:.1e} M☉ were found")
        continue
    # All trees of this mass have the same variance and threshold to within the narrow mass interval.
    varianceTree  = np.mean(sigma    [select])**2
    thresholdTree = np.mean(threshold[select])*(1.0-BUFFER_THRESHOLD)
    x             = np.linspace(-RANGE_TABLE*math.sqrt(varianceEnvironment), min(thresholdEnvironment, thresholdTree), COUNT_TABLE)
    densityVolume = np.clip(noCrossing(x), 0.0, None)
    separation    = thresholdTree-x
    densityHalo   = densityVolume*separation*np.exp(-0.5*separation**2/(varianceTree-varianceEnvironment))
    cdfVolume     = cumulative(x, densityVolume)
    cdfHalo       = cumulative(x, densityHalo  )
    meanHalo      = np.trapezoid(x*densityHalo  , x)/np.trapezoid(densityHalo  , x)
    meanVolume    = np.trapezoid(x*densityVolume, x)/np.trapezoid(densityVolume, x)
    statisticHalo   = statisticKS(np.interp(overdensity[select], x, cdfHalo  ))
    statisticVolume = statisticKS(np.interp(overdensity[select], x, cdfVolume))
    label = (f"{count} trees of mass {massTree:.1e} M☉ (mean δₑ {np.mean(overdensity[select]):+.3f}; expected {meanHalo:+.3f} "
             f"halo-weighted, {meanVolume:+.3f} volume-weighted)")
    if statisticHalo > KS_ACCEPT_MAXIMUM:
        print(f"FAILED: environmental overdensities are inconsistent with the halo-weighted distribution for {label}: √n D = {statisticHalo:.2f}")
    else:
        print(f"SUCCESS: environmental overdensities are consistent with the halo-weighted distribution for {label}: √n D = {statisticHalo:.2f}")
    if massTree > 1.0e13:
        if statisticVolume < KS_REJECT_MINIMUM:
            print(f"FAILED: the volume-weighted distribution is not rejected for {label} (√n D = {statisticVolume:.2f}), so the test is not sensitive")
        else:
            print(f"SUCCESS: the volume-weighted distribution is rejected for {label}: √n D = {statisticVolume:.2f}")
sys.exit(0)
