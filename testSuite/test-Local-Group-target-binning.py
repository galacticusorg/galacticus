#!/usr/bin/env python3
"""Test the observed targets of the Local Group mass-size, mass-velocity dispersion, and mass-metallicity relations.

Each of these analyses bins the Local Group census galaxies by stellar mass, and computes the mean (logarithmic size, logarithmic
velocity dispersion, or [Fe/H]) in each bin as its target. The model side of each analysis uses bins of width one dex centered on
log10(M*/Msun) = 3, 4, ..., 9, so a galaxy belongs to a bin if its mass lies within half a bin width of the bin center. This test
runs a model which evolves no forests (the targets are computed when the analyses are constructed, and written when they are
finalized), then recomputes the mean in each bin directly from the Local Group database, and checks that the two agree.
Previously, galaxies between 0.5 and 1.5 bin widths below the first bin center (e.g. Segue (I) and Draco II) were placed in the
first bin, because the bin index was computed by truncation toward zero.

Galaxies for which only an upper (or lower) limit is available are included in the target as censored data: the mean is found by
maximizing the likelihood of a normal distribution given the measured values and the limits. Previously such galaxies were
omitted, biasing the mean (e.g. high, for the velocity dispersions of the faintest galaxies). This test recomputes that maximum
likelihood estimate independently (using a profile likelihood, rather than the parameterization used by the analyses), and also
checks the variance of each target mean: the variance of the estimated mean (from the curvature of the log-likelihood, with a
factor N/(N-1)) plus the mean measurement variance divided by the number of measured values.

The model run also checks that each analysis gives output weights for exactly its non-empty bins: the base class aborts if the
number of weights differs from the number of bins. Previously, weights were given for all bins, including empty ones.

Finally, it checks that the mass-metallicity relation, which needs iron to be tracked, reports this clearly when it is not.

Andrew Benson, Claude
"""

import math
import os
import subprocess
import sys
import xml.etree.ElementTree as ET

import h5py
import numpy as np

# Means of measured values only should agree to round-off. Where limits are present the mean and its variance are found
# numerically, here by a different method to that used in the analyses, so a looser tolerance is used for those.
toleranceFractional         = 1.0e-6
toleranceFractionalCensored = 1.0e-4

# The binning and sample definition. These must match those used by the analyses.
massLogarithmicCenters = np.arange(3.0, 10.0, 1.0)
massLogarithmicWidth   = 1.0
radiusOuter            = 0.3

os.makedirs("outputs", exist_ok=True)
fileNameChanges  = "outputs/test-Local-Group-target-binning.changes.xml"
fileNameModel    = "outputs/test-Local-Group-target-binning.hdf5"
fileNameDatabase = os.path.join(
    os.environ.get("GALACTICUS_DATA_PATH", ""), "static", "observations", "localGroup", "localGroupSatellites.xml"
)
if not os.path.exists(fileNameDatabase):
    print(f"FAILED: Local Group database '{fileNameDatabase}' not found")
    sys.exit(0)

# Run a model which evolves no forests, but constructs and finalizes the analyses. Satellites must have positions for the
# analyses to be constructed.
with open(fileNameChanges, "w") as fileChanges:
    fileChanges.write("""<?xml version="1.0" encoding="UTF-8"?>
<changes>
  <change type="update" path="componentSatellite" value="orbiting"/>
  <change type="replaceOrAppend" path="elementsToTrack"><elementsToTrack value="Fe"/></change>
  <change type="replaceOrAppend" path="mergerTreeOutputter"><mergerTreeOutputter value="analyzer"/></change>
  <change type="replaceOrAppend" path="luminosityFilter"><luminosityFilter value="Buser_V"/></change>
  <change type="replaceOrAppend" path="luminosityType"><luminosityType value="rest"/></change>
  <change type="replaceOrAppend" path="luminosityRedshift"><luminosityRedshift value="0.0"/></change>
  <change type="replaceOrAppend" path="outputAnalysis">
    <outputAnalysis value="multi">
      <outputAnalysis value="localGroupMassSizeRelation"              ><positionType value="orbital"/></outputAnalysis>
      <outputAnalysis value="localGroupMassVelocityDispersionRelation"><positionType value="orbital"/></outputAnalysis>
      <outputAnalysis value="localGroupMassMetallicityRelation"       ><positionType value="orbital"/></outputAnalysis>
    </outputAnalysis>
  </change>
  <change type="replaceOrAppend" path="task">
    <task value="evolveForests">
      <countForestsMaximum value="0"/>
    </task>
  </change>
  <change type="replaceOrAppend" path="outputFileName">
    <outputFileName value="testSuite/outputs/test-Local-Group-target-binning.hdf5"/>
  </change>
</changes>
""")
if os.path.exists(fileNameModel):
    os.remove(fileNameModel)
status = subprocess.run(f"cd ..; ./Galacticus.exe parameters/quickTest.xml testSuite/{fileNameChanges}", shell=True)
if status.returncode != 0 or not os.path.exists(fileNameModel):
    print(f"FAILED: model run failed (return code {status.returncode})")
    sys.exit(0)


def propertyValue(galaxy, name, attribute="value"):
    """Return the value (or other attribute) of the named property of a galaxy, or None if it has no single measured value (e.g.
    only a limit)."""
    elements = galaxy.findall(name)
    if len(elements) != 1 or elements[0].get("value") is None:
        return None
    if attribute == "uncertainty" and elements[0].get("uncertainty") is None and elements[0].get("uncertaintyLow") is not None:
        return 0.5 * (float(elements[0].get("uncertaintyLow")) + float(elements[0].get("uncertaintyHigh")))
    return None if elements[0].get(attribute) is None else float(elements[0].get(attribute))


def propertyLimit(galaxy, name, limitType):
    """Return the least restrictive limit of the given type ("upper" or "lower") on the named property of a galaxy which has no
    measured value, or None if there is no such limit."""
    elements = galaxy.findall(name)
    if len(elements) != 1 or elements[0].get("value") is not None:
        return None
    limits = [float(limit.get("value")) for limit in elements[0].findall("limit") if limit.get("type") == limitType]
    if not limits:
        return None
    return max(limits) if limitType == "upper" else min(limits)


def logNormalCDF(x):
    """Return log Phi(x) for the standard normal distribution."""
    return math.log(0.5 * math.erfc(-x / math.sqrt(2.0))) if x > -30.0 else -0.5 * x**2 - math.log(-x * math.sqrt(2.0 * math.pi))


def logLikelihood(mean, dispersion, values, limitsUpper, limitsLower):
    """Return the log-likelihood of a normal distribution given measured values, and upper and lower limits."""
    return (
        sum(-0.5 * ((value - mean) / dispersion) ** 2 - math.log(dispersion) for value in values)
        + sum(logNormalCDF((limit - mean) / dispersion) for limit in limitsUpper)
        + sum(logNormalCDF((mean - limit) / dispersion) for limit in limitsLower)
    )


def meanCensored(values, limitsUpper, limitsLower):
    """Return the maximum likelihood estimate of the mean of a normal distribution given measured values and limits, and the
    variance of that estimate. For each dispersion the mean is found by bisection on the derivative of the log-likelihood (which
    is monotonic in the mean), and the dispersion is then found by golden-section search on this profile likelihood. The variance
    of the mean is found from a finite-difference Hessian of the log-likelihood, multiplied by N/(N-1)."""
    count = len(values) + len(limitsUpper) + len(limitsLower)
    if not limitsUpper and not limitsLower:
        mean = np.mean(values)
        return mean, (np.var(values, ddof=1) / len(values) if len(values) > 1 else 0.0)

    def meanProfile(dispersion):
        low, high = min(values + limitsUpper + limitsLower) - 10.0, max(values + limitsUpper + limitsLower) + 10.0
        for i in range(200):
            middle = 0.5 * (low + high)
            step   = 1.0e-7 * dispersion
            slope  = logLikelihood(middle + step, dispersion, values, limitsUpper, limitsLower) - logLikelihood(
                middle - step, dispersion, values, limitsUpper, limitsLower
            )
            low, high = (middle, high) if slope > 0.0 else (low, middle)
        return 0.5 * (low + high)

    def profile(logDispersion):
        dispersion = math.exp(logDispersion)
        return logLikelihood(meanProfile(dispersion), dispersion, values, limitsUpper, limitsLower)

    ratioGolden = 0.5 * (math.sqrt(5.0) - 1.0)
    low, high = math.log(np.std(values)) - 3.0, math.log(np.std(values)) + 3.0
    for i in range(100):
        a, b = high - ratioGolden * (high - low), low + ratioGolden * (high - low)
        low, high = (low, b) if profile(a) > profile(b) else (a, high)
    dispersion = math.exp(0.5 * (low + high))
    mean = meanProfile(dispersion)
    # Hessian of the negative log-likelihood in (mean, dispersion).
    parameters = np.array([mean, dispersion])
    steps = 1.0e-4 * np.array([dispersion, dispersion])
    hessian = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            ei, ej = np.eye(2)[i] * steps[i], np.eye(2)[j] * steps[j]
            f = lambda p: -logLikelihood(p[0], p[1], values, limitsUpper, limitsLower)
            hessian[i, j] = (f(parameters + ei + ej) - f(parameters + ei - ej) - f(parameters - ei + ej) + f(parameters - ei - ej)) / (
                4.0 * steps[i] * steps[j]
            )
    return mean, np.linalg.inv(hessian)[0, 0] * count / (count - 1)


# Select the sample: galaxies within the outer radius of the Milky Way, excluding the Milky Way itself.
galaxies = []
for galaxy in ET.parse(fileNameDatabase).getroot().find("galaxies").findall("galaxy"):
    classification = galaxy.find("classification")
    distance       = propertyValue(galaxy, "distanceMilkyWay")
    if classification is None or classification.get("value") != "galaxy":
        continue
    if distance is None or not distance < radiusOuter or galaxy.get("name") == "The Galaxy":
        continue
    galaxies.append(galaxy)

# Each analysis: (group name, target dataset, database property, whether the target is the logarithm of the property, default
# uncertainty assumed for measured values with no uncertainty, as a fraction for logarithmic properties).
analyses = [
    ("localGroupMassSizeRelation"              , "radiusHalfMassMeanTarget"    , "radiusHalfLight"          , True , 0.25),
    ("localGroupMassVelocityDispersionRelation", "velocityDispersionMeanTarget", "velocityDispersionStellar", True , 0.25),
    ("localGroupMassMetallicityRelation"       , "metallicityMeanTarget"       , "metallicityStellar"       , False, 0.25),
]
failed = False
with h5py.File(fileNameModel, "r") as fileModel:
    for groupName, datasetName, propertyName, isLogarithmic, uncertaintyDefault in analyses:
        # Gather the measured values (with their uncertainties) and the limits in each bin.
        values        = [[] for center in massLogarithmicCenters]
        uncertainties = [[] for center in massLogarithmicCenters]
        limitsUpper   = [[] for center in massLogarithmicCenters]
        limitsLower   = [[] for center in massLogarithmicCenters]
        transform     = (lambda x: math.log10(x)) if isLogarithmic else (lambda x: x)
        for galaxy in galaxies:
            # Stellar masses are estimated from the V-band absolute magnitude under a mass-to-light ratio of 1 (with an absolute
            # magnitude of the Sun of 4.83) where that magnitude is available, as the analyses do, or taken from the listed stellar
            # mass otherwise.
            magnitude = propertyValue(galaxy, "magnitudeAbsoluteV")
            mass      = 10.0**(-0.4*(magnitude-4.83)) if magnitude is not None else propertyValue(galaxy, "massStellar")
            if mass is None:
                continue
            massLogarithmic = math.log10(mass)
            bins = [
                i
                for i, center in enumerate(massLogarithmicCenters)
                if center - 0.5 * massLogarithmicWidth <= massLogarithmic < center + 0.5 * massLogarithmicWidth
            ]
            if not bins:
                continue
            i     = bins[0]
            value = propertyValue(galaxy, propertyName)
            if value is not None:
                uncertainty = propertyValue(galaxy, propertyName, "uncertainty")
                if uncertainty is None:
                    uncertainty = uncertaintyDefault / math.log(10.0) if isLogarithmic else uncertaintyDefault
                elif isLogarithmic:
                    uncertainty = uncertainty / value / math.log(10.0)
                values       [i].append(transform(value))
                uncertainties[i].append(uncertainty)
                continue
            limitUpper = propertyLimit(galaxy, propertyName, "upper")
            limitLower = propertyLimit(galaxy, propertyName, "lower")
            if limitUpper is not None:
                limitsUpper[i].append(transform(limitUpper))
            if limitLower is not None:
                limitsLower[i].append(transform(limitLower))
        binsNonEmpty    = [i for i, valuesBin in enumerate(values) if valuesBin]
        centersExpected = massLogarithmicCenters[binsNonEmpty]
        meansExpected   = np.zeros(len(binsNonEmpty))
        varianceExpected= np.zeros(len(binsNonEmpty))
        isCensored      = np.zeros(len(binsNonEmpty), dtype=bool)
        countLimits     = 0
        for k, i in enumerate(binsNonEmpty):
            limitsUpperBin = limitsUpper[i] if len(values[i]) > 1 else []
            limitsLowerBin = limitsLower[i] if len(values[i]) > 1 else []
            meansExpected[k], varianceSample = meanCensored(values[i], limitsUpperBin, limitsLowerBin)
            varianceExpected[k] = varianceSample + sum(u**2 for u in uncertainties[i]) / len(values[i]) ** 2
            isCensored[k] = bool(limitsUpperBin or limitsLowerBin)
            countLimits += len(limitsUpperBin) + len(limitsLowerBin)
        # Read the target from the model.
        group           = fileModel[f"analyses/{groupName}"]
        centers         = np.log10(group["massStellar"][:])
        means           = group[datasetName][:]
        variances       = np.diag(group[f"{datasetName.removesuffix('Target')}CovarianceTarget"][:])
        if len(centers) != len(centersExpected) or np.any(np.abs(centers - centersExpected) > 1.0e-6):
            print(f"FAILED: {groupName}: target bins {centers} differ from expected {centersExpected}")
            failed = True
            continue
        tolerance = np.where(isCensored, toleranceFractionalCensored, toleranceFractional)
        if np.any(np.abs(means - meansExpected) > tolerance * np.abs(meansExpected)):
            print(f"FAILED: {groupName}: target means {means} differ from expected {meansExpected}")
            failed = True
            continue
        if np.any(np.abs(variances - varianceExpected) > tolerance * np.abs(varianceExpected)):
            print(f"FAILED: {groupName}: target variances {variances} differ from expected {varianceExpected}")
            failed = True
            continue
        print(
            f"{groupName}: target means and variances agree with the database in all {len(centers)} non-empty bins "
            f"({countLimits} limits included, in {np.count_nonzero(isCensored)} bins)"
        )

# The mass-metallicity relation needs iron to be tracked. Check that, without it, constructing the analysis stops with an error
# which says so. Previously it aborted with only "index out of range". (The base parameter file tracks no elements.) The model's
# output is written to a log file rather than shown, since the expected error contains words which the test harnesses treat as
# failure markers.
fileNameChangesNoIron = "outputs/test-Local-Group-target-binning-no-iron.changes.xml"
fileNameLogNoIron     = "outputs/test-Local-Group-target-binning-no-iron.log"
with open(fileNameChangesNoIron, "w") as fileChanges:
    fileChanges.write("""<?xml version="1.0" encoding="UTF-8"?>
<changes>
  <change type="update" path="componentSatellite" value="orbiting"/>
  <change type="replaceOrAppend" path="mergerTreeOutputter"><mergerTreeOutputter value="analyzer"/></change>
  <change type="replaceOrAppend" path="outputAnalysis">
    <outputAnalysis value="localGroupMassMetallicityRelation"><positionType value="orbital"/></outputAnalysis>
  </change>
  <change type="replaceOrAppend" path="task">
    <task value="evolveForests">
      <countForestsMaximum value="0"/>
    </task>
  </change>
  <change type="replaceOrAppend" path="outputFileName">
    <outputFileName value="testSuite/outputs/test-Local-Group-target-binning-no-iron.hdf5"/>
  </change>
</changes>
""")
with open(fileNameLogNoIron, "w") as fileLog:
    status = subprocess.run(
        f"cd ..; ./Galacticus.exe parameters/quickTest.xml testSuite/{fileNameChangesNoIron}",
        shell=True,
        stdout=fileLog,
        stderr=subprocess.STDOUT,
    )
with open(fileNameLogNoIron) as fileLog:
    logNoIron = fileLog.read()
if status.returncode == 0:
    print("FAILED: localGroupMassMetallicityRelation: model without iron tracked ran, but should have stopped with an error")
    failed = True
elif "iron abundance is required for this analysis" not in logNoIron:
    print(
        "FAILED: localGroupMassMetallicityRelation: model without iron tracked stopped without saying that iron must be tracked"
        f" (see testSuite/{fileNameLogNoIron})"
    )
    failed = True
else:
    print("localGroupMassMetallicityRelation: without iron tracked, the model stops and says that iron must be tracked")

if not failed:
    print("SUCCESS: Local Group relation targets bin census galaxies consistently with the model")
sys.exit(0)
