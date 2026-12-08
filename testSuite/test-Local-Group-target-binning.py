#!/usr/bin/env python3
"""Test the observed targets of the Local Group mass-size, mass-velocity dispersion, and mass-metallicity relations.

Each of these analyses bins the Local Group census galaxies by stellar mass, and computes the mean (logarithmic size, logarithmic
velocity dispersion, or [Fe/H]) in each bin as its target. The model side of each analysis uses bins of width one dex centered on
log10(M*/Msun) = 3, 4, ..., 9, so a galaxy belongs to a bin if its mass lies within half a bin width of the bin center. This test
runs a model which evolves no forests (the targets are computed when the analyses are constructed, and written when they are
finalized), then recomputes the mean in each bin directly from the Local Group database, and checks that the two agree.
Previously, galaxies between 0.5 and 1.5 bin widths below the first bin center (e.g. Segue (I) and Draco II) were placed in the
first bin, because the bin index was computed by truncation toward zero.

Andrew Benson, Claude
"""

import math
import os
import subprocess
import sys
import xml.etree.ElementTree as ET

import h5py
import numpy as np

# Means are sums of database values, so agreement should be at round-off level.
toleranceFractional = 1.0e-6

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


def propertyValue(galaxy, name):
    """Return the value of the named property of a galaxy, or None if it has no single measured value (e.g. only a limit)."""
    elements = galaxy.findall(name)
    if len(elements) != 1 or elements[0].get("value") is None:
        return None
    return float(elements[0].get("value"))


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

# Each analysis: (group name, target dataset, database property, whether the target is the logarithm of the property).
analyses = [
    ("localGroupMassSizeRelation"              , "radiusHalfMassMeanTarget"    , "radiusHalfLight"          , True ),
    ("localGroupMassVelocityDispersionRelation", "velocityDispersionMeanTarget", "velocityDispersionStellar", True ),
    ("localGroupMassMetallicityRelation"       , "metallicityMeanTarget"       , "metallicityStellar"       , False),
]
failed = False
with h5py.File(fileNameModel, "r") as fileModel:
    for groupName, datasetName, propertyName, isLogarithmic in analyses:
        # Recompute the target mean in each bin.
        values = [[] for center in massLogarithmicCenters]
        for galaxy in galaxies:
            mass  = propertyValue(galaxy, "massStellar" )
            value = propertyValue(galaxy, propertyName  )
            if mass is None or value is None:
                continue
            massLogarithmic = math.log10(mass)
            for i, center in enumerate(massLogarithmicCenters):
                if center - 0.5 * massLogarithmicWidth <= massLogarithmic < center + 0.5 * massLogarithmicWidth:
                    values[i].append(math.log10(value) if isLogarithmic else value)
        centersExpected = np.array([center for center, valuesBin in zip(massLogarithmicCenters, values) if valuesBin])
        meansExpected   = np.array([np.mean(valuesBin)  for valuesBin in values                          if valuesBin])
        # Read the target from the model.
        group           = fileModel[f"analyses/{groupName}"]
        centers         = np.log10(group["massStellar"][:])
        means           = group[datasetName][:]
        if len(centers) != len(centersExpected) or np.any(np.abs(centers - centersExpected) > 1.0e-6):
            print(f"FAILED: {groupName}: target bins {centers} differ from expected {centersExpected}")
            failed = True
            continue
        if np.any(np.abs(means - meansExpected) > toleranceFractional * np.abs(meansExpected)):
            print(f"FAILED: {groupName}: target means {means} differ from expected {meansExpected}")
            failed = True
            continue
        print(f"{groupName}: target means agree with the database in all {len(centers)} non-empty bins")
if not failed:
    print("SUCCESS: Local Group relation targets bin census galaxies consistently with the model")
sys.exit(0)
