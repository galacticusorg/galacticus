#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET

# Test migration of parameter files.
# Andrew Benson (ported to Python)

subprocess.run("mkdir -p outputs", shell=True)

# Migrate the test parameter file.
status = subprocess.run(
    "cd ..; ./scripts/aux/parametersMigrate.py testSuite/parameters/parameterMigration.xml testSuite/outputs/parameterMigrated.xml --lastModifiedRevision 6eab8997cd73cb0a474228ade542d133890ad138^",
    shell=True
)
if status.returncode == 0:
    print("SUCCESS: migration of parameter file")
else:
    print("FAILED: migration of parameter file")
    sys.exit(0)

# Parse the migrated parameter file.
tree       = ET.parse("outputs/parameterMigrated.xml")
root       = tree.getroot()

# Check expected state.
failures      = 0
nodeOperators = root.findall(".//nodeOperator/nodeOperator")
if nodeOperators:
    firstOperator = nodeOperators[0]
    if firstOperator.find("massDestructionAbsolute") is None and "massDestructionAbsolute" not in firstOperator.attrib:
        print("FAILED: missing parameter 'massDestructionAbsolute'")
        failures += 1

if root.find(".//spheroidVerySimpleTrackLuminosities") is not None:
    print("FAILED: unremoved parameter 'spheroidVerySimpleTrackLuminosities'")
    failures += 1

# The birth cloud coefficient must have become a column of gas. A coefficient of 0.5 is half the column for which a cloud
# of local interstellar medium metallicity has unit optical depth with the default dust properties, 22.8404 M☉/pc².
birthCloud = root.find(".//dustAttenuation[@value='birthCloud']")
if birthCloud is None:
    print("FAILED: the birthCloud attenuator is missing after migration")
    failures += 1
else:
    if birthCloud.find("coefficient") is not None:
        print("FAILED: unmigrated parameter 'coefficient' remains on birthCloud")
        failures += 1
    column = birthCloud.find("densitySurfaceGas")
    if column is None:
        print("FAILED: missing parameter 'densitySurfaceGas' on birthCloud")
        failures += 1
    elif abs(float(column.get("value")) / (0.5 * 22.8404) - 1.0) > 1.0e-5:
        print(f"FAILED: birthCloud 'densitySurfaceGas' is {column.get('value')}, expected {0.5 * 22.8404:.6e}")
        failures += 1

# The compendium's dust-to-metals ratio must have moved into a dust properties object of its own.
compendium = root.find(".//dustAttenuation[@value='atlasCompendium']")
if compendium is None:
    print("FAILED: the atlasCompendium attenuator is missing after migration")
    failures += 1
else:
    if compendium.find("dustToMetalsRatio") is not None:
        print("FAILED: unmigrated parameter 'dustToMetalsRatio' remains on atlasCompendium")
        failures += 1
    ratio = compendium.find("dustProperties[@value='simple']/dustToMetalsRatio")
    if ratio is None or ratio.get("value") != "0.3":
        print("FAILED: atlasCompendium has no dustProperties object carrying its dust-to-metals ratio")
        failures += 1

# Dynamical friction from the CGM must retain the collisionless Chandrasekhar (1943) treatment that predates the
# `dynamicalFrictionGaseous` class.
gaseous = root.findall("dynamicalFrictionGaseous")
if len(gaseous) != 1 or gaseous[0].get("value") != "chandrasekhar1943":
    print("FAILED: missing 'dynamicalFrictionGaseous' set to 'chandrasekhar1943'")
    failures += 1

# An explicitly given blitz2006 star formation frequency must have been rescaled by 1/1.36, as it now applies to all molecular gas
# (including helium) rather than to molecular hydrogen alone.
frequency = root.find(".//starFormationRateSurfaceDensityDisks[@value='blitz2006']/starFormationFrequencyNormalization")
if frequency is None:
    print("FAILED: missing parameter 'starFormationFrequencyNormalization' of blitz2006")
    failures += 1
elif abs(float(frequency.get("value")) / 1.0e-9 - 1.0) > 1.0e-12:
    print(f"FAILED: blitz2006 'starFormationFrequencyNormalization' is {frequency.get('value')}, expected 1.0e-9")
    failures += 1

# The standard merger tree evolver must retain the absence of satellite deferral that predates the change of the default
# of `fractionTimestepSatelliteMinimum` from 0 to 0.75.
fraction = root.findall("mergerTreeEvolver[@value='standard']/fractionTimestepSatelliteMinimum")
if len(fraction) != 1 or float(fraction[0].get("value")) != 0.0:
    print("FAILED: missing 'fractionTimestepSatelliteMinimum' set to 0 in the standard merger tree evolver")
    failures += 1

# Dynamical friction from the interstellar medium must retain the collisionless treatment (using the `local` kinematics of the
# stars) that predates the `kinematicsDistributionInterstellarMedium` parameter.
interstellar = root.findall("kinematicsDistributionInterstellarMedium")
if len(interstellar) != 1 or interstellar[0].get("value") != "local":
    print("FAILED: missing 'kinematicsDistributionInterstellarMedium' set to 'local'")
    failures += 1
# The removed `relativePosition` ram pressure force must have become `orbitalPosition`, without the hot halo mass distribution
# which `orbitalPosition` does not accept.
force = root.findall("circumgalacticMediumRamPressureForce")
if len(force) != 1 or force[0].get("value") != "orbitalPosition":
    print("FAILED: 'circumgalacticMediumRamPressureForce' not migrated from 'relativePosition' to 'orbitalPosition'")
    failures += 1
elif force[0].find("circumgalacticMediumMassDistribution") is not None:
    print("FAILED: unremoved parameter 'circumgalacticMediumMassDistribution' in 'circumgalacticMediumRamPressureForce'")
    failures += 1

# The Baugh (2005) merger mass movements must retain the major merger mass ratio that predates the change of the default of
# `massRatioMajorMerger` from 0.25 to 0.3.
ratio = root.findall("mergerMassMovements[@value='baugh2005']/massRatioMajorMerger")
if len(ratio) != 1 or float(ratio[0].get("value")) != 0.25:
    print("FAILED: missing 'massRatioMajorMerger' set to 0.25 in the baugh2005 merger mass movements")
    failures += 1
# ... and the bulge-to-total burst criterion that predates the `burstCriterion` parameter.
criterion = root.findall("mergerMassMovements[@value='baugh2005']/burstCriterion")
if len(criterion) != 1 or criterion[0].get("value") != "bulgeToTotal":
    print("FAILED: missing 'burstCriterion' set to 'bulgeToTotal' in the baugh2005 merger mass movements")
    failures += 1

# Hot halo parameters and labels must have been renamed to circumgalactic medium, including the component, references to parameters
# within values, and the labels in radius specifiers (in which the `hotHalo` component type became `CGM`, and then `CGMHot`).
for element in root.iter():
    if isinstance(element.tag, str) and "hotHalo" in element.tag:
        print(f"FAILED: unmigrated parameter '{element.tag}'")
        failures += 1
if root.find("componentCGM") is None:
    print("FAILED: 'componentHotHalo' not migrated to 'componentCGM'")
    failures += 1
for name, expected in (("circumgalacticMediumOutflowReincorporation", "velocityMaximum"),
                       ("circumgalacticMediumRamPressureTimescale"  , "acceleration"   )):
    elements = root.findall(name)
    if len(elements) != 1 or elements[0].get("value") != expected:
        print(f"FAILED: '{name}' not migrated to '{expected}'")
        failures += 1
specifiers         = root.find("nodePropertyExtractor[@value='densityProfile']/radiusSpecifiers")
specifiersExpected = "CGMOuterRadius:all:dark:0.9 radius:CGMHot:gaseous:0.1 radius:CGMCold:gaseous:0.1"
if specifiers is None or specifiers.get("value") != specifiersExpected:
    print("FAILED: labels in 'radiusSpecifiers' not migrated")
    failures += 1
name = root.find("modelParameter/name")
if name is None or name.get("value") != "circumgalacticMediumOutflowReincorporation/timeScale":
    print("FAILED: reference to a parameter in 'modelParameter' not migrated")
    failures += 1

if failures == 0:
    print("SUCCESS: migrated parameter file has the expected content")
