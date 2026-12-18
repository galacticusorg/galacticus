#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Check that radius specifiers of the form "galacticLightFraction{<fraction>}{<luminosity>}" are accepted and resolve to the
# radius enclosing the given fraction of the light. The stellar half-light radius (all components) is output by the massProfile
# extractor alongside the stellar half-mass radius. Within a single component luminosity is proportional to mass, so for galaxies
# with stars only in the disk the two radii must agree, while for galaxies with both a disk and a spheroid (whose mass-to-light
# ratios differ) they must differ. Also for the same reason, the light enclosed by the half-light radius is
#   L(<r) = (L_d/M_d) M_d(<r) + (L_s/M_s) M_s(<r),
# where the stellar masses of the disk and spheroid enclosed by that radius are also output by the massProfile extractor. This
# must be half of the total light.
#
# Also check that specifiers with the wrong number of brace-enclosed arguments for their type (a stray luminosity on a mass
# fraction, a light fraction with no luminosity, or too many arguments) are rejected with a message which says so.
# Andrew Benson, Claude (12-December-2026)

subprocess.run("mkdir -p outputs",shell=True)
ET.register_namespace("xi","http://www.w3.org/2001/XInclude")
tree       = ET.parse("parameters/checkpointingNoCheckpoints.xml")
parameters = tree.getroot()
parameters.find("outputFileName").set("value","testSuite/outputs/radiusSpecifierLightFraction.hdf5")
luminosity = "Buser_V:observed:z0.0000"
specifiers = [
    "stellarMassFraction{0.5}:all:stellar:1.0",
    "galacticLightFraction{0.5}{"+luminosity+"}:all:stellar:1.0",
    "galacticLightFraction{0.5}{"+luminosity+"}:disk:stellar:1.0",
    "galacticLightFraction{0.5}{"+luminosity+"}:spheroid:stellar:1.0"
]
for extractor in parameters.iter("nodePropertyExtractor"):
    if extractor.get("value") == "massProfile":
        extractor.find("radiusSpecifiers").set("value"," ".join(specifiers))
        ET.SubElement(extractor,"includeRadii",{"value": "true"})
tree.write("outputs/radiusSpecifierLightFraction.xml")

# Run the model.
log    = open("outputs/test-radius-specifier-light-fraction.log","w")
status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/radiusSpecifierLightFraction.xml",stdout=log,stderr=log,shell=True)
log.close()
if status.returncode != 0 or subprocess.run("grep -q -i -e fatal -e aborted outputs/test-radius-specifier-light-fraction.log",shell=True).returncode == 0:
    print("FAILED: model run:")
    subprocess.run("cat outputs/test-radius-specifier-light-fraction.log",shell=True)
    sys.exit(0)
print("SUCCESS: model run")

with h5py.File("outputs/radiusSpecifierLightFraction.hdf5","r") as model:
    nodes        = model["Outputs/Output1/nodeData"]
    radii              = nodes["massProfileRadius"                          ][:]
    massEnclosed       = nodes["massProfile"                                ][:]
    massDisk           = nodes["diskMassStellar"                            ][:]
    massSpheroid       = nodes["spheroidMassStellar"                        ][:]
    luminosityDisk     = nodes["diskLuminositiesStellar:"    +luminosity][:]
    luminositySpheroid = nodes["spheroidLuminositiesStellar:"+luminosity][:]
massTotal = massDisk+massSpheroid
both      = (massTotal > 1.0e6) & (massDisk > 0.05*massTotal) & (massSpheroid > 0.05*massTotal)
single    = (massTotal > 1.0e6) & (massSpheroid <= 0.0)
if np.count_nonzero(both) == 0 or np.count_nonzero(single) == 0:
    print("FAILED: no galaxies with both a disk and a spheroid, or none with only a disk")
    sys.exit(0)
if np.all(radii[both|single,1] > 0.0):
    print(f"SUCCESS: half-light radii are positive for all {np.count_nonzero(both|single)} galaxies with stars")
else:
    print(f"FAILED: half-light radii are not positive for {np.count_nonzero(radii[both|single,1] <= 0.0)} of {np.count_nonzero(both|single)} galaxies with stars")
difference = np.abs(radii[single,1]/radii[single,0]-1.0)
if np.all(difference < 1.0e-3):
    print(f"SUCCESS: half-light and half-mass radii agree for all {np.count_nonzero(single)} disk-only galaxies")
else:
    print(f"FAILED: half-light and half-mass radii differ for {np.count_nonzero(difference >= 1.0e-3)} of {np.count_nonzero(single)} disk-only galaxies (maximum fractional difference {np.max(difference):.3e})")
difference = np.abs(radii[both,1]/radii[both,0]-1.0)
if np.all(difference > 1.0e-6):
    print(f"SUCCESS: half-light and half-mass radii differ for all {np.count_nonzero(both)} disk+spheroid galaxies (minimum fractional difference {np.min(difference):.3e})")
else:
    print(f"FAILED: half-light and half-mass radii are the same for {np.count_nonzero(difference <= 1.0e-6)} of {np.count_nonzero(both)} disk+spheroid galaxies")
luminosityTotal    = luminosityDisk[both]+luminositySpheroid[both]
luminosityEnclosed = +luminosityDisk    [both]/massDisk    [both]*massEnclosed[both,2] \
                     +luminositySpheroid[both]/massSpheroid[both]*massEnclosed[both,3]
difference         = np.abs(luminosityEnclosed/luminosityTotal-0.5)/0.5
if np.all(difference < 1.0e-3):
    print(f"SUCCESS: half-light radii enclose half of the light for all {np.count_nonzero(both)} disk+spheroid galaxies (maximum fractional difference {np.max(difference):.3e})")
else:
    print(f"FAILED: half-light radii do not enclose half of the light for {np.count_nonzero(difference >= 1.0e-3)} of {np.count_nonzero(both)} disk+spheroid galaxies (maximum fractional difference {np.max(difference):.3e})")

# Malformed specifiers, each with the message expected on rejecting it.
malformed = [
    ("stellarMassFraction{0.5}{"       +luminosity+"}:all:stellar:1.0"           , "`stellarMassFraction` takes one argument, `{<fraction>}`, but 2 were given"                ),
    ("galacticMassFraction{0.5}{"      +luminosity+"}:all:stellar:1.0"           , "`galacticMassFraction` takes one argument, `{<fraction>}`, but 2 were given"               ),
    ("satelliteBoundMassFraction{0.5}{"+luminosity+"}:all:stellar:1.0"           , "`satelliteBoundMassFraction` takes one argument, `{<fraction>}`, but 2 were given"         ),
    ("galacticLightFraction{0.5}:all:stellar:1.0"                                , "`galacticLightFraction` takes two arguments, `{<fraction>}{<luminosity>}`, but 1 was given"),
    ("galacticLightFraction{0.5}{"     +luminosity+"}{"+luminosity+"}:all:stellar:1.0", "`galacticLightFraction` takes two arguments, `{<fraction>}{<luminosity>}`, but 3 were given")
]
for i, (specifier, expected) in enumerate(malformed):
    for extractor in parameters.iter("nodePropertyExtractor"):
        if extractor.get("value") == "massProfile":
            extractor.find("radiusSpecifiers").set("value",specifier)
    parameters.find("outputFileName").set("value",f"testSuite/outputs/radiusSpecifierMalformed{i}.hdf5")
    tree.write(f"outputs/radiusSpecifierMalformed{i}.xml")
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/outputs/radiusSpecifierMalformed{i}.xml",stdout=subprocess.PIPE,stderr=subprocess.STDOUT,shell=True,text=True)
    if status.returncode != 0 and "Failed to parse radius specifier" in status.stdout and expected in status.stdout:
        print(f"SUCCESS: malformed specifier '{specifier}' rejected as expected")
    else:
        print(f"FAILED: malformed specifier '{specifier}' was not rejected with the expected message ('{expected}'); exit status {status.returncode}, output ends:")
        print("\n".join(status.stdout.splitlines()[-20:]))
sys.exit(0)
