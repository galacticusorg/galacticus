#!/usr/bin/env python3
"""Check that a tabulated total transfer function may have a baryon component which passes through zero.

Below the baryonic Jeans scale the baryon transfer function oscillates, and those computed by CLASS at z=0 go negative at the
highest wavenumbers, while the total transfer function, dominated by the dark matter, stays positive. The `file` transfer
function (from which `CAMB` and `CLASSCDM` inherit) once required each component to be positive, so it either aborted for such a
file, or (with `acceptNegativeValues`) took the absolute value of the baryon component before summing, which is wrong. (`CAMB` and
`CLASSCDM` never set `acceptNegativeValues` at all, so which of those happened depended on the build.)

This writes three transfer function files on the wavenumbers of the Millennium gas simulation's, whose dark matter transfer
function they use:

    negativeBaryons: the baryon transfer function is that of the dark matter times cos(k/50 Mpc^-1), so is negative at k > 78 Mpc^-1
    combined       : the dark matter transfer function is the total, (Omega_c T_c + Omega_b T_b)/Omega_m, of negativeBaryons
    negativeTotal  : as negativeBaryons, but with a baryon transfer function ten times larger, so that the total is also negative

and checks that the total transfer function of negativeBaryons is that of combined (read as a dark matter transfer function),
and that negativeTotal is still rejected, with advice to set `acceptNegativeValues`.

Andrew Benson, with assistance from Claude.
"""
import os
import subprocess
import sys

import h5py
import numpy as np

fileReference = os.path.join(os.environ.get("GALACTICUS_DATA_PATH", ""), "static", "largeScaleStructure",
                             "transferFunctionMillGas.hdf5")
datasetName   = "transferFunctionZ0.0000"
os.makedirs("outputs", exist_ok=True)

if not os.path.exists(fileReference):
    print(f"FAILED: the reference transfer function file '{fileReference}' was not found")
    sys.exit(0)
with h5py.File(fileReference, "r") as f:
    wavenumber         = f["wavenumber"][:]
    transferDarkMatter = f["darkMatter"][datasetName][:]
    cosmology          = dict(f["parameters"].attrs)
OmegaMatter = cosmology["OmegaMatter"]
OmegaBaryon = cosmology["OmegaBaryon"]


def writeFile(name, transferDarkMatter_, transferBaryons_=None):
    """Write a transfer function file in the format read by the `file` transfer function class."""
    fileName = os.path.abspath(os.path.join("outputs", f"transferFunctionNegativeBaryons_{name}.hdf5"))
    with h5py.File(fileName, "w") as f:
        f.attrs["fileFormat"] = np.int32(2)
        f.attrs["description"] = f"Synthetic transfer function for test-transfer-function-negative-baryons.py ({name})."
        f.create_dataset("wavenumber", data=wavenumber)
        f.create_group("darkMatter").create_dataset(datasetName, data=transferDarkMatter_)
        if transferBaryons_ is not None:
            f.create_group("baryons").create_dataset(datasetName, data=transferBaryons_)
        parameters = f.create_group("parameters")
        for key, value in cosmology.items():
            parameters.attrs[key] = value
        extrapolation = f.create_group("extrapolation").create_group("wavenumber")
        extrapolation.attrs["low" ] = np.bytes_("fix"        )
        extrapolation.attrs["high"] = np.bytes_("extrapolate")
    return fileName


def run(name, fileName, transferFunctionType):
    """Run the power spectrum task with the given transfer function file. Returns the transfer function (or None) and the log."""
    outputFile    = os.path.join("outputs", f"transferFunctionNegativeBaryons_{name}_output.hdf5")
    parameterFile = os.path.join("outputs", f"transferFunctionNegativeBaryons_{name}.xml")
    with open(parameterFile, "w") as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8"?>
<parameters>
  <formatVersion>2</formatVersion>
  <task value="powerSpectra">
    <pointsPerDecade   value="20"    />
    <wavenumberMinimum value="1.0e-3"/>
    <wavenumberMaximum value="5.0e+2"/>
  </task>
  <cosmologyParameters value="simple">
    <HubbleConstant  value="{cosmology['HubbleConstant' ]}"/>
    <OmegaMatter     value="{cosmology['OmegaMatter'    ]}"/>
    <OmegaDarkEnergy value="{cosmology['OmegaDarkEnergy']}"/>
    <OmegaBaryon     value="{cosmology['OmegaBaryon'    ]}"/>
    <temperatureCMB  value="{cosmology['temperatureCMB' ]}"/>
  </cosmologyParameters>
  <cosmologyFunctions value="matterLambda"/>
  <transferFunction value="file">
    <fileName             value="{fileName}"/>
    <redshift             value="0.0"/>
    <transferFunctionType value="{transferFunctionType}"/>
  </transferFunction>
  <outputFileName value="testSuite/{outputFile}"/>
  <outputTimes value="list">
    <redshifts value="0.0"/>
  </outputTimes>
</parameters>
""")
    if os.path.exists(outputFile):
        os.remove(outputFile)
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/{parameterFile}", shell=True, capture_output=True)
    log    = status.stdout.decode(errors="replace") + status.stderr.decode(errors="replace")
    if status.returncode != 0 or not os.path.exists(outputFile):
        return None, log
    with h5py.File(outputFile, "r") as f:
        return f["Outputs/Output1/transferFunction"][:], log


transferBaryons = transferDarkMatter * np.cos(wavenumber / 50.0)
transferTotal   = (transferDarkMatter * (OmegaMatter - OmegaBaryon) + transferBaryons * OmegaBaryon) / OmegaMatter
transferBaryonsLarge = 10.0 * transferBaryons
transferTotalLarge   = (transferDarkMatter * (OmegaMatter - OmegaBaryon) + transferBaryonsLarge * OmegaBaryon) / OmegaMatter
if not (np.any(transferBaryons < 0.0) and np.all(transferTotal > 0.0) and np.any(transferTotalLarge < 0.0)):
    print("FAILED: the synthetic transfer functions do not have the intended signs, so nothing is being tested")
    sys.exit(0)

fileNegativeBaryons = writeFile("negativeBaryons", transferDarkMatter, transferBaryons     )
fileCombined        = writeFile("combined"       , transferTotal                            )
fileNegativeTotal   = writeFile("negativeTotal"  , transferDarkMatter, transferBaryonsLarge)

transferNegativeBaryons, logNegativeBaryons = run("negativeBaryonsRun", fileNegativeBaryons, "total"     )
transferCombined       , logCombined        = run("combinedRun"       , fileCombined       , "darkMatter")
transferNegativeTotal  , logNegativeTotal   = run("negativeTotalRun"  , fileNegativeTotal  , "total"     )

if transferCombined is None:
    print("FAILED: the model did not run for the combined (dark matter only) transfer function file:")
    print(logCombined[-2000:])
    sys.exit(0)
if transferNegativeBaryons is None:
    print("FAILED: a total transfer function whose baryon component (but not the total) is negative at high wavenumbers was"
          " rejected:")
    print(logNegativeBaryons[-2000:])
else:
    difference = float(np.max(np.abs(transferNegativeBaryons / transferCombined - 1.0)))
    if difference > 1.0e-6:
        print(f"FAILED: the total transfer function differs, by up to {difference:.2e}, from that combined with the signs of its"
              " components")
    else:
        print(f"SUCCESS: a total transfer function whose baryon component is negative at high wavenumbers is accepted, and"
              f" combined with the signs of its components (maximum difference {difference:.2e})")

if transferNegativeTotal is not None:
    print("FAILED: a total transfer function which is negative at high wavenumbers was accepted")
elif "total transfer function contains points at which T(k) < 0" not in logNegativeTotal \
        or "acceptNegativeValues" not in logNegativeTotal:
    print("FAILED: a total transfer function which is negative at high wavenumbers was rejected, but not with the expected"
          " message:")
    print(logNegativeTotal[-2000:])
else:
    print("SUCCESS: a total transfer function which is negative at high wavenumbers is rejected, with advice to set"
          " acceptNegativeValues")

sys.exit(0)
