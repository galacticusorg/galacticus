#!/usr/bin/env python3
"""Test that the bound mass of a halo follows the mass of its branch of the merger tree before infall, if orbits are tracked then.

With pre-infall orbits tracked (`trackPreInfallOrbit`) the `satelliteOrbit` node operator changes the bound mass of a halo which is
off the main branch at the rate at which the mass of its branch changes. In the absence of tidal stripping the bound mass at infall
must then be the mass of the infalling halo. This must be so also if orbits are initialized but not evolved (`initializeOnly`).
Previously, the bound mass was not changed in that case, such that at infall it was the mass of the earliest progenitor.

In the merger tree used, the mass of the branch grows from 1e10 to 1e11 Msun, and then falls to 8e10 Msun, before infall. The model
is run with and without `initializeOnly`. Without it, the orbit must evolve after infall, while with it, the orbit must not.

Andrew Benson, Claude
"""
import os
import subprocess
import sys

import h5py
import numpy as np

# Mass of the infalling halo [Msun], as given in the merger tree file, and the time of infall [Gyr].
massInfall        = 8.0e10
timeInfall        = 10.0
toleranceRelative = 1.0e-3

os.makedirs("outputs", exist_ok=True)
with open("parameters/satellitePreInfallBoundMass.xml") as fileBase:
    parametersBase = fileBase.read()

for initializeOnly in (True, False):
    value          = "true" if initializeOnly else "false"
    label          = f"initializeOnly={value}"
    fileRoot       = f"testSuite/outputs/satellitePreInfallBoundMass_{value}"
    fileModel      = os.path.join("..", f"{fileRoot}.hdf5")
    # Build the parameter file, and run the model.
    parameters = parametersBase.replace("testSuite/outputs/satellitePreInfallBoundMass.hdf5", f"{fileRoot}.hdf5")
    parameters = parameters    .replace('<initializeOnly value="true"/>', f'<initializeOnly value="{value}"/>')
    with open(os.path.join("..", f"{fileRoot}.xml"), "w") as fileOut:
        fileOut.write(parameters)
    if os.path.exists(fileModel):
        os.remove(fileModel)
    with open(os.path.join("..", f"{fileRoot}.log"), "w") as log:
        status = subprocess.run(f"cd ..; ./Galacticus.exe {fileRoot}.xml", shell=True, stdout=log, stderr=subprocess.STDOUT)
    if status.returncode != 0 or not os.path.exists(fileModel):
        print(f"FAILED: model did not complete ({label}; return code {status.returncode}); see {fileRoot}.log")
        continue
    # Extract the properties of the infalling halo at each output. It is the only halo other than that of the main branch, and is
    # always the less massive of the two.
    positions = []
    with h5py.File(fileModel, "r") as model:
        for output in sorted(model["Outputs"].values(), key=lambda output: output.attrs["outputTime"]):
            time        = output.attrs["outputTime"]
            description = f"{label}, t = {time:.1f} Gyr"
            nodeData    = output["nodeData"]
            if len(nodeData["basicMass"]) != 2:
                print(f"FAILED: expected two halos, but found {len(nodeData['basicMass'])} ({description})")
                continue
            i           = np.argmin(nodeData["basicMass"][:])
            isSatellite = nodeData["nodeIsIsolated"][i] == 0
            if isSatellite != (time > timeInfall):
                print(f"FAILED: the halo did not fall in at the expected time ({description}), so the check is not sensitive")
                continue
            massBound    = nodeData["satelliteBoundMass"][i]
            massExpected = massInfall if isSatellite else nodeData["basicMass"][i]
            if np.isclose(massBound, massExpected, rtol=toleranceRelative):
                print(f"SUCCESS: the bound mass is that of the halo, {massExpected:.3e} Msun ({description})")
            else:
                print(f"FAILED: the bound mass is {massBound:.3e} Msun, but should be {massExpected:.3e} Msun ({description})")
            if isSatellite:
                positions.append([nodeData[f"satellitePosition{axis}"][i] for axis in "XYZ"])
    # Check that the orbit evolved after infall only if it should.
    if len(positions) != 2:
        print(f"FAILED: the satellite was not found at both outputs after infall ({label})")
    elif np.array_equal(positions[0], positions[1]) == initializeOnly:
        print(f"SUCCESS: the orbit {'did not evolve' if initializeOnly else 'evolved'} after infall ({label})")
    else:
        print(f"FAILED: the orbit {'evolved' if initializeOnly else 'did not evolve'} after infall ({label})")
sys.exit(0)
