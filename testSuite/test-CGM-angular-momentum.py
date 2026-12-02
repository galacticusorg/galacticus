#!/usr/bin/env python3
import os
import shutil
import subprocess
import sys
import h5py
import numpy as np
from lxml import etree

# Check that the angular momentum of the CGM (hot halo) can not become negative while its mass is positive.
# Andrew Benson, Claude (01-December-2026)
#
# The specific angular momentum of material accreted by a halo, computed from the change in its angular momentum, is negative
# whenever the halo's angular momentum decreases as it grows (as happens when its spin is redrawn by the haloAngularMomentumRandom
# operator). Gas accreted into the CGM must not carry that negative angular momentum, and gas removed from the CGM must carry the
# specific angular momentum of the CGM gas. Previously ~5-10% of halos holding hot gas ended up with non-positive angular
# momentum, which switches off their cooling and heating.
#
# Two variants of the quick test model are run:
#  * "spinRedraws": the quick test model (which redraws spins) with more trees and several outputs;
#  * "noNegativeCGM": as above, with halo masses perturbed so that halos sometimes lose mass, and negative CGM masses not
#    allowed. With negative CGM masses not allowed, rates of accretion of angular momentum (and chemicals) must be skipped when
#    those of mass are, or an empty hot halo acquires negative angular momentum.

def makeVariant(name, perturbed):
    # Build the parameter file for a variant of the quick test model, and return its path (relative to the Galacticus root).
    parameters = etree.parse("../parameters/quickTest.xml")
    root       = parameters.getroot()
    root.find("mergerTreeBuildMasses/treesPerDecade").set("value", "20")
    outputTimes = root.find("outputTimes")
    if outputTimes is not None:
        root.remove(outputTimes)
    outputTimes = etree.SubElement(root, "outputTimes", value="list")
    etree.SubElement(outputTimes, "redshifts", value="0.0 0.5 1.0 2.0")
    outputFileName = root.find("outputFileName")
    if outputFileName is None:
        outputFileName = etree.SubElement(root, "outputFileName")
    outputFileName.set("value", f"testSuite/outputs/{name}.hdf5")
    if perturbed:
        # Perturb halo masses (independently, by 10%) so that halos sometimes lose mass, allow negative accretion, and do not
        # allow negative CGM masses.
        constructor = root.find("mergerTreeConstructor")
        operator    = etree.Element("mergerTreeOperator", value="perturbMasses")
        massError   = etree.SubElement(operator, "nbodyHaloMassError", value="powerLaw")
        for parameter, value in (("normalization", "0.1"), ("exponent", "0.0"), ("fractionalErrorHighMass", "0.1")):
            etree.SubElement(massError, parameter, value=value)
        root.insert(root.index(constructor)+1, operator)
        accretion       = root.find("accretionHalo")
        negativeAllowed = accretion.find("accretionNegativeAllowed")
        if negativeAllowed is None:
            negativeAllowed = etree.SubElement(accretion, "accretionNegativeAllowed")
        negativeAllowed.set("value", "true")
        root.find(".//nodeOperator[@value='CGMAccretion']/allowNegativeCGMMass").set("value", "false")
    os.makedirs("outputs", exist_ok=True)
    parameterFile = f"outputs/{name}.xml"
    parameters.write(parameterFile)
    return f"testSuite/{parameterFile}"

# Hot gas masses below this fraction of the halo mass are not considered significant.
fractionMassMinimum      = 1.0e-6
# Tolerance on negative angular momentum (per unit halo mass) of nodes with no significant hot gas [Mpc km/s].
toleranceAngularMomentum = 1.0e-8

for name, perturbed in (("CGMAngularMomentumSpinRedraws", False), ("CGMAngularMomentumNoNegativeCGM", True)):
    if os.path.exists(f"outputs/{name}.hdf5"):
        os.remove(f"outputs/{name}.hdf5")
    status = subprocess.run(f"cd ..; ./Galacticus.exe {makeVariant(name, perturbed)}", shell=True)
    if status.returncode != 0 or not os.path.exists(f"outputs/{name}.hdf5"):
        print(f"FAILED: model run [{name}]")
        continue
    print(f"SUCCESS: model run [{name}]")
    countNodes    = 0
    countNegative = 0
    with h5py.File(f"outputs/{name}.hdf5", "r") as model:
        for outputName, output in model["Outputs"].items():
            nodeData        = output["nodeData"]
            mass            = nodeData["hotHaloMass"           ][:]
            angularMomentum = nodeData["hotHaloAngularMomentum"][:]
            massHalo        = nodeData["basicMass"             ][:]
            # Nodes holding a significant mass of hot gas (compared to their halo mass) must have positive angular momentum. Nodes
            # with less, or no, hot gas must not have negative angular momentum, unless their hot gas mass is itself negative
            # (allowed in some models), or is so small that its angular momentum is set by the ODE solver's tolerances.
            hasMass         = mass > fractionMassMinimum*massHalo
            hasNoMass       = (mass >= 0.0) & ~hasMass
            countNodes     += np.count_nonzero(hasMass)
            isNegative      = (hasMass & (angularMomentum <= 0.0)) | (hasNoMass & (angularMomentum < -toleranceAngularMomentum*massHalo))
            countNegative  += np.count_nonzero(isNegative)
            if np.any(isNegative):
                print(f"    {outputName}: {np.count_nonzero(isNegative)} nodes, e.g. hot mass {mass[isNegative][0]} with angular momentum {angularMomentum[isNegative][0]}")
    if countNodes == 0:
        print(f"FAILED: CGM angular momentum [{name}] - no nodes contain hot gas")
    elif countNegative > 0:
        print(f"FAILED: CGM angular momentum [{name}] - {countNegative} nodes have non-positive angular momentum with significant hot gas, or negative angular momentum with none")
    else:
        print(f"SUCCESS: CGM angular momentum [{name}] - positive in all {countNodes} nodes with significant hot gas")
sys.exit(0)
