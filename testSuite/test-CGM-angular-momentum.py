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
# operator). Gas accreted into the CGM carrying that negative angular momentum must remove no more than the CGM gas's own
# specific angular momentum per unit mass accreted, and gas removed from the CGM must carry the specific angular momentum of the
# CGM gas. Previously ~5-10% of halos holding hot gas ended up with non-positive angular momentum, which switches off their
# cooling and heating.
#
# The CGM angular momentum can legitimately decay towards zero while its mass remains significant (if its halo's angular
# momentum keeps decreasing as it grows). It may then be slightly negative, by an amount set by the tolerances of the ODE solver,
# so a small tolerance is allowed for nodes with significant hot gas also.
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
toleranceAngularMomentum            = 1.0e-8
# Tolerance on negative angular momentum (per unit halo mass) of nodes with significant hot gas [Mpc km/s]. This is about 1% of
# the absolute tolerance scale of the ODE solver for hot halo angular momentum (per unit halo mass), and is far smaller than the
# angular momenta (per unit halo mass) which were previously found, which were comparable to the specific angular momentum of the
# halo times the hot gas fraction (~1e-2 Mpc km/s).
toleranceAngularMomentumSignificant = 1.0e-4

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
            # Nodes holding a significant mass of hot gas (compared to their halo mass) must not have negative angular momentum,
            # beyond a tolerance set by the ODE solver's tolerances. Nodes with less, or no, hot gas must not have negative angular
            # momentum, unless their hot gas mass is itself negative (allowed in some models), beyond a smaller tolerance.
            hasMass         = mass > fractionMassMinimum*massHalo
            hasNoMass       = (mass >= 0.0) & ~hasMass
            countNodes     += np.count_nonzero(hasMass)
            isNegative      = (hasMass & (angularMomentum < -toleranceAngularMomentumSignificant*massHalo)) | (hasNoMass & (angularMomentum < -toleranceAngularMomentum*massHalo))
            countNegative  += np.count_nonzero(isNegative)
            if np.any(isNegative):
                print(f"    {outputName}: {np.count_nonzero(isNegative)} nodes, e.g. hot mass {mass[isNegative][0]} with angular momentum {angularMomentum[isNegative][0]}")
    if countNodes == 0:
        print(f"FAILED: CGM angular momentum [{name}] - no nodes contain hot gas")
    elif countNegative > 0:
        print(f"FAILED: CGM angular momentum [{name}] - {countNegative} nodes have negative angular momentum")
    else:
        print(f"SUCCESS: CGM angular momentum [{name}] - non-negative in all {countNodes} nodes with significant hot gas")
sys.exit(0)
