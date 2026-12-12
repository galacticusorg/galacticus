#!/usr/bin/env python3
# Test of [O/Fe] vs. [Fe/H] in a closed-box model of an isolated galaxy, against a literature one-zone chemical evolution model.
#
# A disk of primordial gas forms stars at a rate M_gas/τ (τ = 1, 3 and 10 Gyr), with no inflow or outflow, using
# noninstantaneous recycling, the standard compilation of stellar properties, a Chabrier (2001) IMF, and the Nagashima et
# al. (2005) Type Ia supernova model. The gas-phase [O/Fe] as a function of [Fe/H] is compared with that of a one-zone model
# with the same star formation history, using the fiducial yields and Type Ia delay-time distribution of Weinberg, Andrews &
# Freudenburg (2017; ApJ; 837; 183; their Section 2.2 and Table 1): core-collapse yields m_O=0.015 and m_Fe=0.0012, a Type Ia
# iron yield m_Fe=0.0017 (integrated over all time) with an exponential delay-time distribution of timescale 1.5 Gyr after a
# minimum delay of 0.15 Gyr, and instantaneous recycling of a fraction r=0.4. Both are put on the solar scale of that paper
# (Z_O=0.0056, Z_Fe=0.0012 by mass), and [X/Y] is defined by mass fractions.
#
# The two models make different assumptions (Galacticus integrates metallicity-dependent yields and stellar lifetimes over the
# IMF), so only approximate agreement is expected: the test requires the gas-phase [O/Fe] to match to within a tolerance over
# the range of [Fe/H] in which Type Ia supernovae bring [O/Fe] down from its core-collapse plateau.
# Andrew Benson (10-December-2026)
import subprocess
import sys
import numpy as np
import h5py
import xml.etree.ElementTree as ET

# Solar abundances (mass fractions) of Weinberg, Andrews & Freudenburg (2017; Table 1).
massFractionOxygenSolar = 0.0056
massFractionIronSolar   = 0.0012
# Star formation timescales (Gyr) to test.
timescales              = [1.0, 3.0, 10.0]
# Range of [Fe/H] over which [O/Fe] is compared, and the tolerance (dex) on the difference.
abundanceIronMinimum    = -1.5
abundanceIronMaximum    = +0.2
tolerance               =  0.15

def referenceModel(timescale, timeStart=0.5, timeEnd=13.8, timeStep=1.0e-3):
    # One-zone closed-box model with the fiducial prescriptions of Weinberg, Andrews & Freudenburg (2017).
    yieldOxygenCoreCollapse = 0.015
    yieldIronCoreCollapse   = 0.0012
    yieldIronTypeIa         = 0.0017
    timeDelayTypeIa         = 0.15
    timescaleTypeIa         = 1.5
    fractionRecycled        = 0.4
    countSteps              = int((timeEnd-timeStart)/timeStep)
    # Delay-time distribution, normalized to unit integral over all time (as their Type Ia yield is integrated over all time).
    ages                    = timeStep*(np.arange(countSteps)+0.5)
    delayTimeDistribution   = np.where(ages >= timeDelayTypeIa, np.exp(-(ages-timeDelayTypeIa)/timescaleTypeIa)/timescaleTypeIa, 0.0)
    massGas                 = 1.0
    massOxygen              = 0.0
    massIron                = 0.0
    rateStarFormation       = np.zeros(countSteps)
    abundances              = np.zeros((countSteps, 3))
    for i in range(countSteps):
        rateStarFormation[i] = massGas/timescale
        rateIronTypeIa       = yieldIronTypeIa*np.sum(rateStarFormation[:i+1][::-1]*delayTimeDistribution[:i+1])*timeStep
        massOxygen          += (-(1.0-fractionRecycled)*massOxygen/massGas*rateStarFormation[i]+yieldOxygenCoreCollapse*rateStarFormation[i]               )*timeStep
        massIron            += (-(1.0-fractionRecycled)*massIron  /massGas*rateStarFormation[i]+yieldIronCoreCollapse  *rateStarFormation[i]+rateIronTypeIa)*timeStep
        massGas             += - (1.0-fractionRecycled)                   *rateStarFormation[i]                                                             *timeStep
        abundances[i]        = [timeStart+(i+1)*timeStep, massOxygen/massGas, massIron/massGas]
    return abundances

def ratios(massFractionOxygen, massFractionIron):
    abundanceIron       = np.log10(massFractionIron/massFractionIronSolar)
    abundanceOxygenIron = np.log10((massFractionOxygen/massFractionIron)/(massFractionOxygenSolar/massFractionIronSolar))
    return abundanceIron, abundanceOxygenIron

subprocess.run("mkdir -p outputs", shell=True)
for timescale in timescales:
    label = f"tau{timescale:.0f}"
    # Write a parameter file with this star formation timescale.
    tree       = ET.parse("parameters/alphaFeClosedBox.xml")
    parameters = tree.getroot()
    parameters.find("starFormationRateDisks/starFormationTimescale/timescale").set("value", f"{timescale}")
    parameters.find("outputFileName").set("value", f"testSuite/outputs/alphaFeClosedBox_{label}.hdf5")
    tree.write(f"outputs/alphaFeClosedBox_{label}.xml", encoding="UTF-8", xml_declaration=True)
    # Run the model.
    logFileName = f"outputs/alphaFeClosedBox_{label}.log"
    with open(logFileName, "w") as logFile:
        status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/outputs/alphaFeClosedBox_{label}.xml", shell=True, stdout=logFile, stderr=subprocess.STDOUT)
    if status.returncode != 0:
        print(f"FAILED: model run (τ={timescale} Gyr); log follows:")
        with open(logFileName) as logFile:
            print(logFile.read())
        continue
    # Read the gas-phase abundances at each output.
    with h5py.File(f"outputs/alphaFeClosedBox_{label}.hdf5", "r") as model:
        outputs           = model["Outputs"]
        # Order outputs by time (HDF5 lists "Output10" before "Output2").
        names             = sorted(outputs, key=lambda name: int(name.removeprefix("Output")))
        massGas           = np.array([outputs[name]["nodeData/diskMassGas"        ][0] for name in names])
        massOxygen        = np.array([outputs[name]["nodeData/diskAbundancesGasO" ][0] for name in names])
        massIron          = np.array([outputs[name]["nodeData/diskAbundancesGasFe"][0] for name in names])
    hasIron                                  = massIron > 0.0
    abundanceIronModel, abundanceOxygenIronModel = ratios(massOxygen[hasIron]/massGas[hasIron], massIron[hasIron]/massGas[hasIron])
    # Compute the reference model, and interpolate its [O/Fe] to the [Fe/H] of each model output ([Fe/H] increases
    # monotonically in both).
    reference                                = referenceModel(timescale)
    abundanceIronReference, abundanceOxygenIronReference = ratios(reference[1:,1], reference[1:,2])
    inRange                                  = (abundanceIronModel >= abundanceIronMinimum) & (abundanceIronModel <= abundanceIronMaximum)
    if np.count_nonzero(inRange) < 5:
        print(f"FAILED: too few model outputs (τ={timescale} Gyr) with {abundanceIronMinimum} ≤ [Fe/H] ≤ {abundanceIronMaximum}")
        continue
    difference                               = abundanceOxygenIronModel[inRange]-np.interp(abundanceIronModel[inRange], abundanceIronReference, abundanceOxygenIronReference)
    differenceMaximum                        = np.max(np.abs(difference))
    report = " ".join(f"[{x:+.2f},{y:+.2f}]" for x, y in zip(abundanceIronModel[inRange][::4], abundanceOxygenIronModel[inRange][::4]))
    print(f"   τ={timescale} Gyr: model [Fe/H],[O/Fe] = {report}")
    if differenceMaximum < tolerance:
        print(f"SUCCESS: [O/Fe] vs. [Fe/H] matches the reference (τ={timescale} Gyr; maximum difference {differenceMaximum:.3f} dex)")
    else:
        print(f"FAILED: [O/Fe] vs. [Fe/H] differs from the reference (τ={timescale} Gyr; maximum difference {differenceMaximum:.3f} dex, tolerance {tolerance} dex)")
sys.exit(0)
