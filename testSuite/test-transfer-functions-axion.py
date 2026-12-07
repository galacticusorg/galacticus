#!/usr/bin/env python3
import subprocess
import sys
import h5py
import numpy as np

# Test axion transfer functions.
# Andrew Benson (ported to Python)

models = [
    {"label": "CDM",               "testPeaks": "no"},
    {"label": "AxionCAMB",         "testPeaks": "no"},
    {"label": "AxionMurgia2017",   "testPeaks": "no",  "toleranceCutOff": 0.10},
    {"label": "AxionHu2000",       "testPeaks": "yes", "toleranceCutOff": 0.160, "tolerancePeakWavenumber": 0.090, "tolerancePeakAmplitude": 0.802},
    {"label": "AxionPassaglia2022","testPeaks": "yes", "toleranceCutOff": 0.025, "tolerancePeakWavenumber": 0.017, "tolerancePeakAmplitude": 0.165},
]

# Ensure output directory exists.
subprocess.run("mkdir -p outputs", shell=True)

transferFunctions = {}

for model in models:
    # Run models.
    status = subprocess.run(
        f"cd ..; ./Galacticus.exe testSuite/parameters/powerSpectrum{model['label']}.xml",
        shell=True
    )
    if status.returncode != 0:
        print(f"FAILED: failed to run model 'powerSpectrum{model['label']}.xml'")
        sys.exit(0)

    # Read data.
    with h5py.File(f"outputs/powerSpectrum{model['label']}.hdf5", "r") as galacticus:
        output = galacticus["Outputs/Output1"]
        wavenumber       = output["wavenumber"][:]
        transferFunction = output["transferFunction"][:]

    # Normalize the transfer function.
    transferFunction /= transferFunction[0]
    transferFunction  = np.abs(transferFunction)

    transferFunctions[model["label"]] = {
        "wavenumber":       wavenumber,
        "transferFunction": transferFunction,
    }

# Divide by CDM transfer function for non-CDM models.
for model in models:
    if model["label"] != "CDM":
        transferFunctions[model["label"]]["transferFunction"] /= transferFunctions["CDM"]["transferFunction"]

# Perform tests.
for model in models:
    if model["label"] == "CDM":
        continue

    label  = model["label"]
    tf     = transferFunctions[label]["transferFunction"]
    wn     = transferFunctions[label]["wavenumber"]

    # Find locations of peaks.
    peaks = []
    for i in range(1, len(wn) - 1):
        if tf[i] > tf[i-1] and tf[i] > tf[i+1]:
            peaks.append({"wavenumber": wn[i], "transferFunction": tf[i]})
    transferFunctions[label]["peaks"] = peaks

    # Test amplitudes at ~4 Mpc^-1 against AxionCAMB.
    if "toleranceCutOff" in model:
        wavenumberTarget = 4.0
        indexTarget      = np.argmin(np.abs(wn - wavenumberTarget))
        error            = abs(tf[indexTarget] - transferFunctions["AxionCAMB"]["transferFunction"][indexTarget]) / transferFunctions["AxionCAMB"]["transferFunction"][indexTarget]
        errorPercent     = f"{100.0 * error:4.1f}%"
        status_str       = "FAILED" if error > model["toleranceCutOff"] else "SUCCESS"
        print(f"{label} T(k=4 Mpc\u207b\u00b9): {errorPercent} ({status_str})")

    # Test locations and amplitudes of peaks.
    if "tolerancePeakWavenumber" in model:
        subscripts = ["\u2080", "\u2081", "\u2082", "\u2083", "\u2084", "\u2085", "\u2086", "\u2087", "\u2088", "\u2089"]
        for peak in range(2):
            axionCAMBPeaks = transferFunctions["AxionCAMB"]["peaks"]
            modelPeaks     = transferFunctions[label]["peaks"]
            errorWavenumber = (
                abs(modelPeaks[peak]["wavenumber"] - axionCAMBPeaks[peak]["wavenumber"])
                / axionCAMBPeaks[peak]["wavenumber"]
            )
            errorAmplitude = (
                abs(modelPeaks[peak]["transferFunction"] - axionCAMBPeaks[peak]["transferFunction"])
                / axionCAMBPeaks[peak]["transferFunction"]
            )
            errorWavenumberPercent = f"{100.0 * errorWavenumber:4.1f}%"
            errorAmplitudePercent  = f"{100.0 * errorAmplitude:4.1f}%"
            statusWavenumber = "FAILED" if errorWavenumber > model["tolerancePeakWavenumber"] else "SUCCESS"
            statusAmplitude  = "FAILED" if errorAmplitude  > model["tolerancePeakAmplitude"]  else "SUCCESS"
            print(f"{label} k{subscripts[peak+1]}: {errorWavenumberPercent} ({statusWavenumber})")
            print(f"{label} T{subscripts[peak+1]}: {errorAmplitudePercent} ({statusAmplitude})")

# Test fuzzy dark matter models whose transfer function is read from a file by the fileFuzzyDarkMatter class. The tabulated
# transfer function is the CDM transfer function of Bardeen et al. (1986), multiplied by a suppression of the fuzzy dark matter
# component only, using the cut-off scale of Hu, Barkana & Gruzinov (2000). (A tabulation is used, rather than AxionCAMB, so that
# the test is fast for any fuzzy dark matter fraction.) Each model must run, and must return the tabulated transfer function.
# The mixed CDM and fuzzy dark matter model checks that the sigma_8 normalizer and the filteredPower mass variance, which ask for
# the half-mode mass with a status argument, are told that it is undefined for a mixed model, rather than the model aborting.
modelsFile = [
    {"label": "FuzzyDarkMatterFile"     , "fractionFuzzy": 1.0},
    {"label": "FuzzyDarkMatterFileMixed", "fractionFuzzy": 0.5},
]
massFuzzy22    = 1.0
hubble         = 0.702
omegaMatter    = 0.2725
wavenumberFile = np.logspace(-5.0, 3.0, 801)
q              = wavenumberFile / (omegaMatter * hubble**2)
transferCDM    = np.log(1.0 + 2.34 * q) / (2.34 * q) * (1.0 + 3.89 * q + (16.1 * q)**2 + (5.46 * q)**3 + (6.71 * q)**4)**(-0.25)
x              = 1.61 * massFuzzy22**(1.0 / 18.0) * wavenumberFile / (9.0 * massFuzzy22**0.5)
for model in modelsFile:
    transferTabulated = transferCDM * ((1.0 - model["fractionFuzzy"]) + model["fractionFuzzy"] / (1.0 + x**8))
    with h5py.File(f"outputs/transferFunction{model['label']}.hdf5", "w") as fileTransfer:
        fileTransfer.attrs["fileFormat"] = np.int32(2)
        parameters = fileTransfer.create_group("parameters")
        parameters.attrs["HubbleConstant"        ] = 70.2
        parameters.attrs["OmegaMatter"           ] = omegaMatter
        parameters.attrs["OmegaDarkEnergy"       ] = 0.7275
        parameters.attrs["OmegaBaryon"           ] = 0.0455
        parameters.attrs["temperatureCMB"        ] = 2.72548
        parameters.attrs["fuzzyDMMass"           ] = massFuzzy22 * 1.0e-25 # Mass in keV.
        parameters.attrs["fuzzyDMDensityFraction"] = model["fractionFuzzy"]
        extrapolation = fileTransfer.create_group("extrapolation/wavenumber")
        extrapolation.attrs["low" ] = np.bytes_("extrapolate")
        extrapolation.attrs["high"] = np.bytes_("extrapolate")
        fileTransfer.create_dataset("wavenumber"                        , data=wavenumberFile   )
        fileTransfer.create_dataset("darkMatter/transferFunctionZ0.0000", data=transferTabulated)
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/parameters/powerSpectrum{model['label']}.xml", shell=True)
    if status.returncode != 0:
        print(f"FAILED: failed to run model 'powerSpectrum{model['label']}.xml'")
        continue
    with h5py.File(f"outputs/powerSpectrum{model['label']}.hdf5", "r") as galacticus:
        output           = galacticus["Outputs/Output1"]
        wavenumber       = output["wavenumber"      ][:]
        transferFunction = output["transferFunction"][:]
        sigma            = output["sigma"           ][:]
    # The transfer function must be the tabulated one (to within interpolation errors), normalized to unity at small wavenumbers.
    transferExpected = np.interp(np.log(wavenumber), np.log(wavenumberFile), np.log(transferTabulated / transferTabulated[0]))
    errorMaximum     = np.max(np.abs(np.log(transferFunction) - transferExpected))
    statusFile       = "SUCCESS" if errorMaximum < 1.0e-3 and np.all(np.isfinite(sigma)) and np.all(sigma > 0.0) else "FAILED"
    print(f"{statusFile}: model '{model['label']}' runs and returns the tabulated transfer function (maximum |Δln T| = {errorMaximum:.1e})")

# The haloMassFunction task also asks for the half- and quarter-mode masses (passing status arguments), and omits them from its
# output when they are undefined. Run it on the mixed model's tabulation.
status = subprocess.run("cd ..; ./Galacticus.exe testSuite/parameters/haloMassFunctionFuzzyDarkMatterFileMixed.xml", shell=True)
if status.returncode != 0:
    print("FAILED: failed to run model 'haloMassFunctionFuzzyDarkMatterFileMixed.xml'")
else:
    with h5py.File("outputs/haloMassFunctionFuzzyDarkMatterFileMixed.hdf5", "r") as galacticus:
        massFunction        = galacticus["Outputs/Output1/haloMassFunctionLnM"][:]
        attributesSpectrum  = list(galacticus["powerSpectrum"].attrs.keys())
    massesModeAbsent = "massHalfMode" not in attributesSpectrum and "massQuarterMode" not in attributesSpectrum
    statusMassFunction = "SUCCESS" if np.all(np.isfinite(massFunction)) and np.all(massFunction > 0.0) and massesModeAbsent else "FAILED"
    print(f"{statusMassFunction}: halo mass function of the mixed CDM and fuzzy dark matter model is computed, without half- or quarter-mode masses")
