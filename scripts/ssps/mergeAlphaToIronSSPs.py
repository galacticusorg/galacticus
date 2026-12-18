#!/usr/bin/env python3
# Merge simple stellar population (SSP) spectra files, each computed at a single [α/Fe], into a single Galacticus SSP file
# (format 2) with an [α/Fe] axis.
# Andrew Benson, Claude (2026).

import argparse
import datetime
import json
import os
import re
import sys
import numpy as np
import h5py

# Reference abundance patterns which may define the zero point of the [α/Fe] axis. For each, give the logarithmic number
# abundances, log₁₀(N_X/N_H)+12, of the α elements and of iron. These are converted to mass abundances (relative to hydrogen)
# below.
referencePatterns = {
    "Asplund2009": {
        "description": "Asplund et al. 2009",
        "reference"  : "Asplund, Grevesse, Sauval & Scott (2009; ARA&A, 47, 481), Table 1, photospheric values",
        "logEpsilon" : {"O": 8.69, "Ne": 7.93, "Mg": 7.60, "Si": 7.51, "S": 7.12, "Ar": 6.40, "Ca": 6.34, "Ti": 4.95, "Fe": 7.50}
    }
}

# The α elements, as defined for the C3K atmospheres used in the BPASS v2.3 α-enhanced SSPs (Park et al. 2025, ApJ, 994, 165),
# in which all of these elements are scaled together at fixed total metallicity.
alphaElementsDefault = ["O", "Ne", "Mg", "Si", "S", "Ar", "Ca", "Ti"]

# Atomic masses (in atomic mass units).
atomicMasses = {"H": 1.008, "O": 15.999, "Ne": 20.180, "Mg": 24.305, "Si": 28.085, "S": 32.06, "Ar": 39.948, "Ca": 40.078,
                "Ti": 47.867, "Fe": 55.845}

# Wavelength bands (in Å) used to report the leave-one-out validation.
validationBands = [("ionizing", 0.0, 912.0), ("UV", 912.0, 3000.0), ("optical", 3000.0, 1.0e4), ("infrared", 1.0e4, np.inf)]


def parseArguments():
    parser = argparse.ArgumentParser(
        prog='mergeAlphaToIronSSPs.py',
        description='Merge single-[α/Fe] SSP spectra files (Galacticus format 1) into one file (format 2) with an [α/Fe] axis.'
    )
    parser.add_argument('outputFile', help='The merged (format 2) file to write')
    parser.add_argument('--input', nargs=2, action='append', required=True, metavar=('ALPHA_TO_IRON', 'FILE'),
                        help='An [α/Fe] value (in dex) and the format 1 file computed at that value; give once per value')
    parser.add_argument('--referencePattern', default='Asplund2009', choices=sorted(referencePatterns.keys()),
                        help='The abundance pattern which defines [α/Fe]=0 for the input spectra')
    parser.add_argument('--alphaElements', default=",".join(alphaElementsDefault),
                        help='Comma-separated list of the α elements scaled together in the input spectra')
    parser.add_argument('--validationOutput', default=None,
                        help='If given, write the results of the leave-one-out validation to this JSON file')
    parser.add_argument('--description', default=None,
                        help='A description of the merged file (by default, derived from that of the [α/Fe]=0 input)')
    return parser.parse_args()


def referenceAbundances(patternName, alphaElements):
    """Return the mass abundances (relative to hydrogen) of the α elements and of iron in the named reference pattern."""
    pattern = referencePatterns[patternName]["logEpsilon"]
    for element in alphaElements + ["Fe"]:
        if element not in pattern:
            sys.exit(f"element '{element}' is not present in reference pattern '{patternName}'")
    massAbundance = {element: 10.0**(pattern[element]-12.0)*atomicMasses[element]/atomicMasses["H"] for element in alphaElements+["Fe"]}
    return np.array([massAbundance[element] for element in alphaElements]), massAbundance["Fe"]


def readGrids(fileName):
    """Read the grids and format of a format 1 SSP file."""
    with h5py.File(fileName, 'r') as f:
        if int(f.attrs["fileFormat"]) != 1:
            sys.exit(f"'{fileName}' is not a format 1 file")
        return {name: f[name][:] for name in ("ages", "metallicities", "wavelengths")}, f["spectra"].shape


def leaveOneOut(inputs, wavelengths):
    """For each interior [α/Fe] node, predict its spectra by linear interpolation (in [α/Fe], of linear luminosity) between its
    neighbors, and compare with the true spectra."""
    results = []
    for k in range(1, len(inputs)-1):
        alphaLower, fileLower = inputs[k-1]
        alpha     , file      = inputs[k  ]
        alphaUpper, fileUpper = inputs[k+1]
        weight = (alpha-alphaLower)/(alphaUpper-alphaLower)
        with h5py.File(fileLower, 'r') as fL, h5py.File(file, 'r') as f, h5py.File(fileUpper, 'r') as fU:
            spectraTrue      =                     f ["spectra"][:]
            spectraPredicted = (1.0-weight)*fL["spectra"][:]+weight*fU["spectra"][:]
        # Compare only where the true spectrum is significant: above 10⁻⁶ of the peak of that (metallicity, age) spectrum.
        peak        = np.max(spectraTrue, axis=2, keepdims=True)
        significant = spectraTrue > 1.0e-6*peak
        errorRelative = np.zeros_like(spectraTrue)
        errorRelative[significant] = np.abs(spectraPredicted[significant]/spectraTrue[significant]-1.0)
        result = {"alphaToIron": alpha, "neighbors": [alphaLower, alphaUpper], "bands": {}}
        for name, wavelengthMinimum, wavelengthMaximum in validationBands:
            inBand = (wavelengths >= wavelengthMinimum) & (wavelengths < wavelengthMaximum)
            selection = significant[:, :, inBand]
            errors = errorRelative[:, :, inBand][selection]
            if errors.size == 0:
                continue
            # Luminosity-weighted mean relative error, in which each spectrum point is weighted by its true luminosity.
            luminosity = spectraTrue[:, :, inBand][selection]
            result["bands"][name] = {
                "median"          : float(np.median    (errors     )),
                "percentile95"    : float(np.percentile(errors,95.0)),
                "percentile99"    : float(np.percentile(errors,99.0)),
                "maximum"         : float(np.max       (errors     )),
                "luminosityWeightedMean": float(np.sum(errors*luminosity)/np.sum(luminosity))
            }
        results.append(result)
        del spectraTrue, spectraPredicted, errorRelative, significant
    return results


def main():
    args = parseArguments()
    alphaElements = [element.strip() for element in args.alphaElements.split(",") if element.strip()]
    inputs = sorted([(float(alpha), fileName) for alpha, fileName in args.input], key=lambda x: x[0])
    alphas = np.array([alpha for alpha, _ in inputs])
    if len(inputs) < 2:
        sys.exit("at least two [α/Fe] values are required")
    if np.any(np.diff(alphas) <= 0.0):
        sys.exit("[α/Fe] values must be distinct")
    # Check that all inputs share the same grids.
    grids, shape = readGrids(inputs[0][1])
    for _, fileName in inputs[1:]:
        gridsOther, shapeOther = readGrids(fileName)
        if shapeOther != shape:
            sys.exit(f"'{fileName}' has spectra of shape {shapeOther}, but '{inputs[0][1]}' has shape {shape}")
        for name in grids:
            if not np.array_equal(grids[name], gridsOther[name]):
                sys.exit(f"'{fileName}' has a different '{name}' grid from '{inputs[0][1]}'")
    abundancesAlpha, abundanceIron = referenceAbundances(args.referencePattern, alphaElements)
    # Find the [α/Fe]=0 input, from which metadata are copied.
    indexZero = int(np.argmin(np.abs(alphas)))
    # Write the merged file.
    with h5py.File(inputs[indexZero][1], 'r') as fZero, h5py.File(args.outputFile, 'w') as out:
        for name in ("ages", "metallicities", "wavelengths"):
            dataset = out.create_dataset(name, data=grids[name])
            for key, value in fZero[name].attrs.items():
                dataset.attrs[key] = value
        dataset = out.create_dataset("alphaToIron", data=alphas)
        # The zero-based position of this axis in the (HDF5-ordered) "spectra" dataset, as in the emission line tables.
        dataset.attrs["index"         ] = np.int64(0)
        dataset.attrs["description"   ] = "[α/Fe] = log₁₀(Σ M_α / M_Fe) - log₁₀(Σ M_α / M_Fe)_reference"
        dataset.attrs["units"         ] = "dex"
        # String arrays are written as fixed-length ASCII, which Galacticus' HDF5 interface reads into varying strings.
        dataset.attrs["alphaElements" ] = np.array(alphaElements, dtype="S")
        dataset.attrs["abundanceBasis"] = "mass"
        dataset.attrs["referenceAbundances"] = np.append(abundancesAlpha, abundanceIron)
        dataset.attrs["referenceElements"  ] = np.array(alphaElements+["Fe"], dtype="S")
        dataset.attrs["referenceSource"    ] = referencePatterns[args.referencePattern]["description"]
        dataset.attrs["referenceCitation"  ] = referencePatterns[args.referencePattern]["reference"  ]
        spectra = out.create_dataset("spectra", shape=(len(inputs),)+shape, dtype=np.float64)
        for key, value in fZero["spectra"].attrs.items():
            spectra.attrs[key] = value
        for i, (alpha, fileName) in enumerate(inputs):
            print(f"Reading [α/Fe]={alpha:+4.1f} from '{fileName}'")
            with h5py.File(fileName, 'r') as f:
                spectra[i, ...] = f["spectra"][:]
        # Copy file attributes from the [α/Fe]=0 input, replacing those that refer to a single [α/Fe].
        for key, value in fZero.attrs.items():
            if key in ("alphaEnhancement", "fileFormat", "timeStamp", "description"):
                continue
            out.attrs[key] = value
        description = args.description
        if description is None:
            description = fZero.attrs.get("description", "Simple stellar population spectra.")
            if isinstance(description, bytes):
                description = description.decode()
            # Remove the single-[α/Fe] clause of the input description (BPASS v2.3 files describe it as
            # "with α-alement enhancement of Δlog₁₀(α/Fe)=+0.0"), which does not describe the merged file.
            description = re.sub(r" with α-[ae]lement enhancement of Δlog₁₀\(α/Fe\)=[+-]?[0-9.]+", "", description)
            description += f" Merged from spectra at [α/Fe] = {', '.join(f'{a:+4.1f}' for a in alphas)}."
        out.attrs["description"] = description
        out.attrs["fileFormat"   ] = np.int64(2)
        out.attrs["timeStamp"    ] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='milliseconds')
        out.attrs["sourceFiles"  ] = np.array([os.path.basename(fileName) for _, fileName in inputs], dtype="S")
    # Leave-one-out validation of linear interpolation in [α/Fe].
    if len(inputs) >= 3:
        results = leaveOneOut(inputs, grids["wavelengths"])
        print("Leave-one-out validation of interpolation in [α/Fe] (relative error of interpolated spectra):")
        print(f"  {'[α/Fe]':>7s} {'band':>9s} {'median':>9s} {'95%':>9s} {'99%':>9s} {'maximum':>9s} {'L-weighted':>10s}")
        for result in results:
            for band, statistics in result["bands"].items():
                print(f"  {result['alphaToIron']:+7.1f} {band:>9s} {statistics['median']:9.2e} {statistics['percentile95']:9.2e}"
                      f" {statistics['percentile99']:9.2e} {statistics['maximum']:9.2e} {statistics['luminosityWeightedMean']:10.2e}")
        if args.validationOutput is not None:
            with open(args.validationOutput, 'w') as f:
                json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()
