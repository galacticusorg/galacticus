#!/usr/bin/env python3
"""Test the nebular continuum SED property extractor (`SEDNebular`) against the emission line extractor.

The nebular continuum SED extractor averages a tabulated nebular continuum over the population of HII regions, and integrates
it over the star formation history, in the same way as the emission line extractor (`luminosityEmissionLine`) does for
emission lines. This test exploits that: synthetic tables are made, containing a nebular continuum, Lν, plus fake "emission
lines" whose luminosities are that continuum at chosen wavelengths of the tabulation. The emission line extractor then computes,
by its own code, the nebular SED at those wavelengths, and the following are checked:

* At full resolution, the nebular SED at each chosen wavelength must equal the corresponding fake line luminosity, for both
  the disk and spheroid components, to rounding errors.
* At finite resolution the SED in each wavelength bin must equal the average, as defined by the SED extractor, of the
  full-resolution SED (interpolated linearly between the tabulated wavelengths) over that bin, to within the integration
  tolerance.
* Attenuated by dust (with birth cloud and diffuse components), the nebular SED at each chosen wavelength must equal the
  correspondingly attenuated fake line luminosity, since both are emission from HII regions, and so are attenuated
  identically. That the attenuation is significant is also checked, so that this check is sensitive.

Two synthetic tables are used: one tabulated by the stellar mass of HII regions, with its dimensions in the standard order; and
one tabulated by their hydrogen ionizing luminosity, with its dimensions in a different order. Their continua are smooth
functions of age, metallicity, and wavelength (with a Balmer jump), multiplied by pseudo-random factors, so that any error in
the ordering of the dimensions would change the result.

Andrew Benson, Claude
"""
import os
import subprocess
import sys

import h5py
import lxml.etree as etree
import numpy as np

# This script runs with the working directory set to testSuite/, while the model is run from the repository root.
parameterFileBase = "parameters/luminosityFunctionHalpha.xml"
pathOutputs       = "outputs/SEDNebular"
# Wavelengths (in Å) near which the SED is compared with fake lines: far-UV, either side of the Balmer jump, optical, and near-IR.
wavelengthsTarget = [1500.0, 3600.0, 3700.0, 4860.0, 8000.0, 20000.0]
# Range of wavelengths (in Å) of the full-resolution SED, and of the finite resolution SED. The bins of the latter must lie
# within the former (noting that the final bin can extend beyond the maximum wavelength by up to a factor of the bin width), and
# above the Lyman-α line, below which the default postprocessing of the SED attenuates it.
wavelengthFullMinimum   = 1400.0
wavelengthFullMaximum   = 21000.0
wavelengthBinnedMinimum = 1450.0
wavelengthBinnedMaximum = 15000.0
resolution              = 10.0
# Tolerances on the relative differences. At full resolution the SED and the line luminosities are computed by identical
# arithmetic up to the ordering of operations. At finite resolution the SED is integrated over wavelength numerically, to the
# default relative tolerance of 10⁻³ of the extractor.
toleranceFull     = 1.0e-10
toleranceBinned   = 1.0e-2
# Minimum number of galaxies with emission for the comparisons to be sensitive.
countMinimum      = 1
# Minimum attenuation (fractional reduction in luminosity) required in some galaxy for the attenuation check to be sensitive.
attenuationMinimum = 0.1

os.makedirs(pathOutputs, exist_ok=True)


def makeTable(fileName, tabulatedByMass, orderFortran):
    """Make a synthetic table of HII region emission, with dimensions in the given (Fortran) order, followed by wavelength."""
    generator   = np.random.default_rng(42)
    ages        = np.array([0.0, 1.0e-3, 2.0e-3, 4.0e-3, 7.0e-3, 1.0e-2, 3.0e-2, 1.0e-1, 1.0, 14.0])
    metallicity = np.array([0.01, 0.1, 0.4, 1.0, 2.5])
    normalization = np.logspace(2.0, 6.0, 5) if tabulatedByMass else np.logspace(48.0, 52.0, 5)
    density     = np.logspace(1.0, 3.0, 3)
    wavelength  = np.geomspace(912.0, 30000.0, 100)
    # Construct the continuum in canonical (age, metallicity, normalization, density, wavelength) order.
    jump        = np.where(wavelength < 3646.0, 2.5, 1.0)
    shape       = jump*(wavelength/5000.0)**0.5
    ageFactor   = np.exp(-ages/5.0e-3)+1.0e-4
    slope       = 0.2*np.log10(metallicity+0.1)
    luminosity  = (
        1.0e20
        *ageFactor    [:, None, None, None, None]
        *(normalization/normalization[0])[None, None, :, None, None]
        *(1.0+0.1*np.log10(density))[None, None, None, :, None]
        *shape        [None, None, None, None, :]
        *(wavelength/5000.0)[None, None, None, None, :]**(slope[None, :, None, None, None]*(1.0+ages[:, None, None, None, None]))
        *generator.uniform(0.8, 1.2, size=(ages.size, metallicity.size, normalization.size, density.size, wavelength.size))
    )
    # Transpose to the requested Fortran order, then reverse for C order (wavelength first).
    axes        = {"age": 0, "metallicity": 1, "normalization": 2, "densityHydrogen": 3}
    permutation = [axes[name] for name in orderFortran]+[4]
    luminosityC = np.transpose(np.transpose(luminosity, permutation))
    indices     = [int(np.argmin(np.abs(wavelength-w))) for w in wavelengthsTarget]
    nameNormalization = "massStellar" if tabulatedByMass else "ionizingLuminosityHydrogen"
    with h5py.File(fileName, "w") as table:
        for name, values in (("age", ages), ("metallicity", metallicity), (nameNormalization, normalization), ("densityHydrogen", density)):
            dataset = table.create_dataset(name, data=values)
            dataset.attrs["index"] = np.int32(orderFortran.index("normalization" if name == nameNormalization else name))
        # Hydrogen ionizing luminosity per unit mass of stars, as a function of (age, metallicity) in Fortran order.
        ionizingNormalized = 1.0e46*ageFactor[:, None]*(1.0+0.1*metallicity[None, :])
        table.create_dataset("ionizingLuminosityHydrogenNormalized", data=np.transpose(ionizingNormalized))
        continuum = table.create_group("continuum")
        continuum.create_dataset("wavelength", data=wavelength)
        continuum.create_dataset("luminosity", data=luminosityC)
        lines = table.create_group("lines")
        for i, j in enumerate(indices):
            dataset = lines.create_dataset(f"continuum{i}", data=luminosityC[j, ...])
            dataset.attrs["wavelength"] = wavelength[j]
    return wavelength[indices]


def run(label, fileNameTable):
    """Run the model, returning its node data."""
    lineNames  = " ".join(f"continuum{i}" for i in range(len(wavelengthsTarget)))
    parameters = etree.parse(parameterFileBase)
    root       = parameters.getroot()
    for name in ("mergerTreeOutputter", "outputAnalysis", "outputTimes", "outputFileName", "nodePropertyExtractor"):
        for element in root.findall(name):
            root.remove(element)
    etree.SubElement(root, "mergerTreeOutputter", value="standard")
    outputTimes = etree.SubElement(root, "outputTimes", value="list")
    etree.SubElement(outputTimes, "redshifts", value="0.1")
    fileNameOutput = os.path.join("testSuite", pathOutputs, f"{label}.hdf5")
    etree.SubElement(root, "outputFileName", value=fileNameOutput)
    root.find("mergerTreeBuildMasses/treesPerDecade").set("value", "5")

    def addLine(parent, component):
        extractor = etree.SubElement(parent, "nodePropertyExtractor", value="luminosityEmissionLine")
        etree.SubElement(extractor, "cloudyTableFileName", value=fileNameTable)
        etree.SubElement(extractor, "lineNames"          , value=lineNames    )
        etree.SubElement(extractor, "component"          , value=component    )

    def addSED(parent, component, wavelengthMinimum, wavelengthMaximum, resolution_):
        extractor = etree.SubElement(parent, "nodePropertyExtractor", value="SEDNebular")
        etree.SubElement(extractor, "cloudyTableFileName", value=fileNameTable                 )
        etree.SubElement(extractor, "component"          , value=component                     )
        etree.SubElement(extractor, "wavelengthMinimum"  , value=f"{wavelengthMinimum:.1f}"     )
        etree.SubElement(extractor, "wavelengthMaximum"  , value=f"{wavelengthMaximum:.1f}"     )
        etree.SubElement(extractor, "resolution"         , value=f"{resolution_:.1f}"           )

    extractors = etree.SubElement(root, "nodePropertyExtractor", value="multi")
    etree.SubElement(extractors, "nodePropertyExtractor", value="nodeIndices")
    for component in ("disk", "spheroid"):
        addLine(extractors, component)
        addSED (extractors, component, wavelengthFullMinimum, wavelengthFullMaximum, -1.0)
    binned = etree.SubElement(extractors, "nodePropertyExtractor", value="appendSuffix")
    etree.SubElement(binned, "suffix", value=":binned")
    addSED(binned, "disk", wavelengthBinnedMinimum, wavelengthBinnedMaximum, resolution)
    attenuated = etree.SubElement(extractors, "nodePropertyExtractor", value="dustAttenuation")
    etree.SubElement(attenuated, "outputUnattenuated", value="false")
    dust = etree.SubElement(attenuated, "dustAttenuation", value="charlotFall2000")
    etree.SubElement(dust, "wavelengthReference", value="5500.0")
    addLine(attenuated, "disk")
    addSED (attenuated, "disk", wavelengthFullMinimum, wavelengthFullMaximum, -1.0)
    parameterFile = os.path.join(pathOutputs, f"{label}.xml")
    parameters.write(parameterFile)
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/{parameterFile}", shell=True, capture_output=True)
    log    = status.stdout.decode()+status.stderr.decode()
    with open(os.path.join(pathOutputs, f"{label}.log"), "w") as logFile:
        logFile.write(log)
    if status.returncode != 0 or not os.path.exists(os.path.join("..", fileNameOutput)):
        print(f"FAILED: model run '{label}' failed")
        print(log[-3000:])
        sys.exit(0)
    print(f"SUCCESS: model run '{label}'")
    data = {}
    with h5py.File(os.path.join("..", fileNameOutput), "r") as model:
        nodes = model["Outputs/Output1/nodeData"]
        for name in nodes.keys():
            if "SED" in name or "EmissionLine" in name:
                dataset    = nodes[name]
                data[name] = dataset[...]
                # Convert to SI units (except for the wavelengths of SEDs, which are kept in Å).
                if "units" in dataset.attrs and not name.endswith("ColumnValues"):
                    data[name] = data[name]*dataset.attrs["units"]["unitsInSI"]
    return data


def isAuxiliary(name):
    """Return true if the named dataset is an auxiliary (column description) dataset of an array property."""
    return name.endswith("Columns") or name.endswith("ColumnValues")


def sedName(data, label, component, attenuated=False, binned=False):
    """Find the name of the nebular SED dataset of the given kind."""
    names = [
        name for name in data
        if name.startswith(component+"NebularSED") and not isAuxiliary(name)
        and ("dustAttenuated" in name) == attenuated
        and (":binned"        in name) == binned
    ]
    if len(names) != 1:
        print(f"FAILED: [{label}] expected one nebular SED dataset for the {component} (attenuated={attenuated}, binned={binned}), found {names}")
        return None
    return names[0]


def lineName(data, label, component, index, attenuated=False):
    """Find the name of the fake line dataset of the given kind."""
    prefix = f"luminosityEmissionLine{component[0].upper()+component[1:]}:continuum{index}"
    names  = [name for name in data if (name == prefix or name.startswith(prefix+":")) and ("dustAttenuated" in name) == attenuated]
    if len(names) != 1:
        print(f"FAILED: [{label}] expected one dataset for fake line {index} of the {component} (attenuated={attenuated}), found {names}")
        return None
    return names[0]


def compareFull(label, data, wavelengths, component, attenuated=False):
    """Compare the full-resolution SED at the given wavelengths with the corresponding fake line luminosities."""
    nameSED = sedName(data, label, component, attenuated=attenuated)
    if nameSED is None:
        return
    sed            = data[nameSED]
    wavelengthsSED = data[nameSED+"ColumnValues"]
    for i, wavelength in enumerate(wavelengths):
        j        = int(np.argmin(np.abs(wavelengthsSED-wavelength)))
        nameLine = lineName(data, label, component, i, attenuated=attenuated)
        if nameLine is None:
            continue
        line     = data[nameLine]
        emitting = line > 0.0
        count    = int(np.count_nonzero(emitting))
        if count < countMinimum:
            print(f"FAILED: [{label}] only {count} galaxies have {nameLine} emission, too few for the check to be sensitive")
            continue
        if abs(wavelengthsSED[j]/wavelength-1.0) > 1.0e-6:
            print(f"FAILED: [{label}] the SED {nameSED} is not tabulated at λ={wavelength:.3f} Å")
            continue
        if np.any(sed[~emitting, j] != 0.0):
            print(f"FAILED: [{label}] {nameSED} is non-zero at λ={wavelength:.1f} Å where {nameLine} is zero")
            continue
        ratio = sed[emitting, j]/line[emitting]
        if np.max(np.abs(ratio-1.0)) > toleranceFull:
            print(f"FAILED: [{label}] {nameSED} differs from {nameLine} at λ={wavelength:.1f} Å (ratio {np.min(ratio):.12f} to {np.max(ratio):.12f}, in {count} galaxies)")
        else:
            print(f"SUCCESS: [{label}] {nameSED} agrees with {nameLine} at λ={wavelength:.1f} Å in {count} galaxies (maximum relative difference {np.max(np.abs(ratio-1.0)):.2e})")


def compareBinned(label, data):
    """Compare the finite resolution SED with the average of the full-resolution SED over each bin."""
    nameFull   = sedName(data, label, "disk"            )
    nameBinned = sedName(data, label, "disk", binned=True)
    if nameFull is None or nameBinned is None:
        return
    full              = data[nameFull  ]
    binned            = data[nameBinned]
    wavelengthsFull   = data[nameFull  +"ColumnValues"]
    wavelengthsBinned = data[nameBinned+"ColumnValues"]
    factor            = (1.0+np.sqrt(1.0+4.0*resolution**2))/2.0/resolution
    # Find the exact average over each bin of the linear interpolation of the full-resolution SED, using that over each segment
    # [a,b], on which L = p + q λ, ∫ L dλ/λ = p ln(b/a) + q (b-a).
    if wavelengthsBinned[0]/factor < wavelengthsFull[0] or wavelengthsBinned[-1]*factor > wavelengthsFull[-1]:
        print(f"FAILED: [{label}] the bins of the finite resolution SED extend beyond the range of the full resolution SED")
        return
    expected = np.zeros_like(binned)
    for k, wavelengthCenter in enumerate(wavelengthsBinned):
        wavelengthLow  = wavelengthCenter/factor
        wavelengthHigh = wavelengthCenter*factor
        nodes  = np.concatenate(([wavelengthLow], wavelengthsFull[(wavelengthsFull > wavelengthLow) & (wavelengthsFull < wavelengthHigh)], [wavelengthHigh]))
        values = np.array([np.interp(nodes, wavelengthsFull, full[n, :]) for n in range(full.shape[0])])
        a, b   = nodes[:-1], nodes[1:]
        q      = (values[:, 1:]-values[:, :-1])/(b-a)
        p      = values[:, :-1]-q*a
        expected[:, k] = np.sum(p*np.log(b/a)+q*(b-a), axis=1)/(factor-1.0/factor)
    emitting = expected > 1.0e-6*np.max(expected)
    count    = int(np.count_nonzero(np.any(emitting, axis=1)))
    if count < countMinimum:
        print(f"FAILED: [{label}] only {count} galaxies have binned nebular emission, too few for the check to be sensitive")
        return
    if np.any(binned[~emitting] > 1.0e-6*np.max(expected)):
        print(f"FAILED: [{label}] the finite resolution nebular SED is non-zero where the full resolution SED is zero")
        return
    difference = np.abs(binned[emitting]/expected[emitting]-1.0)
    if np.max(difference) > toleranceBinned:
        print(f"FAILED: [{label}] the finite resolution nebular SED differs from the bin averages of the full resolution SED (maximum relative difference {np.max(difference):.3e})")
    else:
        print(f"SUCCESS: [{label}] the finite resolution nebular SED agrees with the bin averages of the full resolution SED in {count} galaxies and {binned.shape[1]} bins (maximum relative difference {np.max(difference):.3e})")


def checkAttenuation(label, data, wavelengths):
    """Check that the attenuated nebular SED matches the attenuated fake lines, and that the attenuation is significant."""
    compareFull(label, data, wavelengths, "disk", attenuated=True)
    nameAttenuated   = sedName(data, label, "disk", attenuated=True)
    nameUnattenuated = sedName(data, label, "disk"                 )
    if nameAttenuated is None or nameUnattenuated is None:
        return
    attenuated   = data[nameAttenuated  ]
    unattenuated = data[nameUnattenuated]
    emitting     = unattenuated > 0.0
    reduction    = 1.0-attenuated[emitting]/unattenuated[emitting]
    if np.any(reduction < -1.0e-12):
        print(f"FAILED: [{label}] the attenuated nebular SED exceeds the unattenuated SED")
    elif np.max(reduction) < attenuationMinimum:
        print(f"FAILED: [{label}] the attenuation of the nebular SED is too small (at most {np.max(reduction):.3e}) for the check to be sensitive")
    else:
        print(f"SUCCESS: [{label}] the nebular SED is attenuated by up to {np.max(reduction):.3f}")


tables = (
    ("mass"      , True , ["age", "metallicity", "normalization", "densityHydrogen"]),
    ("ionizing"  , False, ["densityHydrogen", "age", "normalization", "metallicity"]),
)
for label, tabulatedByMass, order in tables:
    fileNameTable = os.path.join(pathOutputs, f"table_{label}.hdf5")
    wavelengths   = makeTable(fileNameTable, tabulatedByMass, order)
    data          = run(label, "testSuite/"+fileNameTable)
    for component in ("disk", "spheroid"):
        compareFull(label, data, wavelengths, component)
    compareBinned   (label, data             )
    checkAttenuation(label, data, wavelengths)
sys.exit(0)
