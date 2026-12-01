#!/usr/bin/env python3
"""Check that cached emission line luminosity templates are not reused after the HII region mass function changes.

`nodePropertyExtractorLuminosityEmissionLine` stores its luminosity templates in the dynamic data path, under a name
which includes a hash of everything that the templates depend on, and reuses a file whenever one of that name exists.
For a Cloudy table tabulated by HII region mass (as that of `parameters/reference/emissionLines.xml` is) the templates
depend on the HII region mass function, so it must be part of that hash. This runs the Halpha luminosity function
model, outputting the Halpha and [OIII] luminosities of each galaxy computed from that table (the default table, used by
the model's own analysis, is tabulated by ionizing luminosity, so does not depend on the mass function), four times:

    A : mass function exponent -1.8, template cache D (empty to begin with)
    A': mass function exponent -1.8, template cache D (so holding the templates written by A)
    B : mass function exponent -1.5, template cache D (holding the templates written by A)
    C : mass function exponent -1.5, template cache E (empty to begin with)

and checks that A' reused A's templates, writing none (the hash includes the modification time of the Cloudy table,
which was once taken from the unexpanded `%DATASTATICPATH%` name and so was undefined, giving each run a different hash
and making the cache useless); that A' gives A's luminosities; that B wrote templates of its own rather than reusing A's;
and that B's luminosities are those of C, which could not reuse anything. A must differ from C, or the test would not
show that the exponent matters.

Each cache is a private copy of the dynamic data path: every entry of the real one is linked into it, except that
`stellarPopulations/` is a directory of its own, linking every file of the real one except the emission line templates.
So the other dynamic data (stellar population spectra, transfer functions, ...) are reused, while the templates are
written afresh into each cache.

Andrew Benson, with assistance from Claude.
"""
import glob
import os
import shutil
import subprocess
import sys

import h5py
import lxml.etree as etree
import numpy as np

parameterFile  = "testSuite/parameters/luminosityFunctionHalpha.xml"
tableFileName  = ("%DATASTATICPATH%/hiiRegions/emissionLineLuminosities:sspSSP:BC2003:IMF:Chabrier:dustMetalsRatio0.4:"
                  "factorMorphology2.0:abundanceAdjustS:0.2.hdf5")
lineNames      = "balmerAlpha6565 oxygenIII5008"
templatePrefix = "nodePropertyExtractorLuminosityEmissionLine_"
cachesPath     = os.path.abspath(os.path.join("outputs", "emissionLineTemplateCache"))


def reportFailure(message, log):
    """Print a failure together with the part of the model log which explains it."""
    print(f"FAILED: {message}")
    for marker in ("Fatal error", "FATAL", "Error occurred", "experienced a segfault"):
        index = log.find(marker)
        if index >= 0:
            print(log[max(0, index - 500):index + 1500])
            return
    print(log[-2000:])


def dynamicDataPath():
    """Return the dynamic data path that Galacticus would use (see `source/input/paths.F90`)."""
    if "GALACTICUS_DYNAMIC_DATA_PATH" in os.environ:
        return os.environ["GALACTICUS_DYNAMIC_DATA_PATH"]
    if "GALACTICUS_DATA_PATH" in os.environ:
        return os.path.join(os.environ["GALACTICUS_DATA_PATH"], "dynamic")
    return None


def makeCache(label):
    """Make a private dynamic data path which holds no emission line templates, and return its path."""
    cache = os.path.join(cachesPath, label)
    os.makedirs(os.path.join(cache, "stellarPopulations"))
    source = dynamicDataPath()
    if source is None or not os.path.isdir(source):
        return cache
    for entry in os.listdir(source):
        if entry != "stellarPopulations":
            os.symlink(os.path.join(source, entry), os.path.join(cache, entry))
    populations = os.path.join(source, "stellarPopulations")
    if os.path.isdir(populations):
        for entry in os.listdir(populations):
            if not entry.startswith(templatePrefix):
                os.symlink(os.path.join(populations, entry), os.path.join(cache, "stellarPopulations", entry))
    return cache


def templates(cache):
    """Return the set of emission line template files in a cache."""
    return set(glob.glob(os.path.join(cache, "stellarPopulations", templatePrefix + "*.hdf5")))


def run(label, exponent, cache):
    """Run the model with the given mass function exponent and template cache.

    Returns the luminosities of all lines and galaxies, ordered by tree and node index.
    """
    parameters   = etree.parse(os.path.join("..", parameterFile))
    root         = parameters.getroot()
    massFunction = root.find("hiiRegionMassFunction")
    if massFunction is None or massFunction.find("exponent") is None:
        print("FAILED: the HII region mass function exponent is missing from the parameter file")
        return None
    massFunction.find("exponent").set("value", exponent)
    # Output the luminosities of each galaxy, in place of the analysis.
    root.find("mergerTreeOutputter").set("value", "standard")
    extractors = etree.SubElement(root      , "nodePropertyExtractor", value="multi"                 )
    etree.SubElement(             extractors, "nodePropertyExtractor", value="nodeIndices"           )
    etree.SubElement(             extractors, "nodePropertyExtractor", value="indicesTree"           )
    extractor  = etree.SubElement(extractors, "nodePropertyExtractor", value="luminosityEmissionLine")
    etree.SubElement(extractor, "cloudyTableFileName", value=tableFileName)
    etree.SubElement(extractor, "lineNames"          , value=lineNames    )
    etree.SubElement(extractor, "component"          , value="all"        )
    outputFile = f"testSuite/outputs/emissionLineTemplateCache_{label}.hdf5"
    root.find("outputFileName").set("value", outputFile)
    parameterPath = os.path.join("outputs", f"emissionLineTemplateCache_{label}.xml")
    parameters.write(parameterPath, pretty_print=True)

    outputPath = os.path.join("..", outputFile)
    if os.path.exists(outputPath):
        os.remove(outputPath)
    environment = dict(os.environ, GALACTICUS_DYNAMIC_DATA_PATH=cache + "/")
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/{parameterPath}", shell=True, capture_output=True,
                            env=environment)
    log = status.stdout.decode() + status.stderr.decode()
    if status.returncode != 0 or not os.path.exists(outputPath):
        reportFailure(f"the model did not run for case {label}", log)
        return None
    luminosities = []
    with h5py.File(outputPath, "r") as f:
        for outputName in sorted(f["Outputs"].keys()):
            nodeData = f["Outputs"][outputName]["nodeData"]
            names    = sorted(name for name in nodeData.keys() if name.startswith("luminosityEmissionLine"))
            if len(names) != len(lineNames.split()):
                print(f"FAILED: case {label} output {len(names)} emission line luminosities in {outputName}, expected"
                      f" {len(lineNames.split())}")
                return None
            # Galaxies are written in an order which can vary between threads, so order them by tree and node index.
            order = np.lexsort((nodeData["nodeIndex"][:], nodeData["mergerTreeIndex"][:]))
            for name in names:
                luminosities.append(nodeData[name][:][order])
    return np.concatenate(luminosities)


os.makedirs("outputs", exist_ok=True)
if os.path.exists(cachesPath):
    shutil.rmtree(cachesPath)
cacheShared  = makeCache("shared" )
cachePrivate = makeCache("private")

luminositiesA = run("A", "-1.8", cacheShared)
if luminositiesA is None:
    sys.exit(0)
templatesA = templates(cacheShared)
if len(templatesA) == 0:
    print("FAILED: case A wrote no emission line templates, so nothing is being tested")
    sys.exit(0)
luminositiesARepeat = run("ARepeat", "-1.8", cacheShared)
if luminositiesARepeat is None:
    sys.exit(0)
templatesARepeat = templates(cacheShared) - templatesA
luminositiesB = run("B", "-1.5", cacheShared)
if luminositiesB is None:
    sys.exit(0)
templatesB = templates(cacheShared) - templatesA - templatesARepeat
luminositiesC = run("C", "-1.5", cachePrivate)
if luminositiesC is None:
    sys.exit(0)
shutil.rmtree(cachesPath)

if not bool(np.any(luminositiesC > 0.0)):
    print("FAILED: every emission line luminosity is zero, so nothing is being tested")
    sys.exit(0)
if luminositiesA.shape != luminositiesC.shape or luminositiesB.shape != luminositiesC.shape:
    print(f"FAILED: the cases output different numbers of luminosities ({luminositiesA.size}, {luminositiesB.size},"
          f" {luminositiesC.size})")
    sys.exit(0)

# The exponent must matter, or the comparison of B with C could not detect reuse.
differenceAC = float(np.max(np.abs(luminositiesA - luminositiesC)) / np.max(luminositiesC))
if differenceAC < 1.0e-3:
    print(f"FAILED: changing the mass function exponent changes the luminosities by only {differenceAC:.2e}"
          " (relative to the largest), so the test cannot detect reused templates")
    sys.exit(0)
print(f"SUCCESS: changing the mass function exponent changes the luminosities by {differenceAC:.2e}"
      " (relative to the largest)")

if len(templatesARepeat) > 0:
    print(f"FAILED: a repeat of case A wrote {len(templatesARepeat)} templates, rather than reusing the"
          f" {len(templatesA)} written by case A")
else:
    print(f"SUCCESS: a repeat of case A reused the {len(templatesA)} templates written by case A")
if not bool(np.array_equal(luminositiesARepeat, luminositiesA)):
    print("FAILED: a repeat of case A gives different luminosities")
else:
    print("SUCCESS: a repeat of case A gives the same luminosities")

if len(templatesB) == 0:
    print(f"FAILED: case B wrote no templates of its own, but reused the {len(templatesA)} written by case A for a"
          " different HII region mass function")
else:
    print(f"SUCCESS: case B wrote {len(templatesB)} templates of its own, rather than reusing the {len(templatesA)}"
          " written by case A")

differenceBC = float(np.max(np.abs(luminositiesB - luminositiesC)) / np.max(luminositiesC))
if differenceBC > 1.0e-6:
    print(f"FAILED: with a template cache written for another mass function the luminosities differ, by"
          f" {differenceBC:.2e} (relative to the largest), from those computed afresh")
else:
    print(f"SUCCESS: with a template cache written for another mass function the luminosities match those"
          f" computed afresh (maximum difference {differenceBC:.2e} relative to the largest)")

sys.exit(0)
