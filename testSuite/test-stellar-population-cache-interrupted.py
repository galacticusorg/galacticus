#!/usr/bin/env python3
"""Check that an interrupted stellar population tabulation does not leave a cache file which breaks later runs.

`stellarPopulationStandard` tabulates properties (recycled fraction, yields, energy output) of its stellar populations, and
stores each table in the dynamic data path, under a name which includes a hash of everything the table depends on. A file of
that name is reused whenever it exists. The file was once created, holding everything except the table itself, before the
(long) tabulation began, so a run killed during tabulation left a file lacking the table, and every later run with the same
configuration failed trying to read it.

This runs `testSuite/parameters/supernovaeTypeIaYieldsDefault.xml` with a private, initially empty, cache of stellar population tables:

    1. a run which is killed as soon as it begins tabulating a property: it must leave no table file lacking its table;
    2. a complete run: it must succeed, and leave a complete file for every table;
    3. after the table is removed from one of those files (as an earlier version would leave it), a further run: it must
       succeed, and rebuild that file.

The cache is a private copy of the dynamic data path: every entry of the real one is linked into it, except that
`stellarPopulations/` is a directory of its own, linking every file of the real one except the tables of
`stellarPopulationStandard`. So the other dynamic data are reused, while those tables are written afresh.

Andrew Benson, with assistance from Claude.
"""
import glob
import os
import re
import shutil
import signal
import subprocess
import sys

import h5py
import lxml.etree as etree

parameterFile = "testSuite/parameters/supernovaeTypeIaYieldsDefault.xml"
cachePath     = os.path.abspath(os.path.join("outputs", "stellarPopulationCacheInterrupted"))
tablePattern  = re.compile(r"^(recycledFraction|energyOutput|yield[A-Za-z]+)_[0-9a-f]+\.hdf5$")


def dynamicDataPath():
    """Return the dynamic data path that Galacticus would use (see `source/input/paths.F90`)."""
    if "GALACTICUS_DYNAMIC_DATA_PATH" in os.environ:
        return os.environ["GALACTICUS_DYNAMIC_DATA_PATH"]
    if "GALACTICUS_DATA_PATH" in os.environ:
        return os.path.join(os.environ["GALACTICUS_DATA_PATH"], "dynamic")
    return None


def makeCache():
    """Make a private dynamic data path which holds no stellar population tables."""
    if os.path.exists(cachePath):
        shutil.rmtree(cachePath)
    os.makedirs(os.path.join(cachePath, "stellarPopulations"))
    source = dynamicDataPath()
    if source is None or not os.path.isdir(source):
        return
    for entry in os.listdir(source):
        if entry != "stellarPopulations":
            os.symlink(os.path.join(source, entry), os.path.join(cachePath, entry))
    populations = os.path.join(source, "stellarPopulations")
    if os.path.isdir(populations):
        for entry in os.listdir(populations):
            if not tablePattern.match(entry) and not entry.endswith(".lock"):
                os.symlink(os.path.join(populations, entry), os.path.join(cachePath, "stellarPopulations", entry))


def tables():
    """Return a dictionary of the stellar population table files in the cache, giving for each whether it holds its table."""
    result = {}
    for fileName in glob.glob(os.path.join(cachePath, "stellarPopulations", "*.hdf5")):
        name = os.path.basename(fileName)
        if not tablePattern.match(name):
            continue
        label = name.rsplit("_", 1)[0]
        try:
            with h5py.File(fileName, "r") as f:
                result[fileName] = label in f
        except OSError:
            result[fileName] = False
    return result


def writeParameters(label):
    """Write the parameter file for a run, returning its path and the path of its output."""
    parameters = etree.parse(os.path.join("..", parameterFile))
    root       = parameters.getroot()
    outputFile = f"testSuite/outputs/stellarPopulationCacheInterrupted_{label}.hdf5"
    for element in root.findall("outputFileName"):
        root.remove(element)
    etree.SubElement(root, "outputFileName", value=outputFile)
    for element in root.findall("verbosityLevel"):
        root.remove(element)
    etree.SubElement(root, "verbosityLevel", value="working")
    parameterPath = os.path.join("outputs", f"stellarPopulationCacheInterrupted_{label}.xml")
    parameters.write(parameterPath, pretty_print=True)
    return parameterPath, os.path.join("..", outputFile)


environment = dict(os.environ, GALACTICUS_DYNAMIC_DATA_PATH=cachePath + "/", GFORTRAN_UNBUFFERED_PRECONNECTED="y")


def run(label):
    """Run the model to completion, returning whether it succeeded and its log."""
    parameterPath, outputPath = writeParameters(label)
    if os.path.exists(outputPath):
        os.remove(outputPath)
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/{parameterPath}", shell=True, capture_output=True,
                            env=environment)
    log = status.stdout.decode(errors="replace") + status.stderr.decode(errors="replace")
    return status.returncode == 0 and os.path.exists(outputPath), log


def runInterrupted(label):
    """Run the model, killing it as soon as it begins tabulating a stellar population property. Returns whether it was."""
    parameterPath, outputPath = writeParameters(label)
    process = subprocess.Popen(["./Galacticus.exe", f"testSuite/{parameterPath}"], cwd="..", stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, env=environment, start_new_session=True)
    killed = False
    for line in iter(process.stdout.readline, b""):
        if b"Tabulating property" in line:
            os.killpg(process.pid, signal.SIGKILL)
            killed = True
            break
    process.stdout.close()
    process.wait()
    return killed


makeCache()

# 1. An interrupted run.
if not runInterrupted("interrupted"):
    print("FAILED: the model never began tabulating a stellar population property, so nothing is being tested")
    shutil.rmtree(cachePath)
    sys.exit(0)
incomplete = [os.path.basename(fileName) for fileName, complete in tables().items() if not complete]
if incomplete:
    print(f"FAILED: a run killed during tabulation left table files lacking their tables: {', '.join(incomplete)}")
else:
    print("SUCCESS: a run killed during tabulation left no table file lacking its table")

# 2. A complete run, which must not be stopped by anything the interrupted run left.
success, log = run("complete")
if not success:
    print("FAILED: the model failed after an interrupted run:")
    print(log[-2000:])
    shutil.rmtree(cachePath)
    sys.exit(0)
tablesComplete = tables()
if len(tablesComplete) == 0:
    print("FAILED: the model wrote no stellar population tables, so nothing is being tested")
    shutil.rmtree(cachePath)
    sys.exit(0)
if not all(tablesComplete.values()):
    print("FAILED: a complete run left table files lacking their tables")
else:
    print(f"SUCCESS: after an interrupted run, a complete run succeeded and wrote {len(tablesComplete)} complete table files")

# 3. A file lacking its table, as an interrupted run of an earlier version would leave.
fileName = sorted(tablesComplete)[0]
label    = os.path.basename(fileName).rsplit("_", 1)[0]
with h5py.File(fileName, "r+") as f:
    del f[label]
success, log = run("rebuilt")
if not success:
    print(f"FAILED: the model failed when the table file '{os.path.basename(fileName)}' lacked its table:")
    print(log[-2000:])
elif not tables().get(fileName, False):
    print(f"FAILED: the table file '{os.path.basename(fileName)}', which lacked its table, was not rebuilt")
else:
    print(f"SUCCESS: a table file lacking its table ('{os.path.basename(fileName)}') was rebuilt")

shutil.rmtree(cachePath)
sys.exit(0)
