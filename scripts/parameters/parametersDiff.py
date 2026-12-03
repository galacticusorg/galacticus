#!/usr/bin/env python3
import os
import xml.etree.ElementTree as ET
import argparse
from pathlib import Path
import urllib.request
import tarfile
import subprocess
import sys
import tempfile
import time
import re

# Show differences between two Galacticus parameter files. 
# Andrew Benson (07-September-2024)

# Parse command line arguments.
parser = argparse.ArgumentParser(prog='parametersDiff.py',description='Show differences between two Galacticus parameter files.')
parser.add_argument('parameterFile1')
parser.add_argument('parameterFile2')
parser.add_argument('--respectOrder', action='store_true',help='respect the order of elements when comparing files')
parser.add_argument('--canonicalizeValues', action='store',help='canonicalize all numerical values before comparing')
args = parser.parse_args()

# Install xdiff if necessary.
dynamicPath = os.environ['GALACTICUS_DATA_PATH']+"/dynamic"
xdiffPath   = dynamicPath+"/xdiff-2.4"
xdiff       = Path(xdiffPath+"/xdiff.py")
if not xdiff.is_file():
    # Retry the download: the upstream host (SourceHut) intermittently returns gateway errors, and now
    # blocks automated downloads outright (returning "502 Bad Gateway" from behind an AI-scraper
    # blocker). xdiff is GPL-licensed, so a byte-identical copy of the release tarball is hosted at
    # `users.obs.carnegiescience.edu` and is tried first, with the canonical source retained as a
    # fallback. Each attempt tries every source in turn before waiting to retry. A failure here must
    # not masquerade as a comparison result: this tool follows the diff exit convention (0 = no
    # differences, 1 = differences, >= 2 = trouble), and an uncaught exception would exit with code 1
    # -- indistinguishable from "differences found". An additional URL (e.g. a local mirror) can be
    # given via the GALACTICUS_XDIFF_URL environment variable, and is tried before the others.
    xdiffURLs = [
        "https://users.obs.carnegiescience.edu/abenson/galacticus/xdiff-2.4.tar.gz",
        "https://hg.sr.ht/~nolda/xdiff/archive/2.4.tar.gz"
    ]
    if 'GALACTICUS_XDIFF_URL' in os.environ:
        xdiffURLs.insert(0,os.environ['GALACTICUS_XDIFF_URL'])
    os.makedirs(dynamicPath,exist_ok=True)
    tarFile         = xdiffPath+".tar.gz"
    attemptsMaximum = 5
    obtained        = False
    for attempt in range(attemptsMaximum):
        errors = []
        for xdiffURL in xdiffURLs:
            try:
                urllib.request.urlretrieve(xdiffURL, tarFile)
                with tarfile.open(tarFile) as tarball:
                    tarball.extractall(dynamicPath)
                if xdiff.is_file():
                    obtained = True
                    break
                errors.append(f"'{xdiffURL}': tarball did not provide '{xdiff}'")
            except Exception as error:
                errors.append(f"'{xdiffURL}': {error}")
        if obtained:
            break
        if attempt+1 < attemptsMaximum:
            delay = 2**(attempt+1)
            print(f"attempt {attempt+1} of {attemptsMaximum} to obtain xdiff failed ({'; '.join(errors)}); retrying in {delay}s",file=sys.stderr)
            time.sleep(delay)
        else:
            print(f"FATAL: failed to obtain xdiff after {attemptsMaximum} attempts ({'; '.join(errors)})",file=sys.stderr)
            sys.exit(2)

# `xdiff` imports the `blessings` module solely for optional colored terminal output. That package is
# unmaintained and unavailable on recent Python versions. If it is not installed, drop a minimal no-op shim
# into xdiff's own directory (which is first on its `sys.path` when run as a script) so that the
# `from blessings import Terminal` import succeeds, with styling becoming a pass-through.
blessingsShim = Path(xdiffPath+"/blessings.py")
try:
    import blessings
    if blessingsShim.is_file():
        blessingsShim.unlink()
except ImportError:
    blessingsShim.write_text(
        "class _NoStyle(str):\n"
        "    def __call__(self, text=''):\n"
        "        return text\n"
        "class Terminal:\n"
        "    def __init__(self, *args, **kwargs):\n"
        "        pass\n"
        "    def __getattr__(self, name):\n"
        "        return _NoStyle()\n"
    )

# Create list of file names to compare.
fileNames    = [ args.parameterFile1, args.parameterFile2 ]
fileNamesTmp = [ ]

# If parameter order is not to be respected, created copies of our files with parameters sorted by name.
if not args.respectOrder:
    for i in range(2):
        parametersDoc = ET.parse(fileNames[i])
        parameters    = parametersDoc.getroot()
        for parent in parameters.iter():
            parent[:] = sorted(parent,key=lambda x: x.tag)
        ET.indent(parametersDoc, space="  ", level=0)
        fileOut = tempfile.NamedTemporaryFile(mode="w",encoding="utf8",delete=False)
        fileOut.write(ET.tostring(parameters, encoding="unicode"))
        fileOut.close()
        # Replace the file name with that of our temporary file.
        fileNames[i] = fileOut.name
        fileNamesTmp.append(fileOut.name)

# If values are to be canonicalized, do so.
if args.canonicalizeValues:
    formatCanonical = "{:"+args.canonicalizeValues+"}"
    for i in range(2):
        parametersDoc = ET.parse(fileNames[i])
        parameters    = parametersDoc.getroot()
        for parent in parameters.iter():
            if "value" not in parent.attrib:
                continue
            values          = re.split(r'\s+',parent.attrib['value'].strip())
            valuesCanonical = []
            for value in values:
                try:
                    valueNumeric = float(value)
                    valuesCanonical.append(formatCanonical.format(valueNumeric))
                except ValueError:
                    valuesCanonical.append(value)
            parent.attrib['value'] = " ".join(valuesCanonical)
                
        ET.indent(parametersDoc, space="  ", level=0)
        fileOut = tempfile.NamedTemporaryFile(mode="w",encoding="utf8",delete=False)
        fileOut.write(ET.tostring(parameters, encoding="unicode"))
        fileOut.close()
        # Replace the file name with that of our temporary file.
        fileNames[i] = fileOut.name
        fileNamesTmp.append(fileOut.name)    
            
# Run `xdiff` to compare the files.
print(f"Comparing files '{args.parameterFile1}' and '{args.parameterFile2}'")
status = subprocess.run("python3 "+str(xdiff)+" "+" ".join(fileNames),shell=True)
print()

# Remove any temporary files.
if not args.respectOrder:
    for tmp_file in fileNamesTmp:
        os.unlink(tmp_file)

# Return diff status.
sys.exit(status.returncode)

