#!/usr/bin/env python3
"""Test that the `scalarizer` node property extractor rejects an invalid `element` or `item` cleanly.

The scalarizer selects one entry from an array, tuple or multi extractor. It used to check only the upper bounds of `element`
and `item`, and only when extracting a property. The outputter asks for the name, description and units of each property
before extracting any, and these indexed the wrapped extractor's metadata with an unchecked `element`, so an out-of-range
value gave a garbage dataset name or a crash rather than an error message. A value below 1 was never checked at all.

A small model (`quickTest.xml`) is run with a scalarizer wrapping a tuple extractor (`virialProperties`, with 3 elements) and
one wrapping an array extractor (`massProfile`, with 2 items and 1 element). Valid selections must run to completion and write
the scalarized property; each invalid selection must stop with the expected error message (and must not crash or complete).

Andrew Benson (17-December-2026)
"""

import os
import subprocess
import sys

import h5py

pathOutputDirectory = os.path.abspath("outputs/nodePropertyExtractorScalarizer")
os.makedirs(pathOutputDirectory, exist_ok=True)

extractorTuple = '''
  <nodePropertyExtractor value="scalarizer">
    <element value="{element}"/>
    <nodePropertyExtractor value="virialProperties"/>
  </nodePropertyExtractor>
'''
extractorArray = '''
  <nodePropertyExtractor value="scalarizer">
    <item value="{item}"/>
    <element value="{element}"/>
    <nodePropertyExtractor value="massProfile">
      <radiusSpecifiers value="radius:all:all:10.0e-3 radius:all:all:100.0e-3"/>
    </nodePropertyExtractor>
  </nodePropertyExtractor>
'''

# Each case: (label, extractor, expected dataset for a valid case, or expected error message for an invalid one).
cases = [
    ("tuple, element 2"           , extractorTuple.format(element=2        ), ("dataset", "darkMatterOnlyVelocityVirial"            )),
    ("array, item 2, element 1"   , extractorArray.format(item=2,element=1 ), ("dataset", "massProfile"                             )),
    ("tuple, element 0"           , extractorTuple.format(element=0        ), ("error"  , "element must be at least 1"              )),
    ("tuple, element 4 (of 3)"    , extractorTuple.format(element=4        ), ("error"  , "element (4) exceeds the number of properties (3)")),
    ("array, item 0"              , extractorArray.format(item=0,element=1 ), ("error"  , "item must be at least 1"                 )),
    ("array, element 2 (of 1)"    , extractorArray.format(item=1,element=2 ), ("error"  , "element (2) exceeds the number of properties (1)")),
]

with open("../parameters/quickTest.xml") as fileIn:
    parametersBase = fileIn.read()

failed = False
for index, (label, extractor, (kind, expected)) in enumerate(cases):
    name           = f"case{index}"
    fileParameters = os.path.join(pathOutputDirectory, f"{name}.xml")
    fileOutput     = os.path.join(pathOutputDirectory, f"{name}.hdf5")
    fileLog        = os.path.join(pathOutputDirectory, f"{name}.log")
    with open(fileParameters, "w") as fileOut:
        fileOut.write(
            parametersBase.replace(
                "</parameters>",
                f'  <outputFileName value="{fileOutput}"/>\n{extractor}</parameters>'
            )
        )
    with open(fileLog, "w") as log:
        status = subprocess.run(f"cd ..; ./Galacticus.exe {fileParameters}", shell=True, stdout=log, stderr=subprocess.STDOUT)
    with open(fileLog) as log:
        output = log.read()
    if kind == "dataset":
        if status.returncode != 0:
            print(f"FAILED: {label}: model did not complete (return code {status.returncode}); see {fileLog}")
            failed = True
            continue
        with h5py.File(fileOutput, "r") as model:
            datasets = model["Outputs/Output1/nodeData"]
            if expected not in datasets:
                print(f"FAILED: {label}: dataset '{expected}' was not written")
                failed = True
                continue
        print(f"SUCCESS: {label}: model completed and wrote '{expected}'")
    else:
        # A crash reports 128+signal through the shell, or a negative signal number if not run through a shell. Galacticus's own
        # signal handler reports a segfault, and exits with the signal number.
        if status.returncode > 128 or status.returncode < 0 or "segfault" in output:
            print(f"FAILED: {label}: model crashed (return code {status.returncode}); see {fileLog}")
            failed = True
            continue
        if status.returncode == 0:
            print(f"FAILED: {label}: model completed, but the selection is invalid and should have been rejected")
            failed = True
            continue
        if expected not in output:
            print(f"FAILED: {label}: model stopped (return code {status.returncode}) without the expected message ['{expected}']; see {fileLog}")
            failed = True
            continue
        print(f"SUCCESS: {label}: rejected with the expected message")

# Always exit with status 0 - failure is signaled by "FAILED" in the output above.
if failed:
    print("FAILED: scalarizer node property extractor test")
    sys.exit(0)
print("SUCCESS: scalarizer node property extractor test")
