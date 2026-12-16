#!/usr/bin/env python3
"""Test that the Parkinson, Cole & Helly (PCH) and PCH+ merger tree branching probabilities reject parameters they cannot evaluate.

1. For :math:`\\gamma_1 \\ge 1` the subresolution merger fraction diverges, but its closed form is finite and negative. The tree
   builder takes that negative value to mean that the branch is too close to the resolution limit, and silently truncates it.
   The constructor must stop with an error.
2. For :math:`\\gamma_3=-1/2,-3/2,\\ldots` the PCH+ branching probability bounds cannot be evaluated, with or without
   tabulation of the hypergeometric functions. Without tabulation the run previously stopped with a floating point exception
   (at :math:`\\gamma_3=-1/2`). The constructor must stop with an error that says why.

Each case runs `quickTest.xml` with changed parameters, and checks that the model stops with the expected message.

Andrew Benson, Claude
"""

import os
import subprocess
import sys

try:
    os.mkdir("outputs")
except FileExistsError:
    pass

branchingPCH = """
    <mergerTreeBranchingProbability value="parkinsonColeHelly">
      <G0 value="+0.57"/>
      <gamma1 value="{gamma1}"/>
      <gamma2 value="-0.01"/>
      <accuracyFirstOrder value="+0.10"/>
    </mergerTreeBranchingProbability>"""
branchingPCHPlus = """
    <mergerTreeBranchingProbability value="PCHPlus">
      <G0 value="+0.57"/>
      <gamma1 value="+0.38"/>
      <gamma2 value="-0.01"/>
      <gamma3 value="{gamma3}"/>
      <accuracyFirstOrder value="+0.10"/>
      <hypergeometricTabulate value="{tabulate}"/>
    </mergerTreeBranchingProbability>"""

# Each case: a label, the branching probability to use, and the message which the model must report.
cases = [
    ("gamma1-1.2", branchingPCH.format(gamma1="1.2"), "γ₁≥1 leads to divergent integrals"),
    ("gamma1-1.0", branchingPCH.format(gamma1="1.0"), "γ₁≥1 leads to divergent integrals"),
    ("gamma3-0.5-untabulated", branchingPCHPlus.format(gamma3="-0.5", tabulate="false"), "γ₃=-½,-³/₂,… cannot be evaluated"),
    ("gamma3-1.5-untabulated", branchingPCHPlus.format(gamma3="-1.5", tabulate="false"), "γ₃=-½,-³/₂,… cannot be evaluated"),
    ("gamma3-0.5-tabulated", branchingPCHPlus.format(gamma3="-0.5", tabulate="true"), "γ₃=-½,-³/₂,… cannot be evaluated"),
]

for label, branching, message in cases:
    fileNameChanges = f"outputs/test-PCH-parameter-validation-{label}.changes.xml"
    fileNameLog = f"outputs/test-PCH-parameter-validation-{label}.log"
    with open(fileNameChanges, "w") as fileChanges:
        fileChanges.write(f"""<?xml version="1.0" encoding="UTF-8"?>
<changes>
  <change type="replace" path="mergerTreeBranchingProbability">{branching}
  </change>
  <change type="replaceOrAppend" path="outputFileName">
    <outputFileName value="testSuite/outputs/test-PCH-parameter-validation-{label}.hdf5"/>
  </change>
</changes>
""")
    with open(fileNameLog, "w") as fileLog:
        status = subprocess.run(
            f"cd ..; ./Galacticus.exe parameters/quickTest.xml testSuite/{fileNameChanges}",
            shell=True,
            stdout=fileLog,
            stderr=subprocess.STDOUT,
        )
    with open(fileNameLog, encoding="utf-8", errors="replace") as fileLog:
        log = fileLog.read()
    if status.returncode == 0:
        print(f"FAILED: {label}: model ran, but should have stopped with an error (see testSuite/{fileNameLog})")
    elif message not in log:
        print(f"FAILED: {label}: model stopped without reporting '{message}' (see testSuite/{fileNameLog})")
    else:
        print(f"SUCCESS: {label}: model stopped and reported '{message}'")

sys.exit(0)
