#!/usr/bin/env python3
"""Check that the `petts2015` and `lancaster2020` dynamical friction classes honor `[velocityDistributionInHostPotential]`.

Both classes extend `chandrasekhar1943`, which has a `[velocityDistributionInHostPotential]` parameter selecting whether the
velocity distribution of each component of the host is computed in the potential of the whole host or as if that component
were self-gravitating. The subclasses once neither read nor passed on that parameter, so it was reported as unrecognized and
silently ignored. For each class a small galaxy formation model with orbiting satellites is run with the parameter false and
true. It is checked that:

* neither run reports an unrecognized parameter;
* the positions of the satellites present in both runs differ, so the parameter reaches the dynamical friction calculation.
  (Repeated runs with the same parameters give identical positions.)

Andrew Benson, Claude
"""
import os
import re
import subprocess
import sys
import h5py
import numpy as np

# This script runs with the working directory set to testSuite/, while the model is run from the repository root.
parameterFileBase   = "testSuite/parameters/tidalStrippingGalacticComponentsHeated.xml"
frictionElement     = '<satelliteDynamicalFriction value="chandrasekhar1943"/>'
outputFilePattern   = re.compile(r'<outputFileName value="[^"]*"/>')
treeMassesPattern   = re.compile(r'<mergerTreeBuildMasses value="sampledDistributionUniform">.*?</mergerTreeBuildMasses>', re.DOTALL)
outputTimesPattern  = re.compile(r'<outputTimes value="list">.*?</outputTimes>', re.DOTALL)
treeMasses          = '''<mergerTreeBuildMasses value="sampledDistributionUniform">
    <massTreeMinimum value="1.0e11"/>
    <massTreeMaximum value="1.0e12"/>
    <treesPerDecade value="3"/>
  </mergerTreeBuildMasses>'''
outputTimes         = '''<outputTimes value="list">
    <redshifts value="0.0"/>
  </outputTimes>'''
classes             = ("petts2015", "lancaster2020")
# Smallest position difference (in Mpc) counted as a dependence on the parameter.
toleranceDifference = 1.0e-4

os.makedirs("outputs", exist_ok=True)

with open(os.path.join("..", parameterFileBase)) as fileBase:
    parametersBase = fileBase.read()
if parametersBase.count(frictionElement) != 1 or len(outputFilePattern.findall(parametersBase)) != 1 or len(treeMassesPattern.findall(parametersBase)) != 1 or len(outputTimesPattern.findall(parametersBase)) != 1:
    print(f"FAILED: expected exactly one {frictionElement}, one outputFileName, one sampledDistributionUniform mergerTreeBuildMasses, and one list of outputTimes in {parameterFileBase}")
    sys.exit(0)
parametersBase = treeMassesPattern .sub(treeMasses ,parametersBase)
parametersBase = outputTimesPattern.sub(outputTimes,parametersBase)

def runModel(className,inHostPotential):
    """Run the model with the given dynamical friction class and choice of velocity distribution, returning a dictionary of
    satellite positions, or None if the run failed."""
    label          = f"dynamicalFrictionHostPotential_{className}_{inHostPotential}"
    fileParameters = f"testSuite/outputs/{label}.xml"
    fileOutput     = f"testSuite/outputs/{label}.hdf5"
    fileLog        = f"outputs/{label}.log"
    parameters     = parametersBase.replace(frictionElement,f'''<satelliteDynamicalFriction value="{className}">
    <velocityDistributionInHostPotential value="{inHostPotential}"/>
  </satelliteDynamicalFriction>''')
    parameters     = outputFilePattern.sub(f'<outputFileName value="{fileOutput}"/>',parameters)
    with open(os.path.join("..",fileParameters),"w") as fileParametersHandle:
        fileParametersHandle.write(parameters)
    with open(fileLog,"w") as logHandle:
        status = subprocess.run(["./Galacticus.exe",fileParameters],cwd="..",stdout=logHandle,stderr=subprocess.STDOUT)
    with open(fileLog) as logHandle:
        log = logHandle.read()
    if status.returncode != 0:
        print(f"FAILED: model run with satelliteDynamicalFriction={className}, velocityDistributionInHostPotential={inHostPotential} failed (see testSuite/{fileLog})")
        return None
    if re.search(r"unrecognized parameter",log,re.IGNORECASE):
        print(f"FAILED: model run with satelliteDynamicalFriction={className}, velocityDistributionInHostPotential={inHostPotential} reported an unrecognized parameter (see testSuite/{fileLog})")
        return None
    # Trees are output in the order in which they finish, so identify each satellite by its tree and node indices.
    with h5py.File(os.path.join("..",fileOutput),"r") as model:
        output     = model["Outputs/Output1"]
        nodeData   = output["nodeData"]
        satellites = nodeData["nodeIsIsolated"][:] == 0
        indexTree  = np.repeat(output["mergerTreeIndex"][:],output["mergerTreeCount"][:])
        indexNode  = nodeData["nodeIndex"][:]
        position   = np.column_stack([nodeData[f"satellitePosition{axis}"][:] for axis in ("X","Y","Z")])
    return {(tree,node): x for tree, node, x in zip(indexTree[satellites],indexNode[satellites],position[satellites])}

for className in classes:
    positions = {}
    for inHostPotential in ("false","true"):
        positions[inHostPotential] = runModel(className,inHostPotential)
    if positions["false"] is None or positions["true"] is None:
        continue
    satellitesCommon = positions["false"].keys() & positions["true"].keys()
    if not satellitesCommon:
        print(f"FAILED: {className}: the models have no satellites in common")
        continue
    difference = max(np.linalg.norm(positions["true"][satellite]-positions["false"][satellite]) for satellite in satellitesCommon)
    if difference > toleranceDifference:
        print(f"SUCCESS: {className}: satellite orbits depend on velocityDistributionInHostPotential (maximum position difference {difference:.3e} Mpc over {len(satellitesCommon)} satellites)")
    else:
        print(f"FAILED: {className}: satellite orbits do not depend on velocityDistributionInHostPotential (maximum position difference {difference:.3e} Mpc over {len(satellitesCommon)} satellites), so the parameter is ignored")
sys.exit(0)
