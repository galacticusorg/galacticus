#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np

# Check the error-convolved halo mass function against an independent calculation. The observed mass function is the forward
# model n_obs(M) = ∫ n(M′) P(M|M′) dM′, where P(M|M′) is a Gaussian in the observed mass, M, of width σ = f M′ set at the true
# mass, M′. Here the fractional error, f, is constant, and the intrinsic mass function, n(M′), is tabulated finely by a separate
# run of the model, so the integral can be computed directly by quadrature. Previously the convolution was divided by
# ∫ P(M|M′) dM′, which is not unity when σ depends on M′, underestimating the observed mass function (by about 2% for the
# fractional error used here).
# Andrew Benson, Claude (16-December-2026)

errorFractional   = 0.15
toleranceRelative = 1.0e-3

def makeParameters(name,massMinimum,massMaximum,pointsPerDecade,convolved):
    tree       = ET.parse("../parameters/quickTest.haloMassFunction.xml")
    parameters = tree.getroot()
    task       = parameters.find("task")
    for child in list(task):
        task.remove(child)
    task.set("value","haloMassFunction")
    for parameterName, value in (("massHaloMinimum",massMinimum),("massHaloMaximum",massMaximum),("pointsPerDecade",pointsPerDecade),("includeMassAccretionRate","false"),("includeUnevolvedSubhaloMassFunction","false")):
        ET.SubElement(task,parameterName,{"value": value})
    outputFileName = parameters.find("outputFileName")
    if outputFileName is None:
        outputFileName = ET.SubElement(parameters,"outputFileName")
    outputFileName.set("value","testSuite/outputs/"+name+".hdf5")
    outputTimes = parameters.find("outputTimes")
    outputTimes.find("redshifts").set("value","0.0")
    if convolved:
        massFunction = parameters.find("haloMassFunction")
        intrinsic    = ET.fromstring(ET.tostring(massFunction))
        massFunction.clear()
        massFunction.set("value","errorConvolved")
        ET.SubElement(massFunction,"errorFractionalMaximum",{"value": "1.0"   })
        ET.SubElement(massFunction,"toleranceRelative"     ,{"value": "1.0e-6"})
        error = ET.SubElement(massFunction,"nbodyHaloMassError",{"value": "powerLaw"})
        ET.SubElement(error,"normalization"          ,{"value": str(errorFractional)})
        ET.SubElement(error,"exponent"               ,{"value": "0.0"               })
        ET.SubElement(error,"fractionalErrorHighMass",{"value": "0.0"               })
        massFunction.append(intrinsic)
    tree.write("outputs/"+name+".xml")

def runModel(name):
    log    = open("outputs/"+name+".log","w")
    status = subprocess.run("cd ..; ./Galacticus.exe testSuite/outputs/"+name+".xml",stdout=log,stderr=log,shell=True)
    log.close()
    if status.returncode != 0 or subprocess.run("grep -q -i -e fatal -e aborted outputs/"+name+".log",shell=True).returncode == 0:
        print("FAILED: model run ("+name+"):")
        subprocess.run("cat outputs/"+name+".log",shell=True)
        sys.exit(0)

subprocess.run("mkdir -p outputs",shell=True)
# The intrinsic mass function, tabulated finely and over a range wide enough to cover the convolution integrals.
makeParameters("haloMassFunctionErrorConvolvedIntrinsic","1.0e08","1.0e16","100",False)
runModel      ("haloMassFunctionErrorConvolvedIntrinsic")
# The convolved mass function.
makeParameters("haloMassFunctionErrorConvolved"         ,"1.0e10","1.0e14","2"  ,True )
runModel      ("haloMassFunctionErrorConvolved"         )
print("SUCCESS: model runs")

# Compute the convolved mass function by quadrature over the tabulated intrinsic mass function, interpolated in log-log space.
with h5py.File("outputs/haloMassFunctionErrorConvolvedIntrinsic.hdf5","r") as model:
    output                  = model["Outputs/Output1"]
    massIntrinsic           = output["haloMass"         ][:]
    massFunctionIntrinsic   = output["haloMassFunctionM"][:]
with h5py.File("outputs/haloMassFunctionErrorConvolved.hdf5","r") as model:
    output                  = model["Outputs/Output1"]
    mass                    = output["haloMass"         ][:]
    massFunctionConvolved   = output["haloMassFunctionM"][:]
failed = False
for i in range(len(mass)):
    massPrime          = np.exp(np.linspace(np.log(mass[i]/(1.0+8.0*errorFractional)),np.log(mass[i]/(1.0-6.0*errorFractional)),200001))
    sigma              = errorFractional*massPrime
    kernel             = np.exp(-0.5*((massPrime-mass[i])/sigma)**2)/np.sqrt(2.0*np.pi)/sigma
    massFunctionPrime  = np.exp(np.interp(np.log(massPrime),np.log(massIntrinsic),np.log(massFunctionIntrinsic)))
    integrand          = massFunctionPrime*kernel*massPrime
    massFunctionTarget = np.sum(0.5*(integrand[1:]+integrand[:-1])*np.diff(np.log(massPrime)))
    errorRelative      = massFunctionConvolved[i]/massFunctionTarget-1.0
    status             = "ok" if abs(errorRelative) < toleranceRelative else "error"
    print(f"   M = {mass[i]:9.3e}: convolved = {massFunctionConvolved[i]:12.6e}, expected = {massFunctionTarget:12.6e} ({100.0*errorRelative:+7.4f}%) [{status}]")
    if abs(errorRelative) >= toleranceRelative:
        failed = True
if failed:
    print("FAILED: error-convolved halo mass function does not match the independent calculation")
else:
    print("SUCCESS: error-convolved halo mass function matches the independent calculation")
