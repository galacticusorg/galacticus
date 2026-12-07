#!/usr/bin/env python3
"""Check that the Schneider et al. (2015) concentration refuses to supply its definition when its reference cosmology differs.

The `schneider2015` concentration class maps the concentration of a reference model onto the target model. The definition of
that concentration (its virial density contrast, e.g. 200 times the critical density, and its dark matter profile) is built with
the reference cosmology. When the `concentration` scale radius class corrects for the concentration definition
(`correctForConcentrationDefinition=true`) it evaluates that definition at the cosmic time of the target model. If the reference
model has a different background cosmology, that time corresponds to a different redshift in it, and the definition is wrong
(e.g. the density contrast relative to the mean is 7% too high at z=0 for the cosmologies used here). An error must then be
reported instead.

This runs `parameters/quickTest.xml`, with its concentration replaced by `schneider2015`, three times:

    differentCorrected  : reference cosmology differs (H0, Omega_M, Omega_Lambda), definition corrected   - must fail, with the error
    differentUncorrected: reference cosmology differs, definition not corrected                         - must run
    sameCorrected       : reference cosmology differs only in Omega_b, definition corrected             - must run

Andrew Benson, with assistance from Claude.
"""
import os
import subprocess
import sys

import lxml.etree as etree

parameterFile = "parameters/quickTest.xml"
os.makedirs("outputs", exist_ok=True)

# The reference model, taken from the first schneider2015 block of testSuite/test-methods.xml.
referenceXML = """
<reference value="" ignoreWarnings="true">
  <criticalOverdensity value="fixed">
    <criticalOverdensity value="1.686"/>
  </criticalOverdensity>
  <cosmologicalMassVariance value="filteredPower"/>
  <cosmologyParameters value="simple">
    <HubbleConstant value="{HubbleConstant}"/>
    <OmegaMatter value="{OmegaMatter}"/>
    <OmegaDarkEnergy value="{OmegaDarkEnergy}"/>
    <OmegaBaryon value="{OmegaBaryon}"/>
    <temperatureCMB value="2.72548"/>
  </cosmologyParameters>
  <darkMatterProfileConcentration value="gao2008"/>
  <linearGrowth value="collisionlessMatter"/>
  <cosmologyFunctions value="matterLambda"/>
  <powerSpectrumPrimordial value="powerLaw">
    <index value="1.0"/>
    <wavenumberReference value="1.0"/>
    <running value="0.0"/>
  </powerSpectrumPrimordial>
  <powerSpectrumPrimordialTransferred value="simple"/>
  <powerSpectrumNormalizer value="sigma8">
    <sigma_8 value="0.9"/>
  </powerSpectrumNormalizer>
  <powerSpectrumWindowFunction value="topHat"/>
  <transferFunction value="eisensteinHu1999">
    <neutrinoNumberEffective value="3.046"/>
    <neutrinoMassSummed value="0.000"/>
  </transferFunction>
</reference>
"""
messageError = "the reference and target models have different background cosmologies"


def run(label, cosmology, correct):
    """Run the model, returning its exit status and log."""
    parameters = etree.parse(os.path.join("..", parameterFile))
    root       = parameters.getroot()
    # Use the target cosmology of quickTest.xml for the reference model unless told otherwise.
    target     = {name: root.find("cosmologyParameters").find(name).get("value") for name in ("HubbleConstant", "OmegaMatter", "OmegaDarkEnergy", "OmegaBaryon")}
    target.update(cosmology)
    concentration = root.find("darkMatterProfileConcentration")
    concentration.set("value", "schneider2015")
    for child in list(concentration):
        concentration.remove(child)
    concentration.append(etree.fromstring(referenceXML.format(**target)))
    scaleRadius = root.find("darkMatterProfileScaleRadius").find("darkMatterProfileScaleRadius")
    if scaleRadius is None or scaleRadius.get("value") != "concentration":
        return None, "the concentration scale radius class was not found in the parameter file"
    etree.SubElement(scaleRadius, "correctForConcentrationDefinition", value="true" if correct else "false")
    outputFile = f"testSuite/outputs/schneider2015DefinitionCosmology_{label}.hdf5"
    for element in root.findall("outputFileName"):
        root.remove(element)
    etree.SubElement(root, "outputFileName", value=outputFile)
    parameterPath = os.path.join("outputs", f"schneider2015DefinitionCosmology_{label}.xml")
    parameters.write(parameterPath, pretty_print=True)
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/{parameterPath}", shell=True, capture_output=True)
    log    = status.stdout.decode(errors="replace") + status.stderr.decode(errors="replace")
    with open(os.path.join("outputs", f"schneider2015DefinitionCosmology_{label}.log"), "w") as logFile:
        logFile.write(log)
    return status.returncode, log


cosmologyDifferent = {"HubbleConstant": "70.0", "OmegaMatter": "0.32", "OmegaDarkEnergy": "0.68", "OmegaBaryon": "0.045"}
cosmologySame      = {"OmegaBaryon": "0.040"}

status, log = run("differentCorrected", cosmologyDifferent, correct=True)
if status is None:
    print(f"FAILED: {log}")
    sys.exit(0)
if status != 0 and messageError in log:
    print("SUCCESS: an error is reported when the definition is corrected with a different reference cosmology")
else:
    print("FAILED: no error was reported when the definition is corrected with a different reference cosmology")

status, log = run("differentUncorrected", cosmologyDifferent, correct=False)
if status == 0:
    print("SUCCESS: the model runs with a different reference cosmology when the definition is not corrected")
else:
    print("FAILED: the model did not run with a different reference cosmology when the definition is not corrected:")
    print(log[-2000:])

status, log = run("sameCorrected", cosmologySame, correct=True)
if status == 0:
    print("SUCCESS: the model runs with the definition corrected when the reference cosmology differs only in Omega_b")
else:
    print("FAILED: the model did not run with the definition corrected when the reference cosmology differs only in Omega_b:")
    print(log[-2000:])

sys.exit(0)
