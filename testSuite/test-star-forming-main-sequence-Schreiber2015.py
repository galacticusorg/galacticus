#!/usr/bin/env python3
"""
Test the star-forming selection of the `starFormingMainSequenceSchreiber2015` output analysis.

The analysis computes the mean specific star formation rate (sSFR) of star-forming galaxies in bins of stellar mass,
selecting as star-forming those galaxies with an sSFR at or above a threshold which depends on the redshift range of the
dataset (10^logSFR0 Gyr⁻¹, with logSFR0 from -1.15 at 0.3 < z < 0.7 to +0.05 at 3.5 < z < 5.0).

Here a small model is run with the analysis for 3.5 < z < 5.0, together with two instances of the general
`starFormingMainSequence` analysis which read the same dataset and are built from the same operators (including the
conversion of stellar masses and specific star formation rates to the Salpeter IMF of the data, and the scatter in that
conversion), survey geometry and data cosmology, but which are given their galaxy selection explicitly: one selects galaxies with sSFR ≥ 10^0.05
Gyr⁻¹ (the threshold for this redshift range), the other with sSFR ≥ 0.1 Gyr⁻¹. The `Schreiber2015` analysis must agree
with the first. The two reference analyses must differ - otherwise the model contains no galaxies whose selection
depends on the threshold, and the comparison tests nothing.

This guards against a regression in which the per-redshift threshold was computed but not used, and a fixed threshold
of 0.1 Gyr⁻¹ was applied at all redshifts.
"""
import os
import subprocess
import sys
import xml.etree.ElementTree as ET

import h5py
import numpy as np

# Paths below are relative to the root of the Galacticus source tree, so work from there: this test is run both from
# that root and, by `test-all.py` and the CI workflows, from the `testSuite` directory.
os.chdir(os.environ.get('GALACTICUS_EXEC_PATH', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')))

outputPath        = 'testSuite/outputs/starFormingMainSequenceSchreiber2015'
parameterFile     = outputPath+'/parameters.xml'
logFile           = outputPath+'/galacticus.log'
outputFile        = outputPath+'/galacticus.hdf5'
dataPath          = os.environ.get('GALACTICUS_DATA_PATH', '../datasets')
# The redshift range 3.5 < z < 5.0, its index, dataset, and log₁₀ sSFR threshold (as set in
# `source/output/analyses/star_forming_main_sequence/Schreiber2015.F90`), and the formerly-applied fixed threshold.
redshiftIndex     = 6
redshiftMinimum   = 3.5
redshiftMaximum   = 5.0
fileName          = dataPath+'/static/observations/starFormationRate/starFormingMainSequenceSchreiber2015_z3.5_5.0.hdf5'
logSFR0           = 0.05
logSFR0Fixed      = -1.0
labelSchreiber    = 'starFormingMainSequenceSchreiber2015Z3.5_5.0'
# Labels of the reference analyses, to which `starFormingMainSequence` is prefixed in the output.
labelReference    = 'Reference'
labelFixed        = 'Fixed'
# Shift (in dex) applied to model stellar masses by the systematic error polynomial of each analysis, so that model
# galaxies populate the single mass bin of this dataset (at log₁₀M⋆=11.25), while their sSFR and the star-forming
# selection use the unshifted masses.
massShift         = 1.6
toleranceRelative = 1.0e-6

os.makedirs(outputPath, exist_ok=True)

def IMFConversion(parent, name, quantity):
    """Add an operator converting the given quantity from the IMF of the model to the Salpeter IMF of the data."""
    operator     = ET.SubElement(parent, name, value='IMFConversion')
    ET.SubElement(operator, 'quantity', value=quantity)
    dataAnalysis = ET.SubElement(operator, 'dataAnalysis')
    ET.SubElement(dataAnalysis, 'initialMassFunction', value='salpeter1955')

def referenceAnalysis(parameters, label, logSFR0):
    """Add an instance of the general `starFormingMainSequence` analysis which matches the `Schreiber2015` one, but
    for its explicitly-given galaxy selection."""
    analysis = ET.SubElement(parameters, 'outputAnalysis', value='starFormingMainSequence')
    ET.SubElement(analysis, 'fileName', value=fileName)
    ET.SubElement(analysis, 'label'   , value=label   )
    ET.SubElement(analysis, 'comment' , value=label   )
    # Galaxy selection: stellar mass, and sSFR above the given threshold.
    filterAll = ET.SubElement(analysis, 'galacticFilter', value='all')
    filterMass = ET.SubElement(filterAll, 'galacticFilter', value='stellarMass')
    ET.SubElement(filterMass, 'massThreshold', value='1.0e8')
    filterRate = ET.SubElement(filterAll, 'galacticFilter', value='starFormationRate')
    ET.SubElement(filterRate, 'logSFR0', value=str(logSFR0))
    ET.SubElement(filterRate, 'logSFR1', value='1.0'       )
    ET.SubElement(filterRate, 'logM0'  , value='0.0'       )
    # Survey geometry.
    geometry = ET.SubElement(analysis, 'surveyGeometry', value='fullSky')
    ET.SubElement(geometry, 'redshiftMinimum', value=str(redshiftMinimum))
    ET.SubElement(geometry, 'redshiftMaximum', value=str(redshiftMaximum))
    # Cosmology in which the data were analyzed.
    dataAnalysis        = ET.SubElement(analysis, 'dataAnalysis')
    cosmologyFunctions  = ET.SubElement(dataAnalysis, 'cosmologyFunctions', value='matterLambda')
    cosmologyParameters = ET.SubElement(cosmologyFunctions, 'cosmologyParameters', value='simple')
    ET.SubElement(cosmologyParameters, 'OmegaMatter'    , value='0.3'    )
    ET.SubElement(cosmologyParameters, 'OmegaDarkEnergy', value='0.7'    )
    ET.SubElement(cosmologyParameters, 'HubbleConstant' , value='70.0'   )
    ET.SubElement(cosmologyParameters, 'temperatureCMB' , value='2.72548')
    ET.SubElement(cosmologyParameters, 'OmegaBaryon'    , value='0.0'    )
    # Property, weight property, and distribution operators (with the default parameters of the `Schreiber2015` analysis).
    sequence = ET.SubElement(analysis, 'outputAnalysisPropertyOperator', value='sequence')
    IMFConversion(sequence, 'outputAnalysisPropertyOperator', 'mass')
    operator = ET.SubElement(sequence, 'outputAnalysisPropertyOperator', value='systematicPolynomial')
    ET.SubElement(operator, 'zeroPoint'  , value='11.0'        )
    ET.SubElement(operator, 'coefficient', value=str(massShift))
    sequence = ET.SubElement(analysis, 'outputAnalysisWeightPropertyOperator', value='sequence')
    IMFConversion(sequence, 'outputAnalysisPropertyOperator', 'specificStarFormationRate')
    operator = ET.SubElement(sequence, 'outputAnalysisPropertyOperator', value='systematicPolynomial')
    ET.SubElement(operator, 'zeroPoint'  , value='0.0')
    ET.SubElement(operator, 'coefficient', value='0.0')
    sequence = ET.SubElement(analysis, 'outputAnalysisDistributionOperator', value='sequence')
    operator = ET.SubElement(sequence, 'outputAnalysisDistributionOperator', value='randomErrorPolynomial')
    ET.SubElement(operator, 'zeroPoint'   , value='11.0')
    ET.SubElement(operator, 'coefficient' , value='0.07')
    ET.SubElement(operator, 'errorMinimum', value='0.07')
    ET.SubElement(operator, 'errorMaximum', value='0.07')
    operator = ET.SubElement(sequence, 'outputAnalysisDistributionOperator', value='randomErrorIMF')
    IMFConversion(operator, 'outputAnalysisPropertyOperator', 'mass')

# Write a parameter file which adds the analyses to the quick test model. To have galaxies massive enough to pass the
# stellar mass selection at these redshifts, the trees are rooted at the lowest redshift of the range.
tree       = ET.parse('parameters/quickTest.xml')
parameters = tree.getroot()
ET.SubElement(parameters.find('mergerTreeConstructor'), 'redshiftBase', value='3.75')
masses     = parameters.find('mergerTreeBuildMasses')
masses.find('massTreeMinimum').set('value', '1.0e11')
masses.find('massTreeMaximum').set('value', '1.0e13')
masses.find('treesPerDecade' ).set('value', '10'    )
outputter  = parameters.find('mergerTreeOutputter')
parameters.remove(outputter)
multi      = ET.SubElement(parameters, 'mergerTreeOutputter', value='multi')
multi.append(outputter)
ET.SubElement(multi, 'mergerTreeOutputter', value='analyzer')
# The analyses require at least two outputs in their redshift range.
outputTimes = ET.SubElement(parameters, 'outputTimes', value='list')
ET.SubElement(outputTimes, 'redshifts', value='3.75 4.25 4.75')
analyses    = ET.SubElement(parameters, 'outputAnalysis', value='multi')
analysis    = ET.SubElement(analyses, 'outputAnalysis', value='starFormingMainSequenceSchreiber2015')
ET.SubElement(analysis, 'redshiftIndex'                       , value=str(redshiftIndex))
ET.SubElement(analysis, 'systematicErrorPolynomialCoefficient', value=str(massShift)    )
referenceAnalysis(analyses, labelReference, logSFR0     )
referenceAnalysis(analyses, labelFixed    , logSFR0Fixed)
ET.SubElement(parameters, 'outputFileName', value=outputFile)
tree.write(parameterFile)

# Run the model.
status = subprocess.run(f'./Galacticus.exe {parameterFile} > {logFile} 2>&1', shell=True)
if status.returncode != 0:
    print(f'FAILED: model run (see {logFile})')
    subprocess.run(f'tail -n 30 {logFile}', shell=True)
    sys.exit(0)
print('SUCCESS: model run')

with h5py.File(outputFile, 'r') as model:
    means = {}
    for label, name in ((labelSchreiber, labelSchreiber), (labelReference, 'starFormingMainSequence'+labelReference), (labelFixed, 'starFormingMainSequence'+labelFixed)):
        if 'analyses' not in model or name not in model['analyses']:
            print(f'FAILED: analysis "{name}" not found in the model output')
            sys.exit(0)
        group        = model['analyses'][name]
        means[label] = (group['rateStarFormationSpecific'][:], np.diag(group['rateStarFormationSpecificCovariance'][:]))
# Every bin must be populated, or the comparison is empty.
if any(np.any(variance <= 0.0) for mean, variance in means.values()):
    print(f'FAILED: some mass bins contain no model galaxies: {means}')
    sys.exit(0)
print('SUCCESS: all mass bins are populated')
# The reference analyses must differ, or the selection threshold does not matter in this model.
meanSchreiber, meanReference, meanFixed = (means[label][0] for label in (labelSchreiber, labelReference, labelFixed))
if np.allclose(meanReference, meanFixed, rtol=toleranceRelative, atol=0.0):
    print(f'FAILED: the reference analyses with sSFR thresholds of 10^{logSFR0} and 10^{logSFR0Fixed} Gyr⁻¹ agree ({meanReference}), so this model cannot test the selection')
    sys.exit(0)
print(f'SUCCESS: the reference analyses with sSFR thresholds of 10^{logSFR0} and 10^{logSFR0Fixed} Gyr⁻¹ differ ({meanReference} vs. {meanFixed})')
# The Schreiber2015 analysis must apply the threshold for its redshift range.
if np.allclose(meanSchreiber, meanReference, rtol=toleranceRelative, atol=0.0):
    print(f'SUCCESS: the Schreiber2015 analysis matches the reference analysis with an sSFR threshold of 10^{logSFR0} Gyr⁻¹')
else:
    print(f'FAILED: the Schreiber2015 analysis ({meanSchreiber}) does not match the reference analysis with an sSFR threshold of 10^{logSFR0} Gyr⁻¹ ({meanReference}; with 10^{logSFR0Fixed} Gyr⁻¹ it is {meanFixed})')
sys.exit(0)
