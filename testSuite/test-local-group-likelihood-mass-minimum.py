#!/usr/bin/env python3
"""
Test the exclusion of halo mass bins below a minimum halo mass from the likelihoods of the `localGroupStellarMassHaloMassRelation`
and `localGroupOccupationFraction` output analyses.

A small version of the Milky Way validation model (`testSuite/parameters/validate_milkyWay.xml`) is run with these two analyses,
each given a `massHaloMinimum` parameter. The log-likelihood that each analysis writes to the model output is then compared
with one computed here from the model and target datasets written by the analysis:

* for the stellar mass-halo mass relation, -½χ² over the halo mass bins which do not lie wholly below the minimum halo mass;
* for the occupation fraction, the half-normal likelihood of the 50% occupation halo mass, found while ignoring bins which lie
  wholly below the minimum halo mass (and zero if the occupation fraction is at least 50% in all of the remaining bins).

The minimum halo masses are chosen so that excluding bins changes each likelihood, which is also checked, so that the comparison
can tell whether bins were excluded.

This guards against a regression in which bins below the mass resolution of the merger trees, which contain no resolved halos,
were included in these likelihoods.
"""
import os
import subprocess
import sys
import xml.etree.ElementTree as ET

import h5py
import numpy as np

# Paths below are relative to the root of the Galacticus source tree, so work from there: this test is run both from that root
# and, by `test-all.py` and the CI workflows, from the `testSuite` directory.
os.chdir(os.environ.get('GALACTICUS_EXEC_PATH', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')))

# The parameter file is written into `testSuite/outputs`, one directory below the root (as is `testSuite/parameters`), so that the
# relative paths of the files it includes still resolve.
parameterFile = 'testSuite/outputs/localGroupLikelihoodMassMinimum.xml'
logFile       = 'testSuite/outputs/localGroupLikelihoodMassMinimum.log'
outputFile    = 'testSuite/outputs/localGroupLikelihoodMassMinimum.hdf5'
# Number of trees to run at each of the nine Milky Way halo masses (all four at the mean mass).
treeCount     = '0 0 0 0 4 0 0 0 0'
# Minimum halo masses for each analysis. For the stellar mass-halo mass relation this is the mass resolution of the trees, which
# excludes the lowest halo mass bin (spanning 10^7.3 to 10^7.9 M☉). For the occupation fraction it is set above the 50% occupation
# halo mass of this model (about 10^8.7 M☉), so that the occupation fraction is at least 50% in all remaining bins, and the
# log-likelihood is zero (while with all bins included it is about -16).
massHaloMinimumRelation    = 8.0e7
massHaloMinimumOccupation  = 1.0e9
# Parameters of the 50% occupation halo mass constraint (as set in `source/output/analyses/Local_Group/occupation_fraction.F90`).
massHaloHalfLogarithmicConstraint      = 7.51
massHaloHalfLogarithmicConstraintWidth = 0.21
logImprobable                          = -1.0e-16*np.finfo(np.float64).max  # As in `source/models/likelihoods/constants.F90`.
toleranceRelative                      = 1.0e-6

os.makedirs('testSuite/outputs', exist_ok=True)

def binIndexMinimum(binCenterLogarithmic, valueMinimum):
    """Return the index of the first bin which does not lie wholly below the given minimum value."""
    edgesUpper = np.append(0.5*(binCenterLogarithmic[:-1]+binCenterLogarithmic[1:]), binCenterLogarithmic[-1]+0.5*(binCenterLogarithmic[-1]-binCenterLogarithmic[-2]))
    return int(np.argmax(edgesUpper > np.log10(valueMinimum)))

def logLikelihoodRelation(group, indexMinimum):
    """Return -½χ² for the stellar mass-halo mass relation, using bins from the given index."""
    difference = group['massStellarMean'][indexMinimum:]-group['massStellarMeanTarget'][indexMinimum:]
    covariance = group['massStellarMeanCovariance'][indexMinimum:,indexMinimum:]+group['massStellarMeanCovarianceTarget'][indexMinimum:,indexMinimum:]
    return -0.5*difference @ np.linalg.solve(covariance, difference)

def logLikelihoodOccupation(massHaloLogarithmic, fractionOccupation, indexMinimum):
    """Return the log-likelihood of the 50% occupation halo mass, using bins from the given index."""
    for i in range(len(massHaloLogarithmic)-1, indexMinimum-1, -1):
        if fractionOccupation[i] < 0.5:
            if i == len(massHaloLogarithmic)-1:
                return logImprobable
            massHaloHalfLogarithmic = massHaloLogarithmic[i]+(massHaloLogarithmic[i+1]-massHaloLogarithmic[i])/(fractionOccupation[i+1]-fractionOccupation[i])*(0.5-fractionOccupation[i])
            if massHaloHalfLogarithmic > massHaloHalfLogarithmicConstraint:
                return -0.5*(massHaloHalfLogarithmic-massHaloHalfLogarithmicConstraint)**2/massHaloHalfLogarithmicConstraintWidth**2
            return 0.0
    return 0.0

# Write a parameter file: the Milky Way validation model, with fewer trees, and only the two analyses tested here.
ET.register_namespace('xi', 'http://www.w3.org/2001/XInclude')
tree       = ET.parse('testSuite/parameters/validate_milkyWay.xml')
parameters = tree.getroot()
parameters.find('mergerTreeBuildMasses').find('treeCount').set('value', treeCount)
parameters.find('outputFileName').set('value', outputFile)
parameters.remove(parameters.find('outputAnalysis'))
analyses = ET.SubElement(parameters, 'outputAnalysis', value='multi')
for name, massHaloMinimum in (('localGroupStellarMassHaloMassRelation', massHaloMinimumRelation), ('localGroupOccupationFraction', massHaloMinimumOccupation)):
    analysis = ET.SubElement(analyses, 'outputAnalysis', value=name)
    ET.SubElement(analysis, 'positionType'   , value='orbital'           )
    ET.SubElement(analysis, 'massHaloMinimum', value=str(massHaloMinimum))
tree.write(parameterFile)

# Run the model.
status = subprocess.run(f'./Galacticus.exe {parameterFile} > {logFile} 2>&1', shell=True)
if status.returncode != 0:
    print(f'FAILED: model run (see {logFile})')
    subprocess.run(f'tail -n 30 {logFile}', shell=True)
    sys.exit(0)
print('SUCCESS: model run')

with h5py.File(outputFile, 'r') as model:
    for name in ('localGroupStellarMassHaloMassRelation', 'localGroupOccupationFraction'):
        if 'analyses' not in model or name not in model['analyses']:
            print(f'FAILED: analysis "{name}" not found in the model output')
            sys.exit(0)
    # Stellar mass-halo mass relation.
    group                = model['analyses']['localGroupStellarMassHaloMassRelation']
    massHaloLogarithmic  = np.log10(group['massHalo'][:])
    indexMinimum         = binIndexMinimum(massHaloLogarithmic, massHaloMinimumRelation)
    logLikelihoodModel   = group.attrs['logLikelihood']
    logLikelihoodAll     = logLikelihoodRelation(group, 0           )
    logLikelihoodExpect  = logLikelihoodRelation(group, indexMinimum)
    print(f'Stellar mass-halo mass relation: {indexMinimum} bin(s) excluded; log-likelihood {logLikelihoodModel} (expected {logLikelihoodExpect}; with all bins {logLikelihoodAll})')
    if indexMinimum == 0 or np.isclose(logLikelihoodAll, logLikelihoodExpect, rtol=toleranceRelative, atol=0.0):
        print('FAILED: the stellar mass-halo mass relation likelihood is unchanged by excluding bins, so this model cannot test the exclusion')
    elif np.isclose(logLikelihoodModel, logLikelihoodExpect, rtol=toleranceRelative, atol=0.0):
        print('SUCCESS: the stellar mass-halo mass relation likelihood excludes bins below the minimum halo mass')
    else:
        print('FAILED: the stellar mass-halo mass relation likelihood does not match that expected when excluding bins below the minimum halo mass')
    # Occupation fraction.
    group                = model['analyses']['localGroupOccupationFraction']
    massHaloLogarithmic  = np.log10(group['massHalo'][:])
    fractionOccupation   = group['fractionOccupation'][:]
    indexMinimum         = binIndexMinimum(massHaloLogarithmic, massHaloMinimumOccupation)
    logLikelihoodModel   = group.attrs['logLikelihood']
    logLikelihoodAll     = logLikelihoodOccupation(massHaloLogarithmic, fractionOccupation, 0           )
    logLikelihoodExpect  = logLikelihoodOccupation(massHaloLogarithmic, fractionOccupation, indexMinimum)
    print(f'Occupation fraction: {indexMinimum} bin(s) excluded; log-likelihood {logLikelihoodModel} (expected {logLikelihoodExpect}; with all bins {logLikelihoodAll})')
    if indexMinimum == 0 or np.isclose(logLikelihoodAll, logLikelihoodExpect, rtol=toleranceRelative, atol=0.0):
        print('FAILED: the occupation fraction likelihood is unchanged by excluding bins, so this model cannot test the exclusion')
    elif np.isclose(logLikelihoodModel, logLikelihoodExpect, rtol=toleranceRelative, atol=1.0e-12):
        print('SUCCESS: the occupation fraction likelihood excludes bins below the minimum halo mass')
    else:
        print('FAILED: the occupation fraction likelihood does not match that expected when excluding bins below the minimum halo mass')
sys.exit(0)
