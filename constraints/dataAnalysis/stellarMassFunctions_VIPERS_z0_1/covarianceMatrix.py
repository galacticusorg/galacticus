#!/usr/bin/env python3
# Build the HDF5 files of the Davidzon et al. (2013) VIPERS stellar mass functions used by the
# outputAnalysisMassFunctionStellarVIPERS class, and compute their covariance matrices.
# Andrew Benson (11-December-2026)
#
# For each of the five redshift bins of Table 1 of Davidzon et al. (2013), the mass function is read from
# static/observations/massFunctionsStellar/Stellar_Mass_Functions_VIPERS_2013.xml and the bins at or above the mass
# completeness limit are kept. These are written to an HDF5 file as the observed mass function (per unit ln M), along with
# an effective number of galaxies per bin, N=(phi/sigma)^2, where sigma is the mean of the upper and lower Poisson errors of
# Table 1. With this number the Poisson term of the covariance matrix equals sigma^2, so it includes the statistical weights
# of the sample. Galacticus' massFunctionCovariance task then adds the covariance matrix (Poisson, halo occupancy and
# large-scale structure terms) to the file.
#
# The halo occupancy distribution used for the halo and large-scale structure terms is the Behroozi et al. (2010) model
# fitted (in 2014) to the earlier VIPERS mass functions supplied by I. Davidzon (private communication), in the bins
# 0.5<z<0.6, 0.6<z<0.8, and 0.8<z<1.0. Each bin here uses the fit for the earlier bin that contains it. Those data differ
# from Table 1 by less than 0.1 dex below 10^11.3 M_sun.
#
# Usage: covarianceMatrix.py <outputDirectory> [<redshiftBin> ...]
# The files are written to <outputDirectory> (e.g. $GALACTICUS_DATA_PATH/static/observations/massFunctionsStellar). With no
# redshift bins given, all five are computed.

import os
import sys
import subprocess
import numpy as np
import h5py
import xml.etree.ElementTree as ET

execPath = os.environ['GALACTICUS_EXEC_PATH'].rstrip('/') + '/'
dataPath = os.environ['GALACTICUS_DATA_PATH'].rstrip('/') + '/'
if len(sys.argv) < 2:
    print("Usage: covarianceMatrix.py <outputDirectory> [<redshiftBin> ...]", file=sys.stderr)
    sys.exit(1)
outputDirectory = os.path.abspath(sys.argv[1])
redshiftBins    = [int(i) for i in sys.argv[2:]] if len(sys.argv) > 2 else list(range(5))
workDirectory   = execPath + 'constraints/dataAnalysis/stellarMassFunctions_VIPERS_z0_1/'

# Labels used in file names for each redshift bin.
fileLabels = ['0.55', '0.65', '0.75', '0.85', '1.00']

# Behroozi et al. (2010) HOD parameters fitted to the earlier data in 0.5<z<0.6, 0.6<z<0.8, and 0.8<z<1.0.
hodFits = [
    {'alphaSatellite': 0.9806647631162677, 'log10M1': 12.938349980991132, 'log10Mstar0': 10.870444003746988, 'beta': 0.4880944507479968 , 'delta': 1.8630512296143056 , 'gamma': 0.6813108619027599, 'sigmaLogMstar': 0.26598175889465187 , 'BCut': 10.945333903163192, 'BSatellite':  9.552218691210278, 'betaCut': -2.515035342139889 , 'betaSatellite': 1.665573228020417 },
    {'alphaSatellite': 0.9820856459341025, 'log10M1': 12.510108959809731, 'log10Mstar0': 10.697459040292884, 'beta': 0.29911049251873073, 'delta': 0.39272347283856207, 'gamma': 0.9242093628689154, 'sigmaLogMstar': 0.028362155305459755, 'BCut': 118.13706712232774, 'BSatellite':  7.713360814964644, 'betaCut': -3.3394755872993365, 'betaSatellite': 1.2358803086764039},
    {'alphaSatellite': 0.9836487262925802, 'log10M1': 13.00201204021789 , 'log10Mstar0': 10.84596376996207 , 'beta': 0.4838945723103542 , 'delta': 3.9057257315428364 , 'gamma': 3.192501220278752 , 'sigmaLogMstar': 0.2705934313870795  , 'BCut': 108.73827588290536, 'BSatellite': 14.097926880605286, 'betaCut': -2.9072212434365166, 'betaSatellite': 1.630509480273968 },
]
hodForBin = [0, 1, 1, 2, 2]

# Width of the mass bins (in dex).
binWidth = 0.2

# Read the mass functions.
tree    = ET.parse(dataPath + 'static/observations/massFunctionsStellar/Stellar_Mass_Functions_VIPERS_2013.xml')
columns = tree.getroot().find('massFunction').findall('columns')

def data(column, name):
    return np.array([float(d.text) for d in column.find(name).findall('datum')])

def writeParameters(element, group):
    # Write the parameters below an element of a parameter file into an HDF5 group: each parameter becomes an attribute holding
    # its value, and a parameter with subparameters also becomes a subgroup holding them.
    for child in element:
        if not isinstance(child.tag, str):
            continue
        if child.get('value') is not None:
            group.attrs[child.tag] = child.get('value')
        if len(child) > 0:
            writeParameters(child, group.create_group(child.tag))

for redshiftBin in redshiftBins:
    column                = columns[redshiftBin]
    redshiftMinimum       = float(column.find('redshiftLow' ).text)
    redshiftMaximum       = float(column.find('redshiftHigh').text)
    massCompletenessLimit = data(column, 'massCompletenessLimit')[0]
    logarithmicMass       = data(column, 'mass'        )
    massFunction          = data(column, 'massFunction')
    errorLower            = data(column, 'lowerError'  )
    errorUpper            = data(column, 'upperError'  )
    # Keep bins at or above the mass completeness limit.
    complete              = logarithmicMass >= massCompletenessLimit
    logarithmicMass       = logarithmicMass[complete]
    massFunction          = massFunction   [complete]
    error                 = 0.5*(errorLower[complete]+errorUpper[complete])
    numberEffective       = (massFunction/error)**2
    # Write the observed data.
    fileName = outputDirectory + '/Stellar_Mass_Function_VIPERS_2013_z' + fileLabels[redshiftBin] + '.hdf5'
    with h5py.File(fileName, 'w') as dataFile:
        dataFile['massFunctionObserved'] = massFunction/np.log(10.0)
        dataFile['massFunctionObserved'].attrs['description'] = 'Observed mass function; dn/dln(M) [Mpc⁻³]'
        dataFile['numberObserved'      ] = numberEffective
        dataFile['numberObserved'      ].attrs['description'] = 'Effective number of galaxies in each bin, (phi/sigma)^2, where sigma is the Poisson error of Table 1'
        dataFile.attrs['label'       ] = 'Davidzon et al. (2013)'
        dataFile.attrs['reference'   ] = 'Davidzon et al. (2013; A&A; 558; A23)'
        dataFile.attrs['referenceURL'] = 'https://ui.adsabs.harvard.edu/abs/2013A%26A...558A..23D'
        dataFile.attrs['source'      ] = f'Table 1 of Davidzon et al. (2013), {redshiftMinimum}<z<{redshiftMaximum}, bins at or above the mass completeness limit of 10^{massCompletenessLimit} M_sun'
        dataFile.attrs['sourceURL'   ] = 'https://arxiv.org/abs/1303.3808'
    # Construct the parameter file for this bin.
    parameters = ET.parse(workDirectory + 'covarianceMatrix.xml')
    root       = parameters.getroot()
    task       = root.find('task')
    task.find('massFunctionFileName' ).set('value', fileName)
    task.find('surveyRedshiftMinimum').set('value', str(redshiftMinimum))
    task.find('surveyRedshiftMaximum').set('value', str(redshiftMaximum))
    task.find('countMassBins'        ).set('value', str(len(logarithmicMass)))
    task.find('massMinimum'          ).set('value', repr(float(10.0**logarithmicMass[ 0])))
    task.find('massMaximum'          ).set('value', repr(float(10.0**logarithmicMass[-1])))
    root.find('surveyGeometry').find('redshiftBin').set('value', str(redshiftBin))
    hod = root.find('conditionalMassFunction')
    for name, value in hodFits[hodForBin[redshiftBin]].items():
        hod.find(name).set('value', repr(value))
    parameterFileName = outputDirectory + '/covarianceMatrix' + fileLabels[redshiftBin] + '.xml'
    parameters.write(parameterFileName)
    # Run Galacticus to compute the covariance matrix.
    print(f'Computing covariance for {redshiftMinimum}<z<{redshiftMaximum} ({len(logarithmicMass)} mass bins)', flush=True)
    status = subprocess.run([execPath + 'Galacticus.exe', parameterFileName])
    if status.returncode != 0:
        print(f'FAILED: Galacticus failed for redshift bin {redshiftBin}', file=sys.stderr)
        sys.exit(1)
    # Record the parameters used (the task writes no Galacticus output file from which to copy them), and clean up.
    with h5py.File(fileName, 'a') as dataFile:
        if 'Parameters' in dataFile:
            del dataFile['Parameters']
        writeParameters(root, dataFile.create_group('Parameters'))
    os.remove(parameterFileName)
