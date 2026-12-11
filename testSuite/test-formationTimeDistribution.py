#!/usr/bin/env python3
"""Test the `formationTimeDistribution` output analysis.

A small dark matter-only model (testSuite/parameters/formationTimeDistribution.xml) records halo formation times with the
`nodeFormationTimeMassFraction` node operator, and computes the distribution of formation redshifts of halos at z=0 with three
instances of the analysis: one configured by parameters, one configured from a target file in the format written by the
`timeFormation` N-body operator (written by this script), and one selecting only halos that have always been isolated.

The distribution is checked against one computed here, independently, from the halos written to the output: the formation
redshifts of all isolated halos in the parent mass range, weighted by their tree weights, histogrammed, and normalized per unit
redshift and per selected halo. The log-likelihood of the file-configured instance is checked against one computed here from
its target, its covariance, and the model covariance.

Andrew Benson, Claude
"""
import os
import subprocess
import sys

import h5py
import numpy as np

root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
os.environ['GALACTICUS_EXEC_PATH'] = root
os.chdir(root)
os.makedirs('testSuite/outputs', exist_ok=True)

# Relative tolerance for agreement of the distributions, and of the log-likelihood.
TOLERANCE = 1.0e-6
# Formation redshift bins (centers), and the parent mass range - these must match those in the parameter file. The bins
# deliberately exclude some of the halos, which form at higher redshifts, to test that they are counted in the normalization.
redshiftsFormation = np.linspace(0.05, 1.45, 15)
widthBin = redshiftsFormation[1]-redshiftsFormation[0]
massParentMinimum = 5.0e10
massParentMaximum = 2.0e13
# Cosmological parameters of the model (flat).
HUBBLE_CONSTANT = 70.2
OMEGA_MATTER = 0.2725
OMEGA_DARK_ENERGY = 0.7275

# Write the target file, in the format written by the timeFormation N-body operator. Parent mass bins are given by their
# centers, spaced logarithmically, such that the first bin spans the parent mass range above.
massesParent = np.sqrt(massParentMinimum*massParentMaximum)*np.array([1.0, massParentMaximum/massParentMinimum])
valueTarget = 1.2*redshiftsFormation*np.exp(-1.5*redshiftsFormation)
countTarget = np.maximum(np.round(2000.0*valueTarget*widthBin), 1.0).astype(np.int64)
with h5py.File('testSuite/outputs/formationTimeDistributionTarget.hdf5', 'w') as target:
    group = target.create_group('simulation0001/timeFormation')
    group.create_dataset('massParent', data=massesParent)
    group.create_dataset('redshiftFormation', data=redshiftsFormation)
    # Arrays are (parent mass, formation redshift) in Fortran order, so the transpose here.
    group.create_dataset('distribution', data=np.array([valueTarget, 0.5*valueTarget]).T)
    group.create_dataset('count', data=np.array([countTarget, countTarget]).T)
    group.attrs['redshiftParent'] = 0.0

# Run the model.
status = subprocess.run('./Galacticus.exe testSuite/parameters/formationTimeDistribution.xml > testSuite/outputs/formationTimeDistribution.log 2>&1', shell=True)
if status.returncode != 0:
    print('FAILED: formationTimeDistribution model failed to run (see testSuite/outputs/formationTimeDistribution.log)')
    sys.exit(0)

failures = []
with h5py.File('testSuite/outputs/formationTimeDistribution.hdf5', 'r') as model:
    analyses = model['analyses']
    names = {label: f'formationTimeDistribution{label}' for label in ('Parameters', 'File', 'AlwaysIsolated')}
    missing = [name for name in names.values() if name not in analyses]
    if missing:
        print(f'FAILED: analyses missing from the output: {", ".join(missing)}')
        sys.exit(0)
    distribution = {label: analyses[name]['formationRedshiftDistribution'][:] for label, name in names.items()}
    # Compute the expected distribution from the halos at z=0. All halos are isolated halos at the output time.
    output = model['Outputs/Output1']
    nodes = output['nodeData']
    weightTree = np.repeat(output['mergerTreeWeight'][:], output['mergerTreeCount'][:])
    weight = weightTree*nodes['nodeSubsamplingWeight'][:]
    mass = nodes['basicMass'][:]
    selected = (nodes['nodeIsIsolated'][:] == 1) & (mass >= massParentMinimum) & (mass < massParentMaximum)
    # Convert formation times to redshifts, for a flat cosmology with matter and a cosmological constant, normalized such that
    # the time at the output (z=0) matches that of the model.
    timeHubble = output.attrs['outputTime']/(2.0/3.0/np.sqrt(OMEGA_DARK_ENERGY)*np.arcsinh(np.sqrt(OMEGA_DARK_ENERGY/OMEGA_MATTER)))
    timeFormation = nodes['nodeFormationTime'][:][selected]
    expansionFactor = (np.sinh(1.5*np.sqrt(OMEGA_DARK_ENERGY)*timeFormation/timeHubble)/np.sqrt(OMEGA_DARK_ENERGY/OMEGA_MATTER))**(2.0/3.0)
    redshiftFormation = 1.0/expansionFactor-1.0
    edges = np.append(redshiftsFormation-0.5*widthBin, redshiftsFormation[-1]+0.5*widthBin)
    histogram, _ = np.histogram(redshiftFormation, bins=edges, weights=weight[selected])
    expected = histogram/widthBin/np.sum(weight[selected])
    fractionInRange = np.sum(weight[selected][(redshiftFormation >= edges[0]) & (redshiftFormation < edges[-1])])/np.sum(weight[selected])
    distanceEdge = np.min(np.abs(redshiftFormation[:, None]-edges[None, :]))
    print(f'{np.count_nonzero(selected)} halos selected; {fractionInRange:.4f} of them (by weight) form within the tabulated range; closest formation redshift to a bin edge is {distanceEdge:.2e} away')
    if np.count_nonzero(selected) < 30:
        failures.append(f'too few halos were selected ({np.count_nonzero(selected)}) for a meaningful test')
    if fractionInRange > 0.95:
        failures.append(f'too few halos ({1.0-fractionInRange:.3f} by weight) form outside of the tabulated range to test the normalization')
    # The parameter- and file-configured analyses must agree.
    if not np.allclose(distribution['File'], distribution['Parameters'], rtol=1.0e-12, atol=0.0):
        failures.append('file- and parameter-configured distributions differ')
    if not np.allclose(analyses[names['File']]['redshiftFormation'][:], redshiftsFormation, rtol=1.0e-12, atol=0.0):
        failures.append('formation redshift bins read from the file are incorrect')
    # The distribution must match that computed from the halos.
    if not np.allclose(distribution['Parameters'], expected, rtol=TOLERANCE, atol=TOLERANCE*np.max(expected)):
        failures.append(f'distribution does not match that computed from the halos:\n  model    = {distribution["Parameters"]}\n  expected = {expected}')
    # The distribution is normalized per selected halo, including those which form outside of the tabulated range.
    if not np.isclose(np.sum(distribution['Parameters'])*widthBin, fractionInRange, rtol=TOLERANCE):
        failures.append(f'distribution integrates to {np.sum(distribution["Parameters"])*widthBin}, expected {fractionInRange}')
    # Always-isolated halos are a subset of the selected halos, and their distribution is normalized in the same way.
    if np.sum(distribution['AlwaysIsolated'])*widthBin > 1.0+TOLERANCE or np.sum(distribution['AlwaysIsolated']) <= 0.0:
        failures.append(f'always-isolated distribution integrates to {np.sum(distribution["AlwaysIsolated"])*widthBin}')
    # Check the log-likelihood of the file-configured analysis.
    group = analyses[names['File']]
    if 'logLikelihood' not in group.attrs:
        failures.append('no log-likelihood was written for the file-configured analysis')
    else:
        covarianceTarget = np.diag(np.where(countTarget > 0, valueTarget**2/np.maximum(countTarget, 1), 0.0))
        covariance = covarianceTarget+group['formationRedshiftDistributionCovariance'][:]
        used = np.diag(covariance) > 0.0
        difference = (distribution['File']-valueTarget)[used]
        logLikelihoodExpected = -0.5*difference@np.linalg.solve(covariance[np.ix_(used, used)], difference)
        logLikelihood = group.attrs['logLikelihood']
        if not np.isclose(logLikelihood, logLikelihoodExpected, rtol=TOLERANCE):
            failures.append(f'log-likelihood is {logLikelihood}, expected {logLikelihoodExpected}')
        if not np.allclose(group['formationRedshiftDistributionTarget'][:], valueTarget, rtol=1.0e-12, atol=0.0):
            failures.append('target distribution read from the file is incorrect')

if failures:
    for failure in failures:
        print(f'FAILED: {failure}')
else:
    print('SUCCESS: formationTimeDistribution analysis')
sys.exit(0)
