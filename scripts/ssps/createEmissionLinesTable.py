#!/usr/bin/env python3
import numpy as np
import h5py
import argparse
import sys
import os
import shutil
import re
import copy
import itertools
import lxml.etree as ET
import queueManager
import cloudy
from Galacticus.HIIRegions import abundances as hiiAbundances
from Galacticus.HIIRegions import continuum as hiiContinuum
import subprocess
import time
import datetime
import urllib.request
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import json
import yaml
import codecs
from termcolor import colored
from git import Repo

# Generate tables of Cloudy models for use in emission line calculations.
# Andrew Benson (21-April-2025); [α/Fe] axis added by Andrew Benson and Claude (17-December-2026).

# Replace digits with characters.
def replaceDigits(x):
    string = ""
    for i, c in enumerate(str(x)):
        string += chr(int(c)+65)
    return string

# Convert command line arguments to floats.
def restricted_float(x):
    try:
        x = float(x)
    except ValueError:
        raise argparse.ArgumentTypeError("%r not a floating-point literal" % (x,))
    return x

# Convert command line arguments to lists of floats.
def restricted_float_list(x):
    try:
        x = [float(value) for value in x.split(",")]
    except ValueError:
        raise argparse.ArgumentTypeError("%r not a comma-separated list of floating-point literals" % (x,))
    return x

# Convert command line arguments to ints.
def restricted_int(x):
    try:
        x = int(x)
    except ValueError:
        raise argparse.ArgumentTypeError("%r not a integer literal" % (x,))
    return x

def establishGridSSP(grid,args):
    # Establish the grid of models to use for SSP calculations.
    # Get an SSP model.
    ## Download data if necessary.
    match = re.match(r'^http.*\/([^\?]+).*',args.sspFileName)
    grid['sspFileNameOriginal'] = args.sspFileName
    if match:
        fileName = match.group(1)
        if not os.path.isfile(args.workspace+fileName):
            try:
                urllib.request.urlretrieve(args.sspFileName, args.workspace+fileName)
            except urllib.request.HTTPError as e:
                print(f"Failed to download stellar populations file: HTTP Error: {e.code} - {e.reason}")
            except Exception as e:
                print(f"Failed to download stellar populations file: {e}")
        grid['sspURL'] = args.sspFileName
        args.sspFileName = args.workspace+fileName
    ## Read data from file.
    stellarPopulations          = h5py.File(args.sspFileName,'r')
    ages                        = stellarPopulations['ages'         ][:]
    logMetallicities            = stellarPopulations['metallicities'][:]
    ## Find the Solar metallicity to which the metallicities of the stellar population file are referred. This is taken from the
    ## `metallicitySolar` attribute of the `metallicities` dataset if present, otherwise from the `--metallicitySolarSSP` option,
    ## otherwise it is assumed to be the Solar metallicity of Galacticus. Galacticus reads the metallicity axis of both the
    ## stellar population file and the table as relative to its own Solar metallicity, but the gas must be given the absolute
    ## metallicity of the stars of the Cloudy models, which is set by the Solar metallicity of the stellar population file.
    if 'metallicitySolar' in stellarPopulations['metallicities'].attrs:
        grid['metallicitySolar'] = float(stellarPopulations['metallicities'].attrs['metallicitySolar'])
        source                   = "the `metallicitySolar` attribute of the stellar population file"
        if args.metallicitySolarSSP is not None and args.metallicitySolarSSP != grid['metallicitySolar']:
            sys.exit(f"`--metallicitySolarSSP` ({args.metallicitySolarSSP}) differs from the `metallicitySolar` attribute of the stellar population file ({grid['metallicitySolar']})")
    elif args.metallicitySolarSSP is not None:
        grid['metallicitySolar'] = args.metallicitySolarSSP
        source                   = "the `--metallicitySolarSSP` option"
    else:
        grid['metallicitySolar'] = metallicitySolarGalacticus
        source                   = "the Solar metallicity of Galacticus, as the stellar population file records none and `--metallicitySolarSSP` was not given"
    print(f"Metallicities of the stellar population file are taken to be relative to Z☉ = {grid['metallicitySolar']} (from {source}).")
    wavelength                  = stellarPopulations['wavelengths'  ][:]
    ## Read the [α/Fe] axis if present (in files of format 2, as made by `scripts/ssps/mergeAlphaToIronSSPs.py`), in which case
    ## the spectra are ordered as (α/Fe, metallicity, age, wavelength). Spectra are always stored here with a leading [α/Fe] axis,
    ## of size one if the file has none.
    if 'alphaToIron' in stellarPopulations:
        alphaToIron          = stellarPopulations['alphaToIron'][:]
        selectAlphaToIron    = np.arange(alphaToIron.size)
        if args.alphaToIron is not None:
            # Select the requested subset of [α/Fe] values.
            selectAlphaToIron = []
            for value in args.alphaToIron:
                match = np.nonzero(np.abs(alphaToIron-value) < 1.0e-6)[0]
                if match.size != 1:
                    sys.exit(f"[α/Fe] = {value:+.3f} is not tabulated in the stellar populations file (which has {', '.join(f'{x:+.3f}' for x in alphaToIron)})")
                selectAlphaToIron.append(match[0])
            selectAlphaToIron = np.array(sorted(set(selectAlphaToIron)))
        grid['alphaToIron'           ] = alphaToIron[selectAlphaToIron]
        grid['hasAlphaToIronAxis'    ] = True
        grid['sspAlphaToIronMetadata'] = dict(stellarPopulations['alphaToIron'].attrs)
        spectra                        = stellarPopulations['spectra'][selectAlphaToIron,:,:,:]
        if args.abundanceAdjustAlpha != 0.0:
            sys.exit("`--abundanceAdjustAlpha` can not be used with stellar populations tabulated in [α/Fe]")
        print("Tabulating [α/Fe] = "+", ".join(f"{x:+.3f}" for x in grid['alphaToIron']))
    else:
        if args.alphaToIron is not None:
            sys.exit("`--alphaToIron` requires a stellar populations file tabulated in [α/Fe]")
        grid['alphaToIron'           ] = np.array([0.0])
        grid['hasAlphaToIronAxis'    ] = False
        spectra                        = stellarPopulations['spectra'][:][np.newaxis,:,:,:]
    stellarPopulations.close()
    ## Determine energies in Rydbergs.
    energy                      = plancksConstant*speedOfLight/wavelength/angstroms/electronVolt/rydbergEnergy
    ## Construct wavelength intervals.
    deltaWavelength             = copy.deepcopy(wavelength)
    deltaWavelength[0:-2]       = wavelength[1:-1]-deltaWavelength[0:-2]
    deltaWavelength[  -1]       =                  deltaWavelength[  -2]
    # Supersample the range of metallicities, by interpolating the spectra to intermediate points. Simultaneously subsample ages.
    agesRefined               = ages[::args.ageSubsample]
    countRefinedAges          =                              len(agesRefined     )
    countRefinedMetallicities = args.metallicitySupersample*(len(logMetallicities)-1)+1
    logMetallicitiesRefined   = np.zeros([                 countRefinedMetallicities                                  ])
    spectraRefined            = np.zeros([spectra.shape[0],countRefinedMetallicities,countRefinedAges,spectra.shape[3]])
    for i in range(len(logMetallicities)-1):
        deltaLogMetallicity = logMetallicities[i+1]-logMetallicities[i]
        for j in range(args.metallicitySupersample):
            zero    = (spectra[:,i,::args.ageSubsample,:] <= 0.0) | (spectra[:,i+1,::args.ageSubsample,:] <= 0.0)
            nonZero = (spectra[:,i,::args.ageSubsample,:] >  0.0) & (spectra[:,i+1,::args.ageSubsample,:] >  0.0)
            # Spectra are interpolated in log-log space where possible (i.e. where the spectrum is non-zero at both endpoints of the
            # interpolation), and in lin-log space otherwise. Metallicities are always interpolated in log space.
            spectraRefined         [:,(i*args.metallicitySupersample+j),:,:][   zero] =        +       spectra     [:,(i  ),::args.ageSubsample,:][   zero] *(1.0-(j/args.metallicitySupersample)) \
                                                                                               +       spectra     [:,(i+1),::args.ageSubsample,:][   zero] *(0.0+(j/args.metallicitySupersample))
            spectraRefined         [:,(i*args.metallicitySupersample+j),:,:][nonZero] = np.exp(
                                                                                               +np.log(spectra     [:,(i  ),::args.ageSubsample,:][nonZero])*(1.0-(j/args.metallicitySupersample))
                                                                                               +np.log(spectra     [:,(i+1),::args.ageSubsample,:][nonZero])*(0.0+(j/args.metallicitySupersample))
                                                                               	    )
            logMetallicitiesRefined[(i*args.metallicitySupersample+j)      ]          =        +logMetallicities   [(i  )                      ]                                                   \
                                                                                               +deltaLogMetallicity                                         *     (j/args.metallicitySupersample)
    logMetallicitiesRefined[  -1    ] = logMetallicities[  -1                      ]
    spectraRefined         [:,-1,:,:] = spectra         [:,-1,::args.ageSubsample,:]
    grid['ages'            ] = agesRefined
    grid['logMetallicities'] = logMetallicitiesRefined
    grid['spectra'         ] = spectraRefined
    grid['wavelength'      ] = wavelength
    grid['energy'          ] = energy

    # If a fixed stellar-spectrum metallicity was requested, find the closest grid point in the (refined) metallicity grid. The
    # stellar spectrum from this grid point will be used for all Cloudy models (as a function of age), while the HII region gas
    # metallicity continues to follow the metallicity of each grid point.
    if args.stellarSpectrumMetallicity is not None:
        logMetallicitySpectrum           = np.log10(args.stellarSpectrumMetallicity)
        iMetallicitySpectrum             = int(np.argmin(np.abs(grid['logMetallicities']-logMetallicitySpectrum)))
        grid['spectrumMetallicityIndex'] = iMetallicitySpectrum
        print(
            f"Using a fixed stellar spectrum metallicity: requested Z/Z☉ = {args.stellarSpectrumMetallicity:.4g} "
            f"(log₁₀ Z/Z☉ = {logMetallicitySpectrum:+.4f}); using closest grid point [{iMetallicitySpectrum}] "
            f"with Z/Z☉ = {10.0**grid['logMetallicities'][iMetallicitySpectrum]:.4g} "
            f"(log₁₀ Z/Z☉ = {grid['logMetallicities'][iMetallicitySpectrum]:+.4f})."
        )

    # Evaluate the number of Lyman continuum photons emitted per second for each population ([α/Fe],metallicity,age).
    ## Construct the integrand. Spectra are in units of L☉ Hz¯¹. We want to evaluate Qₕ = ∫_Eₕ^∞ dν S_ν/hν = ∫₀^λₕ dλ S_ν / hλ.
    integrand                         = grid['spectra']*deltaWavelength/wavelength*luminositySolar/plancksConstant
    ## Find the range to include in each integral.
    hydrogenContinuum                 = wavelength < wavelengthLymanContinuum
    ## Evaluate the integrals.
    grid['ionizingLuminosityPerMass'] = np.sum(integrand[:,:,:,hydrogenContinuum],axis=3)

    # Determine the normalization method to use.
    if args.normalization == "ionizingLuminosity":
        # Define ionizing luminosities, Qₕ, to tabulate.
        grid['logHydrogenLuminosities'] = np.array([ 46.0, 47.0, 48.0, 49.0, 50.0, 51.0, 52.0            ])
    elif args.normalization == "massStellar":
        # Define ionizing luminosities, Qₕ, to tabulate.
        grid['logStellarMasses'       ] = np.array([  2.0,  2.5,  3.0,  3.5,  4.0,  4.5,  5.0, 5.5,  6.0 ])
    else:
        sys.exit("Expected `normalization` of `ionizingLuminosity` or `massStellar`")
    # Define hydrogen densities, nₕ, to tabulate.
    grid['logHydrogenDensities'   ] = np.array([ 1.0, 1.5,  2.0,  2.5,  3.0, 3.5, 4.0 ])
    # Specify the iterables in the grid.
    if args.normalization == "ionizingLuminosity":
        grid['iterables'] = ( "ages", "logMetallicities", "logHydrogenLuminosities"   , "logHydrogenDensities" )
        grid['names'    ] = ( "age" , "metallicity"     , "ionizingLuminosityHydrogen", "densityHydrogen"      )
    elif args.normalization == "massStellar":
        grid['iterables'] = ( "ages", "logMetallicities", "logStellarMasses"          , "logHydrogenDensities" )
        grid['names'    ] = ( "age" , "metallicity"     , "massStellar"               , "densityHydrogen"      )
    else:
        sys.exit("Expected `normalization` of `ionizingLuminosity` or `massStellar`")
    # Add any [α/Fe] axis. This is the last axis, so that the indices of all other axes are unchanged.
    if grid['hasAlphaToIronAxis']:
        grid['iterables'] += ( "alphaToIron", )
        grid['names'    ] += ( "alphaToIron", )

def establishGridAGN(grid,args):
    # Establish the grid of models to use for AGN calculations.

    # Validate the normalization option.
    if args.normalization != "ionizingLuminosity":
        sys.exit("AGN models require ``--normalization ionizingLuminosity`")

    # Define spectral indices, α, to tabulate.
    grid['spectralIndices'        ] = np.array([ -1.2, -1.4, -1.7, -2.0 ])

    # Define ionization parameters, Uₛ, to tabulate.
    grid['logIonizationParameters'] = np.array([ -5.00, -4.75, -4.50, -4.25, -4.00, -3.75, -3.50, -3.25, -3.00, -2.75, -2.50, -2.25, -2.00, -1.75, -1.50, -1.25, -1.00, -0.75, -0.50, -0.25, 0.00 ])
    
    # Define metallicities, Z, to tabulate.
    grid['logMetallicities'       ] = np.array([ -4.0, -3.75, -3.50, -3.25, -3.00, -2.75, -2.50, -2.25, -2.00, -1.75, -1.50, -1.25, -1.00, -0.75, -0.50, -0.25, 0.00, 0.25, 0.50 ])
    
    # Define hydrogen densities, nₕ, to tabulate.
    grid['logHydrogenDensities'   ] = np.array([ 1.0,  1.5,  2.0,  2.5,  3.0, 3.5, 4.0 ])
    
    # Specify the iterables in the grid.
    grid['iterables'] = ( "spectralIndices", "logMetallicities", "logIonizationParameters", "logHydrogenDensities" )
    grid['names'    ] = ( "spectralIndex"  , "metallicity"     , "ionizationParameter"    , "densityHydrogen"      )

    # Add any [α/Fe] axis. This is the last axis, so that the indices of all other axes are unchanged. The AGN spectrum does not
    # depend on [α/Fe], so only the abundances of the gas vary along this axis.
    if args.alphaToIron is not None:
        if args.abundanceAdjustAlpha != 0.0:
            sys.exit("`--abundanceAdjustAlpha` can not be used with `--alphaToIron`")
        grid['alphaToIron'       ] = np.array(sorted(set(args.alphaToIron)))
        grid['hasAlphaToIronAxis'] = True
        grid['iterables'         ] += ( "alphaToIron", )
        grid['names'             ] += ( "alphaToIron", )
        print("Tabulating [α/Fe] = "+", ".join(f"{x:+.3f}" for x in grid['alphaToIron']))
    else:
        grid['alphaToIron'       ] = np.array([0.0])
        grid['hasAlphaToIronAxis'] = False

    # Construct spectra, and their bolometric luminosity normalization factors.
    ## Our spectrum is (Feltre, Charlot & Gutkin; 2016; MNRAS; 456; 3354; https://ui.adsabs.harvard.edu/abs/2016MNRAS.456.3354F):
    ##
    ##          ⎧ A₀ ν⁻ⁿ for 0.001 ≤ λ/μm ≤ 0.25,
    ##  Sᵥ(λ) = ⎨ A₀ A₁ ν⁻⁰·⁵ for 0.25 < λ/μm ≤ 10.0,
    ##          ⎩ A₀ A₁ A₂ ν² for λ/μm > 10.0,
    ##
    ## where A₁ = ν₁ⁿ⁺⁰·⁵, and A₂ = ν₂⁻²·⁵, where ν₂ and ν₃ are the frequencies corresponding to 0.25 and 10μm respectively. This
    ## is integrated to find the bolometric luminosity in terms of A₀, and, from that, the normalization factor for a given
    ## bolometric lumnosity.
    ##
    ## First find the frequencies (in Rydberg units) corresponding to the break points.
    wavelengths   = np.array([ 10.0, 0.25, 0.001 ]) # in μm.
    frequencies   = plancksConstant*speedOfLight/micron/wavelengths/electronVolt/rydbergEnergy
    
    ## Define a grid of frequencies (in Rydberg units) at which to evaluate the spectrum.
    frequencyLow        = 1.0e-8; # Recommended low-energy limit from Hazy documentation.
    frequencyHigh       = frequencies[2]
    countPerDecade      = 100.0
    countFrequencies    = int(np.log10(frequencyHigh/frequencyLow)*countPerDecade)+2
    grid['frequencies'] = np.logspace(np.log10(frequencyLow),np.log10(frequencyHigh),countFrequencies)
    grid['spectra'    ] = []
    normalization       = np.array([])
    # Integrate for each spectral index.
    for i in range(len(grid['spectralIndices'])):
        # Find the continuity factors.
        A1            = frequencies[1]**(grid['spectralIndices'][i]+0.5)
        A2            = frequencies[0]**(                          -2.5)
        # Evaluate the bolometric luminosity normalization factor.
        integral0     = frequencies[0]**(3.0                           )/ 3.0
        integral1     = frequencies[1]**(0.5                           )/ 0.5                            -frequencies[0]**(0.5                           )/ 0.5
        integral2     = frequencies[1]**(1.0+grid['spectralIndices'][i])/(1.0+grid['spectralIndices'][i])-frequencies[0]**(1.0+grid['spectralIndices'][i])/(1.0+grid['spectralIndices'][i])
        integral      = +integral0+integral1+integral2;
        normalization = np.append(normalization,1.0/integral)
        # Evaluate the spectrum.
        range0     =                                           (grid['frequencies'] < frequencies[0])
        range1     = (grid['frequencies'] >= frequencies[0]) & (grid['frequencies'] < frequencies[1])
        range2     = (grid['frequencies'] >= frequencies[1])
        spectrum   = np.zeros(len(grid['frequencies']))
        spectrum[range0] = A1*A2*grid['frequencies'][range0]**(+2.0                       )
        spectrum[range1] = A1   *grid['frequencies'][range1]**(-0.5                       )
        spectrum[range2] =       grid['frequencies'][range2]**(+grid['spectralIndices'][i])
        grid['spectra'].append(spectrum)
    grid['normalization'] = normalization

def adjustAbundances(metallicity,dustToMetalsRatio,alphaToIron,args):
    # Return abundances suitable for the given metallicity (linear, relative to Solar), dust-to-metals ratio, and [α/Fe] (in dex),
    # applying any adjustments given on the command line. See `Galacticus.HIIRegions.abundances.adjustAbundances`.
    try:
        return hiiAbundances.adjustAbundances(abundancesReference,metallicity,dustToMetalsRatio,abundanceAdjust=args.abundanceAdjust,abundanceAdjustAlpha=args.abundanceAdjustAlpha,alphaToIron=alphaToIron)
    except ValueError as e:
        sys.exit(str(e))

def linesParse(job):
    # Parse output from a Cloudy job to extract line data.
    grid    = job['grid'   ]
    indices = job['indices']
    # Check for successful completion.
    label = " ".join(map(lambda x: str(x),indices))
    grid['lineData']['status'][indices] = 0
    checkDisaster = subprocess.run(['grep', '-q', 'DISASTER', job['logOutput']], capture_output=True, text=True)
    if checkDisaster.returncode == 0:
        print("FAIL (Cloudy failed disasterously): "+label+" see "+job['logOutput'])
        if grid['lineData']['status'][indices] == 0:
            grid['lineData']['status'][indices] = 1
        return
    checkFailed   = subprocess.run(['grep', '-q', 'FAILED'  , job['logOutput']], capture_output=True, text=True)
    if checkFailed  .returncode == 0:
        print("FAIL (Cloudy exited with non-zero status): "+label+" see "+job['logOutput'])
        if grid['lineData']['status'][indices] == 0:
            grid['lineData']['status'][indices] = 2
        return
    # Read the full line list only if we need to establish wavelengths.
    if not "wavelengthsEstablished" in grid:
        # Allow multiple attempts to read the lines file in case the file is written over NFS and we must wait for it to catch up.
        attemptsMaximum = 10
        if "countAttempts" in job:
            attemptsMaximum = job['countAttempts']
        linesFound      = {}
        for attempt in range(attemptsMaximum):
            # Read the lines file.
            badFile = True
            if os.path.isfile(job['linesFullFileName']):
                badFile = False
                linesFile = open(job['linesFullFileName'],"r")
                for line in linesFile:
                    if re.match(r'^#',line):
                        continue
                    columns = re.split(r'\t+',line)
                    if len(columns) != 5:
                        badFile = True
                    # Extract line properties. Use the "intrinsic" line luminosities. From the Cloudy documentation:
                    #
                    #  | This is the spectrum produced within the cloud and does not include effects of dust that lies outside the
                    #  | line-forming region. These intensities do not include the reddening effects of any grains or other opacity
                    #  | sources that lie outside the line-forming region.
                    lineWavelength = columns[0].strip()
                    lineLabel      = columns[1].rstrip()
                    if lineLabel in lineList:
                        lineName       = lineList[lineLabel]
                        lineWavelength = float(lineWavelength)
                        grid['lineData'][lineName]['wavelength'] = lineWavelength
                        linesFound[lineLabel] = 1
                linesFile.close()
            if badFile:
                if attempt == attemptsMaximum-1:
                    print("FAIL [unable to find Cloudy output full lines file]: "+label+" see "+job['logOutput'])
                    if grid['lineData']['status'][indices] == 0:
                        grid['lineData']['status'][indices] = 3
                else:
                    time.sleep(10)
            else:
                break
        # Check that we found all lines.
        for lineName in lineList:
            if lineName not in linesFound:
                print("FAIL [some emission lines missing]: "+label+" '"+lineName+"' see "+job['logOutput'])
                if grid['lineData']['status'][indices] == 0:
                    grid['lineData']['status'][indices] = 3
        # Record that wavelengths have been established.
        grid['wavelengthsEstablished'] = 1
    # Read the specific line list to retrieve luminosities.
    # Allow multiple attempts to read the lines file in case the file is written over NFS and we must wait for it to catch up.
    attemptsMaximum = 10
    if "countAttempts" in job:
        attemptsMaximum = job['countAttempts']
    linesFound      = {}
    for attempt in range(attemptsMaximum):
        # Read the lines file.
        badFile = True
        if os.path.isfile(job['linesFileName']):
            badFile = False
            linesFile = open(job['linesFileName'],"r")
            for line in linesFile:
                if re.match(r'^#'        ,line):
                    continue
                if re.match(r'^iteration',line):
                    continue
                if re.match(r'^\s*$'     ,line):
                    continue
                columns = re.split(r'\t+',line)
                if len(columns) != 2:
                    badFile = True
                # Extract line properties. The luminosity output is the "intrinsic" line luminosities. From the Cloudy documentation:
                #
                #  | This is the spectrum produced within the cloud and does not include effects of dust that lies outside the
                #  | line-forming region. These intensities do not include the reddening effects of any grains or other opacity
                #  | sources that lie outside the line-forming region.
                lineLabel      = columns[0].rstrip()
                lineLuminosity = columns[1].strip()
                if lineLabel in lineListShortened:
                    lineName              = lineListShortened[lineLabel]
                    grid['lineData'][lineName]['luminosity'][indices] = lineLuminosity
                    linesFound[lineLabel] = 1
            linesFile.close()
        if badFile:
            if attempt == attemptsMaximum-1:
                print("FAIL [unable to find Cloudy output lines file]: "+label+" see "+job['logOutput'])
                if grid['lineData']['status'][indices] == 0:
                    grid['lineData']['status'][indices] = 3
            else:
                time.sleep(10)
        else:
            break
    # Check that we found all lines.
    for lineName in lineListShortened:
        if lineName not in linesFound:
            print("FAIL [some emission lines missing]: "+label+" '"+lineName+"' see "+job['logOutput'])
            if grid['lineData']['status'][indices] == 0:
                grid['lineData']['status'][indices] = 3
    # Parse the continuum.
    continuumParse(job,attemptsMaximum)
    # Clean up.
    if grid['lineData']['status'][indices] == 0:
        if not args.noClean:
            os.remove(job['linesFileName'       ])
            os.remove(job['linesFullFileName'   ])
            os.remove(job['continuumFileName'   ])
            os.remove(job['linesGrainFileName'  ])
            os.remove(job['continuumRawFileName'])
            if job['opticalDepthFileName'] is not None:
                os.remove(job['opticalDepthFileName'])
            if job.get('fineTransmissionFileName') is not None:
                os.remove(job['fineTransmissionFileName'])
            os.remove(job['launchFile'          ])
            os.remove(job['logOutput'           ])
            os.remove(job['cloudyScriptFileName'])
    # Periodically write the results so far, so that an interrupted run can be resumed with `--rerun`.
    grid['countParsed'] = grid.get('countParsed',0)+1
    if args.checkpointInterval > 0 and grid['countParsed'] % args.checkpointInterval == 0:
        timeStart = time.time()
        output(grid,args)
        print(f"Checkpoint: wrote results after {grid['countParsed']} models in {time.time()-timeStart:.1f} s",flush=True)

def readCloudyTable(fileName,columnCount,attemptsMaximum):
    # Read a table of numbers output by Cloudy, returning its first `columnCount` columns as an array. Lines beginning with `#`
    # are comments. Return `None` if the file can not be read. Allow multiple attempts to read the file in case it is written over
    # NFS and we must wait for it to catch up.
    for attempt in range(attemptsMaximum):
        if os.path.isfile(fileName):
            try:
                rows = []
                with open(fileName,"r") as tableFile:
                    for line in tableFile:
                        if re.match(r'^#',line) or re.match(r'^\s*$',line):
                            continue
                        columns = re.split(r'\t',line)
                        rows.append(list(map(float,columns[0:columnCount])))
                if len(rows) > 0:
                    return np.array(rows)
            except ValueError:
                pass
        if attempt < attemptsMaximum-1:
            time.sleep(10)
    return None

def readGrainLuminosity(fileName,attemptsMaximum):
    # Read the total grain heating (the "GraT" line) from a Cloudy line list output file. Return `None` if it can not be read.
    for attempt in range(attemptsMaximum):
        if os.path.isfile(fileName):
            with open(fileName,"r") as linesFile:
                for line in linesFile:
                    columns = re.split(r'\t+',line.strip())
                    if len(columns) == 2 and re.match(r'^GraT\s',columns[0]):
                        return float(columns[1])
        if attempt < attemptsMaximum-1:
            time.sleep(10)
    return None

def fineTransmissionReduceCommand(jobNumber):
    # Return shell commands which reduce Cloudy's fine continuum output (about 1.6 million rows) to the rows at which the
    # transmission is below one, giving for each its energy (Ryd), transmission, and the interval in ln(energy) that it represents
    # (half the distance between its neighbors, as the mesh is not exactly uniform). The full file is then removed. A header is
    # always written, so that a reduced file with no rows means that nothing was absorbed.
    fileFull    = "fine"            +str(jobNumber)+".out"
    fileReduced = "fineTransmission"+str(jobNumber)+".out"
    row         = 'printf \"%.7e\\t%.4e\\t%.6e\\n\", ep, tp, d'
    reduce      = (
        "awk -F'\\t' '"
        "BEGIN {print \"#energy/Ryd\\ttransmission\\tlogEnergyInterval\"} "
        "/^#/ {next} "
        "{e=$1+0; t=$2+0; if (n >= 1 && tp < 1) {if (n >= 2) {d=(log(e)-log(epp))/2} else {d=log(e)-log(ep)}; "+row+"}; epp=ep; ep=e; tp=t; n++} "
        "END {if (n >= 2 && tp < 1) {d=log(ep)-log(epp); "+row+"}}' "
    )
    return reduce+fileFull+" > "+fileReduced+".tmp && mv "+fileReduced+".tmp "+fileReduced+"\nrm -f "+fileFull+"\n"

def readFineTransmission(fileName,attemptsMaximum):
    # Read a reduced fine continuum transmission file (see `fineTransmissionReduceCommand`). Returns an array of (energy,
    # transmission, logEnergyInterval) rows, which may be empty, or `None` if the file can not be read.
    for attempt in range(attemptsMaximum):
        if os.path.isfile(fileName):
            try:
                with open(fileName,"r") as fineFile:
                    header = fineFile.readline()
                    if header.startswith("#energy"):
                        rows = [list(map(float,re.split(r'\t',line.strip()))) for line in fineFile if line.strip()]
                        return np.array(rows).reshape(-1,3)
            except ValueError:
                pass
        if attempt < attemptsMaximum-1:
            time.sleep(10)
    return None

def readPumpedLineEmission(fileName,attemptsMaximum):
    # Read the emission of continuum-pumped lines that Cloudy omits from its outward line spectrum. Cloudy adds lines of all species
    # other than the H-like and He-like isoelectronic sequences to the outward line spectrum scaled by the fraction of their
    # excitations that are collisional (`TransitionProxy::outline_resonance()`; `TransitionProxy::outline()` and `outline_base_bin()`
    # in Cloudy 25), treating excitation by the continuum as scattering. This light is, however, removed from the incident continuum
    # by absorption in the line (see `fineTransmissionReduceCommand`), so its re-emission must be counted as line emission. The
    # "Pump" entries in Cloudy's line array give the part of each line's emission that follows excitation by the continuum. These
    # are reduced by the ratio of emergent to intrinsic luminosity of the line (to account for absorption by grains outside the
    # line-forming region, as for the outward line spectrum). Only lines at wavelengths at which absorption in lines is measured are
    # included. Returns an array of (wavelength/Å, luminosity) rows, or `None` if the file can not be read.
    elementAtomicNumber = {
        'H' : 1, 'He': 2, 'Li': 3, 'Be': 4, 'B' : 5, 'C' : 6, 'N' : 7, 'O' : 8, 'F' : 9, 'Ne':10,
        'Na':11, 'Mg':12, 'Al':13, 'Si':14, 'P' :15, 'S' :16, 'Cl':17, 'Ar':18, 'K' :19, 'Ca':20,
        'Sc':21, 'Ti':22, 'V' :23, 'Cr':24, 'Mn':25, 'Fe':26, 'Co':27, 'Ni':28, 'Cu':29, 'Zn':30
    }
    def isIsoSequence(species):
        # Cloudy species labels are four characters: element symbol and ionization stage (1 = neutral), e.g. "C  2", "Fe14".
        element = species[0:2].strip()
        stage   = species[2:4].strip()
        return element in elementAtomicNumber and stage.isdigit() and int(stage) >= elementAtomicNumber[element]-1
    wavelengthMinimum = wavelengthLymanContinuum
    wavelengthMaximum = wavelengthRydberg/energyFineContinuumMinimum
    for attempt in range(attemptsMaximum):
        if os.path.isfile(fileName):
            pumped      = []
            attenuation = {}
            complete    = True
            with open(fileName,"r") as linesFile:
                for line in linesFile:
                    if line.startswith('#'):
                        continue
                    columns = line.rstrip('\n').split('\t')
                    if len(columns) != 5:
                        complete = False
                        break
                    wavelength = float(columns[0])
                    if wavelength < wavelengthMinimum or wavelength > wavelengthMaximum:
                        continue
                    label   = columns[1]
                    species = label[0:4]
                    if isIsoSequence(species):
                        continue
                    words   = label[4:].split()
                    if len(words) == 0:
                        continue
                    isM1    = words[0] == "M1"
                    key     = (species,isM1,words[-1])
                    # Words between the species (and any "M1") and the wavelength give the kind of entry (e.g. "Pump"); none for
                    # the line itself.
                    kinds   = words[1:-1] if isM1 else words[:-1]
                    kind    = kinds[0] if len(kinds) > 0 else None
                    if kind == "Pump":
                        pumped.append((key,wavelength,10.0**float(columns[2])))
                    elif kind is None and columns[4].strip() == 't':
                        intrinsic = 10.0**float(columns[2])
                        emergent  = 10.0**float(columns[3])
                        attenuation[key] = min(1.0,emergent/intrinsic) if intrinsic > 0.0 else 1.0
            if complete:
                return np.array([(wavelength,luminosity*attenuation.get(key,1.0)) for key, wavelength, luminosity in pumped]).reshape(-1,2)
        if attempt < attemptsMaximum-1:
            time.sleep(10)
    return None

def establishContinuumGrid(grid,energy):
    # Establish the wavelength grid used for continuum tables, and allocate arrays to hold the continuum data. We keep Cloudy's own
    # energy mesh (which is the same for all models), restricted to the wavelength range of interest.
    grid['continuumEnergy'] = energy
    wavelength              = wavelengthRydberg/energy
    selectWavelength        = (wavelength >= wavelengthLymanContinuum) & (wavelength <= wavelengthContinuumMaximum)
    # Cloudy's mesh is in order of increasing energy, so reverse it to give increasing wavelength.
    grid['continuumIndices'   ] = np.flip(np.nonzero(selectWavelength)[0])
    grid['continuumWavelength'] = wavelength[grid['continuumIndices']]
    # Interval in logarithmic energy associated with each point on the mesh, used to integrate νLν over frequency.
    grid['continuumLogEnergyInterval'] = np.abs(np.gradient(np.log(energy)))
    # Allocate arrays. Spectral quantities are stored at single precision to limit their size.
    dimensions             = grid['lineData']['status'].shape
    dimensionsSpectral     = dimensions+(grid['continuumWavelength'].size,)
    grid['continuumData'] = {
        "luminosity"                   : np.zeros(dimensionsSpectral,dtype=np.float32),
        "transmission"                 : np.zeros(dimensionsSpectral,dtype=np.float32),
        "luminosityAbsorbedIonizing"   : np.zeros(dimensions                         ),
        "luminosityAbsorbedNonIonizing": np.zeros(dimensions                         ),
        "luminosityAbsorbedLines"      : np.zeros(dimensions                         ),
        "luminosityScatteredLost"      : np.zeros(dimensions                         ),
        "luminosityGrains"             : np.zeros(dimensions                         ),
        "luminosityLines"              : np.zeros(dimensions                         ),
        "luminosityLinesPumped"        : np.zeros(dimensions                         ),
        "luminosityContinuum"          : np.zeros(dimensions                         )
    }

def continuumParse(job,attemptsMaximum):
    # Parse continuum output from a Cloudy job to extract the nebular continuum, the transmission of the incident continuum, and
    # the luminosities needed to check energy conservation.
    grid    = job['grid'   ]
    indices = job['indices']
    label   = " ".join(map(lambda x: str(x),indices))
    if grid['lineData']['status'][indices] != 0:
        return
    # Read the continuum. Columns are: energy (Rydbergs), incident, transmitted, diffuse outward (continuum plus lines), net
    # transmitted, reflected (continuum plus lines), total, reflected lines, outward lines. All are νLν.
    continuum = readCloudyTable(job['continuumFileName'],9,attemptsMaximum)
    if continuum is None:
        print("FAIL [unable to read Cloudy output continuum file]: "+label+" see "+job['logOutput'])
        grid['lineData']['status'][indices] = 5
        return
    energy, incident, transmitted, diffuseOutward, _, reflected, _, _, _ = np.transpose(continuum)
    # Establish the continuum grid if necessary, otherwise check that this model used the same energy mesh.
    if not 'continuumEnergy' in grid:
        establishContinuumGrid(grid,energy)
    elif energy.size != grid['continuumEnergy'].size or not np.allclose(energy,grid['continuumEnergy'],rtol=1.0e-4,atol=0.0):
        print("FAIL [Cloudy continuum energy mesh differs from that of other models]: "+label+" see "+job['logOutput'])
        grid['lineData']['status'][indices] = 5
        return
    # Find the nebular continuum, which is the emission with that in lines, and any reflected incident light, removed. The fraction
    # of the light in each component is found from the raw continuum, as the values in the continuum file are not precise enough to
    # allow strong lines to be subtracted. Thermal emission from grains is included in the nebular continuum, but is negligible (less
    # than 0.4% in tests) at the wavelengths that we store (λ ≤ 3 μm). In an open geometry, emission directed back towards the
    # source also escapes, and is included.
    continuumRaw = readCloudyTable(job['continuumRawFileName'],11,attemptsMaximum)
    if continuumRaw is None or continuumRaw.shape[0] != energy.size:
        print("FAIL [unable to read Cloudy output raw continuum file]: "+label+" see "+job['logOutput'])
        grid['lineData']['status'][indices] = 5
        return
    continuumNebular, linesTotal, scattered = hiiContinuum.nebularContinuum(diffuseOutward,reflected,continuumRaw)
    # In an open geometry some of the incident light scattered by the cloud is lost: Cloudy neither transmits, reflects, nor absorbs
    # it. Estimate this, so that it is not counted as absorbed.
    scatteredLost = np.zeros(energy.size)
    if job['opticalDepthFileName'] is not None:
        # Columns are: energy, and total, absorption, and scattering optical depths.
        opticalDepth = readCloudyTable(job['opticalDepthFileName'],4,attemptsMaximum)
        if opticalDepth is None or opticalDepth.shape[0] != energy.size:
            print("FAIL [unable to read Cloudy output optical depth file]: "+label+" see "+job['logOutput'])
            grid['lineData']['status'][indices] = 5
            return
        scatteredLost = hiiContinuum.scatteredUnreflected(incident,scattered,opticalDepth[:,2],opticalDepth[:,3])
    # Read the grain luminosity.
    luminosityGrains = readGrainLuminosity(job['linesGrainFileName'],attemptsMaximum)
    if luminosityGrains is None:
        print("FAIL [unable to read grain luminosity from Cloudy output]: "+label+" see "+job['logOutput'])
        grid['lineData']['status'][indices] = 5
        return
    # Compute integrated luminosities. Since all quantities are νLν, integrate over ln(ν).
    logEnergyInterval = grid['continuumLogEnergyInterval']
    ionizing          = wavelengthRydberg/energy < wavelengthLymanContinuum
    absorbed          = incident-transmitted-scattered-scatteredLost
    data              = grid['continuumData']
    data['luminosityAbsorbedIonizing'   ][indices] = np.sum((absorbed        *logEnergyInterval)[ ionizing])
    data['luminosityAbsorbedNonIonizing'][indices] = np.sum((absorbed        *logEnergyInterval)[~ionizing])
    data['luminosityScatteredLost'      ][indices] = np.sum( scatteredLost   *logEnergyInterval            )
    # Absorption in lines, measured from the transmission on Cloudy's fine energy mesh (needed only for spherical geometry, in which
    # Cloudy's coarse transmitted continuum omits it). The light absorbed in each fine cell is the transmitted continuum
    # (interpolated in log-log onto the fine mesh) times (1-T), where T is the fine-mesh transmission. This is summed onto the
    # coarse mesh (each fine cell assigned to the nearest coarse energy) and removed from the transmitted continuum, so that the
    # stored transmission includes it. Only non-ionizing energies are included.
    if job.get('fineTransmissionFileName') is not None:
        fine = readFineTransmission(job['fineTransmissionFileName'],attemptsMaximum)
        if fine is None:
            print("FAIL [unable to read Cloudy output fine continuum transmission file]: "+label+" see "+job['logOutput'])
            grid['lineData']['status'][indices] = 5
            return
        energyFine, transmissionFine, logEnergyIntervalFine = np.transpose(fine)
        selectFine    = wavelengthRydberg/energyFine >= wavelengthLymanContinuum
        absorbedLines = np.zeros(energy.size)
        if np.any(selectFine):
            logEnergy          = np.log(energy)
            transmittedFine    = np.exp(np.interp(np.log(energyFine[selectFine]),logEnergy,np.log(np.maximum(transmitted,np.finfo(float).tiny))))
            absorbedFine       = transmittedFine*(1.0-transmissionFine[selectFine])*logEnergyIntervalFine[selectFine]
            logEnergyMidpoints = 0.5*(logEnergy[1:]+logEnergy[:-1])
            indexCoarse        = np.searchsorted(logEnergyMidpoints,np.log(energyFine[selectFine]))
            absorbedLines      = np.bincount(indexCoarse,weights=absorbedFine,minlength=energy.size)
            # Express as νLν on the coarse mesh, and remove from the transmitted continuum.
            absorbedLines      = np.minimum(absorbedLines/logEnergyInterval,transmitted)
            transmitted        = transmitted-absorbedLines
        data['luminosityAbsorbedLines'][indices] = np.sum(absorbedLines*logEnergyInterval)
        # Add the re-emission of continuum-pumped lines that Cloudy omits from its outward line spectrum (see
        # `readPumpedLineEmission`), assigning each line to the nearest energy on the coarse mesh.
        pumped = readPumpedLineEmission(job['linesFullFileName'],attemptsMaximum)
        if pumped is None:
            print("FAIL [unable to read Cloudy output full lines file]: "+label+" see "+job['logOutput'])
            grid['lineData']['status'][indices] = 5
            return
        linesPumped = np.zeros(energy.size)
        if pumped.shape[0] > 0:
            logEnergy          = np.log(energy)
            logEnergyMidpoints = 0.5*(logEnergy[1:]+logEnergy[:-1])
            indexCoarse        = np.searchsorted(logEnergyMidpoints,np.log(wavelengthRydberg/pumped[:,0]))
            linesPumped        = np.bincount(indexCoarse,weights=pumped[:,1],minlength=energy.size)/logEnergyInterval
        linesTotal = linesTotal+linesPumped
        data['luminosityLinesPumped'][indices] = np.sum(linesPumped*logEnergyInterval)
    data['luminosityLines'              ][indices] = np.sum( linesTotal      *logEnergyInterval            )
    data['luminosityContinuum'          ][indices] = np.sum( continuumNebular*logEnergyInterval            )
    data['luminosityGrains'             ][indices] = luminosityGrains
    # Store the nebular continuum as Lν (i.e. νLν/ν), and the transmission of the incident continuum. Where there is no incident
    # light the transmission is set to unity.
    select          = grid['continuumIndices']
    frequency       = speedOfLight/(grid['continuumWavelength']*angstroms)
    transmission    = np.ones(select.size)
    hasIncident     = incident[select] > 0.0
    transmission[hasIncident] = transmitted[select][hasIncident]/incident[select][hasIncident]
    data['luminosity'  ][indices] = continuumNebular[select]/frequency
    data['transmission'][indices] = transmission

def readPreviousResults(grid,args):
    # Read line and continuum data, and model status, from a previously-written output file (for reprocessing or rerunning).
    tableFile                  = h5py.File(args.workspace+args.outputFileName,'r')
    lineGroup                  = tableFile['lines' ]
    grid['lineData']['status'] = np.transpose(lineGroup['status'][:])
    for lineIdentifier in lineList:
        lineName = lineList[lineIdentifier]
        grid['lineData'][lineName]['luminosity'] = np.transpose(lineGroup[lineName][:])
        grid['lineData'][lineName]['wavelength'] =              lineGroup[lineName].attrs['wavelength']
    if 'continuum' in tableFile:
        continuumGroup = tableFile['continuum']
        establishContinuumGrid(grid,continuumGroup['energyCloudy'][:])
        namesMissing = [name for name in grid['continuumData'] if name not in continuumGroup]
        for name in grid['continuumData']:
            if name in continuumGroup:
                grid['continuumData'][name] = np.transpose(continuumGroup[name][:])
        if len(namesMissing) > 0:
            # The file predates some continuum quantities. Mark successful models as lacking continuum data so that they are rerun.
            print(colored('WARNING: previous output lacks continuum data ('+", ".join(namesMissing)+') - all models will be marked for rerunning','yellow'))
            grid['lineData']['status'][grid['lineData']['status'] == 0] = 5
    else:
        # The file predates the continuum tables. Mark successful models as lacking continuum data so that they are rerun.
        print(colored('WARNING: previous output has no continuum data - all models will be marked for rerunning','yellow'))
        grid['lineData']['status'][grid['lineData']['status'] == 0] = 5
    tableFile.close()

def reprocessModels(grid,args,isSSP):
    # Reprocess output files. This can be useful if some previous processing of Cloudy output files failed (we often have tens of
    # thousands of these so some intermittment failures can occur).
    readPreviousResults(grid,args)
    # Iterate over models in the order in which they were generated (and so numbered), i.e. with the first index varying fastest.
    dimensions = grid['lineData']['status'].shape
    jobNumber  = -1
    for indicesReversed in itertools.product(*[range(dimension) for dimension in reversed(dimensions)]):
        indices    = tuple(reversed(indicesReversed))
        jobNumber += 1
        grid['modelNumber'][indices] = jobNumber
        if grid['lineData']['status'][indices] == 0:
            continue
        # Reset the status before attempting to reprocess.
        statusOld = grid['lineData']['status'][indices]
        linesParse(
            {
                "countAttempts":            1                                                         ,
                "label":                                   "emissionLines"   +str(jobNumber)          ,
                "launchFile":               args.workspace+"emissionLines"   +str(jobNumber)+".sh"    ,
                "logOutput":                args.workspace+"emissionLines"   +str(jobNumber)+".log"   ,
                "logError":                 args.workspace+"emissionLines"   +str(jobNumber)+".log"   ,
                "jobNumber":                jobNumber                                                 ,
                "grid":                     grid                                                      ,
                "cloudyScriptFileName":     args.workspace+"cloudyInput"     +str(jobNumber)+".txt"   ,
                "linesFileName":            args.workspace+"lines"           +str(jobNumber)+".out"   ,
                "linesFullFileName":        args.workspace+"linesFull"       +str(jobNumber)+".out"   ,
                "continuumFileName":        args.workspace+"continuum"       +str(jobNumber)+".out"   ,
                "linesGrainFileName":       args.workspace+"linesGrain"      +str(jobNumber)+".out"   ,
                "continuumRawFileName":     args.workspace+"continuumRaw"    +str(jobNumber)+".out"   ,
                "opticalDepthFileName":     None if isSSP else args.workspace+"opticalDepth"+str(jobNumber)+".out"    ,
                "fineTransmissionFileName": args.workspace+"fineTransmission"+str(jobNumber)+".out" if isSSP else None,
                "indices":                  indices
            }
        )
        print("Reprocess job number "+str(jobNumber)+" (status = "+str(statusOld)+" ==> "+str(grid['lineData']['status'][indices])+")")

def reprocessSSP(grid,args):
    # Reprocess Cloudy jobs for SSP calculations.
    reprocessModels(grid,args,isSSP=True)
    # Set data URL.
    match = re.match(r'^http.*\/([^\?]+).*',grid['sspFileNameOriginal'])
    if match:
        grid['sspURL'] = grid['sspFileNameOriginal']

def reprocessAGN(grid,args):
    # Reprocess Cloudy jobs for AGN calculations.
    reprocessModels(grid,args,isSSP=False)

def writeDepletionFile(grid,args,abundances,iMetallicity,iAlphaToIron):
    # Create (if not already done) a depletion file that can be read by Cloudy, and return its name. Cloudy does not permit digits
    # in these file names. To work around this, we translate our numerical metallicity (and [α/Fe]) indices into ASCII characters,
    # by mapping digits (0→A, 1→B, etc.). The [α/Fe] index is included only if the grid has an [α/Fe] axis, so that file names
    # are unchanged for grids without one.
    depletionFileName = "grains_"+replaceDigits(iMetallicity)
    if grid['hasAlphaToIronAxis']:
        depletionFileName += "_"+replaceDigits(iAlphaToIron)
    depletionFileName += ".dpl"
    if not 'depletions' in grid:
        grid['depletions'] = set()
    if not depletionFileName in grid['depletions']:
        depletionFile = open(args.workspace+depletionFileName,"w")
        for element in abundances:
            depletionFile.write(abundances[element]['name']+" "+str(abundances[element]['undepletedFraction'])+"\n")
        depletionFile.close()
        grid['depletions'].add(depletionFileName)
    return depletionFileName

def generateJobSSP(grid,args):
    # Generate a single Cloudy job for SSP calculations.
    # Extract the indices for this job.
    iAge                   = grid['counter'][0]
    iMetallicity           = grid['counter'][1]
    iNormalization         = grid['counter'][2]
    iLogHydrogenDensity    = grid['counter'][3]
    iAlphaToIron           = grid['counter'][4] if grid['hasAlphaToIronAxis'] else 0
    alphaToIron            = grid['alphaToIron'][iAlphaToIron]
    indices                = tuple(grid['counter'])
    # Determine the metallicity index to use for the stellar spectrum. By default this matches the metallicity of the grid point
    # (iMetallicity), so that the ionizing spectrum corresponds to the same metallicity as the HII region gas. If a fixed stellar
    # spectrum metallicity was requested, use the closest grid point instead, while leaving the HII region gas metallicity
    # (iMetallicity, used to set abundances and depletion) unchanged.
    if 'spectrumMetallicityIndex' in grid:
        iMetallicitySpectrum = grid['spectrumMetallicityIndex']
    else:
        iMetallicitySpectrum = iMetallicity
    # Do not generate jobs for populations older than the maximum age to be considered.
    if grid['ages'][iAge] > args.ageMaximum:
        return
    # If this is a rerun, load line and continuum data, and status.
    if args.rerun:
        if not 'rerunStatusRead' in grid:
            readPreviousResults(grid,args)
            grid['rerunStatusRead'] = 1
        statusOld = grid['lineData']['status'][indices]
        if statusOld == 0:
            return
    # Normalize the spectrum - this is a convenience only as the normalization will be recomputed by Cloudy.
    if not 'normalized' in grid:
        grid['normalized'] = np.zeros([len(grid['alphaToIron']),len(grid['logMetallicities']),len(grid['ages'])],dtype=int)
    if grid['normalized'][iAlphaToIron,iMetallicitySpectrum,iAge] != 1:
        normalizer = np.max(grid['spectra'][iAlphaToIron,iMetallicitySpectrum,iAge,:])
        grid['spectra'   ][iAlphaToIron,iMetallicitySpectrum,iAge,:] /= normalizer
        grid['normalized'][iAlphaToIron,iMetallicitySpectrum,iAge  ]  = 1
    # Find the logarithmic luminosity in ionizing photons for this model. Note that, when a fixed stellar spectrum metallicity is in
    # use, the ionizing photon rate per unit stellar mass corresponds to that spectrum (i.e. iMetallicitySpectrum), since it is
    # emitted by the stellar population.
    if args.normalization == "ionizingLuminosity":
        logHydrogenLuminosity = grid['logHydrogenLuminosities'][iNormalization]
    elif args.normalization == "massStellar":
        logHydrogenLuminosity = grid['logStellarMasses'       ][iNormalization]+np.log10(grid['ionizingLuminosityPerMass'][iAlphaToIron,iMetallicitySpectrum,iAge])
    else:
        sys.exit("Expected `normalization` of `ionizingLuminosity` or `massStellar`")
    # Get abundances for this metallicity and [α/Fe].
    ## Compute metallicity relative to the reference abundance pattern, such that the gas has the same absolute metallicity as
    ## the stars (whose metallicity is relative to the Solar metallicity of the stellar population file).
    metallicity                                    = 10.0**grid['logMetallicities'][iMetallicity]*grid['metallicitySolar']/metallicityReferenceAbundances
    ## Get the dust-to-metals ratio and adjust abundances appropriately.
    dustToMetals                                   = args.dustToMetalsRatio
    (dustToMetalsBoostLogarithmic, abundances)     = adjustAbundances(metallicity,dustToMetals,alphaToIron,args)
    # Compute the Strömgren radius for this model.
    radiusStromgrenLogarithmic = (logHydrogenLuminosity-np.log10(4.0*np.pi/3.0*coefficientRecombinationCaseB)-2.0*grid['logHydrogenDensities'][iLogHydrogenDensity])/3.0
    # Determine the inner radius of the cloud.
    radiusCloudInnerLogarithmic = radiusStromgrenLogarithmic+np.log10(args.factorMorphology)
    # If required, determine the cloud outer radius.
    if args.normalization == "massStellar" and args.stopOuterRadius:
        epsilonStar                 = 3.000000000e-02 # Star formation efficiency of clouds (Grudic et al.; 2019; MNRASm 488, 1501).
        massAtomic                  = 1.660539040e-24 # Atomic mass unit in g.
        massSolar                   = 1.989100000e+33 # Solar mass in g.
        elements                    = sorted(abundances,key=lambda x: abundancesReference[x]['atomicNumber'])
        fractionMassHydrogen        = abundances['H']['abundanceByMass']/np.sum(list(map(lambda x: abundances[x]['abundanceByMass'],elements)))
        massCloudGas                = (10.0**grid['logStellarMasses'    ][iNormalization]     )*massSolar                               /epsilonStar
        densityGas                  = (10.0**grid['logHydrogenDensities'][iLogHydrogenDensity])*massAtomic*abundances['H']['atomicMass']/fractionMassHydrogen
        radiusCloudOuter            = (3.0*massCloudGas/4.0/np.pi/densityGas+10.0**(3.0*radiusCloudInnerLogarithmic))**(1.0/3.0)
        radiusCloudOuterLogarithmic = np.log10(radiusCloudOuter)
    # Create a depletion file that can be read by Cloudy.
    if not args.noGrains:
        depletionFileName = writeDepletionFile(grid,args,abundances,iMetallicity,iAlphaToIron)
    # Generate a Cloudy parameter file.
    cloudyScript      = "title emission line job number "+str(jobNumber)+"\n"
    cloudyScript     += "# ["+str(iAge                )+"] age            = "+str(grid['ages'                ][iAge                ])+"\n"
    cloudyScript     += "# ["+str(iMetallicity        )+"] log Z          = "+str(grid['logMetallicities'    ][iMetallicity        ])+"\n"
    if iMetallicitySpectrum != iMetallicity:
        cloudyScript += "# ["+str(iMetallicitySpectrum)+"] log Z_spectrum = "+str(grid['logMetallicities'    ][iMetallicitySpectrum])+"\n"
    cloudyScript     += "# ["+str(iNormalization      )+"] log Q_H        = "+str(      logHydrogenLuminosity                       )+"\n"
    if args.normalization == "massStellar":
        cloudyScript += "# ["+str(iNormalization      )+"] log M_*        = "+str(grid['logStellarMasses'    ][iNormalization      ])+"\n"
    cloudyScript     += "# ["+str(iLogHydrogenDensity )+"] log n_H        = "+str(grid['logHydrogenDensities'][iLogHydrogenDensity ])+"\n"
    if grid['hasAlphaToIronAxis']:
        cloudyScript += "# ["+str(iAlphaToIron        )+"] [alpha/Fe]     = "+str(grid['alphaToIron'         ][iAlphaToIron        ])+"\n"
    ## Set the input spectrum for Cloudy.
    if not 'cloudySpectrum' in grid:
        grid['cloudySpectrum'] = {}
    keySpectrum = (iAge,iMetallicitySpectrum,iAlphaToIron)
    if not keySpectrum in grid['cloudySpectrum']:
        nonZero        = grid['spectra'][iAlphaToIron,iMetallicitySpectrum,iAge,:] > 0.0
        energy         =          grid['energy' ][                                       :][nonZero]
        logSpectrum    = np.log10(grid['spectra'][iAlphaToIron,iMetallicitySpectrum,iAge,:][nonZero])
        counter        = -1
        cloudySpectrum = ""
        for iWavelength in reversed(range(len(energy))):
            counter += 1
            if counter % 3 == 0:
                if counter == 0:
                    cloudySpectrum +=  "interpolate"
                else:
                    cloudySpectrum +=  "\ncontinue"
            cloudySpectrum +=  " ("+str(energy[iWavelength])+" "+str(logSpectrum[iWavelength])+")"
        cloudySpectrum += "\n"
        grid['cloudySpectrum'][keySpectrum] = cloudySpectrum
    cloudyScript += grid['cloudySpectrum'][keySpectrum]
    ## Set normalization of the spectrum.
    cloudyScript += "q(h) = "+str(logHydrogenLuminosity)+"\n"
    # Set the chemical composition of the HII region.
    # Start with Cloudy's HII region abundances - but no grains - we will add these later.
    cloudyScript += "abundances HII region no grains\n"
    # Set individual element abundances.
    for element in abundances:
        # Skip hydrogen.
        if abundances[element]['atomicNumber'] < 2:
            continue
        # Set the abundance for this element.
        cloudyScript += "element abundances "+abundances[element]['name'].lower()+" "+str(abundances[element]['logAbundanceByNumber'])+"\n"
    # Specify Cloudy's default ISM grains, but with abundance reduced in proportion to the metallicity to retain a fixed
    # dust-to-metals ratio. Include the sublimation suppression function (see section 7.9.5 of Hazy1;
    # https://data.nublado.org/cloudy_releases/c23/c23.01.tar.gz).
    if not args.noGrains:
        cloudyScript += "grains Orion "+str(dustToMetalsBoostLogarithmic)+" _log function sublimation\n"
    # Deplete metals into grains using our custom depletions file. Note that these depletions differ from those assumed by
    # the "grains _ISM" model above. This seems to be at the ~10% level, so we do not worry too much about this.
    if not args.noGrains:
        cloudyScript += "metals deplete \""+depletionFileName+"\"\n"
    # Set HII region density - this is log₁₀(nₕ/cm¯³).
    cloudyScript += "hden "+str(grid['logHydrogenDensities'][iLogHydrogenDensity])+"\n"
    # Set other HII region properties.
    cloudyScript += "sphere expanding\n"
    if args.normalization == "massStellar" and args.stopOuterRadius:
        radiusCloudOuterLogarithmicLabel = f' {radiusCloudOuterLogarithmic:.3f}'
    else:
        radiusCloudOuterLogarithmicLabel = ''
    cloudyScript += f"radius {radiusCloudInnerLogarithmic:.3f}{radiusCloudOuterLogarithmicLabel}\n"
    # Set cosmic rays (needed to avoid problems in Cloudy in neutral gas).
    cloudyScript += "cosmic rays background\n"
    # Set stopping criteria.
    ## Using temperature as a stopping criterion can be problematic as the model can then extend far into the neutral region if
    ## grains are present and cause heating. Instead, we stop based when an electron fraction (default of 1%) is reached, or when
    ## an Lyman limit optical depth (default of 10) is reached which should accurately capture the ionization front.
    cloudyScript += "stop temperature off\n"
    cloudyScript += "stop efrac "                +str(         args.stopElectronFraction  )+"\n"
    cloudyScript += "stop Lyman optical depth = "+str(np.log10(args.stopLymanOpticalDepth))+"\n"
    if args.iterationsMaximum == 0:
        cloudyScript += "iterate to convergence\n"
    else:
        cloudyScript += "iterate "+str(args.iterationsMaximum)+"\n"
    ## Set overview output.
    if args.overview:
        cloudyScript += "save overview \"overview"+str(jobNumber)+".out\"\n"
    ## Output the continuum, for the final iteration only (without `last` one block is written per iteration). This provides the
    ## nebular continuum, and the transmission of the incident continuum through the cloud.
    cloudyScript += "save continuum last \"continuum"+str(jobNumber)+".out\"\n"
    ## Output the raw continuum, which gives line and continuum emission (and reflected incident light) separately.
    cloudyScript += "save raw continuum last \"continuumRaw"+str(jobNumber)+".out\"\n"
    ## Output the transmission on Cloudy's fine energy mesh, which includes absorption of the incident continuum in lines. With
    ## `sphere` Cloudy omits this from the transmitted continuum written by `save continuum` (it folds the fine opacity into the
    ## coarse transmission only when scattering is on, and `sphere` turns scattering off), but the absorbed light is re-emitted
    ## (as continuum-pumped lines and their cascades), so it is needed to close the energy budget. Only non-ionizing energies are
    ## needed (ionizing light is already almost fully absorbed in the continuum). No fine cells are merged (the final argument),
    ## as merging averages the optical depth, not the transmission. The file is large, so the job reduces it to the absorbing
    ## cells (see `fineTransmissionReduceCommand`).
    cloudyScript += "save fine continuum last \"fine"+str(jobNumber)+".out\" range "+str(energyFineContinuumMinimum)+" 1.0 1\n"
    ## Output the total heating of grains (the "GraT" line), which, in equilibrium, is equal to the luminosity emitted by grains.
    cloudyScript += "save lines list \"linesGrain"+str(jobNumber)+".out\" \"lineListGrain.txt\" column last absolute\n"
    ## Set line output options.
    cloudyScript += "print lines faint _off\n"
    cloudyScript += "save lines array \"linesFull"+str(jobNumber)+".out\" units angstrom last \n"
    cloudyScript += "save lines list \"lines"+str(jobNumber)+".out\" \"lineList.txt\" column last absolute\n"
    ## Write the Cloudy script to file.
    cloudyScriptFileName = "cloudyInput"+str(jobNumber)+".txt"
    cloudyScriptFile = open(args.workspace+cloudyScriptFileName,"w")
    cloudyScriptFile.write(cloudyScript)
    cloudyScriptFile.close()
    ## Construct a job to run this parameter file.
    job = {
        "label":                               "emissionLines"+str(jobNumber)       ,
        "launchFile":           args.workspace+"emissionLines"+str(jobNumber)+".sh" ,
        "logOutput":            args.workspace+"emissionLines"+str(jobNumber)+".log",
        "logError":             args.workspace+"emissionLines"+str(jobNumber)+".log",
        "nodes":                1                                                   ,
 	"cpusPerTask":          1                                                   ,
 	"walltime":             args.walltime                                       ,
        "onCompletion":         linesParse                                          ,
        "jobNumber":            jobNumber                                           ,
        "grid":                 grid                                                ,
 	"cloudyScriptFileName": args.workspace+cloudyScriptFileName                 ,
 	"linesFileName":        args.workspace+"lines"        +str(jobNumber)+".out",
 	"linesFullFileName":    args.workspace+"linesFull"    +str(jobNumber)+".out",
 	"continuumFileName":    args.workspace+"continuum"    +str(jobNumber)+".out",
 	"linesGrainFileName":   args.workspace+"linesGrain"   +str(jobNumber)+".out",
 	"continuumRawFileName": args.workspace+"continuumRaw" +str(jobNumber)+".out",
 	"opticalDepthFileName": None                                                ,
 	"fineTransmissionFileName": args.workspace+"fineTransmission"+str(jobNumber)+".out",
 	"indices":      	indices                                             ,
        "command":              "cd "+args.workspace+"; ulimit -c 0\n"+cloudyPath+"/source/cloudy.exe < "+cloudyScriptFileName+"\n"+"if [ $? != 0 ]; then\necho CLOUDY FAILED\nfi\n"
                               +fineTransmissionReduceCommand(jobNumber)
    }
    ## Push job to job list.
    if not 'jobs' in grid:
        grid['jobs'] = []
    grid['jobs'].append(job)

def generateJobAGN(grid,args):
    # Generate a single Cloudy job for AGN calculations.
    # Extract the indices for this job.
    iSpectralIndex       = grid['counter'][0]
    iMetallicity         = grid['counter'][1]
    iIonizationParameter = grid['counter'][2]
    iLogHydrogenDensity  = grid['counter'][3]
    iAlphaToIron         = grid['counter'][4] if grid['hasAlphaToIronAxis'] else 0
    alphaToIron          = grid['alphaToIron'][iAlphaToIron]
    indices              = tuple(grid['counter'])
    # If this is a rerun, load line and continuum data, and status.
    if args.rerun:
        if not 'rerunStatusRead' in grid:
            readPreviousResults(grid,args)
            grid['rerunStatusRead'] = 1
        statusOld = grid['lineData']['status'][indices]
        if statusOld == 0:
            return
    # Get abundances for this metallicity and [α/Fe].
    ## Compute metallicity relative to Solar.
    metallicity                                    = 10.0**grid['logMetallicities'][iMetallicity]
    ## Get the dust-to-metals ratio and adjust abundances appropriately.
    dustToMetals                                   = args.dustToMetalsRatio
    (dustToMetalsBoostLogarithmic, abundances)     = adjustAbundances(metallicity,dustToMetals,alphaToIron,args)
    # Create a depletion file that can be read by Cloudy.
    if not args.noGrains:
        depletionFileName = writeDepletionFile(grid,args,abundances,iMetallicity,iAlphaToIron)
    # Generate a Cloudy parameter file.
    cloudyScript      = "title emission line job number "+str(jobNumber)+"\n"
    cloudyScript     += "# ["+str(iSpectralIndex      )+"] alpha   = "   +str(grid['spectralIndices'        ][iSpectralIndex      ])+"\n"
    cloudyScript     += "# ["+str(iMetallicity        )+"] log Z   = "   +str(grid['logMetallicities'       ][iMetallicity        ])+"\n"
    cloudyScript     += "# ["+str(iIonizationParameter)+"] log U_H = "   +str(grid['logIonizationParameters'][iIonizationParameter])+"\n"
    cloudyScript     += "# ["+str(iLogHydrogenDensity )+"] log n_H = "   +str(grid['logHydrogenDensities'   ][iLogHydrogenDensity ])+"\n"
    if grid['hasAlphaToIronAxis']:
        cloudyScript += "# ["+str(iAlphaToIron        )+"] [alpha/Fe] = "+str(grid['alphaToIron'            ][iAlphaToIron        ])+"\n"
    ## Set the input spectrum for Cloudy.
    counter = -1
    for iFrequency in range(len(grid['frequencies'])):
        counter += 1
        if counter % 3 == 0:
            if counter == 0:
                cloudyScript +=  "interpolate"
            else:
                cloudyScript +=  "\ncontinue"
        cloudyScript +=  " ("+str(grid['frequencies'][iFrequency])+" "+str(np.log10(grid['spectra'][iSpectralIndex][iFrequency]))+")"
    cloudyScript += "\n"
    ## Set normalization of the spectrum.
    cloudyScript += "ionization parameter = "+str(grid['logIonizationParameters'][iIonizationParameter])+"\n"
    # Set the chemical composition of the HII region.
    # Start with Cloudy's HII region abundances - but no grains - we will add these later.
    cloudyScript += "abundances HII region no grains\n"
    # Set individual element abundances.
    for element in abundances:
        # Skip hydrogen.
        if abundances[element]['atomicNumber'] < 2:
            continue
        # Set the abundance for this element.
        cloudyScript += "element abundances "+abundances[element]['name'].lower()+" "+str(abundances[element]['logAbundanceByNumber'])+"\n"
    # Specify Cloudy's default ISM grains, but with abundance reduced in proportion to the metallicity to retain a fixed
    # dust-to-metals ratio. Include the sublimation suppression function (see section 7.9.5 of Hazy1;
    # https://data.nublado.org/cloudy_releases/c23/c23.01.tar.gz).
    if not args.noGrains:
        cloudyScript += "grains Orion "+str(dustToMetalsBoostLogarithmic)+" _log function sublimation\n"
    # Deplete metals into grains using our custom depletions file. Note that these depletions differ from those assumed by
    # the "grains _ISM" model above. This seems to be at the ~10% level, so we do not worry too much about this.
    if not args.noGrains:
        cloudyScript += "metals deplete \""+depletionFileName+"\"\n"
    # Set HII region density - this is log₁₀(nₕ/cm¯³).
    cloudyScript += "hden "+str(grid['logHydrogenDensities'][iLogHydrogenDensity])+"\n"
    # Set cosmic rays (needed to avoid problems in Cloudy in neutral gas).
    cloudyScript += "cosmic rays background\n"
    # Set stopping criteria.
    ## Using temperature as a stopping criterion can be problematic as the model can then extend far into the neutral region if
    ## grains are present and cause heating. Instead, we stop based when an electron fraction (default of 1%) is reached, or when
    ## an Lyman limit optical depth (default of 10) is reached which should accurately capture the ionization front.
    cloudyScript += "stop temperature off\n"
    cloudyScript += "stop efrac "                +str(         args.stopElectronFraction  )+"\n"
    cloudyScript += "stop Lyman optical depth = "+str(np.log10(args.stopLymanOpticalDepth))+"\n"
    if args.iterationsMaximum == 0:
        cloudyScript += "iterate to convergence\n"
    else:
        cloudyScript += "iterate "+str(args.iterationsMaximum)+"\n"
    ## Output the continuum, for the final iteration only (without `last` one block is written per iteration). This provides the
    ## nebular continuum, and the transmission of the incident continuum through the cloud.
    cloudyScript += "save continuum last \"continuum"+str(jobNumber)+".out\"\n"
    ## Output the raw continuum, which gives line and continuum emission (and reflected incident light) separately.
    cloudyScript += "save raw continuum last \"continuumRaw"+str(jobNumber)+".out\"\n"
    ## Output the total heating of grains (the "GraT" line), which, in equilibrium, is equal to the luminosity emitted by grains.
    cloudyScript += "save lines list \"linesGrain"+str(jobNumber)+".out\" \"lineListGrain.txt\" column last absolute\n"
    ## Output the absorption and scattering optical depths, needed to find how much of the light scattered in the open geometry of
    ## these models Cloudy does not count as reflected.
    cloudyScript += "save optical depths last \"opticalDepth"+str(jobNumber)+".out\"\n"
    ## Set line output options.
    cloudyScript += "print lines faint _off\n"
    cloudyScript += "save lines array \"linesFull"+str(jobNumber)+".out\" units angstrom last \n"
    cloudyScript += "save lines list \"lines"+str(jobNumber)+".out\" \"lineList.txt\" column last absolute\n"
    ## Write the Cloudy script to file.
    cloudyScriptFileName = "cloudyInput"+str(jobNumber)+".txt"
    cloudyScriptFile = open(args.workspace+cloudyScriptFileName,"w")
    cloudyScriptFile.write(cloudyScript)
    cloudyScriptFile.close()
    ## Construct a job to run this parameter file.
    job = {
        "label":                               "emissionLines"+str(jobNumber)       ,
        "launchFile":           args.workspace+"emissionLines"+str(jobNumber)+".sh" ,
        "logOutput":            args.workspace+"emissionLines"+str(jobNumber)+".log",
        "logError":             args.workspace+"emissionLines"+str(jobNumber)+".log",
        "nodes":                1                                                   ,
 	"cpusPerTask":          1                                                   ,
 	"walltime":             args.walltime                                       ,
        "onCompletion":         linesParse                                          ,
        "jobNumber":            jobNumber                                           ,
        "grid":                 grid                                                ,
 	"cloudyScriptFileName": args.workspace+cloudyScriptFileName                 ,
 	"linesFileName":        args.workspace+"lines"        +str(jobNumber)+".out",
 	"linesFullFileName":    args.workspace+"linesFull"    +str(jobNumber)+".out",
 	"continuumFileName":    args.workspace+"continuum"    +str(jobNumber)+".out",
 	"linesGrainFileName":   args.workspace+"linesGrain"   +str(jobNumber)+".out",
 	"continuumRawFileName": args.workspace+"continuumRaw" +str(jobNumber)+".out",
 	"opticalDepthFileName": args.workspace+"opticalDepth" +str(jobNumber)+".out",
 	"indices":      	indices                                             ,
        "command":              "cd "+args.workspace+"; ulimit -c 0\n"+cloudyPath+"/source/cloudy.exe < "+cloudyScriptFileName+"\n"+"if [ $? != 0 ]; then\necho CLOUDY FAILED\nfi\n"
    }
    ## Push job to job list.
    if not 'jobs' in grid:
        grid['jobs'] = []
    grid['jobs'].append(job)


def validateStatus(grid):
    # Validate the status of all models (at all [α/Fe]), and their energy conservation.
    selectSuccess       = grid['lineData']['status'] == 0
    selectDisaster      = grid['lineData']['status'] == 1
    selectExit          = grid['lineData']['status'] == 2
    selectMissingOutput = grid['lineData']['status'] == 3
    selectMissingLine   = grid['lineData']['status'] == 4
    selectMissingCont   = grid['lineData']['status'] == 5
    selectNotRun        = grid['lineData']['status'] == 6
    modelsTotal         = grid['lineData']['status'].size
    modelsSuccess       = np.count_nonzero(selectSuccess      )
    modelsDisaster      = np.count_nonzero(selectDisaster     )
    modelsExit          = np.count_nonzero(selectExit         )
    modelsMissingOutput = np.count_nonzero(selectMissingOutput)
    modelsMissingLine   = np.count_nonzero(selectMissingLine  )
    modelsMissingCont   = np.count_nonzero(selectMissingCont  )
    modelsNotRun        = np.count_nonzero(selectNotRun       )
    print("Validation: model success")
    print("      Total models: "+str(modelsTotal        ))
    print("        Successful: "+str(modelsSuccess      ))
    print("         Disasters: "+str(modelsDisaster     ))
    print("    Bad exit codes: "+str(modelsExit         ))
    print("   Missing outputs: "+str(modelsMissingOutput))
    print("     Missing lines: "+str(modelsMissingLine  ))
    print(" Missing continuum: "+str(modelsMissingCont  ))
    print("           Not run: "+str(modelsNotRun       ))
    # Validate energy conservation.
    validateEnergyBudget(grid)

def sliceAlphaToIron(grid):
    # Return a view of the grid at a single [α/Fe] (that closest to zero), with the [α/Fe] axis removed, for use by the validation
    # functions (which expect arrays without an [α/Fe] axis). Without an [α/Fe] axis, only the (size one) [α/Fe] axis of the
    # ionizing luminosities is removed.
    gridSlice  = dict(grid)
    iAlphaZero = int(np.argmin(np.abs(grid['alphaToIron'])))
    gridSlice['ionizingLuminosityPerMass'] = grid['ionizingLuminosityPerMass'][iAlphaZero,:,:] if 'ionizingLuminosityPerMass' in grid else None
    if grid['hasAlphaToIronAxis']:
        print(f"Validating models at [α/Fe] = {grid['alphaToIron'][iAlphaZero]:+.3f}\n")
        gridSlice['iterables'] = grid['iterables'][:-1]
        gridSlice['names'    ] = grid['names'    ][:-1]
        gridSlice['lineData' ] = {}
        for name, data in grid['lineData'].items():
            if name == 'status':
                gridSlice['lineData'][name] = data[...,iAlphaZero]
            else:
                gridSlice['lineData'][name] = dict(data)
                gridSlice['lineData'][name]['luminosity'] = data['luminosity'][...,iAlphaZero]
    return gridSlice

def validateAlphaToIron(grid,args):
    # Show how the diagnostic line ratios of the BPT diagram change with [α/Fe], for models at the metallicity closest to Solar.
    iAlphaZero   = int(np.argmin(np.abs(grid['alphaToIron'     ])))
    iMetallicity = int(np.argmin(np.abs(grid['logMetallicities'])))
    with np.errstate(divide='ignore', invalid='ignore'):
        ratioNIIHalpha = np.log10(grid['lineData']['nitrogenII6585']['luminosity']/grid['lineData']['balmerAlpha6565']['luminosity'])[:,iMetallicity,...]
        ratioOIIIHbeta = np.log10(grid['lineData']['oxygenIII5008' ]['luminosity']/grid['lineData']['balmerBeta4863' ]['luminosity'])[:,iMetallicity,...]
    success = (grid['lineData']['status'] == 0)[:,iMetallicity,...]
    print(f"Validation: change in BPT line ratios with [α/Fe] (median over models at log₁₀ Z/Z☉ = {grid['logMetallicities'][iMetallicity]:+.2f}, relative to [α/Fe] = {grid['alphaToIron'][iAlphaZero]:+.3f})")
    figure, axes = plt.subplots(tight_layout=True)
    axes.set_xlabel("log([NII]6584/H$\\alpha$)" )
    axes.set_ylabel("log([OIII]5007/H$\\beta$)" )
    axes.set_xlim([-3.5,1.0])
    axes.set_ylim([-2.5,2.0])
    colors = plt.get_cmap('viridis')(np.linspace(0.0,1.0,len(grid['alphaToIron'])))
    for iAlpha in range(len(grid['alphaToIron'])):
        select = success[...,iAlpha] & np.isfinite(ratioNIIHalpha[...,iAlpha]) & np.isfinite(ratioOIIIHbeta[...,iAlpha])
        axes.scatter(ratioNIIHalpha[...,iAlpha][select],ratioOIIIHbeta[...,iAlpha][select],color=colors[iAlpha],s=1,label=f"[α/Fe] = {grid['alphaToIron'][iAlpha]:+.2f}")
        both = select & success[...,iAlphaZero] & np.isfinite(ratioNIIHalpha[...,iAlphaZero]) & np.isfinite(ratioOIIIHbeta[...,iAlphaZero])
        if np.any(both):
            shiftNII  = np.median(ratioNIIHalpha[...,iAlpha][both]-ratioNIIHalpha[...,iAlphaZero][both])
            shiftOIII = np.median(ratioOIIIHbeta[...,iAlpha][both]-ratioOIIIHbeta[...,iAlphaZero][both])
            print(f"   [α/Fe] = {grid['alphaToIron'][iAlpha]:+.3f}: Δlog([NII]/Hα) = {shiftNII:+.3f}; Δlog([OIII]/Hβ) = {shiftOIII:+.3f} ({np.count_nonzero(both)} models)")
    axes.legend(markerscale=5,fontsize='small')
    plt.savefig(args.workspace+'bptDiagramAlphaToIron.svg')
    plt.close(figure)
    print("")

def validateSSP(grid,args):    
    # Validate the results of the Cloudy calculations for SSPs.
    # Validate the ratio L_Hα/Qₕ. From Osterbrock & Ferland (2006; https://ui.adsabs.harvard.edu/abs/2006agna.book.....O) we
    # expect:
    #
    #    (L_Hα/ergs s¯¹) / (Qₕ/photons s¯¹) = (α^eff_Hα/α_B) hν_Hα = 1.37 x 10¯¹²
    #    
    # where α^eff_Hα is the effective recombination coefficient for Hα, α_B is the case B recombination coefficient, and hν_Hα is
    # the energy of an Hα photon. The numerical value above is for a pure hydrogen/helium nebula, with temperature of 10,000K and
    # density n_e = 100 cm¯³.
    selectAge         = grid['ages'            ]                                            <  0.01                        # Consider young (< 10 Myr) populations.
    selectMetallicity = grid['logMetallicities']                                            == grid['logMetallicities'][0] # Select primordial metallicity.
    selection         = grid['lineData'        ]['status'][selectAge,selectMetallicity,:,:] == 0                           # Select successful models.
    # Compute the ratio.
    ratio = copy.deepcopy(grid['lineData']['balmerAlpha6565']['luminosity'])
    if args.normalization == "ionizingLuminosity":
        for i in range(ratio.shape[2]):
            ratio[:,:,i,:] /= 10.0**grid['logHydrogenLuminosities'][i]
    elif args.normalization == "massStellar":
        for i in range(ratio.shape[2]):
            for iMetallicity in range(ratio.shape[1]):
                # When a fixed stellar spectrum metallicity is in use, the ionizing photon rate corresponds to that spectrum, so
                # match the normalization that was actually applied when the models were run.
                iMetallicitySpectrum = grid['spectrumMetallicityIndex'] if 'spectrumMetallicityIndex' in grid else iMetallicity
                for iAge in range(ratio.shape[0]):
                    logHydrogenLuminosity = grid['logStellarMasses'][i]+np.log10(grid['ionizingLuminosityPerMass'][iMetallicitySpectrum,iAge])
                    ratio[iAge,iMetallicity,i,:] /= 10.0**logHydrogenLuminosity
    else:
        sys.exit("Expected `normalization` of `ionizingLuminosity` or `massStellar`")

    # Find the minimum and maximum ratios.
    ratioMinimum = np.min(ratio[selectAge,selectMetallicity,:,:][selection])
    ratioMaximum = np.max(ratio[selectAge,selectMetallicity,:,:][selection])
    # Report.
    ratioTarget = 1.37e-12;
    print(f"Validation: ratio L_Hα/Qₕ")
    print(f"   Expected: {ratioTarget:8.3e}")
    print(f"   Found range: {ratioMinimum:8.3e} to {ratioMaximum:8.3e}\n")

    # Validate the ionizing photon luminosity per star formation rate. Compute the ratio of star formation rate to ionizing
    # luminosity. This assumes a constant star formation rate of φ=1 M☉/yr. The ratio is then:
    #
    #    (SFR/M☉ yr¯¹)/(Qₕ/photons s¯¹) = φ / ∫₀᪲ φ Qₕ(t) dt
    #
    # a value of 7.4 x 10¯⁵⁴ is expected for a Kroupa IMF (Osterbrock & Ferland, 2006;
    # https://ui.adsabs.harvard.edu/abs/2006agna.book.....O). For a Chabrier IMF a lower value of around 4.7 x 10¯⁵⁴ is expected.
    ageStep       = copy.deepcopy(grid['ages'])
    ageStep[0:-2] = +grid['ages'][1:-1] \
                    -grid['ages'][0:-2]
    ageStep[  -1] = ageStep[-2]
    giga          = 1.0e9
    starFormationRateToIonizingLuminosity = 1.0/np.sum(grid['ionizingLuminosityPerMass'][0,:]*ageStep*giga)
    # Report.
    print( "Validation: ratio SFR/Qₕ")
    print( "   Expected (  Kroupa IMF): 7.54e-54")
    print( "   Expected (Chabrier IMF): 4.74e-54")
    print(f"   Found: {starFormationRateToIonizingLuminosity:8.3e}")

    # Validate BPT diagram location of the "standard" model of Gutkin, Charlot & Bruzual (2016;
    # https://ui.adsabs.harvard.edu/abs/2016MNRAS.462.1757G).
    # Their standard model has:
    #  Z_ISM   = 0.014
    #  ξ_d     = 0.28
    #  log U_S = −3.4
    #  n_H     = 10² cm⁻³
    # and they generate BPT diagrams assuming a constant star formation rate over the past 100 Myr.
    #
    # Set target ratios matching those from Gutkin, Charlot & Bruzual (2016).
    ratioNIIHalphaTarget = -0.60
    ratioOIIIHbetaTarget = +0.00
    ratioSIIHalphaTarget = -0.47
    ratioNIIOIITarget    = -0.61
    ratioOIIOIIITarget   = +0.48
    toleranceSuccess     = +0.20
    if args.normalization == "ionizingLuminosity":
        # Select model based on a distance metric.
        densityHydrogenStandard                =  100.0
        ionizationParameterLogarithmicStandard = -3.4
        metallicityStandard                    =  0.014/grid['metallicitySolar'] # Convert to relative to the Solar metallicity to which the metallicity axis is referred.
        radiiStromgrenLogarithmic              = (grid['logHydrogenLuminosities']+np.log10(3.0/4.0/np.pi/densityHydrogenStandard**2/coefficientRecombinationCaseB))/3.0
        ionizationParameterLogarithmic         =  grid['logHydrogenLuminosities']-np.log10(4.0*np.pi*(hecto*speedOfLight))-np.log10(densityHydrogenStandard)-2.0*radiiStromgrenLogarithmic
        distanceMetals                         = (grid['logMetallicities'       ]-np.log10(metallicityStandard                   ))**2
        distanceDensity                        = (grid['logHydrogenDensities'   ]-np.log10(densityHydrogenStandard               ))**2
        distanceIonizationParameter            = (ionizationParameterLogarithmic-          ionizationParameterLogarithmicStandard )**2
        selectMetals                           = np.argmin(distanceMetals             )
        selectDensity                          = np.argmin(distanceDensity            )
        selectIonizationParameter              = np.argmin(distanceIonizationParameter)
        selectAge                              = grid['ages'] < 100.0e-3
        deltaAge                               = copy.deepcopy(grid['ages'])
        deltaAge[0:-2]                         = grid['ages'][1:-1]-deltaAge[0:-2]
        deltaAge[  -1]                         =                    deltaAge[  -2]
        # Compute luminosities of all diagnostic lines.
        luminosityHalpha               = np.sum(grid['lineData']['balmerAlpha6565']['luminosity'][selectAge,selectMetals,selectIonizationParameter,selectDensity]*deltaAge[selectAge]*grid['ionizingLuminosityPerMass'][selectMetals,selectAge])
        luminosityHbeta                = np.sum(grid['lineData']['balmerBeta4863' ]['luminosity'][selectAge,selectMetals,selectIonizationParameter,selectDensity]*deltaAge[selectAge]*grid['ionizingLuminosityPerMass'][selectMetals,selectAge])
        luminosityOII                  = np.sum(grid['lineData']['oxygenII3727'   ]['luminosity'][selectAge,selectMetals,selectIonizationParameter,selectDensity]*deltaAge[selectAge]*grid['ionizingLuminosityPerMass'][selectMetals,selectAge])
        luminosityOIII                 = np.sum(grid['lineData']['oxygenIII5008'  ]['luminosity'][selectAge,selectMetals,selectIonizationParameter,selectDensity]*deltaAge[selectAge]*grid['ionizingLuminosityPerMass'][selectMetals,selectAge])
        luminosityNII                  = np.sum(grid['lineData']['nitrogenII6585' ]['luminosity'][selectAge,selectMetals,selectIonizationParameter,selectDensity]*deltaAge[selectAge]*grid['ionizingLuminosityPerMass'][selectMetals,selectAge])
        luminositySIIa                 = np.sum(grid['lineData']['sulfurII6718'   ]['luminosity'][selectAge,selectMetals,selectIonizationParameter,selectDensity]*deltaAge[selectAge]*grid['ionizingLuminosityPerMass'][selectMetals,selectAge])
        luminositySIIb                 = np.sum(grid['lineData']['sulfurII6733'   ]['luminosity'][selectAge,selectMetals,selectIonizationParameter,selectDensity]*deltaAge[selectAge]*grid['ionizingLuminosityPerMass'][selectMetals,selectAge])
        # Construct BPT diagram line ratios.
        ratioNIIHalpha                 = np.log10( luminosityNII                 /luminosityHalpha)
        ratioOIIIHbeta                 = np.log10( luminosityOIII                /luminosityHbeta )
        ratioSIIHalpha                 = np.log10((luminositySIIa+luminositySIIb)/luminosityHalpha)
        ratioNIIOII                    = np.log10( luminosityNII                 /luminosityOII   )
        ratioOIIOIII                   = np.log10( luminosityOII                 /luminosityOIII  )
        # Determine success.
        successNIIHalpha = "within acceptable range" if np.abs(ratioNIIHalpha-ratioNIIHalphaTarget) < toleranceSuccess else "NOT within acceptable range"
        successOIIIHbeta = "within acceptable range" if np.abs(ratioOIIIHbeta-ratioOIIIHbetaTarget) < toleranceSuccess else "NOT within acceptable range"
        successSIIHalpha = "within acceptable range" if np.abs(ratioSIIHalpha-ratioSIIHalphaTarget) < toleranceSuccess else "NOT within acceptable range"
        successNIIOII    = "within acceptable range" if np.abs(ratioNIIOII   -ratioNIIOIITarget   ) < toleranceSuccess else "NOT within acceptable range"
        successOIIOIII   = "within acceptable range" if np.abs(ratioOIIOIII  -ratioOIIOIIITarget  ) < toleranceSuccess else "NOT within acceptable range"
        # Report on agreement.
        print(f'BPT diagram ratio [NII]6584/Hα         (actual : target) = {ratioNIIHalpha:+.2f} : {ratioNIIHalphaTarget:+.2f}; {successNIIHalpha}')
        print(f'BPT diagram ratio [OIII]5007/Hβ        (actual : target) = {ratioOIIIHbeta:+.2f} : {ratioOIIIHbetaTarget:+.2f}; {successOIIIHbeta}')
        print(f'BPT diagram ratio [SII]6717,6731/Hα    (actual : target) = {ratioSIIHalpha:+.2f} : {ratioSIIHalphaTarget:+.2f}; {successSIIHalpha}')
        print(f'BPT diagram ratio [NII]6584/[OII]3727  (actual : target) = {ratioNIIOII   :+.2f} : {ratioNIIOIITarget   :+.2f}; {successNIIOII   }')
        print(f'BPT diagram ratio [OII]3727/[OIII]5007 (actual : target) = {ratioOIIOIII  :+.2f} : {ratioOIIOIIITarget  :+.2f}; {successOIIOIII  }')

    # Make plots of BPT diagrams.
    ## Construct line ratios.
    if args.normalization == "ionizingLuminosity":
        normalizationName = "logHydrogenLuminosities"
    elif args.normalization == "massStellar":
        normalizationName = "logStellarMasses"
    else:
        sys.exit("Expected `normalization` of `ionizingLuminosity` or `massStellar`")        
    with np.errstate(divide='ignore', invalid='ignore'):
        ratioNIIHalphaAll     = np.log10( grid['lineData']['nitrogenII6585' ]['luminosity']                                                /grid['lineData']['balmerAlpha6565']['luminosity'])
        ratioOIIIHbetaAll     = np.log10( grid['lineData']['oxygenIII5008'  ]['luminosity']                                                /grid['lineData']['balmerBeta4863' ]['luminosity'])
        ratioSIIHalphaAll     = np.log10((grid['lineData']['sulfurII6718'   ]['luminosity']+grid['lineData']['sulfurII6733']['luminosity'])/grid['lineData']['balmerAlpha6565']['luminosity'])
        ratioNIIOIIAll        = np.log10( grid['lineData']['nitrogenII6585' ]['luminosity']                                                /grid['lineData']['oxygenII3727'   ]['luminosity'])
        ratioOIIOIIIAll       = np.log10( grid['lineData']['oxygenII3727'   ]['luminosity']                                                /grid['lineData']['oxygenIII5008'  ]['luminosity'])
        ageAll                = np.broadcast_to(grid['ages'                ][   :,None,None,None],(len(grid['ages']),len(grid['logMetallicities']),len(grid[normalizationName]),len(grid['logHydrogenDensities'])))
        metallicityRatioAll   = np.broadcast_to(grid['logMetallicities'    ][None,   :,None,None],(len(grid['ages']),len(grid['logMetallicities']),len(grid[normalizationName]),len(grid['logHydrogenDensities'])))
        ionizingLuminosityAll = np.broadcast_to(grid[normalizationName     ][None,None,   :,None],(len(grid['ages']),len(grid['logMetallicities']),len(grid[normalizationName]),len(grid['logHydrogenDensities'])))
        densityHydrogenAll    = np.broadcast_to(grid['logHydrogenDensities'][None,None,None,   :],(len(grid['ages']),len(grid['logMetallicities']),len(grid[normalizationName]),len(grid['logHydrogenDensities'])))
    rng       = np.random.default_rng()
    selectAll = rng.choice(ratioNIIHalphaAll.ravel().shape[0], 10000)
    ## Read SDSS data.
    sdss = h5py.File(os.environ.get('GALACTICUS_DATA_PATH')+'/static/observations/emissionLines/emissionLineFluxesStarFormingSDSSDR8.hdf5','r')
    flux = {}
    for lineName in sdss:
        flux[lineName] = sdss[lineName][:]
    with np.errstate(divide='ignore', invalid='ignore'):
        ratioNIIHalphaSDSS = np.log10( flux['nitrogenII6585' ]                      /flux['balmerAlpha6565'])
        ratioOIIIHbetaSDSS = np.log10( flux['oxygenIII5008'  ]                      /flux['balmerBeta4863' ])
        ratioSIIHalphaSDSS = np.log10((flux['sulfurII6718'   ]+flux['sulfurII6733'])/flux['balmerAlpha6565'])
        ratioNIIOIISDSS    = np.log10( flux['nitrogenII6585' ]                      /flux['oxygenII3727'   ])
        ratioOIIOIIISDSS   = np.log10( flux['oxygenII3727'   ]                      /flux['oxygenIII5008'  ])
    selectSDSS         = rng.choice(ratioNIIHalphaSDSS.shape[0], 3000)
    ## OIII vs. NII
    figure, axes = plt.subplots(tight_layout=True)
    axes.set_xlabel("log([NII]6584/H$\\alpha$)" )
    axes.set_ylabel("log([OIII]5007/H$\\beta$)" )
    axes.set_xlim([-3.5,1.0])
    axes.set_ylim([-2.5,2.0])
    axes.scatter(ratioNIIHalphaSDSS        [selectSDSS],ratioOIIIHbetaSDSS        [selectSDSS],color="#AAAAAA",marker=".",s=1)
    axes.scatter(ratioNIIHalphaAll .ravel()[selectAll ],ratioOIIIHbetaAll .ravel()[selectAll ],c=metallicityRatioAll.ravel()[selectAll],cmap='viridis',norm='linear',s=1)
    if args.normalization == "ionizingLuminosity":
        axes.scatter(ratioNIIHalpha                        ,ratioOIIIHbeta                        ,s=100,color='black',marker="x")
    target = patches.Rectangle((ratioNIIHalphaTarget-toleranceSuccess, ratioOIIIHbetaTarget-toleranceSuccess), 2.0*toleranceSuccess, 2.0*toleranceSuccess, edgecolor='black', facecolor='none', linewidth=2)
    axes.add_patch(target)
    plt.savefig(args.workspace+'bptDiagramOIIINII.svg')  
    plt.clf()
    ## OIII vs. SII
    figure, axes = plt.subplots(tight_layout=True)
    axes.set_xlabel("log([SII]6716,6731/H$\\alpha$)" )
    axes.set_ylabel("log([OIII]5007/H$\\beta$)" )
    axes.set_xlim([-3.5,1.0])
    axes.set_ylim([-2.5,2.0])
    axes.scatter(ratioSIIHalphaSDSS        [selectSDSS],ratioOIIIHbetaSDSS        [selectSDSS],color="#AAAAAA",marker=".",s=1)
    axes.scatter(ratioSIIHalphaAll .ravel()[selectAll ],ratioOIIIHbetaAll .ravel()[selectAll ],c=metallicityRatioAll.ravel()[selectAll],cmap='viridis',norm='linear',s=1)
    if args.normalization == "ionizingLuminosity":
        axes.scatter(ratioSIIHalpha                        ,ratioOIIIHbeta                        ,s=100,color='black',marker="x")
    target = patches.Rectangle((ratioSIIHalphaTarget-toleranceSuccess, ratioOIIIHbetaTarget-toleranceSuccess), 2.0*toleranceSuccess, 2.0*toleranceSuccess, edgecolor='black', facecolor='none', linewidth=2)
    axes.add_patch(target)
    plt.savefig(args.workspace+'bptDiagramOIIISII.svg')  
    plt.clf()
    ## OIII vs. NIIOII
    figure, axes = plt.subplots(tight_layout=True)
    axes.set_xlabel("log([NII]6584/[OII]3727)" )
    axes.set_ylabel("log([OIII]5007/H$\\beta$)" )
    axes.set_xlim([-3.0,1.5])
    axes.set_ylim([-2.5,2.0])
    axes.scatter(ratioNIIOIISDSS        [selectSDSS],ratioOIIIHbetaSDSS        [selectSDSS],color="#AAAAAA",marker=".",s=1)
    axes.scatter(ratioNIIOIIAll .ravel()[selectAll ],ratioOIIIHbetaAll .ravel()[selectAll ],c=metallicityRatioAll.ravel()[selectAll],cmap='viridis',norm='linear',s=1)
    if args.normalization == "ionizingLuminosity":
        axes.scatter(ratioNIIOII                        ,ratioOIIIHbeta                        ,s=100,color='black',marker="x")
    target = patches.Rectangle((ratioNIIOIITarget-toleranceSuccess, ratioOIIIHbetaTarget-toleranceSuccess), 2.0*toleranceSuccess, 2.0*toleranceSuccess, edgecolor='black', facecolor='none', linewidth=2)
    axes.add_patch(target)
    plt.savefig(args.workspace+'bptDiagramNIIOII.svg')  
    plt.clf()
    ## OIII vs. OIIOIII
    figure, axes = plt.subplots(tight_layout=True)
    axes.set_xlabel("log([OII]3727/[OIII]5007)" )
    axes.set_ylabel("log([OIII]5007/H$\\beta$)" )
    axes.set_xlim([-2.5,2.0])
    axes.set_ylim([-2.5,2.0])
    axes.scatter(ratioOIIOIIISDSS        [selectSDSS],ratioOIIIHbetaSDSS        [selectSDSS],color="#AAAAAA",marker=".",s=1)
    axes.scatter(ratioOIIOIIIAll .ravel()[selectAll ],ratioOIIIHbetaAll .ravel()[selectAll ],c=metallicityRatioAll.ravel()[selectAll],cmap='viridis',norm='linear',s=1)
    if args.normalization == "ionizingLuminosity":
        axes.scatter(ratioOIIOIII                        ,ratioOIIIHbeta                        ,s=100,color='black',marker="x")
    target = patches.Rectangle((ratioOIIOIIITarget-toleranceSuccess, ratioOIIIHbetaTarget-toleranceSuccess), 2.0*toleranceSuccess, 2.0*toleranceSuccess, edgecolor='black', facecolor='none', linewidth=2)
    axes.add_patch(target)
    plt.savefig(args.workspace+'bptDiagramOIIOIII.svg')  
    plt.clf()

    # Update results in the datasets repo GitHub pages.
    if args.suffixGitHubPages is not None and args.skipGitHubPages:
        print(colored('Skipping GitHub pages update (`--skipGitHubPages` was set).','yellow'))
    elif args.suffixGitHubPages is not None:
        # Any failure in this section (e.g. no access to the datasets repo) must only warn, never abort - otherwise we would lose
        # all of the computed results before the final output file is written below.
        try:
            ## Clone the repo (gh-pages branch).
            if not os.path.isdir(args.workspace+'datasets'):
                Repo.clone_from("git@github.com:galacticusorg/datasets.git", args.workspace+'datasets', branch='gh-pages')
            ## Parse the JSON definition file if present.
            if os.path.exists(args.workspace+'datasets/hiiRegions/tableDefinitions.json'):
                with open(args.workspace+'datasets/hiiRegions/tableDefinitions.json', 'r') as file:
                    next(file)
                    data = file.read()
                    definition = json.loads(data)
            else:
                definition = {}
            ## Copy and rename our plots to the repo.
            if not os.path.isdir(args.workspace+'datasets/hiiRegions'):
                os.mkdir(args.workspace+'datasets/hiiRegions')
            shutil.copy(args.workspace+'bptDiagramOIIINII.svg', args.workspace+'datasets/hiiRegions/bptDiagramOIIINII_'+args.suffixGitHubPages+'.svg')
            shutil.copy(args.workspace+'bptDiagramOIIISII.svg', args.workspace+'datasets/hiiRegions/bptDiagramOIIISII_'+args.suffixGitHubPages+'.svg')
            shutil.copy(args.workspace+'bptDiagramNIIOII.svg' , args.workspace+'datasets/hiiRegions/bptDiagramNIIOII_' +args.suffixGitHubPages+'.svg')
            shutil.copy(args.workspace+'bptDiagramOIIOIII.svg', args.workspace+'datasets/hiiRegions/bptDiagramOIIOIII_'+args.suffixGitHubPages+'.svg')
            if grid['hasAlphaToIronAxis']:
                shutil.copy(args.workspace+'bptDiagramAlphaToIron.svg', args.workspace+'datasets/hiiRegions/bptDiagramAlphaToIron_'+args.suffixGitHubPages+'.svg')
            ## Update and output the JSON definition file.
            definition[args.suffixGitHubPages] = {
                "time":          str(datetime.datetime.now()),
                "gitRevision":   grid['gitRevision'  ],
                "cloudyVersion": grid['cloudyVersion'],
                "commandLine":   grid['commandLine'  ],
                "fileName":      args.outputFileName
            }
            if 'sspURL' in grid:
                definition[args.suffixGitHubPages]['sspURL'] = grid['sspURL']
            f = codecs.open(args.workspace+'datasets/hiiRegions/tableDefinitions.json', "w", "utf-8")
            f.write("window.TABLE_DATA =\n")
            f.write(json.dumps(definition,indent=4,ensure_ascii=False))
            f.close()
            ## Display instructions for updating the repo.
            print(colored('\n\nGitHub pages content has been updated.','red', attrs=["bold"])+' To deploy, do:\n')
            print(colored('   cd '+args.workspace+'datasets','green'))
            print(colored('   git add hiiRegions/tableDefinitions.json','green'))
            print(colored('   git add hiiRegions/bptDiagramOIIINII_'+args.suffixGitHubPages+'.svg','green'))
            print(colored('   git add hiiRegions/bptDiagramOIIISII_'+args.suffixGitHubPages+'.svg','green'))
            print(colored('   git add hiiRegions/bptDiagramNIIOII_' +args.suffixGitHubPages+'.svg','green'))
            print(colored('   git add hiiRegions/bptDiagramOIIOIII_'+args.suffixGitHubPages+'.svg','green'))
            if grid['hasAlphaToIronAxis']:
                print(colored('   git add hiiRegions/bptDiagramAlphaToIron_'+args.suffixGitHubPages+'.svg','green'))
            print(colored('   git commit -m "feat: Update BPT diagrams"','green'))
            print(colored('   git push\n\n','green'))
        except Exception as e:
            print(colored('WARNING: failed to update the datasets repo GitHub pages: '+str(e),'yellow'))
            print(colored('         Continuing to the final output phase; the computed results will still be written.','yellow'))

def validateEnergyBudget(grid):
    # Validate energy conservation in successful models: the luminosity absorbed from the incident continuum (in the continuum and
    # in lines) should equal that emitted in lines and in the continuum (including thermal emission from grains).
    if not 'continuumData' in grid:
        return
    data     = grid['continuumData']
    select   = grid['lineData']['status'] == 0
    absorbed = data['luminosityAbsorbedIonizing'][select]+data['luminosityAbsorbedNonIonizing'][select]+data['luminosityAbsorbedLines'][select]
    emitted  = data['luminosityLines'           ][select]+data['luminosityContinuum'          ][select]
    if absorbed.size == 0:
        return
    hasAbsorption = absorbed > 0.0
    ratio         = emitted[hasAbsorption]/absorbed[hasAbsorption]
    toleranceEnergy = 0.1
    countDeviant    = np.count_nonzero(np.abs(ratio-1.0) > toleranceEnergy)
    print("Validation: energy conservation (emitted/absorbed)")
    print(f"   Expected: 1")
    print(f"   Found range: {np.min(ratio):8.3e} to {np.max(ratio):8.3e} (median {np.median(ratio):8.3e})")
    print(f"   Models deviating by more than {toleranceEnergy:.0%}: {countDeviant} of {ratio.size}")
    if np.any(data['luminosityAbsorbedLines'][select] > 0.0):
        # Spherical geometry, for which the absorption in lines is measured from Cloudy's fine continuum.
        print("   Note: an excess of emission is expected in models in which absorption in H I Lyman lines dominates. Cloudy computes")
        print("   the rate of continuum pumping of these lines using an approximate continuum shielding function (by default that of")
        print("   Federman et al. 1979), independent of the absorption that it computes on its fine continuum mesh, and the two need not")
        print("   agree (by ~20% in tests).")
        print("   Note: an excess of emission (up to ~12% in tests) is also expected in models that are density bounded (in which the")
        print("   outer radius cuts the cloud off before its ionization front; most prominent in young, massive, low-density, low-")
        print("   metallicity models). In these, the outward recombination continuum at ionizing energies written by Cloudy's `save")
        print("   continuum` also counts emission that its radiative transfer treats as absorbed on the spot.")
    if np.any(data['luminosityScatteredLost'][select] > 0.0):
        # Open geometry, in which some scattered light is lost.
        lost = data['luminosityScatteredLost'][select][hasAbsorption]/(absorbed[hasAbsorption]+data['luminosityScatteredLost'][select][hasAbsorption])
        print(f"   Note: light scattered (mostly by grains) that Cloudy neither reflects nor absorbs is not counted as absorbed. It is up")
        print(f"   to {np.max(lost):.1%} of the light removed from the beam and not reflected. This is estimated from the optical depths of the cloud.")
    print("")

def validateAGN(grid,args):
    # Validate the results of the Cloudy calculations for AGN.
    # Validate the ratio L_Hα/Qₕ. From Osterbrock & Ferland (2006; https://ui.adsabs.harvard.edu/abs/2006agna.book.....O) we
    # expect:
    #
    #    (L_Hα/ergs s¯¹) / (Qₕ/photons s¯¹) = (α^eff_Hα/α_B) hν_Hα = 1.37 x 10¯¹²
    #    
    # where α^eff_Hα is the effective recombination coefficient for Hα, α_B is the case B recombination coefficient, and hν_Hα is
    # the energy of an Hα photon. The numerical value above is for a pure hydrogen/helium nebula, with temperature of 10,000K and
    # density n_e = 100 cm¯³.
    #
    # For this AGN model the source is parameterized in terms of the ionization parameter:
    #
    #  U = Q / 4π r² n c
    #
    # which means that:
    #
    #  Q = 4π U r² n c
    #
    # In this case, the line output from Cloudy is the "energy radiated by a unit area of cloud into 4 π sr (4πJ, erg cm¯²
    # s¯¹). The line luminosity (assuming unit covering factor) is then:
    #
    #  L_Hα = J 4π r²
    #
    # Therefore:
    #
    #  (L_Hα/ergs s¯¹) / (Qₕ/photons s¯¹) = J 4π r² / 4π r² n c = J / U n c
    #
    # where c should be in units of cm s¯¹.
    selectMetallicity = grid['logMetallicities']                                    == grid['logMetallicities'][0] # Select primordial metallicity.
    selection         = grid['lineData'        ]['status'][:,selectMetallicity,:,:] == 0                           # Select successful models.
    # Compute the ratio.
    ratio = copy.deepcopy(grid['lineData']['balmerAlpha6565']['luminosity'])
    for i in range(ratio.shape[2]):
        for j in range(ratio.shape[3]):
            ratio[:,:,i,j] /= 10.0**(grid['logIonizationParameters'][i]+grid['logHydrogenDensities'][j])*speedOfLight*hecto
    # Find the minimum and maximum ratios.
    ratioMinimum = np.min(ratio[:,selectMetallicity,:,:][selection])
    ratioMaximum = np.max(ratio[:,selectMetallicity,:,:][selection])
    # Report.
    ratioTarget = 1.37e-12
    print(f"Validation: ratio L_Hα/Qₕ")
    print(f"   Expected: {ratioTarget:8.3e}")
    print(f"   Found range: {ratioMinimum:8.3e} to {ratioMaximum:8.3e}\n")


def writeUnitsAttribute(dataset, unitsInSI, description="", quantity="", isComoving=0):
    """Write a compound 'units' HDF5 attribute matching the Galacticus unitType layout."""
    unit_dtype = np.dtype([('unitsInSI', '<f8'), ('description', 'S512'), ('quantity', 'S512'), ('isComoving', '<i4')])
    unit_data  = np.array([(unitsInSI, description.encode('utf-8'), quantity.encode('utf-8'), isComoving)], dtype=unit_dtype)
    dataset.attrs.create('units', data=unit_data, dtype=unit_dtype)

def writeContinuum(tableFile,grid,unitsLuminosity,unitsLabel,isPerArea):
    # Write continuum data to the output file. `unitsLuminosity` and `unitsLabel` give the units of luminosity (in SI, and as a
    # label) used by Cloudy for these models, and `isPerArea` indicates if these are per unit area of cloud (as for models
    # normalized by an ionization parameter) rather than total luminosities.
    if not 'continuumData' in grid:
        print(colored('WARNING: no continuum data is available (no model succeeded) - continuum will not be written','yellow'))
        return
    perArea         = " per unit area of cloud" if isPerArea else ""
    continuumGroup  = tableFile.create_group('continuum')
    continuumGroup.attrs['description'] = "Nebular continuum emission, and transmission of the incident continuum, computed by Cloudy."
    datasetWavelength = continuumGroup.create_dataset('wavelength',data=grid['continuumWavelength'])
    datasetWavelength.attrs['description'] = "Wavelength (in vacuum) at which the continuum is tabulated."
    writeUnitsAttribute(datasetWavelength,angstroms,description="\u212b",quantity="\u212b")
    datasetEnergy = continuumGroup.create_dataset('energyCloudy',data=grid['continuumEnergy'])
    datasetEnergy.attrs['description'] = "The full energy mesh used by Cloudy, in Rydbergs. Used to check consistency when reprocessing or rerunning models."
    # Spectral quantities. These are transposed for output, as for the line data, so that wavelength is the slowest-varying index
    # in the file (and the final index when read by Fortran).
    datasetLuminosity = continuumGroup.create_dataset('luminosity',data=np.transpose(grid['continuumData']['luminosity']))
    datasetLuminosity.attrs['description'] = (
        "Luminosity per unit frequency, Lν, of the nebular continuum"+perArea+", excluding line emission. Thermal emission from "
        "grains is included but is negligible at these wavelengths. Incident light scattered by the cloud is excluded."
    )
    writeUnitsAttribute(datasetLuminosity,unitsLuminosity,description=unitsLabel+" Hz\u00af\u00b9",quantity=unitsLabel+" Hz\u00af\u00b9")
    datasetTransmission = continuumGroup.create_dataset('transmission',data=np.transpose(grid['continuumData']['transmission']))
    datasetTransmission.attrs['description'] = (
        "Fraction of the incident continuum transmitted through the cloud (Cloudy's transmitted/incident), including absorption in "
        "lines (see luminosityAbsorbedLines)."
    )
    writeUnitsAttribute(datasetTransmission,one,description="dimensionless",quantity="dimensionless")
    # Integrated luminosities.
    descriptions = {
        "luminosityAbsorbedIonizing"   : "Luminosity"+perArea+" of the incident continuum absorbed at hydrogen-ionizing wavelengths.",
        "luminosityAbsorbedNonIonizing": "Luminosity"+perArea+" of the incident continuum absorbed in the continuum at non-ionizing wavelengths (by grains).",
        "luminosityAbsorbedLines"      : (
            "Luminosity"+perArea+" of the incident continuum absorbed in lines at non-ionizing wavelengths. This light is re-emitted "
            "(as continuum-pumped lines and their cascades), and so is part of the nebular emission. It is measured from Cloudy's fine "
            "continuum for spherical geometries, in which Cloudy's transmitted continuum omits it. It is zero for open geometries, in "
            "which Cloudy's transmitted continuum already includes it (so that it is part of luminosityAbsorbedNonIonizing). Where "
            "absorption in H I Lyman lines dominates, the emission of the pumped lines can exceed this by ~20%: Cloudy computes the "
            "pumping rate of these lines using an approximate continuum shielding function, independent of the absorption computed "
            "on its fine continuum mesh."
        ),
        "luminosityScatteredLost"      : (
            "Luminosity"+perArea+" of the incident continuum that is scattered out of the transmitted beam, but that Cloudy counts "
            "neither as reflected nor as absorbed. This is not included in the absorbed luminosities. It is estimated from the "
            "absorption and scattering optical depths through the cloud. Zero for spherical geometries, for which Cloudy does not "
            "remove scattered light from the beam."
        ),
        "luminosityGrains"             : "Luminosity"+perArea+" emitted by grains (equal to the total heating of grains, Cloudy's \"GraT\" line).",
        "luminosityLines"              : "Luminosity"+perArea+" emitted in all lines (including luminosityLinesPumped).",
        "luminosityLinesPumped"        : (
            "Luminosity"+perArea+" emitted in continuum-pumped lines of species other than the H-like and He-like isoelectronic "
            "sequences, which Cloudy treats as scattering and omits from its outward line spectrum, but which re-emit light counted in "
            "luminosityAbsorbedLines. Zero for open geometries."
        ),
        "luminosityContinuum"          : (
            "Luminosity"+perArea+" emitted in the continuum at all wavelengths, including thermal emission from grains. In "
            "density-bounded models (in which the cloud ends before its ionization front) this can be overestimated (by up to ~12% of "
            "the absorbed luminosity in tests): the recombination continuum at ionizing wavelengths written by Cloudy's `save "
            "continuum` also counts emission that its radiative transfer treats as absorbed on the spot. The stored nebular continuum "
            "spectrum (at non-ionizing wavelengths) is not affected."
        )
    }
    for name, description in descriptions.items():
        dataset = continuumGroup.create_dataset(name,data=np.transpose(grid['continuumData'][name]))
        dataset.attrs['description'] = description
        writeUnitsAttribute(dataset,unitsLuminosity,description=unitsLabel,quantity=unitsLabel)

def writeAlphaToIron(tableFile,grid,args):
    # Write the [α/Fe] axis, if any, and its metadata. The zero point of the axis is defined by the abundances of the gas at
    # [α/Fe] = 0 (the pattern of Gutkin, Charlot & Bruzual 2016, with any per-element adjustments from the command line), recorded
    # as reference mass abundances (relative to hydrogen) of the α elements and of iron, in the same form as is used for the
    # stellar population spectra (see `scripts/ssps/mergeAlphaToIronSSPs.py`). For SSP models, the spectra used at each [α/Fe]
    # are those tabulated at that [α/Fe] in the stellar population file, whose zero point (which may differ) is recorded in the
    # `stellarAlphaElements` and `stellarReference*` attributes.
    if not grid['hasAlphaToIronAxis']:
        return
    # Mark the file as having a format which older versions of Galacticus can not read.
    tableFile.attrs['fileFormat'] = np.int64(2)
    (_, abundancesZero) = adjustAbundances(1.0,args.dustToMetalsRatio,0.0,args)
    (alphaElementsReference, abundancesAlpha, abundanceIron) = hiiAbundances.alphaToIronReference(abundancesZero)
    dataset = tableFile.create_dataset('alphaToIron',data=grid['alphaToIron'])
    dataset.attrs['description'        ] = "[α/Fe] = log₁₀(Σ M_α / M_Fe) - log₁₀(Σ M_α / M_Fe)_reference of the gas, at fixed total metallicity."
    dataset.attrs['units'              ] = "dex"
    dataset.attrs['alphaElements'      ] = np.array(alphaElementsReference       ,dtype="S")
    dataset.attrs['abundanceBasis'     ] = "mass"
    dataset.attrs['referenceAbundances'] = np.append(abundancesAlpha,abundanceIron)
    dataset.attrs['referenceElements'  ] = np.array(alphaElementsReference+["Fe"],dtype="S")
    dataset.attrs['referenceSource'    ] = "abundances of the gas at [α/Fe]=0 (Gutkin, Charlot & Bruzual 2016, with the adjustments given in the commandLine attribute)"
    dataset.attrs['referenceCitation'  ] = "Gutkin, Charlot & Bruzual (2016; MNRAS, 462, 1757)"
    if 'sspAlphaToIronMetadata' in grid:
        dataset.attrs['sspFileName'] = os.path.basename(grid['sspFileNameOriginal'])
        for name in ( 'alphaElements', 'referenceAbundances', 'referenceElements', 'referenceSource', 'referenceCitation' ):
            if name in grid['sspAlphaToIronMetadata']:
                dataset.attrs['stellar'+name[0].upper()+name[1:]] = grid['sspAlphaToIronMetadata'][name]

def outputSSP(grid,args):
    # Output the results of the Cloudy calculations for SSPs.
    # Write the line data to file.
    # Write to a temporary file which is then renamed, so that an interruption never leaves a corrupt output file.
    tableFile = h5py.File(args.workspace+args.outputFileName+".tmp","w")
    # Add useful metadata.
    tableFile.attrs['time'         ] = str(datetime.datetime.now())
    tableFile.attrs['gitRevision'  ] = grid['gitRevision'  ]
    tableFile.attrs['commandLine'  ] = grid['commandLine'  ]
    tableFile.attrs['cloudyVersion'] = grid['cloudyVersion']
    # If a fixed stellar spectrum metallicity was used, record the requested and (closest grid point) metallicities used for the
    # stellar spectrum. In this case the HII region gas metallicity still follows the metallicity of each grid point.
    if 'spectrumMetallicityIndex' in grid:
        tableFile.attrs['stellarSpectrumMetallicityRequested'] = args.stellarSpectrumMetallicity
        tableFile.attrs['stellarSpectrumMetallicity'         ] = 10.0**grid['logMetallicities'][grid['spectrumMetallicityIndex']]
    # Write parameter grid points and attributes.
    datasetAge             = tableFile.create_dataset('age'                       ,data=      grid['ages'                   ])
    datasetMetallicity     = tableFile.create_dataset('metallicity'               ,data=10.0**grid['logMetallicities'       ])
    datasetDensityHydrogen = tableFile.create_dataset('densityHydrogen'           ,data=10.0**grid['logHydrogenDensities'   ])
    datasetAge            .attrs['description'] = "Age of the stellar population."
    writeUnitsAttribute(datasetAge            , secondsPerGyr  , description="Gyr"              , quantity="Gyr"              )
    datasetMetallicity    .attrs['description'     ] = "Metallicity relative to Solar (see the metallicitySolar attribute, the Solar metallicity of the stellar population file), of both the stellar population and the gas."
    datasetMetallicity    .attrs['metallicitySolar'] = grid['metallicitySolar']
    datasetDensityHydrogen.attrs['description'     ] = "Hydrogen density."
    writeUnitsAttribute(datasetDensityHydrogen, mega           , description="cm\u00af\u00b3"   , quantity="cm\u00af\u00b3"   )
    if args.normalization == "ionizingLuminosity":
        datasetIonizationLuminosityHydrogen = tableFile.create_dataset('ionizingLuminosityHydrogen',data=10.0**grid['logHydrogenLuminosities'])
        datasetIonizationLuminosityHydrogen.attrs['description'] = "Hydrogen ionizing photon emission rate."
        writeUnitsAttribute(datasetIonizationLuminosityHydrogen, one     , description="photons s\u00af\u00b9"  , quantity="photons s\u00af\u00b9"  )
    elif args.normalization == "massStellar":
        datasetMassStellar = tableFile.create_dataset('massStellar',data=10.0**grid['logStellarMasses'])
        datasetMassStellar.attrs['description'] = "Zero-age stellar mass of the HII region."
        writeUnitsAttribute(datasetMassStellar, massSolar      , description="M\u2609"          , quantity="Msun"             )
    else:
        sys.exit("Expected `normalization` of `ionizingLuminosity` or `massStellar`")
    writeAlphaToIron(tableFile,grid,args)
    # Write index in the tables for each iterable.
    i = 0
    for iterable in grid['names']:
        tableFile[iterable].attrs['index'] = i
        i += 1
    # Write table of ionizing rates per unit mass of stars formed. When a fixed stellar spectrum metallicity is in use, every grid
    # point was run using the spectrum from that metallicity, so the ionizing photon rate per unit stellar mass is that of the
    # fixed spectrum metallicity for all metallicities (still varying with age). This is ordered as ([α/Fe], metallicity, age), and
    # so is read as (age, metallicity, [α/Fe]) by Galacticus. Without an [α/Fe] axis it is ordered as (metallicity, age), as before.
    ionizingLuminosityPerMass = grid['ionizingLuminosityPerMass']
    if 'spectrumMetallicityIndex' in grid:
        ionizingLuminosityPerMass = np.broadcast_to(ionizingLuminosityPerMass[:,[grid['spectrumMetallicityIndex']],:],ionizingLuminosityPerMass.shape)
    if not grid['hasAlphaToIronAxis']:
        ionizingLuminosityPerMass = ionizingLuminosityPerMass[0,:,:]
    datasetNormalization = tableFile.create_dataset('ionizingLuminosityHydrogenNormalized',data=ionizingLuminosityPerMass)
    datasetNormalization.attrs['description'] = "Hydrogen ionizing photon emission rate per unit mass of stars."
    writeUnitsAttribute(datasetNormalization  , 1.0/massSolar  , description="photons s\u00af\u00b9 M\u2609\u00af\u00b9", quantity="photons s\u00af\u00b9 Msun\u00af\u00b9")
    # Write line data. Note that the grids are transposed for output in order to match the ordering produced by the original
    # (Perl-based) version of this script.
    lineGroup = tableFile.create_group('lines')
    datasetStatus = lineGroup.create_dataset('status'     ,data=np.transpose(grid['lineData']['status'     ]))
    datasetModel  = lineGroup.create_dataset('modelNumber',data=np.transpose(grid            ['modelNumber']))
    datasetStatus.attrs['description'] = "Cloudy model status: 0 = success; 1 = disaster; 2 = non-zero exit status; 3 = missing output file; 4 = missing emission lines; 5 = missing or inconsistent continuum output; 6 = not yet run"
    datasetModel .attrs['description'] = "Cloudy model number"
    for lineLabel in lineList:
        lineName    = lineList[lineLabel]
        datasetLine = lineGroup.create_dataset(lineName,data=np.transpose(grid['lineData'][lineName]['luminosity']))
        # The source is normalized by its ionizing photon rate, `q(h)`, and the cloud placed at an absolute radius, so Cloudy
        # reports the total line luminosity---not the intensity per unit area of cloud that it reports for the AGN models,
        # which are normalized by an ionization parameter instead.
        datasetLine.attrs['description'] = "Luminosity of the line."
        writeUnitsAttribute(datasetLine       , joulesPerErg   , description="erg s\u00af\u00b9"             , quantity="erg s\u00af\u00b9"             )
        datasetLine.attrs['wavelength' ] = grid['lineData'][lineName]['wavelength']
    # Write continuum data.
    writeContinuum(tableFile,grid,joulesPerErg,"erg s\u00af\u00b9",isPerArea=False)
    tableFile.close()
    os.replace(args.workspace+args.outputFileName+".tmp",args.workspace+args.outputFileName)

def outputAGN(grid,args):
    # Output the results of the Cloudy calculations for AGN.
    # Write the line data to file.
    # Write to a temporary file which is then renamed, so that an interruption never leaves a corrupt output file.
    tableFile = h5py.File(args.workspace+args.outputFileName+".tmp","w")
    # Add useful metadata.
    tableFile.attrs['time'         ] = str(datetime.datetime.now())
    tableFile.attrs['gitRevision'  ] = grid['gitRevision'  ]
    tableFile.attrs['commandLine'  ] = grid['commandLine'  ]
    tableFile.attrs['cloudyVersion'] = grid['cloudyVersion']
    # Write parameter grid points and attributes.
    datasetSpectralIndex       = tableFile.create_dataset('spectralIndex'      ,data=      grid['spectralIndices'        ])
    datasetMetallicity         = tableFile.create_dataset('metallicity'        ,data=10.0**grid['logMetallicities'       ])
    datasetIonizationParameter = tableFile.create_dataset('ionizationParameter',data=10.0**grid['logIonizationParameters'])
    datasetDensityHydrogen     = tableFile.create_dataset('densityHydrogen'    ,data=10.0**grid['logHydrogenDensities'   ])
    datasetSpectralIndex      .attrs['description'] = "Spectral index at optical/UV wavelength population."
    datasetMetallicity        .attrs['description'] = "Metallicity (mass fraction of metals) of the gas, divided by that of the reference abundances of Gutkin, Charlot & Bruzual (2016), which is given by the `metallicitySolar` attribute."
    datasetIonizationParameter.attrs['description'] = "Ionization parameter."
    datasetDensityHydrogen    .attrs['description'] = "Hydrogen density."
    # Record the mass fraction of metals to which the metallicities are relative, so that Galacticus can match them to those of its gas.
    datasetMetallicity.attrs['metallicitySolar'] = hiiAbundances.metallicityMassFraction(abundancesReference)
    writeUnitsAttribute(datasetDensityHydrogen, mega, description="cm\u00af\u00b3", quantity="cm\u00af\u00b3")
    writeAlphaToIron(tableFile,grid,args)
    # Write index in the tables for each iterable.
    i = 0
    for iterable in grid['names']:
        tableFile[iterable].attrs['index'] = i
        i += 1
    # Write line data. Note that the grids are transposed for output in order to match the ordering produced by the original
    # (Perl-based) version of this script.
    lineGroup = tableFile.create_group('lines')
    datasetStatus = lineGroup.create_dataset('status'     ,data=np.transpose(grid['lineData']['status'     ]))
    datasetModel  = lineGroup.create_dataset('modelNumber',data=np.transpose(grid            ['modelNumber']))
    datasetStatus.attrs['description'] = "Cloudy model status: 0 = success; 1 = disaster; 2 = non-zero exit status; 3 = missing output file; 4 = missing emission lines; 5 = missing or inconsistent continuum output; 6 = not yet run"
    datasetModel .attrs['description'] = "Cloudy model number"
    for lineLabel in lineList:
        lineName    = lineList[lineLabel]
        datasetLine = lineGroup.create_dataset(lineName,data=np.transpose(grid['lineData'][lineName]['luminosity']))
        datasetLine.attrs['description'] = "Energy radiated by a unit area of cloud into 4 π sr."
        writeUnitsAttribute(datasetLine           , unitsIntensity , description="erg cm\u00af\u00b2 s\u00af\u00b9" , quantity="erg cm\u00af\u00b2 s\u00af\u00b9" )
        datasetLine.attrs['wavelength' ] = grid['lineData'][lineName]['wavelength']
    # Write continuum data.
    writeContinuum(tableFile,grid,unitsIntensity,"erg cm\u00af\u00b2 s\u00af\u00b9",isPerArea=True)
    tableFile.close()
    os.replace(args.workspace+args.outputFileName+".tmp",args.workspace+args.outputFileName)

# Determine the version of Cloudy in use by Galacticus.
with open('aux/dependencies.yml', 'r') as dependencyFile:
    dependencies = yaml.load(dependencyFile, Loader=yaml.BaseLoader)
    
# Parse command line arguments.
parser = argparse.ArgumentParser(prog='analysesPlotcreateEmissionLinesTable.py',description='Generate tables of Cloudy models for use in emission line calculations.')
parser.add_argument('--outputFileName'                                      ,action='store'                            ,help='the file to which the table should be output'                                                                         )
parser.add_argument('--sspFileName'                                         ,action='store'                            ,help='the SSP file for which to compute emission line luminosities. If the file is tabulated in [α/Fe] (format 2, as made by `scripts/ssps/mergeAlphaToIronSSPs.py`) the table gains an [α/Fe] axis: the models at each [α/Fe] use the spectra at that [α/Fe], and gas with its α elements shifted by that [α/Fe] at fixed total metallicity. This multiplies the number of models by the number of [α/Fe] values.')
parser.add_argument('--alphaToIron'                                         ,action='store'      ,type=restricted_float_list,help='a comma-separated list of [α/Fe] values (in dex) to tabulate. For SSP models, these select a subset of those tabulated in the SSP file (by default all are used). For AGN models, these define an [α/Fe] axis (by default there is none). Along this axis the α elements of the gas are shifted relative to the other metals at fixed total metallicity, relative to the pattern of Gutkin, Charlot & Bruzual (2016). The number of models is multiplied by the number of values.')
parser.add_argument('--agnModel'                                            ,action='store'                            ,help='the AGN model for which to compute emission line luminosities'                                                        )
parser.add_argument('--workspace'            ,default='cloudyTable/'        ,action='store'                            ,help='the path in which temporary files should be created'                                                                  )
parser.add_argument('--reprocess'                                           ,action='store_true'                       ,help='reprocess models that failed to be read previously'                                                                   )
parser.add_argument('--rerun'                                               ,action='store_true'                       ,help='rerun models that previously failed'                                                                                  )
parser.add_argument('--generateOnly'                                        ,action='store_true'                       ,help='only generate model input files, do not run them'                                                                     )
parser.add_argument('--overview'                                            ,action='store_true'                       ,help='include the Cloudy overview in the output'                                                                            )
parser.add_argument('--noClean'                                             ,action='store_true'                       ,help='do not clean up temporary files'                                                                                      )
parser.add_argument('--noGrains'                                            ,action='store_true'                       ,help='do not include dust grains in the models'                                                                             )
parser.add_argument('--normalization'        ,default='ionizingLuminosity'  ,action='store'                            ,help='specify how the spectrum is to be normalized (`ionizingLuminosity` or `massStellar`)'                                 )
parser.add_argument('--factorMorphology'     ,default='1.0'                 ,action='store'      ,type=restricted_float,help='set the morphology factor (f=R_{in}/R_{Strömgren}; https://ui.adsabs.harvard.edu/abs/2016A%%26A...594A..37M)'         )
parser.add_argument('--metallicitySupersample',default='2'                  ,action='store'      ,type=restricted_int  ,help='the factor by which to supersample stellar metallicities)'                                                            )
parser.add_argument('--ageSubsample'          ,default='1'                  ,action='store'      ,type=restricted_int  ,help='the factor by which to subsample stellar ages)'                                                                       )
parser.add_argument('--metallicitySolarSSP' ,default=None                  ,action='store'      ,type=restricted_float,help='the Solar metallicity to which the metallicities of the SSP file are referred, used to give the gas of the HII regions the same absolute metallicity as the stars. Used only if the `metallicities` dataset of the SSP file has no `metallicitySolar` attribute; if neither is given, the Solar metallicity of Galacticus (0.0188) is assumed. Files made by `convertBPASSv2.2.1SSPsToGalacticus.py` and `convertBPASSv2.3SSPsToGalacticus.py` (and those merged from them by `mergeAlphaToIronSSPs.py`) need 0.02. Applies to SSP models only.')
parser.add_argument('--stellarSpectrumMetallicity',default=None            ,action='store'      ,type=restricted_float,help='if set (as a metallicity, Z/Z☉, linear and relative to Solar), use the stellar spectrum from the closest grid point to this metallicity for all Cloudy models (as a function of age), while the HII region gas metallicity still follows the metallicity of each grid point. Applies to SSP models only.')
#  Dust-to-metals ratio. Defaults to 0.401 corresponding to the dust-to-metals ratio for the reference model of Gutkin, Charlot &
#  Bruzual (2016; https://ui.adsabs.harvard.edu/abs/2016MNRAS.462.1757G; table 1). This differs slightly from their stated value,
#  but agrees with our internal calculation of this value from their data.'
parser.add_argument('--dustToMetalsRatio'    ,default='0.401'               ,action='store'      ,type=restricted_float,help='set the dust-to-metals ratio (ξ; https://ui.adsabs.harvard.edu/abs/2016MNRAS.462.1757G).'                             )
parser.add_argument('--abundanceAdjust'      ,default=[]                    ,action='append'                           ,help='specify an adjustment to the abundance of an element, e.g. `S:0.2` would increase the abundance of sulfur by 0.2 dex.')
parser.add_argument('--abundanceAdjustAlpha' ,default=0.0                   ,action='store'      ,type=restricted_float,help='specify a shift (in dex) to apply to the abundances of all α-elements (O, Ne, Mg, Si, S, Ar, Ca, Ti), e.g. `0.2` would increase all α-element abundances by 0.2 dex. As for `--abundanceAdjust`, the total metallicity is held fixed, so this changes the α/Fe-like abundance pattern.')
parser.add_argument('--stopOuterRadius'                                     ,action='store_true'                       ,help='set Cloudy to stop at the cloud outer radius'                                                                         )
parser.add_argument('--stopElectronFraction' ,default='0.01'                ,action='store'      ,type=restricted_float,help='set the elctron fraction at which to stop the Cloudy models'                                                          )
parser.add_argument('--stopLymanOpticalDepth',default='10.0'                ,action='store'      ,type=restricted_float,help='set the Lyman optical depth at which to stop the Cloudy models'                                                       )
parser.add_argument('--ageMaximum'           ,default='1.0e30'              ,action='store'      ,type=restricted_float,help='set the maximum age of stellar populations for which to compute models'                                               )
parser.add_argument('--iterationsMaximum'    ,default='0'                   ,action='store'      ,type=restricted_int  ,help='set the maximum number of iterations in Cloudy (0 to iterate to convergence)'                                         )
parser.add_argument('--cloudyVersion'        ,default=dependencies['cloudy'],action='store'                            ,help='the version of Cloudy to use'                                                                                         )
parser.add_argument('--suffixGitHubPages'                                   ,action='store'                            ,help='update GitHub pages content using this suffix'                                                                        )
parser.add_argument('--skipGitHubPages'                                     ,action='store_true'                       ,help='skip updating the results in the datasets repo GitHub pages (e.g. if you lack access to that repo)'                   )
parser.add_argument('--model'                                               ,action='store'      ,type=restricted_int  ,help='run only the given model number'                                                                                      )
parser.add_argument('--partition'                                           ,action='store'                            ,help='the partition to which to submit jobs'                                                                                )
parser.add_argument('--nice'                                                ,action='store'      ,type=restricted_int  ,help='lower the SLURM priority of the Cloudy jobs by this (non-negative) amount, so that a large grid yields to other users\' jobs')
parser.add_argument('--jobMaximum'                                          ,action='store'      ,type=restricted_int  ,help='the maximum number of active jobs to allow'                                                                           )
parser.add_argument('--waitOnSubmit'                                        ,action='store'      ,type=restricted_int  ,help='the time (in seconds) to wait after submitting each job'                                                              )
parser.add_argument('--walltime'             ,default='0:15:00'             ,action='store'                            ,help='the wall time limit for each Cloudy job; models that exceed it are recorded as missing output (status 3) and can be rerun with `--rerun` and a longer limit')
parser.add_argument('--checkpointInterval'   ,default='5000'                ,action='store'      ,type=int             ,help='write the results so far after every this many models are parsed, so that an interrupted run can be resumed with `--rerun` (0 to disable)')
parser.add_argument('--waitOnActive'                                        ,action='store'      ,type=restricted_int  ,help='the time (in seconds) to wait after polling active jobs'                                                              )
args = parser.parse_args()

# Validate options.
if args.outputFileName is None:
    sys.exit("An output file name must be specified via the `--outputFileName` option")
if args.sspFileName is not None and args.agnModel is not None:
    sys.exit("Can not specify both  `--sspFileName` and `--agnModel`")
if args.metallicitySolarSSP is not None and args.sspFileName is None:
    sys.exit("`--metallicitySolarSSP` can only be used with SSP models (i.e. with `--sspFileName`)")
if args.metallicitySolarSSP is not None and args.metallicitySolarSSP <= 0.0:
    sys.exit("`--metallicitySolarSSP` must be a positive metallicity (an absolute mass fraction)")
if args.stellarSpectrumMetallicity is not None and args.sspFileName is None:
    sys.exit("`--stellarSpectrumMetallicity` can only be used with SSP models (i.e. with `--sspFileName`)")
if args.stellarSpectrumMetallicity is not None and args.stellarSpectrumMetallicity <= 0.0:
    sys.exit("`--stellarSpectrumMetallicity` must be a positive metallicity (Z/Z☉, linear and relative to Solar)")
if args.sspFileName is not None:
    print("Computing emission line luminosities for stellar populations using file:\n\t"+args.sspFileName)
    establishGrid = establishGridSSP
    generateJob   = generateJobSSP
    reprocess     = reprocessSSP
    validate      = validateSSP
    output        = outputSSP
elif args.agnModel is not None:
    print("Computing emission line luminosities for AGN using model:\n\t"               +args.agnModel   )
    establishGrid = establishGridAGN
    generateJob   = generateJobAGN
    reprocess     = reprocessAGN 
    validate      = validateAGN
    output        = outputAGN
else:
    sys.exit("Specify either `--sspFileName` or `--agnModel`")

# Move any existing output file to a backup. This avoids attempting to overwrite HDF5 datasets with arrays of different size.
if not args.generateOnly and not args.reprocess and not args.rerun:
    if os.path.isfile(args.workspace+args.outputFileName):
        print("Moving old output file to `"+args.outputFileName+".bak`")
        os.rename(args.workspace+args.outputFileName,args.workspace+args.outputFileName+".bak")

# Create workspace.
if not args.workspace.endswith(os.sep):
    args.workspace += os.sep
os.makedirs(args.workspace, exist_ok=True)

# Initalize Cloudy.
options = {"version": args.cloudyVersion}
(cloudyPath, cloudyVersion) = cloudy.initialize(options)

# Set physical constants.
plancksConstant               = 6.6260700400000e-34 # J s
speedOfLight                  = 2.9979245800000e+08 # m s¯¹
coefficientRecombinationCaseB = 2.6000000000000e-13 # cm³ s⁻¹
electronVolt                  = 1.6021766340000e-19 # J
rydbergEnergy                 = 1.3605693122994e+01 # eV
micron                        = 1.0000000000000e-06 # μm
angstroms                     = 1.0000000000000e-10 # m
luminositySolar               = 3.8390000000000e+26 # W
wavelengthLymanContinuum      = 9.1176000000000e+02 # Å
wavelengthRydberg             = 9.1126705050000e+02 # Å; 1/R_∞, as used by Cloudy to convert energy in Rydbergs to wavelength
wavelengthContinuumMaximum    = 3.0000000000000e+04 # Å; longest wavelength at which the nebular continuum is tabulated
energyFineContinuumMinimum    = 1.0000000000000e-04 # Ryd; lowest energy at which absorption in lines is measured from Cloudy's fine continuum
massSolar                     = 1.9900000000000e+30 # M☉
one                           = 1.0000000000000e+00
hecto                         = 1.0000000000000e+02
mega                          = 1.0000000000000e+06
joulesPerErg                  = 1.0000000000000e-07
secondsPerGyr                 = 3.1557600000000e+16
unitsIntensity                = joulesPerErg*hecto**2

# Specify abundances and depletion model. This is based upon the work by Gutkin, Charlot & Bruzual (2016;
# https://ui.adsabs.harvard.edu/abs/2016MNRAS.462.1757G). Augment these with names and atomic masses, read from Galacticus' atomic
# data file.
abundancesReference = hiiAbundances.abundancesReferenceGutkin2016()
hiiAbundances.addAtomicData(abundancesReference,os.environ['GALACTICUS_DATA_PATH']+"/static/abundances/Atomic_Data.xml")

# Galacticus reads the metallicities of stellar population files, and the metallicity axis of tables made from them, as relative
# to its own Solar metallicity (`metallicitySolar` in `source/numerical/constants/astronomical.F90`). Most stellar population
# files are tabulated relative to that value, but some are not (e.g. those of BPASS v2.2.1 and v2.3, which use 0.02; see
# `establishGridSSP()`). The reference abundance pattern has a different metallicity again (0.01508), so, for SSP models, the
# gas metallicity relative to that pattern is scaled such that the gas has the same absolute metallicity as the stars.
metallicitySolarGalacticus     = 0.0188
metallicityReferenceAbundances = hiiAbundances.metallicityMassFraction(abundancesReference)
        
# Define the list of lines to extract. The following dictionary contains keys which match the line names in the Cloudy emission
# lines output file, and values which are our internal names for these lines.
lineList = {
    # Cloudy uses in-air wavelengths are used for the line labels. Vacuum wavelengths will be obtained from the output files.
    "H  1                6562.80A": "balmerAlpha6565"  ,
    "H  1                4861.32A": "balmerBeta4863"   ,
    "H  1                4340.46A": "balmerGamma4342"  ,
    "H  1                4101.73A": "balmerDelta4103"  ,
    "H  1                1.87510m": "paschenAlpha18756",
    "H  1                1.28181m": "paschenBeta12822" ,
    "O  2                3726.03A": "oxygenII3727"     ,
    "O  2                3728.81A": "oxygenII3730"     ,
    "O  3                4958.91A": "oxygenIII4960"    ,
    "O  3                5006.84A": "oxygenIII5008"    ,
    "O  3                4931.23A": "oxygenIII4933"    ,
    "N  2                6583.45A": "nitrogenII6585"   ,
    "N  2                6548.05A": "nitrogenII6550"   ,
    "S  2                6730.82A": "sulfurII6733"     ,
    "S  2                6716.44A": "sulfurII6718"     ,
    "S  3                9068.62A": "sulfurIII9071"    ,
    "S  3                9530.62A": "sulfurIII9533"
}

# Build a shortened label list that is used for reading the short Cloudy outputs.
lineListShortened = {}
for lineLabel in lineList:
    lineLabelShortened = re.sub(r'                ',' ',lineLabel)
    lineListShortened[lineLabelShortened] = lineList[lineLabel]

# Write a line list file - this controls which lines Cloudy will output.
lineListFile = open(args.workspace+"lineList.txt","w")
for lineLabel in lineList:
    lineListFile.write(f'{lineLabel}\n')
lineListFile.close()

# Write a line list file for the total grain heating, which gives the luminosity emitted by grains.
lineListGrainFile = open(args.workspace+"lineListGrain.txt","w")
lineListGrainFile.write("GraT 0\n")
lineListGrainFile.close()

# Establish the model grid.
grid = {}
grid['type'] = "SSP" if args.sspFileName is not None else "AGN"
establishGrid(grid,args)

# Find the current git revision hash.
repo                = Repo(os.environ['GALACTICUS_EXEC_PATH'])
lastRevision        = repo.head.object.hexsha
grid['gitRevision'] = lastRevision

# Add the command line arguments for possible output.
grid['commandLine'] = " ".join(sys.argv)

# Store Cloudy version.
grid['cloudyVersion'] = cloudyVersion

# Initialize the line luminosity tables.
dimensions       = list(map(lambda x: grid[x].size,grid['iterables']))
grid['lineData'] = {}
for lineName in lineList.keys():
    grid['lineData'][lineList[lineName]] = {"luminosity": np.zeros(dimensions)}
grid['lineData']['status'] = np.zeros(dimensions,dtype=int)

# Iterate over all iterables to build an array of jobs.
grid['counter'    ] = [0]*len(grid['iterables'])
grid['modelNumber'] = np.zeros(dimensions,dtype=int)
jobNumber = -1
jobCount  =  1
for i in range(len(grid['counter'])):
    jobCount *= len(grid[grid['iterables'][i]])

if args.reprocess:
    # Reprocess output files. This can be useful if some previous processing of Cloudy output files failed (we often have tens of
    # thousands of these so some intermittment failures can occur).
    reprocess(grid,args)
else:
    while True:
        jobNumber += 1
        indices    = ()
        for i in range(len(grid['iterables'])):
            indices = indices+(grid['counter'][i],)
        grid['modelNumber'][indices] = jobNumber
        if args.model is None or args.model == jobNumber:
            if jobNumber % 100 == 0 or args.model is not None:
                print("Generating model "+str(jobNumber)+" of "+str(jobCount))
            generateJob(grid,args)
        for i in range(len(grid['counter'])):
            grid['counter'][i] += 1
            if grid['counter'][i] == dimensions[i]:
                grid['counter'][i] = 0
            else:
                break
        if all(x == 0 for x in grid['counter']):
            break
    # Exit here if we are to only generate models.
    if args.generateOnly:
        sys.exit()
    # Mark all models to be run as "not yet run" (status 6). Their status is set when their output is parsed, so a checkpoint
    # written part way through records which models remain to be run.
    for job in grid.get('jobs',[]):
        grid['lineData']['status'][job['indices']] = 6
    # Get a job manager to allow us to submit and monitor jobs.
    manager = queueManager.factory(args)
    # Launch all jobs.
    if 'jobs' in grid:
        manager.submitJobs(grid['jobs'])
    
# Validate results. Validation of the physics uses the models at [α/Fe] closest to zero only, but the status (and energy
# conservation) of all models is checked.
if grid['hasAlphaToIronAxis']:
    validateAlphaToIron(grid,args)
validate(sliceAlphaToIron(grid),args)
validateStatus(grid)

# Output results.
output(grid,args)

