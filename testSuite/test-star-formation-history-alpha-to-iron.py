#!/usr/bin/env python3
import os
import subprocess
import sys
import h5py
import numpy as np

# Test tracking of [α/Fe] in star formation histories, and its use in computing SEDs from them. Synthetic stellar population
# spectra files with an [α/Fe] axis (format 2) are made from the Bruzual & Charlot (2003) spectra, by merging copies of them
# scaled by a factor which depends only on [α/Fe]. A lightcone model, which tracks O, Mg, and Fe with non-instantaneous recycling,
# is then run:
#   * "flat"           : with spectra which are the same at every [α/Fe], not tracking [α/Fe];
#   * "flatTracked"    : with the same spectra, tracking [α/Fe];
#   * "synthetic"      : with spectra scaled by 1+2[α/Fe], tracking [α/Fe].
# Tracking [α/Fe] must not change the masses in the star formation histories, and with spectra which do not depend on [α/Fe] it
# must not change the SEDs. With the scaled spectra, each bin of the history contributes its spectrum at [α/Fe]=0 times
# 1+2⟨[α/Fe]⟩ (with the mean clamped to the tabulated range), so the ratio of the SED of each galaxy to that of the "flatTracked"
# model must lie between the smallest and largest such factor among the bins of its history. Finally the galaxies of the
# "synthetic" model are postprocessed, rebuilding their star formation histories (including the sums of mass times [α/Fe]) from
# the output, and the SEDs must be reproduced.
# Andrew Benson, Claude (16-December-2026)

outputPath     = "outputs/test-star-formation-history-alpha-to-iron"
alphaToIron    = [ -0.2, 0.0, 0.3 ]
scale          = 2.0
spectraSource  = os.environ["GALACTICUS_DATA_PATH"]+"/static/stellarPopulations/SSP_Spectra_BC2003_lowResolution_imfSalpeter.hdf5"

def makeSpectra(label,slope):
    # Make a format 2 spectra file by merging copies of the source spectra scaled by 1+slope×[α/Fe]. Returns true on success.
    inputs = []
    for alpha in alphaToIron:
        fileName = outputPath+"/spectra_"+label+"_"+str(alpha)+".hdf5"
        with h5py.File(spectraSource,"r") as source, h5py.File(fileName,"w") as destination:
            for name in source:
                source.copy(name,destination)
            for name, value in source.attrs.items():
                destination.attrs[name] = value
            destination["spectra"][...] = source["spectra"][:]*(1.0+slope*alpha)
        inputs += [ "--input", str(alpha), fileName ]
    status = subprocess.run([sys.executable,"../scripts/ssps/mergeAlphaToIronSSPs.py",outputPath+"/spectra_"+label+".hdf5"]+inputs,stdout=subprocess.DEVNULL)
    if status.returncode != 0:
        print("FAILED: construction of the "+label+" spectra file")
        return False
    return True

def runModel(label,parameterFile,changes):
    # Run a model with the given changes, and check for completion and for errors. Returns true on success.
    print("Running model ("+label+")...")
    changesFileName = outputPath+"/"+label+"Changes.xml"
    with open(changesFileName,"w") as changesFile:
        changesFile.write("<changes>\n"+changes+"</changes>\n")
    logFileName = outputPath+"/"+label+".log"
    with open(logFileName,"w") as log:
        status = subprocess.run("cd ..; ./Galacticus.exe testSuite/parameters/"+parameterFile+" testSuite/"+changesFileName,stdout=log,stderr=log,shell=True)
    print("...done ("+str(status)+")")
    if status.returncode != 0:
        print("FAILED: model run ("+label+"):")
        subprocess.run("cat "+logFileName,shell=True)
        return False
    status = subprocess.run("grep -q -i -e fatal -e aborted -e \"Galacticus experienced an error in the GSL library\" "+logFileName,shell=True)
    if status.returncode == 0:
        print("FAILED: model run ("+label+") (errors):")
        subprocess.run("cat "+logFileName,shell=True)
        return False
    print("SUCCESS: model run ("+label+")")
    return True

def histories(dataset):
    # Read star formation histories, each stored as one array (over times) per metallicity bin, into a list of 2D arrays (empty for
    # galaxies with no history).
    return [ np.stack(list(history)) if history.size > 0 else np.zeros((0,0)) for history in dataset[:] ]

def changesModel(label,spectra,track):
    # Construct the changes for a model.
    changes  = '  <change type="replace" path="stellarPopulationSpectra"><stellarPopulationSpectra value="file"><fileName value="testSuite/'+outputPath+'/spectra_'+spectra+'.hdf5"/></stellarPopulationSpectra></change>\n'
    changes += '  <change type="replace" path="stellarPopulationProperties"><stellarPopulationProperties value="noninstantaneous"><countHistoryTimes value="100"/></stellarPopulationProperties></change>\n'
    if track:
        changes += '  <change type="append" path="starFormationHistory"><trackAlphaToIron value="true"/></change>\n'
    if label is not None:
        changes += '  <change type="update" path="outputFileName" value="testSuite/'+outputPath+'/model'+label+'.hdf5"/>\n'
    return changes

subprocess.run("mkdir -p "+outputPath,shell=True)
if not ( makeSpectra("flat",0.0) and makeSpectra("synthetic",scale) ):
    sys.exit(0)
for label, spectra, track in ( ( "Flat", "flat", False ), ( "FlatTracked", "flat", True ), ( "Synthetic", "synthetic", True ) ):
    if not runModel(label,"test-star-formation-history-alpha-to-iron.xml",changesModel(label,spectra,track)):
        sys.exit(0)

models = { label: h5py.File(outputPath+"/model"+label+".hdf5","r") for label in ( "Flat", "FlatTracked", "Synthetic" ) }
nodes  = { label: model["Lightcone/Output1/nodeData"] for label, model in models.items() }
for label in ( "Flat", "FlatTracked", "Synthetic" ):
    if not np.array_equal(nodes[label]["nodeIndex"][:],nodes["Flat"]["nodeIndex"][:]):
        print("FAILED: the galaxies of the "+label+" model differ from those of the Flat model")
        sys.exit(0)

for component in ( "disk", "spheroid" ):
    nameMass  = component+"StarFormationHistoryMass"
    nameAlpha = component+"StarFormationHistoryMassAlphaToIron"
    nameSED   = component+"StellarSED:identity"
    # The sums of mass times [α/Fe] must be output if, and only if, they are tracked.
    if nameAlpha in nodes["Flat"]:
        print("FAILED: "+component+": sums of mass times [α/Fe] were output, but are not tracked")
    if nameAlpha not in nodes["FlatTracked"] or nameAlpha not in nodes["Synthetic"]:
        print("FAILED: "+component+": sums of mass times [α/Fe] were not output, but are tracked")
        continue
    # Tracking must not change the masses formed.
    massesFlat     = histories(nodes["Flat"       ][nameMass])
    massesTracked  = histories(nodes["FlatTracked"][nameMass])
    massesSynthetic= histories(nodes["Synthetic"  ][nameMass])
    differenceMaximum = 0.0
    for i in range(len(massesFlat)):
        if massesFlat[i].size > 0:
            scaleMass         = max(np.max(np.abs(massesFlat[i])),np.finfo(float).tiny)
            differenceMaximum = max(differenceMaximum,np.max(np.abs(massesTracked[i]-massesFlat[i]))/scaleMass,np.max(np.abs(massesSynthetic[i]-massesFlat[i]))/scaleMass)
    if differenceMaximum < 1.0e-6:
        print("SUCCESS: "+component+": tracking [α/Fe] does not change the star formation history (maximum relative difference "+str(differenceMaximum)+")")
    else:
        print("FAILED: "+component+": tracking [α/Fe] changes the star formation history (maximum relative difference "+str(differenceMaximum)+")")
    # With spectra independent of [α/Fe], tracking must not change the SEDs.
    sedFlat    = nodes["Flat"       ][nameSED][:]
    sedTracked = nodes["FlatTracked"][nameSED][:]
    if np.allclose(sedTracked,sedFlat,rtol=1.0e-6,atol=0.0):
        print("SUCCESS: "+component+": with spectra independent of [α/Fe], tracking [α/Fe] does not change the SED")
    else:
        print("FAILED: "+component+": with spectra independent of [α/Fe], tracking [α/Fe] changes the SED (maximum relative difference "+str(np.max(np.abs(sedTracked-sedFlat)/np.maximum(np.abs(sedFlat),np.finfo(float).tiny)))+")")
    # Mean [α/Fe] of each bin must be within the limits, and must vary.
    alphaSynthetic  = histories(nodes["Synthetic"][nameAlpha])
    meansAll        = []
    countViolations = 0
    countGalaxies   = 0
    sedSynthetic    = nodes["Synthetic"][nameSED][:]
    for i in range(len(massesSynthetic)):
        if massesSynthetic[i].size == 0:
            continue
        masses = massesSynthetic[i]
        sums   = alphaSynthetic [i]
        if sums.shape != masses.shape:
            print("FAILED: "+component+": sums of mass times [α/Fe] have shape "+str(sums.shape)+" but masses have shape "+str(masses.shape))
            sys.exit(0)
        selection = masses > 0.0
        if not np.any(selection):
            continue
        means = sums[selection]/masses[selection]
        meansAll.extend(means.tolist())
        # Factors by which each bin's light is scaled.
        factors   = 1.0+scale*np.clip(means,alphaToIron[0],alphaToIron[-1])
        positive  = sedTracked[i] > 0.0
        if not np.any(positive):
            continue
        countGalaxies += 1
        ratio = sedSynthetic[i][positive]/sedTracked[i][positive]
        if np.any(ratio < np.min(factors)*(1.0-1.0e-6)) or np.any(ratio > np.max(factors)*(1.0+1.0e-6)):
            countViolations += 1
    meansAll = np.array(meansAll)
    if meansAll.size == 0:
        print("FAILED: "+component+": no star formation history bins with mass were found")
        continue
    if np.all(np.abs(meansAll) <= 1.0) and np.ptp(meansAll) > 0.0:
        print("SUCCESS: "+component+": mean [α/Fe] of star formation history bins are within the limits, and vary (range "+str(np.min(meansAll))+" to "+str(np.max(meansAll))+")")
    else:
        print("FAILED: "+component+": mean [α/Fe] of star formation history bins are outside of the limits, or do not vary (range "+str(np.min(meansAll))+" to "+str(np.max(meansAll))+")")
    if countGalaxies > 0 and countViolations == 0:
        print("SUCCESS: "+component+": the SED of each of "+str(countGalaxies)+" galaxies is consistent with the [α/Fe] of its star formation history")
    else:
        print("FAILED: "+component+": the SEDs of "+str(countViolations)+" of "+str(countGalaxies)+" galaxies are inconsistent with the [α/Fe] of their star formation histories")

# The run with spectra tabulated in [α/Fe] must report the numbers of evaluations beyond the tabulated range.
metaData = models["Synthetic"]["metaData"]
if all(name in metaData.attrs for name in ( "alphaToIronEvaluationCount", "alphaToIronMassEvaluated", "alphaToIronMassBelowRange", "alphaToIronMassAboveRange" )):
    print("SUCCESS: statistics of [α/Fe] evaluations were output")
else:
    print("FAILED: statistics of [α/Fe] evaluations were not output")

# Postprocess the synthetic model, and check that the SEDs are reproduced.
if runModel("postprocess","test-star-formation-history-alpha-to-iron-postprocess.xml",changesModel(None,"synthetic",False)):
    nodesPostprocessed = h5py.File(outputPath+"/postprocessed.hdf5","r")["Lightcone/Output1/nodeData"]
    indices            = nodesPostprocessed['nodeIndexPostprocessSource'][:]
    for component in ( "disk", "spheroid" ):
        name                = component+"StellarSED:identity"
        valuesOriginal      = nodes["Synthetic"][name][:][indices]
        valuesPostprocessed = nodesPostprocessed  [name][:]
        if valuesOriginal.shape == valuesPostprocessed.shape and np.allclose(valuesPostprocessed,valuesOriginal,rtol=1.0e-10,atol=0.0):
            print("SUCCESS: "+component+": postprocessed SEDs agree with the original model")
        else:
            print("FAILED: "+component+": postprocessed SEDs differ from the original model")

sys.exit(0)
