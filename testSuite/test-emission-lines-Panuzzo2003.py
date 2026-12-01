#!/usr/bin/env python3
import subprocess
import sys
import xml.etree.ElementTree as ET
import h5py
import numpy as np
from scipy.interpolate import RegularGridInterpolator

# Check the emission line luminosities of the Panuzzo et al. (2003) HII region model
# (`nodePropertyExtractorLuminosityEmissionLinePanuzzo2003`) against an independent evaluation of its table.
#
# For each disk, the HII region properties - gas metallicity, hydrogen density of the clouds, Lyman continuum photon rate per HII
# region and the He/H and O/He ionizing photon ratios - are computed from the model's output as the class documents them, and
# the tabulated line luminosity per HII region is interpolated at them (linearly in the logarithms of all quantities, with values
# outside the table held at its edges). The photon rate per region and the density are truncated at both ends of the table, and a
# photon rate truncated at either end is compensated for by scaling the luminosity in proportion. Multiplied by the number of HII
# regions, this must match the luminosity the model reports for each of the two [SII] lines, whose ratio depends strongly on
# density.
#
# Before this test was added the truncation at the upper end of the table selected values *below* the maximum, so that every
# region was given the maximum density (300 cm⁻³, versus the ~10 cm⁻³ of these disks), and every in-range photon rate was replaced
# by the maximum one with a compensating factor.
# Andrew Benson, Claude (30-November-2026)

# Constants as in Galacticus (GSL values, and source/numerical/constants/).
massSolar              = 1.98892e30         # kg.
parsec                 = 3.08567758135e16   # m.
megaParsec             = 1.0e6*parsec       # m.
atomicMassUnit         = 1.660538782e-27    # kg.
atomicMassHydrogen     = 1.0078250322       # amu.
hydrogenByMassSolar    = 0.7070
metallicitySolar       = 0.0188
plancksConstant        = 6.62606896e-34     # J s.
offsetAB               = 48.57
luminosityZeroPointAB  = 10.0**(-offsetAB/2.5)*4.0*np.pi*(10.0*parsec*100.0)**2*1.0e-7 # W/Hz.
# Parameters of the HII region model, as in source/nodes/property_extractor/luminosity_emission_line/Panuzzo2003.F90.
massMinimum            = 1.0e-06
radiusMinimum          = 1.0e-06
rateStarFormationMin   = 1.0e-06
luminosityIonizingMin  = 1.0e-20
massHIIRegion          = 7.5e+03            # M☉.
massGMC                = 3.7e+07            # M☉.
lifetimeHIIRegion      = 1.0e-03            # Gyr.
efficiencyHIIRegion    = 1.0e-02
densitySurfaceCritical = 8.5e+13            # M☉ Mpc⁻².
toleranceRelative      = 1.0e-6

subprocess.run("mkdir -p outputs",shell=True)

# Run the model.
log    = open("outputs/test-emission-lines-Panuzzo2003.log","w")
status = subprocess.run("cd ..; ./Galacticus.exe testSuite/parameters/emissionLinesPanuzzo2003.xml",stdout=log,stderr=log,shell=True)
log.close()
if status.returncode != 0 or subprocess.run("grep -q -i -e fatal -e aborted outputs/test-emission-lines-Panuzzo2003.log",shell=True).returncode == 0:
    print("FAILED: model run:")
    subprocess.run("cat outputs/test-emission-lines-Panuzzo2003.log",shell=True)
    sys.exit(0)
print("SUCCESS: model run")

# Read the table of line luminosities per HII region. Its datasets are indexed by (metallicity, density, H-ionizing photon rate,
# He/H, O/He).
dataPath = subprocess.run("echo $GALACTICUS_DATA_PATH",shell=True,capture_output=True,text=True).stdout.strip()
table    = h5py.File(dataPath+"/static/hiiRegions/emissionLinesPanuzzo2003.hdf5","r")
axes     = [np.log10(table[name][:]) for name in ("metallicity","densityHydrogen","ionizingFluxHydrogen","ionizingFluxHeliumToHydrogen","ionizingFluxOxygenToHelium")]
lineNames = ("sulfurII6718","sulfurII6733")
interpolators = {name: RegularGridInterpolator(axes,np.log10(table["lines/"+name][:]),method="linear") for name in lineNames}

# Find the ranges of the ionizing continuum filters (their first and last tabulated wavelengths).
def filterExtent(name):
    data = [float(datum.text.split()[0]) for datum in ET.parse(dataPath+"/static/filters/"+name+".xml").getroot().iter("datum")]
    return data[0], data[-1]
factorPhotons = {name: luminosityZeroPointAB/plancksConstant*np.log(filterExtent(name)[1]/filterExtent(name)[0]) for name in ("Lyc","HeliumContinuum","OxygenContinuum")}

# Read the model.
model = h5py.File("outputs/emissionLinesPanuzzo2003.hdf5","r")
nodes = model["Outputs/Output1/nodeData"]
def get(name):
    return nodes[name][:]
massGas    = get("diskMassGas"                    )
massMetals = get("diskAbundancesGasMetals"        )
radius     = get("diskRadius"                     )
rateSFR    = get("diskStarFormationRate"          )
photons    = {name: get(f"diskLuminositiesStellar:{name}:rest:z0.0000")*factorPhotons[name] for name in factorPhotons}
luminosity = {name: get(f"luminosityEmissionLine:{name}") for name in lineNames}

# Select disks which are physical in the model's sense, and which are alone: the model reports the sum over disk and spheroid, so
# discard any galaxy whose spheroid is physical too.
def isPhysical(prefix):
    return (
        (get(prefix+"MassGas"             ) > massMinimum         )
        &
        (get(prefix+"Radius"              ) > radiusMinimum       )
        &
        (get(prefix+"StarFormationRate"   ) > rateStarFormationMin)
        &
        (get(prefix+"LuminositiesStellar:Lyc:rest:z0.0000") > luminosityIonizingMin)
    )
select = isPhysical("disk") & ~isPhysical("spheroid")
if np.count_nonzero(select) < 5:
    print(f"FAILED: only {np.count_nonzero(select)} disks with HII regions (and no star-forming spheroid) found")
    sys.exit(0)

# Compute the properties of the HII regions.
massGas    = massGas   [select]
radius     = radius    [select]
rateSFR    = rateSFR   [select]
massMetals = massMetals[select]
photons    = {name: value[select] for name, value in photons.items()}
metallicity                 = np.log10(massMetals/massGas/metallicitySolar)
densitySurfaceGas           = massGas/2.0/np.pi/radius**2
massClouds                  = massGMC*densitySurfaceGas/densitySurfaceCritical
densitySurfaceClouds        = np.maximum(densitySurfaceCritical,densitySurfaceGas)
densityHydrogen             = np.log10(0.75*np.sqrt(np.pi)/np.sqrt(massClouds)*densitySurfaceClouds**1.5/megaParsec**3*1.0e-6*hydrogenByMassSolar*massSolar/atomicMassUnit/atomicMassHydrogen)
countHIIRegion              = rateSFR*lifetimeHIIRegion/massHIIRegion/efficiencyHIIRegion
ratioHeliumToHydrogen       = np.log10(np.maximum(photons["HeliumContinuum"],luminosityIonizingMin)/photons["Lyc"])
ratioOxygenToHelium         = np.log10(np.maximum(photons["OxygenContinuum"],luminosityIonizingMin)/np.maximum(photons["HeliumContinuum"],luminosityIonizingMin))
photonsPerRegion            = np.log10(photons["Lyc"])-np.log10(countHIIRegion)
# Hold values at the edges of the table, scaling the luminosity for any truncation of the photon rate.
properties                  = np.array([metallicity,densityHydrogen,photonsPerRegion,ratioHeliumToHydrogen,ratioOxygenToHelium]).T
propertiesTruncated         = np.clip(properties,[axis[0] for axis in axes],[axis[-1] for axis in axes])
multiplier                  = 10.0**(properties[:,2]-propertiesTruncated[:,2])
inRangeDensity              = (densityHydrogen  > axes[1][0]) & (densityHydrogen  < axes[1][-1])
inRangePhotons              = (photonsPerRegion > axes[2][0]) & (photonsPerRegion < axes[2][-1])
print(f"   {np.count_nonzero(select)} disks; {np.count_nonzero(inRangeDensity)} within the tabulated density range (10^{densityHydrogen.min():.2f} to 10^{densityHydrogen.max():.2f} cm⁻³) and {np.count_nonzero(inRangePhotons)} within the tabulated photon rate range (10^{photonsPerRegion.min():.2f} to 10^{photonsPerRegion.max():.2f} s⁻¹)")
if np.count_nonzero(inRangeDensity) == 0:
    print("FAILED: no disk has a density within the tabulated range, so the test does not discriminate")
    sys.exit(0)

# Compare the model's line luminosities with the expected values.
for name in lineNames:
    expected   = 10.0**interpolators[name](propertiesTruncated)*multiplier*countHIIRegion
    difference = np.abs(luminosity[name][select]/expected-1.0)
    if np.all(difference < toleranceRelative):
        print(f"SUCCESS: {name} luminosities match the table at the HII region properties of every disk (maximum fractional difference {difference.max():.2e})")
    else:
        worst = np.argmax(difference)
        print(f"FAILED: {name} luminosities differ from the table at the HII region properties of {np.count_nonzero(difference >= toleranceRelative)} of {len(difference)} disks (maximum fractional difference {difference.max():.2e}, for a disk with density 10^{densityHydrogen[worst]:.2f} cm⁻³ and photon rate 10^{photonsPerRegion[worst]:.2f} s⁻¹ per HII region)")
