#!/usr/bin/env python3
import subprocess
import sys
import h5py
import numpy as np

# Regression test: CGM ram pressure stripping must be applied to a satellite whose CGM outer radius
# exceeds its virial radius.
#
# Ram pressure stripping of a satellite's CGM used to be gated on
# `radiusOuter <= darkMatterHaloScale_%radiusVirial(node)`. That comparison was never between like
# quantities: the outer radius returned by the standard CGM component's deferred getter is
# already clamped to [0.1*rVir, rVir], but against a darkMatterHaloScale that the COMPONENT builds
# from its own subParameters, whereas the guard compared it against a SEPARATE darkMatterHaloScale
# built by the node operator from the top-level parameters. Being distinct instances the two are not
# guaranteed to agree bit-for-bit, and whenever they disagreed (in practice by a relative 1e-6 to
# 1e-4) the clamped outer radius came out fractionally above the operator's virial radius, the guard
# failed, and ram pressure stripping was skipped entirely -- the satellite retained its gas and
# formed far more stars.
#
# Because the component's getter clamps the outer radius, this regime CANNOT be reached by setting a
# large outerRadius in the tree file; such a value is silently clamped away. The model instead
# reproduces the real failure mode, giving the node operator its own darkMatterHaloScale with 8x the
# virial density contrast so that its virial radius is exactly half the component's. The regime is
# then entered deliberately and by a factor of two rather than by floating point accident.
#
# With no cooling, star formation or feedback, ram pressure stripping is the only process that can
# change the satellite's CGM mass: without the fix the mass is exactly constant, with it the
# mass decreases.
#
# Andrew Benson

status = subprocess.run("cd ..; ./Galacticus.exe testSuite/parameters/cgmRamPressureOuterRadius.xml", shell=True)
if status.returncode != 0:
    print("FAILED: model run")
    sys.exit(0)
print("SUCCESS: model run")

with h5py.File("outputs/cgmRamPressureOuterRadius.hdf5", "r") as model:
    outputs = model["Outputs"]

    def read(output, name):
        return outputs[f"Output{output}/nodeData/{name}"][:]

    isSatellite  = read(1, "nodeIsIsolated") == 0
    if isSatellite.sum() != 1:
        print(f"FAILED: expected exactly 1 satellite in the first output, found {isSatellite.sum()}")
        sys.exit(0)

    radiusOuterInitial  = read(1, "CGMOuterRadius"            )[isSatellite][0]
    radiusVirialInitial = read(1, "darkMatterOnlyRadiusVirial")[isSatellite][0]
    massInitial         = read(1, "CGMMass"                   )[isSatellite][0]

    isSatelliteFinal = read(2, "nodeIsIsolated") == 0
    if isSatelliteFinal.sum() != 1:
        print(f"FAILED: expected exactly 1 satellite in the final output, found {isSatelliteFinal.sum()}")
        sys.exit(0)
    massFinal = read(2, "CGMMass")[isSatelliteFinal][0]

# The virial radius reported above comes from the global darkMatterHaloScale, which is also the one
# the CGM component's (deferred, clamping) outerRadius getter uses. The ram pressure stripping
# node operator is deliberately given its own darkMatterHaloScale with 8x the virial density
# contrast, and the guard under test used THAT virial radius. Since the virial radius scales as
# densityContrast^(-1/3), the operator sees exactly half the global value.
#
# Keep this factor in step with <densityContrastValue> under the CGMOuterRadiusRamPressureStripping
# node operator in testSuite/parameters/cgmRamPressureOuterRadius.xml.
radiusVirialOperator = radiusVirialInitial * (329.6207717164546 / 2636.9661737316368)**(1.0/3.0)

# Verify the test's own preconditions. Without these the test could silently become vacuous if the
# model setup ever drifted -- it would then pass on both fixed and unfixed code while testing
# nothing.
if abs(radiusOuterInitial - radiusVirialInitial) > 1.0e-6 * radiusVirialInitial:
    print(f"FAILED: test precondition not met -- satellite CGM outer radius ({radiusOuterInitial:.6f} "
          f"Mpc) is not clamped to the virial radius ({radiusVirialInitial:.6f} Mpc) as the CGM "
          f"component's outerRadius getter should enforce; the model setup has drifted")
    sys.exit(0)

if radiusOuterInitial > radiusVirialOperator:
    print(f"SUCCESS: satellite CGM outer radius exceeds the virial radius seen by the ram pressure "
          f"stripping operator ({radiusOuterInitial:.6f} > {radiusVirialOperator:.6f} Mpc)")
else:
    print(f"FAILED: test precondition not met -- satellite CGM outer radius does not exceed the "
          f"virial radius seen by the ram pressure stripping operator "
          f"({radiusOuterInitial:.6f} <= {radiusVirialOperator:.6f} Mpc); "
          f"the model no longer exercises the regime this test targets")
    sys.exit(0)

# The actual regression check.
if massFinal < massInitial:
    print(f"SUCCESS: satellite CGM was ram pressure stripped "
          f"({massInitial:.4e} -> {massFinal:.4e} M_sun, "
          f"{100.0*(1.0-massFinal/massInitial):.2f}% removed)")
else:
    print(f"FAILED: satellite CGM was not ram pressure stripped "
          f"({massInitial:.4e} -> {massFinal:.4e} M_sun); ram pressure stripping is being skipped "
          f"for a satellite whose CGM outer radius exceeds its virial radius")
    sys.exit(0)

# Test that stripping ceases at the minimum outer radius. Here the node operator and the component use the same virial radius. The
# ram pressure radius lies inside the minimum outer radius, so the outer radius should approach the minimum, and remain there. As
# gas is removed only from the outer edge of the CGM, the mass remaining is that initially within the final outer radius. Before
# this was enforced the outer radius was held at the minimum while mass continued to be removed, draining the CGM entirely.
#
# The CGM has a beta-profile (with beta=2/3, and core radius of 0.3 virial radii - the defaults), for which the mass within x core
# radii is proportional to x-atan(x).
def massEnclosed(radiusOverRadiusVirial):
    x = radiusOverRadiusVirial / 0.3
    return x - np.arctan(x)

# Make a copy of the merger tree in which the satellite's CGM outer radius is initially just inside of the virial radius. (In the
# original it is far outside, and mass is lost as it shrinks to the virial radius, which the above does not account for.)
with open("parameters/cgmRamPressureOuterRadiusTree.xml") as treeFile:
    tree = treeFile.read()
radiusOuterOriginal = "<outerRadius>0.08507</outerRadius>"
if tree.count(radiusOuterOriginal) != 1:
    print("FAILED: could not find the satellite CGM outer radius in the merger tree file")
    sys.exit(0)
with open("outputs/cgmRamPressureOuterRadiusMinimumTree.xml", "w") as treeFile:
    treeFile.write(tree.replace(radiusOuterOriginal, f"<outerRadius>{0.999*radiusVirialInitial:.8f}</outerRadius>"))

for label, radiusMinimum in (("Minimum", 0.1), ("MinimumLarge", 0.3)):
    status = subprocess.run(f"cd ..; ./Galacticus.exe testSuite/parameters/cgmRamPressureOuterRadius.xml testSuite/parameters/cgmRamPressureOuterRadius{label}.xml", shell=True)
    if status.returncode != 0:
        print(f"FAILED: model run ({label})")
        continue
    with h5py.File(f"outputs/cgmRamPressureOuterRadius{label}.hdf5", "r") as model:
        properties = {}
        for output in (1, 2):
            nodeData    = model[f"Outputs/Output{output}/nodeData"]
            isSatellite = nodeData["nodeIsIsolated"][:] == 0
            if isSatellite.sum() != 1:
                print(f"FAILED: expected exactly 1 satellite in output {output} ({label}), found {isSatellite.sum()}")
                break
            properties[output] = (
                nodeData["CGMMass"       ][:][isSatellite][0],
                nodeData["CGMOuterRadius"][:][isSatellite][0]/nodeData["darkMatterOnlyRadiusVirial"][:][isSatellite][0]
            )
    if len(properties) != 2:
        continue
    massInitial, radiusInitial = properties[1]
    massFinal  , radiusFinal   = properties[2]
    # The outer radius should be close to, but not below, the minimum.
    if radiusMinimum*(1.0-1.0e-3) <= radiusFinal <= 1.3*radiusMinimum:
        print(f"SUCCESS: CGM outer radius approaches the minimum ({radiusFinal:.4f} vs. {radiusMinimum:.4f} virial radii)")
    else:
        print(f"FAILED: CGM outer radius does not approach the minimum ({radiusFinal:.4f} vs. {radiusMinimum:.4f} virial radii)")
    # The mass remaining should be that within the final outer radius.
    fractionRemaining       = massFinal                /massInitial
    fractionRemainingTarget = massEnclosed(radiusFinal)/massEnclosed(radiusInitial)
    if abs(fractionRemaining-fractionRemainingTarget) < 0.05*fractionRemainingTarget:
        print(f"SUCCESS: CGM mass remaining is that within the outer radius (fraction {fractionRemaining:.4e} vs. {fractionRemainingTarget:.4e} expected)")
    else:
        print(f"FAILED: CGM mass remaining is not that within the outer radius (fraction {fractionRemaining:.4e} vs. {fractionRemainingTarget:.4e} expected)")

# Test that the ram pressure stripping radius is the outermost radius at which the ram pressure force equals the binding force of
# the satellite's CGM. For a cored (beta-profile) CGM the binding force per unit area, alpha G M(r) rho(r) / r, rises from zero at
# the center to a peak (at about 0.1 virial radii here), and then falls. Here the host CGM mass is reduced so that the ram pressure
# force lies between the binding force at the satellite's virial radius and its peak. The binding force is then smaller than the
# ram pressure force both at the virial radius and at very small radii, and larger in between. Previously, finding the binding
# force smaller at both the virial radius and 1e-6 virial radii, the stripping radius was taken to be zero, and the CGM was stripped
# down to the minimum outer radius (0.1 virial radii), even though the gas inside the outermost root is bound.
#
# The expected stripping radius is found here independently: the satellite's mass is that of an NFW dark matter halo (holding a
# fraction 1-Omega_b/Omega_m of its mass, as in the darkMatterOnly dark matter profile) plus that of its CGM, and its CGM density is
# a beta-profile (beta=2/3, core radius 0.3 virial radii) normalized to the CGM mass within the initial outer radius. The ram
# pressure force is taken from the model output.
gravitationalConstant = 4.30091727e-9   # Mpc (km/s)^2 / M_sun.
formFactor            = 2.0             # Default formFactor of the font2008 ram pressure stripping class.
fractionDarkMatter    = 1.0-0.04930/0.31530 # 1 - OmegaBaryon / OmegaMatter, from cgmRamPressureOuterRadius.xml.
radiusScale           = 0.0057          # Satellite NFW scale radius (Mpc), from cgmRamPressureOuterRadiusTree.xml.
radiusOuterMinimum    = 0.1             # Default minimum CGM outer radius (in units of the virial radius).

def massNFW(radius):
    x = radius/radiusScale
    return np.log(1.0+x)-x/(1.0+x)

# Make a copy of the merger tree (with the satellite's CGM outer radius initially just inside the virial radius, as above) in which
# the host CGM mass is reduced by a factor of 20, and so is the ram pressure force.
massCGMHostOriginal = "<mass>1.0e11</mass>"
with open("outputs/cgmRamPressureOuterRadiusMinimumTree.xml") as treeFile:
    tree = treeFile.read()
if tree.count(massCGMHostOriginal) != 2:
    print("FAILED: could not find the host CGM masses in the merger tree file")
    sys.exit(0)
with open("outputs/cgmRamPressureOuterRadiusIntermediateTree.xml", "w") as treeFile:
    treeFile.write(tree.replace(massCGMHostOriginal, "<mass>5.0e9</mass>"))

status = subprocess.run("cd ..; ./Galacticus.exe testSuite/parameters/cgmRamPressureOuterRadius.xml testSuite/parameters/cgmRamPressureOuterRadiusIntermediate.xml", shell=True)
if status.returncode != 0:
    print("FAILED: model run (Intermediate)")
    sys.exit(0)
with h5py.File("outputs/cgmRamPressureOuterRadiusIntermediate.hdf5", "r") as model:
    properties = {}
    for output in (1, 2):
        nodeData    = model[f"Outputs/Output{output}/nodeData"]
        isSatellite = nodeData["nodeIsIsolated"][:] == 0
        if isSatellite.sum() != 1:
            print(f"FAILED: expected exactly 1 satellite in output {output} (Intermediate), found {isSatellite.sum()}")
            sys.exit(0)
        properties[output] = {name: nodeData[name][:][isSatellite][0] for name in ("CGMMass", "CGMOuterRadius", "darkMatterOnlyRadiusVirial", "basicMass", "satelliteRamPressure")}
radiusVirial        = properties[1]["darkMatterOnlyRadiusVirial"]
radiusCore          = 0.3*radiusVirial
radiusOuterInitial  = properties[1]["CGMOuterRadius"]
massCGMInitial      = properties[1]["CGMMass"]
forceRamPressure    = properties[2]["satelliteRamPressure"]
radiusOuterFinal    = properties[2]["CGMOuterRadius"]/radiusVirial
def massCGM(radius):
    x = np.minimum(radius,radiusOuterInitial)/radiusCore
    return massCGMInitial*(x-np.arctan(x))/massEnclosed(radiusOuterInitial/radiusVirial)
densityCGMCentral   = massCGMInitial/(4.0*np.pi*radiusCore**3*massEnclosed(radiusOuterInitial/radiusVirial))
radii               = np.logspace(-6.0, 0.0, 6001)*radiusOuterInitial
forceBinding        = +formFactor*gravitationalConstant                                                                   \
                      *(fractionDarkMatter*properties[1]["basicMass"]*massNFW(radii)/massNFW(radiusVirial)+massCGM(radii)) \
                      *densityCGMCentral/(1.0+(radii/radiusCore)**2)                                                      \
                      /radii
isBound             = forceBinding > forceRamPressure
# Verify the test's own preconditions: the binding force must be smaller than the ram pressure force at the initial outer radius
# and at the smallest radius, and larger somewhere in between, with the outermost root well above the minimum outer radius.
if isBound[0] or isBound[-1] or not isBound.any():
    print(f"FAILED: test precondition not met -- the ram pressure force ({forceRamPressure:.4e}) does not lie between the binding force at the outer radius ({forceBinding[-1]:.4e}) and its peak ({forceBinding.max():.4e})")
    sys.exit(0)
radiusRoot = radii[isBound].max()/radiusVirial
if radiusRoot < 3.0*radiusOuterMinimum:
    print(f"FAILED: test precondition not met -- the outermost root ({radiusRoot:.4f} virial radii) is not well above the minimum outer radius")
    sys.exit(0)
print(f"SUCCESS: test preconditions met (binding force / ram pressure force is {forceBinding[-1]/forceRamPressure:.3f} at the outer radius, peaks at {forceBinding.max()/forceRamPressure:.3f}; outermost root at {radiusRoot:.4f} virial radii)")
# The actual regression check: the outer radius should approach the outermost root, not the minimum outer radius.
if abs(radiusOuterFinal-radiusRoot) < 0.05*radiusRoot:
    print(f"SUCCESS: CGM outer radius approaches the outermost ram pressure stripping radius ({radiusOuterFinal:.4f} vs. {radiusRoot:.4f} virial radii)")
else:
    print(f"FAILED: CGM outer radius does not approach the outermost ram pressure stripping radius ({radiusOuterFinal:.4f} vs. {radiusRoot:.4f} virial radii; minimum outer radius is {radiusOuterMinimum:.4f})")
