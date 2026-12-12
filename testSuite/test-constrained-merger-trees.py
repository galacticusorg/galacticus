#!/usr/bin/env python3
import argparse
import json
import subprocess
import sys
import h5py
import numpy as np

# Check construction of constrained merger trees.
# Andrew Benson (ported to Python)

# Statistics of constrained branches. A branch is described by the logarithm of its mass at a set of redshifts below the
# constraint, and by the number of halos merging directly into it below the constraint, in bins of their mass. For constrained
# trees the branch is the constrained branch. For unconstrained trees (used to make the reference) every halo within the window
# about the constrained mass at the constrained redshift is selected, and traced to the root: this is the rejection method,
# which samples branches with the correct distribution. The window is that into which constrained branches are conditioned to
# arrive (the default half-width, 0.05 in ln M, of mergerTreeBranchingProbabilityConstraintConditioned). A wider window would
# select halos whose mean mass is below the constrained mass, as lower masses are more abundant. The tree builder places all
# progenitors of a node at the time at which the node branches, so the halo which exists at the constrained redshift, between
# a node below it and that node's progenitors above it, is the node's own: its mass is interpolated between the total mass of
# the progenitors and the mass of the node. Halos merging into the branch are those which do so below the constrained redshift.
redshiftsBranch        = np.array([0.25,0.5,1.0,1.5,2.0,3.0])
binsMassSecondary      = np.array([10.0,10.5,11.0,11.5,12.0,15.0])
halfWidthSelection     = 0.05
# Largest mass, relative to the constrained mass, with which a constrained branch may reach the constrained redshift. This is the
# upper edge of the default window of mergerTreeBranchingProbabilityConstraintConditioned (exp(0.05)), plus three cells of its
# default tabulation in mass (0.005 each in ln M), within which interpolation lets a branch arrive just outside the window.
arrivalMaximum         = np.exp(0.05+3.0*0.005)

def treeLinks(tree):
    # Return masses, redshifts, the index of each node's parent (-1 for none), and a dictionary of each node's children.
    index    = tree["nodeIndex"  ][:]
    mass     = tree["massBasic"  ][:]
    redshift = tree["redshift"   ][:]
    position = {int(nodeIndex): i for i, nodeIndex in enumerate(index)}
    parent   = np.array([position.get(int(parentIndex),-1) for parentIndex in tree["parentIndex"][:]])
    children = {}
    for i, j in enumerate(parent):
        if j >= 0:
            children.setdefault(int(j),[]).append(i)
    return mass, redshift, parent, children

def branchStatistics(redshifts, masses, secondaries, mass):
    order          = np.argsort(redshifts)
    massBranch     = np.interp(redshiftsBranch,np.array(redshifts)[order],np.log10(np.array(masses)[order]))
    countSecondary = np.histogram(np.log10(mass[secondaries]),binsMassSecondary)[0] if len(secondaries) > 0 else np.zeros(len(binsMassSecondary)-1)
    return massBranch, countSecondary

def branchesConstrained(fileName, massConstraint, redshiftConstraint):
    # Statistics of the constrained branch of each tree. Also returns the number of trees in which the branch does not pass
    # through the constrained mass, and the mass (relative to the constrained mass) with which the branch reaches the constrained
    # redshift in each tree. (The node of the constrained mass is placed slightly before the constrained redshift, at z=4.005
    # for z=4, so the redshift is matched only to 1%. Any mass of the branch in excess of the constrained mass, if above the
    # resolution, is inserted as a second, unconstrained, progenitor, which is the only sibling of the constrained node. The halo
    # at the constrained redshift is that of their parent, so the branch has the combined mass there, and that progenitor is not
    # counted as merging below the constrained redshift.)
    branches = []; secondaries = []; missed = 0; arrivals = []
    with h5py.File(fileName,"r") as model:
        trees = model["mergerTreeStructures"]
        for treeName in trees.keys():
            tree                             = trees[treeName]
            mass, redshift, parent, children = treeLinks(tree)
            isConstrained                    = tree["nodeIsConstrained"][:]
            constrained = np.where(isConstrained == 1)[0]
            below       = constrained[redshift[constrained] < redshiftConstraint*(1.0-1.0e-6)]
            atConstraint= constrained[(np.abs(redshift[constrained]-redshiftConstraint) < 1.0e-2*redshiftConstraint) & (np.abs(mass[constrained]/massConstraint-1.0) < 1.0e-3)]
            if len(atConstraint) == 0:
                missed += 1
                continue
            nodeConstrained = atConstraint[0]
            excess          = sum(mass[k] for k in children.get(int(parent[nodeConstrained]),[]) if isConstrained[k] == 0)
            arrivals.append(1.0+excess/massConstraint)
            onBranch = set(constrained.tolist())
            merging  = [k for j in below for k in children.get(int(j),[]) if k not in onBranch and redshift[k] < redshiftConstraint*(1.0-1.0e-6)]
            b, s     = branchStatistics(list(redshift[below])+[redshiftConstraint],list(mass[below])+[massConstraint+excess],merging,mass)
            branches.append(b); secondaries.append(s)
    return np.array(branches), np.array(secondaries), missed, np.array(arrivals)

def branchesRejection(fileName, massConstraint, redshiftConstraint, offset):
    # Statistics of all branches through the constrained mass and redshift, found by rejection in unconstrained trees. Returns
    # also the tree (numbered from the given offset) in which each branch was found.
    branches = []; secondaries = []; treeOf = []
    with h5py.File(fileName,"r") as model:
        trees = model["mergerTreeStructures"]
        for treeNumber, treeName in enumerate(trees.keys()):
            mass, redshift, parent, children = treeLinks(trees[treeName])
            for j, progenitors in children.items():
                # Find nodes below the constrained redshift whose progenitors are above it. All progenitors of a node share the
                # same redshift.
                redshiftProgenitors = redshift[progenitors[0]]
                if redshift[j] >= redshiftConstraint or redshiftProgenitors < redshiftConstraint:
                    continue
                # Mass at the constrained redshift: interpolated between the total mass of the progenitors and the mass of the node.
                weight       = (redshiftProgenitors-redshiftConstraint)/(redshiftProgenitors-redshift[j])
                massCrossing = np.exp((1.0-weight)*np.log(mass[progenitors].sum())+weight*np.log(mass[j]))
                if abs(np.log(massCrossing/massConstraint)) > halfWidthSelection:
                    continue
                path = []
                while j >= 0:
                    path.append(j); j = parent[j]
                onBranch = set(path)
                merging  = [k for j in path for k in children.get(int(j),[]) if k not in onBranch and redshift[k] < redshiftConstraint]
                b, s     = branchStatistics([redshiftConstraint]+list(redshift[path]),[massCrossing]+list(mass[path]),merging,mass)
                branches.append(b); secondaries.append(s); treeOf.append(offset+treeNumber)
    return branches, secondaries, treeOf

def compareBranches(fileName, reference):
    # Compare the statistics of constrained branches with those found by rejection in unconstrained trees, printing the
    # outcome of each check. The allowed offsets combine a fixed margin with three times the combined statistical error. Over
    # 640 trees the constraint-conditioned branching rates match rejection to within the statistical errors (at most 0.02 dex,
    # or 1.2σ, in branch mass and 1.3% in the number of merging halos), so the fixed margin is a safeguard, not an allowance for
    # a known bias.
    toleranceMassBranch = 0.1
    toleranceSecondary  = 0.1
    significance        = 3.0
    branches, secondaries, missed, arrivals = branchesConstrained(fileName,reference["massConstraint"],reference["redshiftConstraint"])
    statusStr = "SUCCESS" if missed == 0 and len(branches) > 0 else "FAILED"
    print(f"{statusStr}: constrained branches pass through the constraint ({missed} of {len(branches)+missed} do not)")
    if len(branches) < 2:
        return
    # Mass with which the branch reaches the constraint. Conditioned branches must arrive within the window about the
    # constrained mass, as rejection branches do by construction. Steps which are too long close to the constraint let some
    # branches miss the window, arriving more massive, with the excess split off at the constrained redshift.
    countAbove = np.count_nonzero(arrivals > arrivalMaximum)
    statusStr  = "SUCCESS" if countAbove == 0 else "FAILED"
    print(f"{statusStr}: constrained branches reach the constraint within the window ({countAbove} of {len(arrivals)} arrive above M/M₁ = {arrivalMaximum:.4f}; largest {arrivals.max():.4f})")
    # Mass of the branch.
    offset    = branches.mean(axis=0)-np.array(reference["massBranchMean"])
    error     = np.sqrt(branches.std(axis=0,ddof=1)**2/len(branches)+np.array(reference["massBranchError"])**2)
    allowed   = toleranceMassBranch+significance*error
    statusStr = "SUCCESS" if np.all(np.abs(offset) <= allowed) else "FAILED"
    print(f"{statusStr}: mass of constrained branches matches rejection")
    for z, d, a in zip(reference["redshifts"],offset,allowed):
        print(f"    z = {z:4.2f}: Δlog₁₀M = {d:+6.3f} (allowed ±{a:5.3f})")
    # Halos merging into the branch.
    meanReference = np.array(reference["secondaryMean"])
    ratio         = secondaries.mean(axis=0)/meanReference
    error         = ratio*np.sqrt((secondaries.std(axis=0,ddof=1)/np.sqrt(len(secondaries))/secondaries.mean(axis=0))**2+(np.array(reference["secondaryError"])/meanReference)**2)
    allowed       = toleranceSecondary+significance*error
    statusStr     = "SUCCESS" if np.all(np.abs(ratio-1.0) <= allowed) else "FAILED"
    print(f"{statusStr}: halos merging into constrained branches match rejection")
    for low, high, r, a in zip(reference["binsMass"][:-1],reference["binsMass"][1:],ratio,allowed):
        print(f"    log₁₀M = {low:4.1f}-{high:4.1f}: ratio = {r:5.3f} (allowed 1±{a:5.3f})")

# Make the reference from rejection runs if requested.
parser = argparse.ArgumentParser()
parser.add_argument("--reference",nargs="+",help="Make the reference summary from the given models of constrainedMergerTreesRejection.xml, then exit.")
arguments = parser.parse_args()
if arguments.reference is not None:
    branches = []; secondaries = []; treeOf = []; countTrees = 0
    for fileName in arguments.reference:
        b, s, t = branchesRejection(fileName,1.0e12,4.0,countTrees)
        branches += b; secondaries += s; treeOf += t
        with h5py.File(fileName,"r") as model:
            countTrees += len(model["mergerTreeStructures"].keys())
    branches = np.array(branches); secondaries = np.array(secondaries); treeOf = np.array(treeOf)
    # Errors are found by bootstrap resampling of trees, as branches found in the same tree are correlated.
    generator      = np.random.default_rng(4321)
    branchesOfTree = [np.where(treeOf == tree)[0] for tree in range(countTrees)]
    resampled      = [np.concatenate([branchesOfTree[k] for k in generator.integers(0,countTrees,countTrees)]) for _ in range(500)]
    reference      = {
        "description"       : "Statistics of branches passing through a halo of mass 10^12 Msun (to within 0.05 in ln M) at z=4 in trees of 10^14 Msun at z=0, found by rejection in unconstrained trees (testSuite/parameters/constrainedMergerTreesRejection.xml) and made by test-constrained-merger-trees.py.",
        "massConstraint"    : 1.0e12,
        "redshiftConstraint": 4.0,
        "countTrees"        : countTrees,
        "countBranches"     : int(len(branches)),
        "redshifts"         : redshiftsBranch.tolist(),
        "binsMass"          : binsMassSecondary.tolist(),
        "massBranchMean"    : branches.mean(axis=0).tolist(),
        "massBranchError"   : np.std([branches[r].mean(axis=0) for r in resampled],axis=0).tolist(),
        "secondaryMean"     : secondaries.mean(axis=0).tolist(),
        "secondaryError"    : np.std([secondaries[r].mean(axis=0) for r in resampled],axis=0).tolist()
    }
    with open("data/constrainedMergerTreesRejection.json","w") as referenceFile:
        json.dump(reference,referenceFile,indent=1)
    sys.exit(0)

# Ensure output directory exists.
subprocess.run("mkdir -p outputs", shell=True)

# Run the model.
with open("outputs/constrainedMergerTrees.log", "w") as logFile:
    status = subprocess.run(
        "cd ..; ./Galacticus.exe testSuite/parameters/constrainedMergerTrees.xml",
        shell=True, stdout=logFile, stderr=subprocess.STDOUT
    )
if status.returncode != 0:
    print("FAILED:  model run:")
    with open("outputs/constrainedMergerTrees.log") as f:
        print(f.read())
else:
    print("SUCCESS: model run")

# Define the constraint.
redshiftConstraint = 8.0
massConstraint     = 1.0e12

# Read the model data and check constraint is met.
with h5py.File("outputs/constrainedMergerTrees.hdf5", "r") as model:
    trees = model["mergerTreeStructures"]
    massesClosest = []
    for treeName in trees.keys():
        tree                  = trees[treeName]
        isOnConstrainedBranch = tree["nodeIsConstrained"][:]
        redshift              = tree["redshift"][:]
        mass                  = tree["massBasic"][:]
        constrainedBranch     = np.where((isOnConstrainedBranch == 1) & (redshift >= redshiftConstraint))[0]
        if len(constrainedBranch) > 0:
            redshiftDelta   = np.abs(redshift[constrainedBranch] - redshiftConstraint)
            redshiftClosest = np.argmin(redshiftDelta)
            massesClosest.append(mass[constrainedBranch[redshiftClosest]])

    massesClosest = np.array(massesClosest)
    tolerance     = 1.0e-3
    status_str    = "SUCCESS" if np.all(np.abs(massesClosest - massConstraint) < massConstraint * tolerance) else "FAILED"
    print(f"{status_str}: constrained merger trees")

    # Check propagation of constrained branch indicator.
    output        = model["Outputs/Output1"]
    nodes         = output["nodeData"]
    treeIndices   = output["mergerTreeIndex"][:]
    treeIndex     = nodes["mergerTreeIndex"][:]
    isConstrained = nodes["nodeIsConstrained"][:]
    statusIndicator = "SUCCESS"
    for i in range(len(treeIndices)):
        selection = np.where((treeIndex == treeIndices[i]) & (isConstrained == 1))[0]
        if len(selection) != 1:
            statusIndicator = "FAILED"
            break
    print(f"{statusIndicator}: constrained branch indicator")

# Check constrained merger trees with the constraint given as a critical overdensity and variance (rather than a redshift and
# mass). The builder's time variable is w=δc(t)/D(t), and the variance is that of the present-day field, σ²(M,t₀)=[σ(M,t)/D(t)]²
# (for the scale-independent growth used here). The constraint (w,σ²) = (11.6998,4.6587) is equivalent to the constraint
# (M,z) = (10¹² M☉,8) used above (so that the same excursion set tables are used). The constrained node is inserted at a time
# variable 1.001 times that of the constraint, so the first node on the constrained branch at or above w=11.6998 must have w in
# [1,1.002]×11.6998 and σ² equal to 4.6587.
with open("outputs/constrainedMergerTreesVarianceForm.log", "w") as logFile:
    status = subprocess.run(
        "cd ..; ./Galacticus.exe testSuite/parameters/constrainedMergerTreesVarianceForm.xml",
        shell=True, stdout=logFile, stderr=subprocess.STDOUT
    )
if status.returncode != 0:
    print("FAILED: model run (critical overdensity and variance constraint):")
    with open("outputs/constrainedMergerTreesVarianceForm.log") as f:
        print(f.read())
else:
    print("SUCCESS: model run (critical overdensity and variance constraint)")
    criticalOverdensityConstraint = 11.6998
    varianceConstraint            =  4.6587
    with h5py.File("outputs/constrainedMergerTreesVarianceForm.hdf5", "r") as model:
        trees             = model["mergerTreeStructures"]
        variancesClosest  = []
        timesClosest      = []
        for treeName in trees.keys():
            tree                  = trees[treeName]
            isOnConstrainedBranch = tree["nodeIsConstrained"              ][:]
            linearGrowth          = tree["linearGrowth"                   ][:]
            criticalOverdensity   = tree["criticalOverdensityLastIsolated"][:]/linearGrowth
            variance              = (tree["haloSigma"                     ][:]/linearGrowth)**2
            # Select the constrained node: the node on the constrained branch with the smallest w at or above the constraint (that
            # is, the latest node at or before the constrained epoch). A node just below the constraint in w can be closer to it, as
            # nodes on the branch after the constrained epoch are raised to the constrained mass.
            constrainedBranch     = np.where((isOnConstrainedBranch == 1) & (criticalOverdensity >= criticalOverdensityConstraint*(1.0-1.0e-6)))[0]
            if len(constrainedBranch) > 0:
                closest = np.argmin(criticalOverdensity[constrainedBranch])
                variancesClosest.append(variance           [constrainedBranch[closest]])
                timesClosest    .append(criticalOverdensity[constrainedBranch[closest]])
        variancesClosest = np.array(variancesClosest)
        timesClosest     = np.array(timesClosest    )/criticalOverdensityConstraint
        tolerance        = 1.0e-3
        constraintMet    = (
                len   (variancesClosest) == len(trees.keys())
            and len   (variancesClosest) >  0
            and np.all(np.abs(variancesClosest-varianceConstraint) < varianceConstraint*tolerance)
            and np.all(timesClosest >= 1.0-1.0e-6         )
            and np.all(timesClosest <= 1.0+2.0e0*tolerance)
        )
        if constraintMet:
            print("SUCCESS: constrained merger trees (critical overdensity and variance constraint)")
        else:
            print(f"FAILED: constrained merger trees (critical overdensity and variance constraint): variances {variancesClosest} and w/w₁ {timesClosest} at the constraint")

# Check the statistics of constrained branches against those found by rejection in unconstrained trees.
with open("outputs/constrainedMergerTreesRegression.log", "w") as logFile:
    status = subprocess.run(
        "cd ..; ./Galacticus.exe testSuite/parameters/constrainedMergerTreesRegression.xml",
        shell=True, stdout=logFile, stderr=subprocess.STDOUT
    )
if status.returncode != 0:
    print("FAILED: model run (constrained branch statistics):")
    with open("outputs/constrainedMergerTreesRegression.log") as f:
        print(f.read())
    sys.exit(0)
print("SUCCESS: model run (constrained branch statistics)")
with open("data/constrainedMergerTreesRejection.json") as referenceFile:
    reference = json.load(referenceFile)
compareBranches("outputs/constrainedMergerTreesRegression.hdf5",reference)
