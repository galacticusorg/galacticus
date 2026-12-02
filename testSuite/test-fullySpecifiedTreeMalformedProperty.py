#!/usr/bin/env python3
"""Check that a malformed fully-specified merger tree is reported, not silently ignored.

Two ways of getting such a tree wrong used to leave the run to do nothing while reporting nothing (issue #1512):

  * a rank-1 node component property is read one XML element per value, and writing it as a single element holding several
    values left the run to be stopped by the XML layer with a zero exit status and a two-line message on standard error naming
    neither the file, the node, nor the property;
  * a node which is listed in the file but is not the child, sibling, or satellite of any other node is simply absent from the
    constructed tree, which was left quietly incomplete.

Inconsistent links were also accepted silently: a node whose `parent` is not the node linking to it, a node reached twice (for
example a node which is its own sibling, after which the tree walkers loop forever), and duplicate node indices.

Andrew Benson
"""

import os
import subprocess
import sys

treeFileName     ="parameters/fullySpecifiedTreeMalformedPropertyTree.xml"
parameterFileName="parameters/fullySpecifiedTreeMalformedProperty.xml"

# Ensure output directory exists.
os.makedirs("outputs",exist_ok=True)

def runModel(name,parameterFile):
    """Run the model and return its exit status and log. A run which does not finish within the time limit (as a tree walk
    around a cycle of links would not) is treated as a success, so that `check` reports the defect as undetected."""
    logFileName="outputs/"+name+".log"
    with open(logFileName,"w") as logFile:
        try:
            status = subprocess.run(
                "cd ..; export OMP_NUM_THREADS=1; exec ./Galacticus.exe testSuite/"+parameterFile,
                shell=True, stdout=logFile, stderr=subprocess.STDOUT, timeout=120
            )
            returnCode=status.returncode
        except subprocess.TimeoutExpired:
            returnCode=0
    return returnCode, open(logFileName).read()

def check(description,returnCode,log,phrases):
    """Require that the run failed, with a message naming what went wrong and where."""
    if returnCode == 0:
        print("FAILED: "+description+" was not detected")
        return
    missing=[phrase for phrase in phrases if phrase not in log]
    if missing:
        print("FAILED: error message for "+description+" omits: "+", ".join(missing))
    else:
        print("SUCCESS: "+description+" was detected and reported")

# A rank-1 property written as a single element holding three values.
returnCode, log = runModel("fullySpecifiedTreeMalformedProperty",parameterFileName)
check(
    "a malformed rank-1 property in a fully-specified merger tree",
    returnCode, log,
    ["'position'","'orbiting'","'satellite'","node 2","too many values found"]
)

# A node which is specified in the file but is linked to by no other node. Build this case from the files above, so that the
# two differ only in the `firstSatellite` element which is removed here, and in the `position` property which is repaired.
tree=open(treeFileName).read()
tree=tree.replace(
    "      <position>+0.310934597000000 +0.000000000000000 +0.000000000000000</position>\n",
    "      <position>+0.310934597000000</position>\n"
    "      <position>+0.000000000000000</position>\n"
    "      <position>+0.000000000000000</position>\n"
)
tree=tree.replace("    <firstSatellite>2</firstSatellite>\n","")
open("outputs/fullySpecifiedTreeUnreachableNodeTree.xml","w").write(tree)
parameters=open(parameterFileName).read().replace(
    "testSuite/"+treeFileName,
    "testSuite/outputs/fullySpecifiedTreeUnreachableNodeTree.xml"
)
open("outputs/fullySpecifiedTreeUnreachableNode.xml","w").write(parameters)
returnCode, log = runModel("fullySpecifiedTreeUnreachableNode","outputs/fullySpecifiedTreeUnreachableNode.xml")
check(
    "a node unreachable from the root of a fully-specified merger tree",
    returnCode, log,
    ["node 2","not reachable"]
)

# Trees with inconsistent links, built from the repaired tree (with its `firstSatellite` link intact) by a single substitution
# each.
treeRepaired=open(treeFileName).read().replace(
    "      <position>+0.310934597000000 +0.000000000000000 +0.000000000000000</position>\n",
    "      <position>+0.310934597000000</position>\n"
    "      <position>+0.000000000000000</position>\n"
    "      <position>+0.000000000000000</position>\n"
)
cases=[
    (
        "fullySpecifiedTreeParentMismatch",
        "a node whose parent is not the node linking to it in a fully-specified merger tree",
        # The satellite names itself as its parent, while the host names it as its first satellite.
        ("    <index>2</index>\n    <parent>1</parent>\n","    <index>2</index>\n    <parent>2</parent>\n"),
        ["node 2","parent"]
    ),
    (
        "fullySpecifiedTreeSiblingCycle",
        "a node which is its own sibling in a fully-specified merger tree",
        ("    <parent>1</parent>\n    <firstChild>-1</firstChild>\n    <sibling>-1</sibling>\n",
         "    <parent>1</parent>\n    <firstChild>-1</firstChild>\n    <sibling>2</sibling>\n"),
        ["node 2","more than once"]
    ),
    (
        "fullySpecifiedTreeDuplicateIndex",
        "a duplicated node index in a fully-specified merger tree",
        # The satellite takes the host's index (and so points to the host as its parent, and is reached as the host's satellite).
        ("    <index>2</index>\n    <parent>1</parent>\n","    <index>1</index>\n    <parent>1</parent>\n"),
        ["index 1","more than one node"]
    ),
]
for name, description, (old, new), phrases in cases:
    if treeRepaired.count(old) != 1:
        print("FAILED: could not construct the tree for "+description)
        continue
    open("outputs/"+name+"Tree.xml","w").write(treeRepaired.replace(old,new))
    parameters=open(parameterFileName).read().replace(
        "testSuite/"+treeFileName,
        "testSuite/outputs/"+name+"Tree.xml"
    )
    open("outputs/"+name+".xml","w").write(parameters)
    returnCode, log = runModel(name,"outputs/"+name+".xml")
    check(description,returnCode,log,phrases)

sys.exit(0)
