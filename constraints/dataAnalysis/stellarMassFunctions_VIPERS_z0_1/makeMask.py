#!/usr/bin/env python3
# Build the mangle polygon files describing the VIPERS PDR-1 survey geometry, used by the surveyGeometryDavidzon2013VIPERS
# class (and so by the outputAnalysisMassFunctionStellarVIPERS class).
# Andrew Benson (15-December-2026)
#
# The masks are built from the public VIPERS PDR-1 region files (http://vipers.inaf.it/rel-pdr1.html): the spectroscopic
# masks (one polygon per VIMOS quadrant) and the photometric masks (holes around bright stars, and regions of poor
# photometry). The PDR-1 sample is that used by Davidzon et al. (2013). The photometric masks are identical to the "Samhain"
# version (13-November-2012) from which the original (2014) masks were built.
#
# The region files (DS9 format, FK5 polygons) are converted to mangle "vertices" format. mangle requires each such polygon
# to be convex, so non-convex polygons (quadrants with vignetted parts removed) are split into triangles by ear clipping in
# the tangent plane at the polygon's center (the polygons are at most ~0.1 degrees across, so the difference between
# straight edges in that plane and great-circle edges is negligible). The mangle steps then follow those used in 2014:
#
# 1. The spectroscopic masks are snapped, pixelized, balkanized, and unified to give the surveyed region,
#    maskCombinedBU.ply.
# 2. The complement of the surveyed region on the sky is constructed as a zero-weight mask.
# 3. The photometric masks of each field are balkanized with that zero-weight complement, so that only the parts of the
#    photometric holes that lie within the surveyed region retain non-zero weight, then unified and stripped of zero-weight
#    polygons to give photoW1.BU2.ply and photoW4.BU2.ply. The photometric masks (about 11,000 polygons per field) are
#    pixelized before they are snapped, as snapping them unpixelized takes hours.
#
# The geometry is then the surveyed region minus the two sets of photometric holes. Its solid angle is 10.308 deg^2,
# compared to 10.311 deg^2 from the original masks, and 5.34+4.97=10.31 deg^2 given by Davidzon et al. (2013).
#
# The full build takes about 70 minutes and needs about 5 GB of memory and 5 GB of disk space for intermediate files.
#
# Usage: makeMask.py [--outputDirectory <directory>] [--workDirectory <directory>] [--keep]
#  --outputDirectory: where to write the three mask files (default: $GALACTICUS_DATA_PATH/static/surveyGeometry/VIPERS).
#  --workDirectory  : where to download the region files and build the masks (default: a new directory in the current
#                     directory, removed on success unless --keep is given). Avoid a RAM-backed /tmp.

import os
import re
import sys
import math
import shutil
import argparse
import tarfile
import tempfile
import subprocess
import urllib.request

# Region files to download.
urlBase      = 'http://vipers.inaf.it/data/pdr1/'
regionFiles  = {
    'spectroscopic': 'vipers_spectro_regions.tar.gz',
    'photometric'  : 'vipers_photo_regions.tar.gz'
}
fields       = ['W1', 'W4']
# Pixelization scheme used for all masks.
pixelization = '-Ps0,11'

def manglePath():
    # Locate the mangle executables, as built by Galacticus (see source/geometry/mangle.F90).
    execPath = os.environ.get('GALACTICUS_EXEC_PATH')
    if execPath is None:
        sys.exit('makeMask.py: GALACTICUS_EXEC_PATH must be set')
    version = None
    with open(os.path.join(execPath, 'aux', 'dependencies.yml')) as dependencies:
        for line in dependencies:
            match = re.match(r'\s*mangle\s*:\s*(\S+)', line)
            if match:
                version = match.group(1)
    if version is None:
        sys.exit('makeMask.py: unable to find the mangle version in aux/dependencies.yml')
    if 'GALACTICUS_TOOLS_PATH' in os.environ:
        toolsPath = os.environ['GALACTICUS_TOOLS_PATH']
    elif 'GALACTICUS_DYNAMIC_DATA_PATH' in os.environ:
        toolsPath = os.environ['GALACTICUS_DYNAMIC_DATA_PATH']
    elif 'GALACTICUS_DATA_PATH' in os.environ:
        toolsPath = os.path.join(os.environ['GALACTICUS_DATA_PATH'], 'dynamic')
    else:
        sys.exit('makeMask.py: GALACTICUS_DATA_PATH must be set')
    path = os.path.join(toolsPath, 'mangle-'+version, 'bin')
    if not os.path.exists(os.path.join(path, 'balkanize')):
        sys.exit(f'makeMask.py: mangle executables not found in {path} - run any Galacticus model that uses a mangle survey geometry to build them')
    return path

def mangle(command, *arguments):
    # Run a mangle command.
    status = subprocess.run([os.path.join(mangleBin, command), '-q', *arguments])
    if status.returncode != 0:
        sys.exit(f'makeMask.py: mangle {command} failed')

def polygons(fileName):
    # Iterate over the polygons in a DS9 region file, yielding lists of (right ascension, declination) vertices in degrees.
    for line in open(fileName):
        match = re.match(r'\s*polygon\(([^)]*)\)', line)
        if match:
            values = [float(t) for t in match.group(1).split(',')]
            yield list(zip(values[0::2], values[1::2]))

def cross(a, b, c):
    return (b[0]-a[0])*(c[1]-b[1])-(b[1]-a[1])*(c[0]-b[0])

def area(points):
    return 0.5*sum(points[i][0]*points[(i+1) % len(points)][1]-points[(i+1) % len(points)][0]*points[i][1] for i in range(len(points)))

def inside(p, a, b, c):
    # Test whether p lies inside, or on the boundary of, the clockwise triangle (a, b, c).
    return cross(a, b, p) <= 0.0 and cross(b, c, p) <= 0.0 and cross(c, a, p) <= 0.0

def triangulate(points):
    # Ear clipping of a simple, clockwise polygon. Returns lists of vertex indices.
    indices   = list(range(len(points)))
    triangles = []
    while len(indices) > 3:
        for k in range(len(indices)):
            i, j, l = indices[k-1], indices[k], indices[(k+1) % len(indices)]
            if cross(points[i], points[j], points[l]) >= 0.0:
                continue  # A reflex (or degenerate) vertex.
            if any(inside(points[m], points[i], points[j], points[l]) for m in indices if m not in (i, j, l)):
                continue
            triangles.append([i, j, l])
            del indices[k]
            break
        else:
            sys.exit('makeMask.py: ear clipping failed - polygon is not simple')
    triangles.append(indices)
    return triangles

def regionsToMangle(outputFileName, regionFileNames):
    # Convert DS9 region files into a mangle "vertices" file of convex polygons, wound right-handedly (clockwise as seen on the
    # sky with east to the left).
    countPolygons = countSplit = 0
    with open(outputFileName, 'w') as output:
        for regionFileName in regionFileNames:
            for vertices in polygons(regionFileName):
                countPolygons += 1
                # Remove repeated vertices (including any repeat of the first vertex at the end).
                unique = [vertices[0]]
                for vertex in vertices[1:]:
                    if vertex != unique[-1]:
                        unique.append(vertex)
                if unique[-1] == unique[0]:
                    unique.pop()
                # Project to the tangent plane, with x increasing to the east (left) as seen on the sky. Clockwise in this plane
                # is right-handed for mangle.
                rightAscensionCenter = sum(v[0] for v in unique)/len(unique)
                declinationCenter    = sum(v[1] for v in unique)/len(unique)
                points = [(-(v[0]-rightAscensionCenter)*math.cos(math.radians(declinationCenter)), v[1]-declinationCenter) for v in unique]
                if area(points) > 0.0:
                    unique.reverse()
                    points.reverse()
                # Split non-convex polygons.
                if all(cross(points[i-1], points[i], points[(i+1) % len(points)]) < 0.0 for i in range(len(points))):
                    pieces = [list(range(len(points)))]
                else:
                    countSplit += 1
                    pieces = triangulate(points)
                for piece in pieces:
                    output.write(' '.join(f'{unique[i][0]!r} {unique[i][1]!r}' for i in piece)+'\n')
    print(f'   {os.path.basename(outputFileName)}: {countPolygons} polygons, of which {countSplit} non-convex polygons were triangulated', flush=True)

def setWeight(inputFileName, outputFileName, weightFrom, weightTo):
    # Change the weight of all polygons in a mangle polygon file.
    with open(inputFileName) as input, open(outputFileName, 'w') as output:
        for line in input:
            output.write(line.replace(f' {weightFrom} weight', f' {weightTo} weight'))

def solidAngle(fileName):
    # Sum the solid angles of the polygons in a mangle polygon file.
    total = 0.0
    with open(fileName) as file:
        for line in file:
            match = re.search(r'([0-9.eE+-]+) str\)', line)
            if match:
                total += float(match.group(1))
    return total

# Parse arguments.
parser = argparse.ArgumentParser(description='Build the VIPERS PDR-1 mangle masks.')
parser.add_argument('--outputDirectory', default=None)
parser.add_argument('--workDirectory'  , default=None)
parser.add_argument('--keep'           , action='store_true')
arguments = parser.parse_args()
if arguments.outputDirectory is None:
    if 'GALACTICUS_DATA_PATH' not in os.environ:
        sys.exit('makeMask.py: GALACTICUS_DATA_PATH must be set, or --outputDirectory given')
    arguments.outputDirectory = os.path.join(os.environ['GALACTICUS_DATA_PATH'], 'static', 'surveyGeometry', 'VIPERS')
mangleBin = manglePath()
if arguments.workDirectory is None:
    workDirectory = tempfile.mkdtemp(prefix='vipersMask', dir=os.getcwd())
else:
    workDirectory = os.path.abspath(arguments.workDirectory)
    os.makedirs(workDirectory, exist_ok=True)
os.chdir(workDirectory)

# Download and unpack the region files.
print('Downloading region files', flush=True)
for regionFile in regionFiles.values():
    if not os.path.exists(regionFile):
        urllib.request.urlretrieve(urlBase+regionFile, regionFile)
    with tarfile.open(regionFile) as archive:
        try:
            archive.extractall(path='regions', filter='data')
        except TypeError:
            # Python < 3.12 lacks extraction filters: check member names before extracting.
            if any(member.name.startswith('/') or '..' in member.name.split('/') or not (member.isfile() or member.isdir()) for member in archive.getmembers()):
                sys.exit(f'makeMask.py: unexpected contents in {regionFile}')
            archive.extractall(path='regions')

# Convert the region files to mangle format.
print('Converting region files to mangle format', flush=True)
regionsToMangle('spectro.vert', [f'regions/vipers_spectro_regions/vipers_pdr1_spectromask_{field}.reg' for field in fields])
for field in fields:
    regionsToMangle(f'photo{field}.vert', [f'regions/vipers_photo_pdr1/vipers_photo_pdr1_{field}.reg'])

# Build the surveyed region.
print('Building the surveyed region', flush=True)
mangle('snap'     , '-iv', 'spectro.vert', 'spectroS.ply')
mangle('pixelize' , pixelization, 'spectroS.ply', 'spectroSP.ply')
mangle('balkanize', 'spectroSP.ply'    , 'maskCombinedB.ply')
mangle('unify'    , 'maskCombinedB.ply', 'maskCombinedBU.ply')

# Build the complement of the surveyed region, as a zero-weight mask.
print('Building the complement of the surveyed region', flush=True)
with open('allsky.pol', 'w') as allSky:
    allSky.write('1 polygons\nsnapped\npolygon 0 ( 0 caps, 1 weight, 0 pixel, 12.566370614359172954 str):\n')
mangle('pixelize' , pixelization, 'allsky.pol', 'allsky.ply')
setWeight('maskCombinedBU.ply', 'maskCombinedBUH.ply', 1, 0)
mangle('balkanize', 'allsky.ply' , 'maskCombinedBUH.ply', 'allskyB.ply')
mangle('unify'    , 'allskyB.ply', 'allskyBU.ply')
mangle('poly2poly', '-k1.0e-16'  , '-j1.0e-16', 'allskyBU.ply', 'allskyBU2.ply')
setWeight('allskyBU2.ply', 'allskyBU2H.ply', 1, 0)

# Build the photometric holes within the surveyed region.
for field in fields:
    print(f'Building the photometric holes in field {field}', flush=True)
    mangle('pixelize' , pixelization, '-iv', f'photo{field}.vert', f'photo{field}.P.ply')
    mangle('snap'     , f'photo{field}.P.ply' , f'photo{field}.PS.ply')
    mangle('balkanize', f'photo{field}.PS.ply', 'allskyBU2H.ply', f'photo{field}.B.ply')
    mangle('unify'    , f'photo{field}.B.ply' , f'photo{field}.BU.ply')
    mangle('poly2poly', '-k1.0e-16', '-j1.0e-16', f'photo{field}.BU.ply', f'photo{field}.BU2.ply')

# Report the solid angles, and copy the masks to the output directory.
toSquareDegrees = (180.0/math.pi)**2
solidAngleSurvey = solidAngle('maskCombinedBU.ply')
solidAngleHoles  = {field: solidAngle(f'photo{field}.BU2.ply') for field in fields}
print(f'Surveyed region: {solidAngleSurvey*toSquareDegrees:.4f} deg^2')
for field in fields:
    print(f'Photometric holes in {field}: {solidAngleHoles[field]*toSquareDegrees:.4f} deg^2')
print(f'Effective area: {(solidAngleSurvey-sum(solidAngleHoles.values()))*toSquareDegrees:.4f} deg^2')
os.makedirs(arguments.outputDirectory, exist_ok=True)
for fileName in ['maskCombinedBU.ply']+[f'photo{field}.BU2.ply' for field in fields]:
    shutil.copy(fileName, arguments.outputDirectory)
print(f'Masks written to {arguments.outputDirectory}')
if not arguments.keep and arguments.workDirectory is None:
    os.chdir('..')
    shutil.rmtree(workDirectory)
