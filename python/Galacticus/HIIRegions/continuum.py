"""Separate the components of the continuum computed by Cloudy, for use in making tables of nebular emission.

These functions are used by `scripts/ssps/createEmissionLinesTable.py`.

Andrew Benson, Claude (28-December-2026)
"""
import numpy as np

__all__ = [
    'columnsRaw',
    'nebularContinuum',
    'scatteredUnreflected',
]

# Columns of the file written by Cloudy's `save raw continuum` command that are used here. All are photon fluxes per cell of
# Cloudy's energy mesh, so only their ratios (at a given energy) are meaningful without knowing the widths of the cells.
columnsRaw = {
    'linesReflected'    :  4,
    'incidentReflected' :  5,
    'continuumReflected':  6,
    'linesOutward'      :  8,
    'continuumOutward'  : 10
}


def _fraction(part, total):
    """Return `part`/`total`, or zero where `total` is zero."""
    return np.divide(part, total, out=np.zeros(np.shape(total)), where=total > 0.0)


def nebularContinuum(outward, reflected, raw):
    """Return the nebular continuum, the line emission, and the reflected incident light from a Cloudy model.

    Cloudy's `save continuum` command gives the total outward emission, and the total reflected light, each of which includes
    lines, and (for reflected light) incident light scattered back toward the source. It gives the lines too, but these can not
    simply be subtracted: all values have just four significant figures, and a strong line can be thousands of times brighter than
    the continuum in the same cell, so the difference is dominated by rounding error (and is negative in some cells). Instead, the
    fraction of the total in each component is found from the output of the `save raw continuum` command, which gives each
    separately.

    Arguments are the `outward` and `reflected` columns of `save continuum`, and the array of `save raw continuum` output (with
    the energy in the first column). In spherical geometry there is no reflected light. All values returned are in the units of the
    first two arguments.
    """
    component         = {name: raw[:, column] for name, column in columnsRaw.items()}
    outwardRaw        = component['linesOutward'  ]+component['continuumOutward'  ]
    reflectedRaw      = component['linesReflected']+component['continuumReflected']+component['incidentReflected']
    continuum         = outward  *_fraction(component['continuumOutward'  ], outwardRaw  ) \
                       +reflected*_fraction(component['continuumReflected'], reflectedRaw)
    lines             = outward  *_fraction(component['linesOutward'      ], outwardRaw  ) \
                       +reflected*_fraction(component['linesReflected'    ], reflectedRaw)
    incidentReflected = reflected*_fraction(component['incidentReflected' ], reflectedRaw)
    return continuum, lines, incidentReflected


def scatteredUnreflected(incident, incidentReflected, depthAbsorption, depthScattering):
    """Return an estimate of the incident light that is scattered out of the beam, but that Cloudy does not count as reflected.

    In open geometry Cloudy removes all scattered light from the transmitted beam, but adds only a fraction E₂(τ) of it to the
    reflected continuum, where τ is the absorption optical depth to the illuminated face. (See `RT_continuum()`, in
    `rt_continuum.cpp`.) The remainder is neither transmitted, reflected, nor used to heat the cloud, so must not be counted as
    having been absorbed.

    The total light scattered is estimated from the absorption and scattering optical depths through the cloud, by assuming that
    the ratio of the two opacities is the same at all depths.
    """
    depth     = depthAbsorption+depthScattering
    scattered = -incident*np.expm1(-depth)*_fraction(depthScattering, depth)
    return np.maximum(scattered-incidentReflected, 0.0)
