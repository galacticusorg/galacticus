"""Tests of the separation of the components of the continuum computed by Cloudy."""
import numpy as np
import pytest

from Galacticus.HIIRegions.continuum import columnsRaw, nebularContinuum, scatteredUnreflected


def asPrinted(values):
    """Round values to the four significant figures written by Cloudy."""
    return np.array([float(f"{value:.3e}") for value in np.ravel(values)]).reshape(np.shape(values))


@pytest.fixture
def model():
    """A synthetic model, in which lines are up to 10⁴ times brighter than the continuum, and most cells have no line."""
    random    = np.random.default_rng(8422)
    count     = 2000
    continuum = 10.0**random.uniform(-2.0, 0.0, (2, count))
    lines     = continuum*10.0**random.uniform(0.0, 4.0, (2, count))*(random.uniform(size=(2, count)) < 0.3)
    incident  = 10.0**random.uniform(-1.0, 2.0, count)
    # Convert to photon fluxes per cell, by dividing by an arbitrary factor for each cell.
    factor    = 10.0**random.uniform(-15.0, -10.0, count)
    raw       = np.zeros((count, 11))
    raw[:, columnsRaw['continuumOutward'  ]] = continuum[0]/factor
    raw[:, columnsRaw['continuumReflected']] = continuum[1]/factor
    raw[:, columnsRaw['linesOutward'      ]] = lines    [0]/factor
    raw[:, columnsRaw['linesReflected'    ]] = lines    [1]/factor
    raw[:, columnsRaw['incidentReflected' ]] = incident    /factor
    return {
        "continuum": continuum                               ,
        "lines"    : lines                                   ,
        "incident" : incident                                ,
        "outward"  : asPrinted(continuum[0]+lines[0]         ),
        "reflected": asPrinted(continuum[1]+lines[1]+incident),
        "raw"      : asPrinted(raw)
    }


def test_components(model):
    # Each component is recovered to the precision with which Cloudy writes its output, even under strong lines.
    continuum, lines, incidentReflected = nebularContinuum(model['outward'], model['reflected'], model['raw'])
    assert continuum         == pytest.approx(np.sum(model['continuum'], axis=0), rel=2.0e-3)
    assert lines             == pytest.approx(np.sum(model['lines'    ], axis=0), rel=2.0e-3)
    assert incidentReflected == pytest.approx(       model['incident' ]         , rel=2.0e-3)
    assert np.all(continuum > 0.0)


def test_subtraction_is_not_precise(model):
    # Subtracting lines (and reflected incident light) from the totals, as was once done, fails: the outward continuum can be lost
    # entirely, and the reflected continuum can be negative. This checks that the test above is demanding.
    outward   = model['outward'  ]-asPrinted(model['lines'][0])
    reflected = model['reflected']-asPrinted(model['lines'][1])-asPrinted(model['incident'])
    assert np.max(np.abs(outward/model['continuum'][0]-1.0)) >= 1.0
    assert np.any(reflected < 0.0)


def test_empty_cells():
    # Cells with no light have none in any component.
    for component in nebularContinuum(np.zeros(3), np.zeros(3), np.zeros((3, 11))):
        assert np.all(component == 0.0)


def test_no_reflection_in_spherical_geometry(model):
    raw = model['raw'].copy()
    raw[:, [columnsRaw[name] for name in ('linesReflected', 'incidentReflected', 'continuumReflected')]] = 0.0
    continuum, _, incidentReflected = nebularContinuum(model['outward'], np.zeros(len(raw)), raw)
    assert continuum == pytest.approx(model['continuum'][0], rel=2.0e-3)
    assert np.all(incidentReflected == 0.0)


def cloudyScattering(depthAbsorption, depthScattering, zones=20000):
    """Follow a beam of unit flux through a cloud in the way that Cloudy does, for a fixed ratio of the opacities.

    Returns the transmitted, absorbed, and reflected light.
    """
    from scipy.special import expn
    dAbsorption = depthAbsorption/zones
    dScattering = depthScattering/zones
    flux, absorbed, reflected = 1.0, 0.0, 0.0
    for zone in range(zones):
        fluxNew    = flux*np.exp(-dAbsorption)
        absorbed  += flux-fluxNew
        flux       = fluxNew/(1.0+dScattering)
        reflected += flux*dScattering*expn(2, (zone+1)*dAbsorption)
    return flux, absorbed, reflected


@pytest.mark.parametrize("depthAbsorption,depthScattering", [(0.01, 0.01), (0.5, 0.3), (1.0, 2.0), (5.0, 5.0), (0.0, 1.0), (1.0, 0.0)])
def test_scattered_light_closes_energy_budget(depthAbsorption, depthScattering):
    # The light that is not transmitted, reflected, or lost must equal that absorbed.
    transmitted, absorbed, reflected = cloudyScattering(depthAbsorption, depthScattering)
    lost = scatteredUnreflected(np.ones(1), np.array([reflected]), np.array([depthAbsorption]), np.array([depthScattering]))[0]
    assert 1.0-transmitted-reflected-lost == pytest.approx(absorbed, abs=1.0e-3)


def test_nothing_lost_without_optical_depth():
    assert np.all(scatteredUnreflected(np.ones(4), np.zeros(4), np.zeros(4), np.zeros(4)) == 0.0)
