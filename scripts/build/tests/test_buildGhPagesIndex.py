"""Tests for the dashboard status rules of the convergence validations in the gh-pages index builder."""

import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import buildGhPagesIndex as index  # noqa: E402

RATIO = {"tolerance": 0.05, "significance": 3.0, "count_fail": 3, "exclude": ["massResolution"]}
DISTRIBUTION = {"tolerance_warn": 0.02, "tolerance_fail": 0.05, "significance": 3.0,
                "exclude": ["massResolutionFractional"]}


def valid(results):
    return {"data": {"results": results}}


def ratio_entry(ratio, error):
    return {"redshift": 0.0, "mass": list(range(len(ratio))), "ratio": ratio, "error": error}


def ratio_status(results):
    return index.AGGREGATORS["convergenceRatio"](valid(results), {}, RATIO)


def test_ratio_within_tolerance_passes_however_significant():
    # A 2% difference measured to 0.01% is 200 sigma, but is too small to matter.
    status, detail, _ = ratio_status({"accretionLimit": [ratio_entry([0.02, -0.02], [1.0e-4, 1.0e-4])]})
    assert status == "ok", detail


def test_ratio_beyond_tolerance_passes_if_not_significant():
    # A 30% difference in a sparsely populated bin, but only 2 sigma.
    status, detail, _ = ratio_status({"mergeProbability": [ratio_entry([0.30], [0.15])]})
    assert status == "ok", detail


def test_ratio_one_discrepant_point_warns():
    status, detail, value = ratio_status({
        "accretionLimit":   [ratio_entry([0.0, 0.0], [0.01, 0.01])],
        "mergeProbability": [ratio_entry([0.0, 0.10], [0.01, 0.01])],
    })
    assert status == "warn"
    assert detail.startswith("1/2 warn: mergeProbability (1 point)")
    assert value == 1


def test_ratio_discrepant_points_are_counted_across_redshifts():
    # Two discrepant points at one redshift and one at another make three: a failure.
    status, detail, _ = ratio_status({"massThreshold": [ratio_entry([0.10, -0.10], [0.01, 0.01]),
                                                        ratio_entry([0.10], [0.01])]})
    assert status == "fail"
    assert "massThreshold (3 points)" in detail


def test_ratio_excluded_analysis_is_ignored():
    status, detail, _ = ratio_status({
        "massResolution": [{"redshift": 0.0, "resolutions": [ratio_entry([0.5] * 5, [0.01] * 5)]}],
        "accretionLimit": [ratio_entry([0.0], [0.01])],
    })
    assert status == "ok", detail
    assert "all 1 analyses" in detail


def test_ratio_non_finite_points_are_ignored():
    status, detail, _ = ratio_status({"accretionLimit": [ratio_entry([math.nan, 0.5, None], [0.01, math.inf, 0.01])]})
    assert status == "ok", detail


def test_ratio_without_data_is_unknown():
    assert ratio_status({})[0] == "unknown"
    assert ratio_status({"massResolution": [ratio_entry([0.5], [0.01])]})[0] == "unknown"


EDGES = [0.0, 1.0, 2.0, 3.0, 4.0]


def distribution_entry(pdf, error, pdf_default, error_default):
    return {"radius": EDGES, "pdf": pdf, "error": error, "pdfDefault": pdf_default, "errorDefault": error_default}


def distribution_status(results):
    return index.AGGREGATORS["convergenceDistribution"](valid(results), {}, DISTRIBUTION)


def test_distribution_mean_and_error():
    # Mean of bin centers 0.5 and 1.5 weighted equally is 1.0; each bin contributes (0.5 * 0.1 / 2)^2 to the variance.
    mean, error = index._distribution_mean([0.0, 1.0, 2.0], [1.0, 1.0], [0.1, 0.1])
    assert mean == pytest.approx(1.0)
    assert error == pytest.approx(math.sqrt(2.0) * 0.025)
    assert index._distribution_mean([0.0, 1.0], [0.0], [0.1]) is None


def test_distribution_identical_passes():
    pdf = [0.1, 0.4, 0.4, 0.1]
    status, detail, value = distribution_status({"accretionLimit": distribution_entry(pdf, [0.01] * 4, pdf, [0.01] * 4)})
    assert status == "ok", detail
    assert value == pytest.approx(0.0)


@pytest.mark.parametrize("weight, expected", [
    # Moving weight from the lowest to the highest bin shifts the mean by 3 * weight / (sum of the pdf).
    (0.005, "ok"),    # Shift 0.015: within the warning tolerance.
    (0.010, "warn"),  # Shift 0.030: beyond the warning tolerance only.
    (0.030, "fail"),  # Shift 0.090: beyond the failure tolerance.
])
def test_distribution_shift_is_classified_by_tolerance(weight, expected):
    pdf_default = [0.1, 0.4, 0.4, 0.1]
    pdf = [0.1 - weight, 0.4, 0.4, 0.1 + weight]
    status, detail, value = distribution_status({"massThreshold": distribution_entry(pdf, [1.0e-4] * 4, pdf_default, [1.0e-4] * 4)})
    assert status == expected, detail
    assert value == pytest.approx(3.0 * weight)


def test_distribution_large_shift_passes_if_not_significant():
    pdf_default = [0.1, 0.4, 0.4, 0.1]
    pdf = [0.07, 0.4, 0.4, 0.13]
    status, detail, _ = distribution_status({"massThreshold": distribution_entry(pdf, [0.1] * 4, pdf_default, [0.1] * 4)})
    assert status == "ok", detail


def test_distribution_excluded_analysis_is_ignored():
    status, detail, _ = distribution_status({
        "massResolutionFractional": [{"massTrees": 1.0e10, "results": []}],
        "accretionLimit": distribution_entry([0.1, 0.4, 0.4, 0.1], [0.01] * 4, [0.1, 0.4, 0.4, 0.1], [0.01] * 4),
    })
    assert status == "ok", detail
    assert "all 1 analyses" in detail


def test_results_status_reads_a_results_file(tmp_path):
    results = tmp_path / "results.json"
    results.write_text("window.VALIDATION_DATA = " + json.dumps(
        {"commit": {"id": "a" * 40}, "results": {"mergeProbability": [ratio_entry([0.0, 0.10], [0.01, 0.01])]}}))
    manifest = {"metrics": {"mergerTreeConvergence": dict(RATIO, aggregator="convergenceRatio")}}
    status, detail = index.results_status(manifest, {}, "mergerTreeConvergence", results)
    assert status == "warn", detail
    assert index.results_status(manifest, {}, "notListed", results)[0] == "unknown"


def test_manifest_configures_the_convergence_metrics():
    manifest = index.load_manifest(Path(__file__).resolve().parents[1] / "ghPagesMetricsManifest.yml")
    metrics = manifest["metrics"]
    assert metrics["mergerTreeConvergence"]["aggregator"] == "convergenceRatio"
    assert metrics["concentrationConvergence"]["aggregator"] == "convergenceDistribution"
    for name in ("mergerTreeConvergence", "concentrationConvergence"):
        assert metrics[name]["aggregator"] in index.AGGREGATORS
