import numpy as np
import pytest

from pypsass.analysis import Params, site_stats
from pypsass.counts import ContigCounts
from pypsass.segregation import (
    depth_histogram,
    frequency_histogram,
    psass_bands,
    segregation_summary,
)


def test_frequency_histogram():
    counts = frequency_histogram(np.array([0, 0.5, 1, np.nan]), np.array([1, 0.5, 0, 0.5]))
    assert counts.shape == (51, 51) and counts.sum() == 3
    assert counts[50, 0] == counts[25, 25] == counts[0, 50] == 1  # [male, female]


def test_depth_histogram():
    counts, outside = depth_histogram(np.array([0, 1, 2.5, 3, np.nan]), np.array([0.5, 1, 2, 1, 1]))
    assert outside == 1 and counts.sum() == 3
    assert counts[10, 0] == counts[20, 20] == counts[40, 50] == 1


EXPECTED = {  # Table 1: (female, male) frequency for f
    "A": lambda f: (f, f),
    "XY1": lambda f: (f, f / 2),
    "XY2": lambda f: (1 - f, 1 - f / 2),
    "XY3": lambda f: (0, f / 2),
    "XY4": lambda f: (1, 1 - f / 2),
    "ZW1": lambda f: (f / 2, f),
    "ZW2": lambda f: (1 - f / 2, 1 - f),
    "ZW3": lambda f: (f / 2, 0),
    "ZW4": lambda f: (1 - f / 2, 1),
}


def test_theory_lines():
    empty = np.array([])
    lines = segregation_summary(np.zeros((51, 51)), empty, empty, [])["lines"]
    assert [line["name"] for line in lines] == list(EXPECTED)
    for line in lines:
        assert (line["x0"], line["y0"]) == EXPECTED[line["name"]](0)
        assert (line["x1"], line["y1"]) == EXPECTED[line["name"]](1)


@pytest.mark.parametrize("ranges", [(0.15, 0.05), ((0.3, 0.6), (0.9, 1.0))])
def test_bands_match_site_stats(ranges):
    params = Params(range_het=ranges[0], range_hom=ranges[1])
    depth = 97  # prime, so that no frequency falls on a band edge
    k = np.arange(depth + 1)
    alt_f, alt_m = (a.ravel() for a in np.meshgrid(k, k))
    n = len(alt_f)
    counts = ContigCounts(
        "c",
        np.arange(1, n + 1),
        np.full(n, "A", dtype=object),
        np.full(n, "G", dtype=object),
        np.column_stack([depth - alt_f, alt_f]),
        np.column_stack([depth - alt_m, alt_m]),
    )
    stats = site_stats(counts, params)
    bands = psass_bands(params.freq_het, ranges[0], params.freq_hom, ranges[1])
    x, y = alt_f / depth, alt_m / depth
    for pool in ("female", "male"):
        inside = np.any(
            [
                (x >= b["x0"]) & (x <= b["x1"]) & (y >= b["y0"]) & (y <= b["y1"])
                for b in bands
                if b["pool"] == pool
            ],
            axis=0,
        )
        assert np.array_equal(inside, getattr(stats, f"{pool}_specific"))
