"""Observed female / male histograms and the expected position of each segregation case.

The theory follows Figure 1 and Table 1 of ``modelling_sex_linked_sites.md``. It is written once
here, and stored with the histograms in ``summary.json`` for the figures and the dashboard.
"""

from __future__ import annotations

from typing import Any

import numpy as np

FREQ_BINS = 51  # centres 0, 0.02, ..., 1
DEPTH_BINS = 51  # centres 0, 0.05, ..., 2.5
FREQ_STEP = 0.02
DEPTH_STEP = 0.05

# Expected (female, male) frequency of an allele, linear in f: the ends at f = 0 and f = 1, and
# where to write the label (position, angle in degrees, horizontal justification).
_LINES = (
    # name, system, formula, (x0, y0), (x1, y1), dashed, (label x, label y, angle, hjust)
    ("A", "autosomal", "(f, f)", (0, 0), (1, 1), False, (0.25, 0.28, 45, 0)),
    ("XY1", "XY", "(f, f/2)", (0, 0), (1, 0.5), False, (0.70, 0.31, 26.6, 0)),
    ("XY2", "XY", "(1-f, 1-f/2)", (1, 1), (0, 0.5), True, (0.50, 0.78, 26.6, 0)),
    ("XY3", "XY", "(0, f/2)", (0, 0), (0, 0.5), False, (0.04, 0.24, 90, 0.5)),
    ("XY4", "XY", "(1, 1-f/2)", (1, 1), (1, 0.5), False, (0.96, 0.74, 90, 0.5)),
    ("ZW1", "ZW", "(f/2, f)", (0, 0), (0.5, 1), False, (0.25, 0.42, 63.4, 0)),
    ("ZW2", "ZW", "(1-f/2, 1-f)", (1, 1), (0.5, 0), True, (0.64, 0.15, 0, 0)),
    ("ZW3", "ZW", "(f/2, 0)", (0, 0), (0.5, 0), False, (0.46, 0.025, 0, 1)),
    ("ZW4", "ZW", "(1-f/2, 1)", (1, 1), (0.5, 1), False, (0.54, 0.965, 0, 0)),
)
# fixed X-Y or Z-W differences (f = 1)
_DOTS = (
    ("XY3 / XY2, f = 1", "XY", 0, 0.5),
    ("XY4 / XY1, f = 1", "XY", 1, 0.5),
    ("ZW3 / ZW2, f = 1", "ZW", 0.5, 0),
    ("ZW4 / ZW1, f = 1", "ZW", 0.5, 1),
)
# expected (female, male) relative depth, with a reference built from the homogametic sex
_DEPTH_POINTS = (
    ("normal: autosome, PAR, young XY/ZW", "autosomal", 1, 1),
    ("duplicated / paralog", "autosomal", 2, 2),
    ("X-hemizygous", "XY", 1, 0.5),
    ("Y-specific", "XY", 0, 0.5),
    ("Z-hemizygous", "ZW", 0.5, 1),
    ("W-specific", "ZW", 0.5, 0),
)


def _histogram(x: np.ndarray, y: np.ndarray, step: float, bins: int) -> tuple[np.ndarray, int]:
    """Counts[y bin, x bin] of the points, bins centred on multiples of ``step`` from 0.

    Points with a missing coordinate are ignored. Return also the number of points beyond the
    last bin, which are not counted.
    """
    present = np.isfinite(x) & np.isfinite(y)
    i, j = (np.floor(v[present] / step + 0.5).astype(np.int64) for v in (y, x))
    inside = (i >= 0) & (i < bins) & (j >= 0) & (j < bins)
    counts = np.bincount(i[inside] * bins + j[inside], minlength=bins * bins)
    return counts.reshape(bins, bins), int((~inside).sum())


def frequency_histogram(female: np.ndarray, male: np.ndarray) -> np.ndarray:
    """Counts[male bin, female bin] of the sites' allele frequencies in the two pools."""
    return _histogram(female, male, FREQ_STEP, FREQ_BINS)[0]


def depth_histogram(female: np.ndarray, male: np.ndarray) -> tuple[np.ndarray, int]:
    """Counts[male bin, female bin] of relative depths, and the number outside the range."""
    return _histogram(female, male, DEPTH_STEP, DEPTH_BINS)


def _interval(centre: float, rng: float | tuple[float, float]) -> tuple[float, float]:
    lo, hi = rng if isinstance(rng, tuple) else (centre - rng, centre + rng)
    return max(0.0, lo), min(1.0, hi)


def psass_bands(
    freq_het: float,
    range_het: float | tuple[float, float],
    freq_hom: float,
    range_hom: float | tuple[float, float],
) -> list[dict[str, Any]]:
    """Rectangles of the (female, male) ALT frequencies giving a pool-specific SNP.

    A pool-specific allele is "het" in its pool and "hom" in the other; the rule applies to ALT
    and to REF, whose frequency is one minus that of ALT.
    """
    het, hom = _interval(freq_het, range_het), _interval(freq_hom, range_hom)
    bands = []
    for pool, female, male in (("male", hom, het), ("female", het, hom)):
        for mirrored in (False, True):
            (x0, x1), (y0, y1) = (
                (1 - hi, 1 - lo) if mirrored else (lo, hi) for lo, hi in (female, male)
            )
            bands.append({"pool": pool, "x0": x0, "x1": x1, "y0": y0, "y1": y1})
    return bands


def segregation_summary(
    freq_counts: np.ndarray,
    rel_female: np.ndarray,
    rel_male: np.ndarray,
    bands: list[dict[str, Any]],
) -> dict[str, Any]:
    """The histograms and the theory as plain JSON data."""
    depth_counts, outside = depth_histogram(rel_female, rel_male)
    lines = [
        {
            "name": name, "system": system, "label": f"{name}  {formula}",
            "x0": start[0], "y0": start[1], "x1": end[0], "y1": end[1], "dashed": dashed,
            "label_x": at[0], "label_y": at[1], "angle": at[2], "hjust": at[3],
        }
        for name, system, formula, start, end, dashed, at in _LINES
    ]  # fmt: skip

    def points(table: tuple) -> list[dict[str, Any]]:
        return [{"label": label, "system": s, "x": x, "y": y} for label, s, x, y in table]

    return {
        "frequencies": {
            "step": FREQ_STEP,
            "counts": freq_counts.astype(int).tolist(),
            "n_sites": int(freq_counts.sum()),
        },
        "depth": {
            "step": DEPTH_STEP,
            "counts": depth_counts.tolist(),
            "n_windows": int(depth_counts.sum()),
            "n_outside": outside,
        },
        "lines": lines,
        "dots": points(_DOTS),
        "depth_points": points(_DEPTH_POINTS),
        "bands": bands,
    }
