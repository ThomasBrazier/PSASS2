"""Depth model of sex-linkage, and its combination with the allele-frequency model.

The depth model (section 7 of ``modelling_sex_linked_sites.md``) is a mixture over the windows'
(female, male) log2 relative depths: Gaussian classes with fixed means and one shared covariance,
two uniform sex-limited classes (one pool nearly without reads) and a uniform background.
The integrated model gives each window a joint class, using both the depth density and the
allele-frequency likelihood of the window, assumed independent given the class.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.special import logsumexp

PSEUDO_DEPTH = 0.02  # floor of the relative depth, so that empty windows stay finite
DEPTH_CLASSES = (
    "normal", "x_hemi", "y_specific", "z_hemi", "w_specific", "duplicated", "outlier",
)  # fmt: skip
# a sex-limited window: one pool below LIMITED_ABSENT, the other above LIMITED_PRESENT, whatever
# its copy number (a Y or B chromosome need not have half the autosomal depth)
LIMITED_ABSENT = 0.1
LIMITED_PRESENT = 0.2
# expected (female, male) relative depth of the Gaussian classes; "duplicated" is (kappa, kappa)
_EXPECTED = {
    "normal": (1.0, 1.0),
    "x_hemi": (1.0, 0.5),
    "z_hemi": (0.5, 1.0),
}
# the pool, 0 female or 1 male, that alone has the sequence of a sex-limited class
_LIMITED = {"y_specific": 1, "w_specific": 0}
_GAUSSIAN = [DEPTH_CLASSES.index(c) for c in ("normal", "x_hemi", "z_hemi", "duplicated")]
# uniform background over this range of log2 relative depth, in both pools
_BOX = (float(np.log2(PSEUDO_DEPTH)) - 0.5, 4.0)
_MIN_VARIANCE = 0.01  # log2 units: standard deviation of at least 0.1
_MIN_PROPORTION = 1e-3  # a rare class must stay recognisable
# bounds of the depth of the duplicated class. A collapsed duplicate has at least 2 copies; below
# that the class overlaps the normal one, where it slides when there are few duplicated windows
_KAPPA_BOUNDS = (2.0, 6.0)
MAX_ITERATIONS = 500

# joint classes: (name, system, depth class, frequency term)
# the frequency term is the type whose likelihood applies, or "any": the frequencies do not
# tell the class apart, so the autosomal and the system's likelihoods are averaged
JOINT_CLASSES = (
    ("autosomal", None, "normal", "a"),
    ("xy_young", "xy", "normal", "xy"),
    ("x_hemizygous", "xy", "x_hemi", "any"),
    ("y_specific", "xy", "y_specific", "any"),
    ("zw_young", "zw", "normal", "zw"),
    ("z_hemizygous", "zw", "z_hemi", "any"),
    ("w_specific", "zw", "w_specific", "any"),
    ("duplicated", None, "duplicated", "a"),
    ("outlier", None, "outlier", "any"),
)


def log_depth(rel_depth: np.ndarray) -> np.ndarray:
    with np.errstate(invalid="ignore"):
        return np.log2(np.maximum(rel_depth, PSEUDO_DEPTH))


@dataclass
class DepthMixture:
    proportions: np.ndarray  # in the order of DEPTH_CLASSES
    covariance: np.ndarray  # (2, 2), shared by the Gaussian classes
    kappa: float
    iterations: int

    def as_dict(self) -> dict[str, Any]:
        return {
            "proportions": dict(zip(DEPTH_CLASSES, self.proportions.tolist(), strict=True)),
            "covariance": self.covariance.tolist(),
            "kappa": self.kappa,
            "iterations": self.iterations,
        }


def class_means(kappa: float) -> np.ndarray:
    """(4, 2) log2 means of the Gaussian classes, in the order of ``_GAUSSIAN``."""
    expected = [_EXPECTED.get(DEPTH_CLASSES[c], (kappa, kappa)) for c in _GAUSSIAN]
    return log_depth(np.array(expected))


def limited_pool(female: np.ndarray, male: np.ndarray) -> np.ndarray:
    """1 where only the male pool has the sequence, -1 only the female pool, 0 elsewhere.

    ``female``/``male`` are relative depths; a missing one gives 0.
    """
    with np.errstate(invalid="ignore"):
        male_only = (female < LIMITED_ABSENT) & (male > LIMITED_PRESENT)
        female_only = (male < LIMITED_ABSENT) & (female > LIMITED_PRESENT)
    return male_only.astype(int) - female_only.astype(int)


def log_densities(y: np.ndarray, covariance: np.ndarray, kappa: float) -> np.ndarray:
    """(n, 7) log densities of the log2 depth pairs ``y`` (n, 2) under each depth class.

    The sex-limited classes are uniform over their region and 0 outside it. The background is
    uniform over the rest of the box, so that it does not compete with them.
    """
    inverse = np.linalg.inv(covariance)
    constant = -np.log(2 * np.pi) - 0.5 * np.log(np.linalg.det(covariance))
    out = np.full((len(y), len(DEPTH_CLASSES)), -np.inf)
    for c, mean in zip(_GAUSSIAN, class_means(kappa), strict=True):
        d = y - mean
        out[:, c] = constant - 0.5 * np.einsum("ni,ij,nj->n", d, inverse, d)
    relative = 2.0**y
    limited = limited_pool(relative[:, 0], relative[:, 1])
    area = (np.log2(LIMITED_ABSENT) - _BOX[0]) * (_BOX[1] - np.log2(LIMITED_PRESENT))
    for name, pool in _LIMITED.items():
        inside = limited == (1 if pool == 1 else -1)
        out[inside, DEPTH_CLASSES.index(name)] = -np.log(area)
    rest = (_BOX[1] - _BOX[0]) ** 2 - len(_LIMITED) * area
    out[limited == 0, -1] = -np.log(rest)
    return out


def _normalise(log_values: np.ndarray) -> np.ndarray:
    return np.exp(log_values - logsumexp(log_values, axis=1, keepdims=True))


def fit_depth(y: np.ndarray, kappa: float = 2.0, estimate_kappa: bool = True) -> DepthMixture:
    """EM of the mixture on the finite log2 depth pairs ``y`` (n, 2) of non-overlapping windows."""
    y = y[np.isfinite(y).all(axis=1)]
    n_classes = len(DEPTH_CLASSES)
    proportions = np.full(n_classes, 0.02)
    proportions[0] = 1 - 0.02 * (n_classes - 1)
    covariance = np.eye(2) * 0.06
    iterations = 0
    previous = -np.inf
    while len(y) and iterations < MAX_ITERATIONS:
        iterations += 1
        with np.errstate(divide="ignore"):
            joint = log_densities(y, covariance, kappa) + np.log(proportions)
        norm = logsumexp(joint, axis=1)
        r = np.exp(joint - norm[:, None])
        proportions = np.maximum(r.mean(axis=0), _MIN_PROPORTION)
        proportions /= proportions.sum()
        if estimate_kappa:
            mass = r[:, DEPTH_CLASSES.index("duplicated")]
            if mass.sum() > 1:
                level = (mass @ y).mean() / mass.sum()
                kappa = float(np.clip(2**level, *_KAPPA_BOUNDS))
        scatter = np.zeros((2, 2))
        for c, mean in zip(_GAUSSIAN, class_means(kappa), strict=True):
            d = y - mean
            scatter += (r[:, c, None] * d).T @ d
        gaussian_mass = r[:, _GAUSSIAN].sum()
        if gaussian_mass > 0:
            covariance = scatter / gaussian_mass
            # floor the variances, and keep the matrix well conditioned
            sd = np.sqrt(np.maximum(np.diag(covariance), _MIN_VARIANCE))
            correlation = np.clip(covariance[0, 1] / (sd[0] * sd[1]), -0.9, 0.9)
            covariance = np.outer(sd, sd) * np.array([[1, correlation], [correlation, 1]])
        likelihood = float(norm.sum())
        if likelihood - previous < 1e-8 * max(1.0, abs(likelihood)):
            break
        previous = likelihood
    return DepthMixture(proportions, covariance, kappa, iterations)


def depth_posteriors(y: np.ndarray, mixture: DepthMixture) -> np.ndarray:
    """(n, 7) class posteriors of every window, NaN where a depth is missing."""
    out = np.full((len(y), len(DEPTH_CLASSES)), np.nan)
    present = np.isfinite(y).all(axis=1)
    if present.any():
        joint = log_densities(y[present], mixture.covariance, mixture.kappa)
        out[present] = _normalise(joint + np.log(mixture.proportions))
    return out


def joint_posteriors(
    y: np.ndarray,
    log_freq: np.ndarray,
    mixture: DepthMixture,
    systems: tuple[str, ...],
) -> np.ndarray:
    """(n, 9) posteriors of the joint classes, with a uniform prior over them.

    ``log_freq`` (n, 3) holds each window's mean log likelihood under A, XY and ZW: the log of the
    geometric mean, so a window weighs as one site. It is NaN for windows with too few sites, where
    the gametologous ("young") classes, which only frequencies can show, are left out and the depth
    decides. Classes of systems not in ``systems`` are left out too.
    """
    n = len(y)
    informative = np.isfinite(log_freq[:, 0])
    values = np.where(np.isfinite(log_freq), log_freq, -np.inf)
    values[~informative] = 0.0
    types = {"a": 0, "xy": 1, "zw": 2}
    density = log_densities(np.nan_to_num(y), mixture.covariance, mixture.kappa)
    out = np.full((n, len(JOINT_CLASSES)), -np.inf)
    with np.errstate(divide="ignore", invalid="ignore"):
        for c, (_, system, depth_class, term) in enumerate(JOINT_CLASSES):
            if system is not None and system not in systems:
                continue
            if term == "any":
                used = [0] + [types[s] for s in ((system,) if system else systems)]
                frequency = logsumexp(values[:, used], axis=1) - np.log(len(used))
            else:
                frequency = values[:, types[term]]
            column = frequency + density[:, DEPTH_CLASSES.index(depth_class)]
            if term in ("xy", "zw"):
                column = np.where(informative, column, -np.inf)
            out[:, c] = column
    post = _normalise(out)
    post[~np.isfinite(y).all(axis=1)] = np.nan
    return post


def system_probability(joint: np.ndarray, system: str) -> np.ndarray:
    """P(window is linked to ``system``) from the joint class posteriors."""
    columns = [c for c, entry in enumerate(JOINT_CLASSES) if entry[1] == system]
    return joint[:, columns].sum(axis=1)


def sex_calls(
    joint: np.ndarray, depth: np.ndarray, post_freq: dict[str, np.ndarray], threshold: float
) -> np.ndarray:
    """One word per window, following the decision table of section 7.

    The joint class with the highest posterior, when its group (XY, ZW, or the class itself) reaches
    ``threshold``. Below it, a window whose best class is autosomal is called ``autosomal`` (no
    evidence of sex-linkage), any other one ``uncertain``. Two cases of the table override it: a
    frequency posterior above the threshold with hemizygous depth of the same system
    (``xy_partially_diverged``) or of the other one (``conflict``). ``depth`` are the (n, 7) depth
    posteriors.
    """
    names = np.array([c[0] for c in JOINT_CLASSES], dtype=object)
    present = np.isfinite(joint).all(axis=1)
    calls = np.full(len(joint), None, dtype=object)
    if not present.any():
        return calls
    best = np.argmax(np.nan_to_num(joint), axis=1)
    group = joint[np.arange(len(joint)), best].copy()
    for system in ("xy", "zw"):
        members = [c for c, entry in enumerate(JOINT_CLASSES) if entry[1] == system]
        here = np.isin(best, members)
        group[here] = system_probability(joint, system)[here]
    unsure = np.where(names[best] == "autosomal", "autosomal", "uncertain")
    calls[present] = np.where(group[present] >= threshold, names[best[present]], unsure[present])
    hemi = {
        system: sum(depth[:, DEPTH_CLASSES.index(c)] for c in classes)
        for system, classes in (("xy", ("x_hemi", "y_specific")), ("zw", ("z_hemi", "w_specific")))
    }
    for system, other in (("xy", "zw"), ("zw", "xy")):
        with np.errstate(invalid="ignore"):
            high = post_freq[system] >= threshold
            calls[present & high & (hemi[system] >= threshold)] = f"{system}_partially_diverged"
            calls[present & high & (hemi[other] >= threshold)] = "conflict"
    return calls
