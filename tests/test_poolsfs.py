import numpy as np
import pytest

from pypsass.analysis import Params
from pypsass.counts import InputError
from pypsass.poolsfs import detected, fold, min_reads, pool_sfs


def test_defaults_are_freebayes_ones():
    p = Params()
    assert (p.min_alternate_count, p.min_alternate_fraction) == (2, 0.05)


def test_thresholds():
    assert min_reads(np.array([10, 40, 41, 100]), 2, 0.05).tolist() == [2, 2, 3, 5]
    k = np.array([1, 2, 38, 39])
    assert detected(k, np.full(4, 40), 2, 0.05).tolist() == [False, True, True, False]


def test_fold():
    assert fold(np.array([0.1, 0.2, 0.7])).tolist() == pytest.approx([0.8, 0.2])
    assert fold(np.array([0.1, 0.9])).tolist() == pytest.approx([1.0])


def test_recovers_missed_rare_alleles():
    rng = np.random.default_rng(1)
    n, depth = 10, 60
    truth = 1 / np.arange(1, n)
    truth /= truth.sum()
    j = rng.choice(np.arange(1, n), 100_000, p=truth)
    k = rng.binomial(depth, j / n * 0.999 + (1 - j / n) * 0.001)
    k = k[detected(k, np.full(len(k), depth), 3, 0.05)]
    values, sites = np.unique(k, return_counts=True)
    out = pool_sfs(values, np.full(len(values), depth), sites.astype(float), n, 3, 0.05, 0.001)
    assert out.sum() == pytest.approx(1)
    assert out == pytest.approx(truth, abs=0.015)


def test_no_sites():
    empty = np.array([], dtype=np.int64)
    assert pool_sfs(empty, empty, empty, 4, 2, 0.05, 0.001).tolist() == [0, 0, 0]


@pytest.mark.parametrize(
    "option",
    [
        {"pool_size_female": 0},
        {"min_alternate_count": 0},
        {"min_alternate_fraction": 0.5},
        {"sequencing_error": 0},
    ],
)
def test_validation(option):
    with pytest.raises(InputError):
        Params(**option)
