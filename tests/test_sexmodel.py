"""The sex-linkage models: frequency, depth, integrated, and the whole run on simulated data."""

import json

import numpy as np
import pandas as pd
import pytest
from scipy.stats import binom

from pypsass.analysis import Params, run_analysis
from pypsass.counts import ContigCounts, InputError
from pypsass.depthmodel import (
    DEPTH_CLASSES,
    JOINT_CLASSES,
    depth_posteriors,
    fit_depth,
    joint_posteriors,
    log_depth,
    sex_calls,
    system_probability,
)
from pypsass.sexmodel import (
    FitOptions,
    PoolModel,
    calibrate,
    fit_all,
    log_likelihoods,
    model_sites,
    pool_overdispersion,
    posterior_settings,
    select_model,
    site_posteriors,
    type_posteriors,
)
from pypsass.simulate import GenomeDesign, SiteDesign, simulate_genome, simulate_sites

SWAP = [2, 3, 0, 1]


def simulated(seed=0, **design):
    values = {"n_sites": 4000, "size_female": 10, "size_male": 10, "depth": 40, **design}
    return simulate_sites(SiteDesign(**values), np.random.default_rng(seed))


def fitted(counts, pools=None, models=("m0", "xy", "zw")):
    pools, options, info = calibrate(counts, pools or PoolModel(), FitOptions())
    return fit_all(counts, pools, options, models), pools, info


def test_model_sites_keeps_the_two_most_read_alleles():
    female = np.array([[10, 0, 2], [3, 9, 8], [20, 1, 0], [20, 0, 0], [4, 4, 0]])
    male = np.array([[5, 0, 5], [0, 5, 7], [20, 0, 0], [20, 0, 0], [10, 10, 0]])
    counts = ContigCounts(
        "c", np.arange(1, 6), np.array(["A"] * 5, dtype=object),
        np.array(["C,G"] * 5, dtype=object), female, male,
    )  # fmt: skip
    sites = model_sites(counts, min_depth=10, min_minor_reads=2)
    # site 3 has one minor read, site 4 none, site 5 too few female reads
    assert sites.pos.tolist() == [1, 2]
    assert sites.allele_a.tolist() == ["A", "G"]
    assert sites.allele_b.tolist() == ["G", "C"]
    assert sites.counts().tolist() == [[2, 12, 5, 10], [9, 17, 5, 12]]


def test_exact_likelihood_matches_a_direct_sum():
    counts = np.array([[3, 20, 9, 30]])
    log_m, f = log_likelihoods(counts, 0.01, 0.0, PoolModel(4, 6, "exact"))
    # XY1: females hold 8 X, males 6 X and 6 Y fixed for a
    c_f, c_m = np.arange(9), np.arange(7)
    reads = lambda k, n, x: binom.pmf(k, n, 0.01 + x * 0.98)  # noqa: E731
    female = (binom.pmf(c_f, 8, f[0, 1]) * reads(3, 20, c_f / 8)).sum()
    male = (binom.pmf(c_m, 6, f[0, 1]) * reads(9, 30, c_m / 12)).sum()
    assert log_m[0, 1] == pytest.approx(np.log(female * male))


@pytest.mark.parametrize(
    "pools", [PoolModel(), PoolModel(10, 30), PoolModel(10, 30, "betabinomial")]
)
def test_swapping_the_pools_exchanges_xy_and_zw(pools):
    counts, _ = simulated(pi_xy=0.05)
    straight, _, _ = fitted(counts, pools)
    swapped, _, _ = fitted(counts[:, SWAP], pools.swapped())
    for here, there in (("xy", "zw"), ("zw", "xy"), ("m0", "m0")):
        assert straight[here].log_likelihood == pytest.approx(swapped[there].log_likelihood)
        assert straight[here].pi["xy"] == pytest.approx(swapped[there].pi["zw"], abs=1e-9)


@pytest.mark.parametrize("size", [5, 20])
def test_overdispersion_estimate_recovers_the_pool_sampling(size):
    counts, _ = simulated(n_sites=20_000, size_female=size, size_male=size, pi_xy=0.0)
    assert pool_overdispersion(counts, 0.001) == pytest.approx(1 / (2 * size), rel=0.15)


@pytest.mark.parametrize("known", [True, False])
@pytest.mark.parametrize("size,depth", [(5, 50), (10, 50), (20, 20)])
def test_no_sex_chromosome_is_preferred_without_sex_linkage(known, size, depth):
    counts, _ = simulated(size_female=size, size_male=size, depth=depth, pi_xy=0.0)
    fits, _, _ = fitted(counts, PoolModel(size, size) if known else PoolModel())
    assert select_model(fits, "auto") == "m0"
    assert fits["xy"].pi["xy"] < 0.01
    assert fits["zw"].pi["zw"] < 0.01


@pytest.mark.parametrize("known", [True, False])
def test_xy_proportion_is_recovered(known):
    counts, truth = simulated(n_sites=20_000, size_female=20, size_male=20, pi_xy=0.02, rho=0.5)
    fits, _, _ = fitted(counts, PoolModel(20, 20) if known else PoolModel())
    assert select_model(fits, "auto") == "xy"
    assert fits["xy"].pi["xy"] == pytest.approx((truth > 0).mean(), rel=0.35)


def test_rho_follows_the_share_of_x_polymorphic_sites():
    # biased upwards (rare Y alleles look autosomal), so only the order is checked
    rho = []
    for truth in (0.1, 0.9):
        counts, _ = simulated(n_sites=20_000, size_female=20, size_male=20, pi_xy=0.05, rho=truth)
        rho.append(fitted(counts, PoolModel(20, 20))[0]["xy"].rho["xy"])
    assert rho[1] > rho[0] + 0.3


def test_window_posteriors_separate_sex_linked_windows():
    counts, truth = simulated(n_sites=20_000, size_female=20, size_male=20, pi_xy=0.05)
    fits, pools, _ = fitted(counts, PoolModel(20, 20), ("m0", "xy", "zw", "both"))
    sites = site_posteriors(counts, posterior_settings(fits, "auto", "xy"), pools)
    k = len(counts) // 50
    post = type_posteriors(sites.log_b[: k * 50].reshape(k, 50, 3).mean(axis=1), ("xy", "zw"))
    share = (truth[: k * 50] > 0).reshape(k, 50).mean(axis=1)
    assert np.median(post[share == 1, 1]) > 0.6
    assert np.quantile(post[share == 0, 1], 0.99) < 0.4
    # sites: prior-weighted posteriors of the autosomal sites are low
    assert sites.prior[truth == 0, 1].mean() < 0.03


def depth_windows(rng, expected, n):
    return log_depth(np.array(expected) * rng.lognormal(0, 0.08, (n, 2)))


def test_depth_classes():
    rng = np.random.default_rng(0)
    y = np.vstack(
        [
            depth_windows(rng, (1, 1), 300),
            depth_windows(rng, (1, 0.5), 20),
            depth_windows(rng, (0.001, 0.5), 10),
            depth_windows(rng, (2, 2), 10),
            [[np.nan, np.nan]],
        ]
    )
    post = depth_posteriors(y, fit_depth(y))
    best = np.array(DEPTH_CLASSES)[np.argmax(np.nan_to_num(post[:-1]), axis=1)]
    assert (best[:300] == "normal").mean() > 0.99
    assert (best[300:320] == "x_hemi").all()
    assert (best[320:330] == "y_specific").all()
    assert (best[330:] == "duplicated").all()
    assert np.isnan(post[-1]).all()


@pytest.mark.parametrize(("system", "own"), [("xy", "y_specific"), ("zw", "w_specific")])
def test_sex_limited_depth_allows_leakage_and_any_copy_number(system, own):
    rng = np.random.default_rng(2)
    # (female, male): the absent pool keeps a few mismapped reads, the copy number varies
    limited = np.column_stack([rng.uniform(0, 0.09, 40), rng.uniform(0.22, 2.5, 40)])
    if system == "zw":
        limited = limited[:, ::-1]
    hemi = (1, 0.5) if system == "xy" else (0.5, 1)
    y = np.vstack(
        [depth_windows(rng, (1, 1), 300), depth_windows(rng, hemi, 20), log_depth(limited)]
    )
    mixture = fit_depth(y)
    best = np.array(DEPTH_CLASSES)[np.argmax(depth_posteriors(y, mixture), axis=1)]
    assert (best[300:320] == ("x_hemi" if system == "xy" else "z_hemi")).all()
    assert (best[320:] == own).all()
    joint = joint_posteriors(y, np.full((len(y), 3), np.nan), mixture, ("xy", "zw"))
    assert (system_probability(joint, system)[320:] > 0.99).all()


def test_duplicated_class_stays_away_from_normal_depth():
    # a wide spread and no duplicated window: the duplicated level must not slide onto normal depth
    y = log_depth(np.random.default_rng(3).lognormal(0, 0.16, (5000, 2)))
    mixture = fit_depth(y)
    assert mixture.kappa >= 2
    joint = joint_posteriors(y, np.full((len(y), 3), np.nan), mixture, ("xy", "zw"))
    names = np.array([c[0] for c in JOINT_CLASSES])
    assert (names[joint.argmax(axis=1)] == "duplicated").mean() < 0.005


def test_integrated_posterior_limits():
    rng = np.random.default_rng(1)
    y_normal = depth_windows(rng, (1, 1), 200)
    mixture = fit_depth(y_normal)
    normal, hemi = np.array([0.0, 0.0]), np.array([0.0, -1.0])
    # mean log likelihoods under A, XY, ZW: favouring XY, uninformative sites, no sites
    favour_xy, none = [-3.0, -1.5, -4.0], [np.nan] * 3
    y = np.array([normal, hemi, hemi, normal])
    log_freq = np.array([favour_xy, favour_xy, none, none])
    joint = joint_posteriors(y, log_freq, mixture, ("xy", "zw"))
    xy = system_probability(joint, "xy")
    # with normal depth: the frequency posterior
    frequency = type_posteriors(np.array([favour_xy]), ("xy", "zw"))[0, 1]
    assert xy[0] == pytest.approx(frequency, abs=1e-3)
    assert xy[1] > 0.99 and xy[2] > 0.99  # hemizygous depth, with or without sites
    assert xy[3] < 0.01  # normal depth without sites: nothing says sex-linked
    assert joint.sum(axis=1) == pytest.approx(1)
    only_xy = joint_posteriors(y, log_freq, mixture, ("xy",))
    assert (system_probability(only_xy, "zw") == 0).all()

    depth = depth_posteriors(y, mixture)
    post_freq = {"xy": np.array([0.9, 0.9, np.nan, np.nan]), "zw": np.full(4, np.nan)}
    calls = sex_calls(joint, depth, post_freq, 0.8)
    assert calls.tolist() == [
        "uncertain", "xy_partially_diverged", "x_hemizygous", "autosomal",
    ]  # fmt: skip


def test_joint_classes_cover_every_depth_class():
    assert {entry[2] for entry in JOINT_CLASSES} == set(DEPTH_CLASSES)


@pytest.mark.parametrize(
    "values",
    [
        {"sex_model": "yes"},
        {"sex_likelihood": "other"},
        {"overdispersion": 0.7},
        {"min_minor_reads": 0},
        {"min_model_sites": 0},
        {"posterior_threshold": 0.2},
        {"bootstrap": -1},
        {"sex_min_block": 0},
    ],
)
def test_sex_model_parameters_are_checked(values):
    with pytest.raises(InputError):
        Params(**values)


GENOME = GenomeDesign(autosome_length=300_000, snp_spacing=400)
PARAMS = Params(window_size=20_000, output_resolution=10_000, pool_size_female=20,
                pool_size_male=20)  # fmt: skip


def by_region(windows: pd.DataFrame, regions) -> pd.Series:
    """The kind of region each window lies in entirely, else "edge"."""
    kind = pd.Series("edge", index=windows.index)
    for region in regions:
        inside = (
            (windows["contig"] == region.contig)
            & (windows["start"] > region.start)
            & (windows["end"] <= region.end)
        )
        kind[inside] = region.kind
    return kind


@pytest.fixture(scope="module", params=["xy", "zw"])
def synthetic(request, tmp_path_factory):
    tmp = tmp_path_factory.mktemp(request.param)
    design = GenomeDesign(**{**GENOME.__dict__, "system": request.param})
    genome = simulate_genome(tmp, design)

    def run(name, threads=1, **changes):
        params = Params(**{**PARAMS.__dict__, **changes})
        return run_analysis(
            genome.vcf, "F", "M", genome.female_bam, genome.male_bam, tmp / name, params,
            plot=False, progress=False, threads=threads,
        )  # fmt: skip

    return request.param, genome, run


def test_synthetic_genome_is_recovered(synthetic):
    system, genome, run = synthetic
    other = {"xy": "zw", "zw": "xy"}[system]
    out = run("auto", bootstrap=2)
    windows = pd.read_csv(out.windows, sep="\t")
    windows["kind"] = by_region(windows, genome.regions)
    median = windows.groupby("kind")[
        [f"post_freq_{system}", f"post_depth_{system}", f"post_joint_{system}",
         f"post_joint_{other}", f"log10_bf_{system}"]
    ].median()  # fmt: skip
    young, old, auto, par = (median.loc[k] for k in ("young", "old", "autosome", "par"))
    # frequencies find the young stratum, depth the old one, the integrated model both
    assert young[f"post_freq_{system}"] > max(auto[f"post_freq_{system}"], 0.2) + 0.3
    assert young[f"post_freq_{system}"] > par[f"post_freq_{system}"] + 0.3
    assert young[f"log10_bf_{system}"] > 0 > auto[f"log10_bf_{system}"]
    assert young[f"post_depth_{system}"] < 0.05
    assert old[f"post_depth_{system}"] > 0.95
    assert old[f"post_joint_{system}"] > 0.95
    assert young[f"post_joint_{system}"] > 0.5 > auto[f"post_joint_{system}"]
    assert old[f"post_joint_{other}"] < 0.05

    calls = windows.groupby("kind")["sex_call"].agg(lambda c: c.value_counts().index[0])
    assert calls[["autosome", "par", "young", "old"]].tolist() == [
        "autosomal", "autosomal", f"{system}_young",
        {"xy": "x_hemizygous", "zw": "z_hemizygous"}[system],
    ]  # fmt: skip
    summary = json.loads(out.summary.read_text())["sex_model"]
    assert summary["selected"] == system
    assert summary["models"][system]["delta_bic"] < -10
    assert summary["bootstrap"]["delta_bic"][system]["p_value"] == pytest.approx(1 / 3)
    # the reference of the synthetic genome holds only the X (Z)
    verdict = json.loads(out.summary.read_text())["sex_system"]
    assert verdict["system"] == system.upper()
    assert verdict["genome_sex"] == "homogametic"
    assert verdict["reference_sex"] == {"xy": "female", "zw": "male"}[system]
    assert f"system\t{system.upper()}" in out.qc.read_text()
    sites = pd.read_csv(out.sex_sites, sep="\t")
    assert {"contig", "pos", "post_auto", "post_xy", "post_zw", "best_subtype"} <= set(sites)
    assert len(sites) == summary["n_sites"]


def test_synthetic_results_do_not_depend_on_threads_or_chunks(synthetic, monkeypatch):
    _, _, run = synthetic
    one = run("one")
    monkeypatch.setattr("pypsass.analysis.CHUNK_BP", 40_000)
    many = run("many", threads=2)
    for name in ("windows", "sex_sites"):
        pd.testing.assert_frame_equal(
            pd.read_csv(getattr(one, name), sep="\t"), pd.read_csv(getattr(many, name), sep="\t")
        )


@pytest.mark.parametrize(("system", "call"), [("xy", "y_specific"), ("zw", "w_specific")])
def test_limited_contig_with_mismapped_reads(system, call, tmp_path):
    design = GenomeDesign(
        **{**GENOME.__dict__, "system": system, "limited_length": 100_000, "mismap": 0.3}
    )
    genome = simulate_genome(tmp_path / "genome", design)

    def calls(min_map_quality):
        params = Params(**{**PARAMS.__dict__, "min_map_quality": min_map_quality})
        out = run_analysis(
            genome.vcf, "F", "M", genome.female_bam, genome.male_bam,
            tmp_path / str(min_map_quality), params, plot=False, progress=False,
        )  # fmt: skip
        windows = pd.read_csv(out.windows, sep="\t")
        verdicts[min_map_quality] = json.loads(out.summary.read_text())["sex_system"]
        return windows[windows["contig"] == "chrB"]["sex_call"]

    verdicts = {}
    assert (calls(20) == call).mean() > 0.9
    # sex-limited sequence in the reference: it is that of the heterogametic sex
    assert verdicts[20]["system"] == system.upper()
    assert verdicts[20]["genome_sex"] == "heterogametic"
    assert verdicts[20]["reference_sex"] == {"xy": "male", "zw": "female"}[system]
    # without the filter, the mismapped reads fill in the depth of the pool lacking the sequence
    assert (calls(0) == call).mean() < 0.1


def test_one_system_only_and_off(synthetic):
    system, _, run = synthetic
    other = {"xy": "zw", "zw": "xy"}[system]
    windows = pd.read_csv(run("single", sex_model=system).windows, sep="\t")
    assert windows[f"post_freq_{other}"].isna().all()
    assert windows[f"post_joint_{other}"].isna().all()
    assert windows[f"post_joint_{system}"].notna().any()
    off = run("off", sex_model="off")
    assert off.sex_sites is None
    assert not [c for c in pd.read_csv(off.windows, sep="\t") if c.startswith("post_")]
    assert "sex_model" not in json.loads(off.summary.read_text())
    assert "sex_system" not in json.loads(off.summary.read_text())
    assert "## Sex system" not in off.qc.read_text()
