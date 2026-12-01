import numpy as np
import pandas as pd
import pytest

from pypsass.sexsystem import find_blocks, infer_sex_system

WINDOW = 100_000
STEP = 10_000
MIN_BLOCK = 200_000
N = 100


def windows(*signals, contigs=("chr1", "chr2")):
    """Autosomal windows of two contigs, with ``(contig, first, n, column, value)`` set."""
    frames = []
    for contig in contigs:
        start = np.arange(N) * STEP + 1
        frames.append(
            pd.DataFrame(
                {
                    "contig": contig,
                    "start": start,
                    "end": start + WINDOW - 1,
                    "depth_class": "normal",
                    "post_freq_xy": 0.3,
                    "post_freq_zw": 0.3,
                }
            )
        )
    out = pd.concat(frames, ignore_index=True)
    for contig, first, n, column, value in signals:
        rows = np.flatnonzero(out["contig"] == contig)[first : first + n]
        out.loc[rows, column] = value
    return out


def model(selected="m0", mode="auto", bootstrap=None, **delta):
    """A sex-model summary; ``xy=(delta_bic, thinned_delta_bic)``."""
    models = {
        name: dict(zip(("delta_bic", "thinned_delta_bic"), delta.get(name, (20.0, 15.0))))
        for name in ("xy", "zw")
    }
    out = {"mode": mode, "selected": selected, "models": models}
    if bootstrap:
        replicates, p_value = bootstrap
        out["bootstrap"] = {
            "replicates": replicates,
            "delta_bic": {name: {"p_value": p_value} for name in models},
        }
    return out


def infer(data, summary=None, **kwargs):
    return infer_sex_system(data, summary or model(), MIN_BLOCK, 0.5, **kwargs)


def verdict(data, summary=None, **kwargs):
    out = infer(data, summary, **kwargs)
    return out["system"], out["genome_sex"], out["reference_sex"]


LIMITED = ("chr1", 0, 30, "depth_class", "y_specific")
HEMI = ("chr2", 0, 30, "depth_class", "x_hemi")
FREQ = ("chr2", 50, 30, "post_freq_xy", 0.8)
SUPPORT = model("xy", xy=(-100.0, -10.0))


def test_blocks_are_consecutive_windows_of_one_contig():
    data = windows()
    flag = np.zeros(len(data), dtype=bool)
    flag[90:111] = True  # the end of chr1 and the start of chr2
    assert find_blocks(data, flag, MIN_BLOCK) == [{"contig": "chr2", "start": 1, "end": 200_000}]
    assert find_blocks(data, flag, MIN_BLOCK + 1) == []


def test_no_signal_is_none():
    assert verdict(windows()) == ("none", "undetermined", None)


def test_short_or_scattered_windows_do_not_count():
    short = windows(("chr1", 0, 10, "depth_class", "y_specific"))
    scattered = windows(*(("chr1", i, 1, "depth_class", "y_specific") for i in range(0, 90, 15)))
    for data in (short, scattered):
        assert verdict(data) == ("none", "undetermined", None)


@pytest.mark.parametrize(
    ("signals", "expected"),
    [
        ((LIMITED,), ("XY", "heterogametic", "male")),
        ((HEMI,), ("XY", "homogametic", "female")),
        # an XY reference has the X at half depth in males, besides the Y
        ((LIMITED, HEMI), ("XY", "heterogametic", "male")),
        ((("chr1", 0, 30, "depth_class", "w_specific"),), ("ZW", "heterogametic", "female")),
        ((("chr1", 0, 30, "depth_class", "z_hemi"),), ("ZW", "homogametic", "male")),
        ((LIMITED, ("chr2", 0, 30, "depth_class", "z_hemi")), ("ambiguous", "undetermined", None)),
        ((LIMITED, ("chr2", 0, 30, "post_freq_zw", 0.8)), ("ambiguous", "undetermined", None)),
        ((FREQ,), ("ambiguous", "undetermined", None)),
    ],
)
def test_calls_from_blocks(signals, expected):
    assert verdict(windows(*signals)) == expected


def test_depth_only_call_is_flagged():
    out = infer(windows(LIMITED))
    assert out["support"] == ["depth"]
    assert "B chromosome" in out["notes"][0]
    assert out["evidence"]["xy"]["sex_limited_bp"] == 29 * STEP + WINDOW
    assert out["regions"] == [
        {"system": "XY", "kind": "sex_limited", "contig": "chr1", "start": 1, "end": 390_000}
    ]
    supported = infer(windows(LIMITED, FREQ), SUPPORT)
    assert supported["support"] == ["depth", "frequency"]
    assert supported["notes"] == []


def test_genome_wide_model_support():
    # frequencies without depth do not tell which sequence the reference holds
    for data in (windows(), windows(FREQ)):
        assert verdict(data, SUPPORT) == ("XY", "undetermined", None)
    # selected on all sites only: linked sites make that over-confident
    full_only = model("xy", xy=(-100.0, 15.0))
    assert verdict(windows(), full_only) == ("ambiguous", "undetermined", None)
    assert verdict(windows(LIMITED), full_only) == ("XY", "heterogametic", "male")
    # the model supports one system and the depth the other
    zw = model("zw", zw=(-100.0, -10.0))
    assert verdict(windows(LIMITED), zw) == ("ambiguous", "undetermined", None)


@pytest.mark.parametrize(
    ("replicates", "p_value", "system"),
    [(99, 0.01, "XY"), (99, 0.4, "ambiguous"), (2, 1 / 3, "XY")],  # 2 replicates cannot reject
)
def test_bootstrap_counts_only_with_enough_replicates(replicates, p_value, system):
    summary = model("xy", xy=(-100.0, -10.0), bootstrap=(replicates, p_value))
    assert verdict(windows(), summary)[0] == system


def test_forced_mode():
    # the forced system is "selected" whatever its BIC
    assert verdict(windows(), model("xy", mode="xy"))[0] == "none"
    out = infer(windows(LIMITED), model("xy", mode="xy"))
    assert out["system"] == "XY"
    assert any("only tested XY" in note for note in out["notes"])


def test_both_mode_supports_each_system_by_its_own_bic():
    summary = model("both", mode="both", xy=(-100.0, -10.0))
    assert verdict(windows(), summary)[0] == "XY"


def test_region_is_not_inferred():
    out = infer(windows(LIMITED), region="chr1")
    assert (out["system"], out["genome_sex"], out["reference_sex"]) == (
        "ambiguous", "undetermined", None,
    )  # fmt: skip
    assert "--region" in out["reason"]


def test_without_sites_or_depth_model():
    data = windows(LIMITED)
    data["post_freq_xy"] = np.nan
    assert verdict(data, {"mode": "auto"}) == ("XY", "heterogametic", "male")
    data["depth_class"] = None
    assert verdict(data, {"mode": "auto"}) == ("none", "undetermined", None)


@pytest.mark.parametrize(
    "signals", [(), (LIMITED,), (HEMI,), (LIMITED, FREQ)], ids=["none", "limited", "hemi", "both"]
)
def test_swapping_the_pools_swaps_the_system(signals):
    swap = {"y_specific": "w_specific", "x_hemi": "z_hemi", "post_freq_xy": "post_freq_zw"}
    mirrored = [
        (contig, first, n, swap.get(column, column), swap.get(value, value))
        for contig, first, n, column, value in signals
    ]
    one, other = infer(windows(*signals)), infer(windows(*mirrored))
    assert other["system"] == {"XY": "ZW"}.get(one["system"], one["system"])
    assert other["genome_sex"] == one["genome_sex"]
    swapped_sex = {"male": "female", "female": "male", None: None}
    assert other["reference_sex"] == swapped_sex[one["reference_sex"]]
