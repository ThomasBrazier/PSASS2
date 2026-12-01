"""One verdict for the whole run: the sex system and the sex of the reference genome.

The sex-linkage models give a value per window and a genome-wide BIC. The BIC alone is not enough:
linked sites make it over-confident, and it only sees allele frequencies. The verdict therefore
rests on blocks, runs of consecutive windows on one contig, of three kinds: sex-limited depth,
hemizygous depth and a frequency posterior above the threshold.
"""

from __future__ import annotations

from itertools import groupby
from typing import Any

import numpy as np
import pandas as pd

SYSTEMS = ("xy", "zw")
# the depth classes of each kind of block, per system
DEPTH_BLOCKS = {
    "xy": {"sex_limited": "y_specific", "hemizygous": "x_hemi"},
    "zw": {"sex_limited": "w_specific", "hemizygous": "z_hemi"},
}
KINDS = ("sex_limited", "hemizygous", "frequency")
BOOTSTRAP_ALPHA = 0.05
# the sex whose reference holds the sex-limited (Y or W) sequence
HETEROGAMETIC_SEX = {"xy": "male", "zw": "female"}


def find_blocks(windows: pd.DataFrame, flag: np.ndarray, min_block: int) -> list[dict[str, Any]]:
    """Runs of consecutive flagged windows of one contig spanning at least ``min_block`` bp.

    ``windows`` needs ``contig``, ``start`` and ``end`` (1-based, inclusive), in genome order.
    """
    rows = zip(windows["contig"], windows["start"], windows["end"], flag, strict=True)
    blocks = []
    for (contig, flagged), run in groupby(rows, key=lambda row: (row[0], bool(row[3]))):
        if not flagged:
            continue
        run = list(run)
        start, end = int(run[0][1]), int(run[-1][2])
        if end - start + 1 >= min_block:
            blocks.append({"contig": str(contig), "start": start, "end": end})
    return blocks


def _flags(windows: pd.DataFrame, system: str, threshold: float) -> dict[str, np.ndarray]:
    depth_class = windows["depth_class"].to_numpy(dtype=object)
    posterior = windows[f"post_freq_{system}"].to_numpy(dtype=float)
    flags = {kind: depth_class == name for kind, name in DEPTH_BLOCKS[system].items()}
    with np.errstate(invalid="ignore"):
        flags["frequency"] = posterior >= threshold
    return flags


def _evidence(
    windows: pd.DataFrame,
    sex_summary: dict[str, Any],
    system: str,
    min_block: int,
    threshold: float,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """The block lengths and genome-wide model results of one system, and its blocks."""
    regions = []
    evidence: dict[str, Any] = {}
    for kind, flag in _flags(windows, system, threshold).items():
        blocks = find_blocks(windows, flag, min_block)
        evidence[f"{kind}_bp"] = sum(b["end"] - b["start"] + 1 for b in blocks)
        regions += [{"system": system.upper(), "kind": kind, **b} for b in blocks]

    model = sex_summary.get("models", {}).get(system, {})
    bootstrap = sex_summary.get("bootstrap", {})
    test = bootstrap.get("delta_bic", {}).get(system, {})
    evidence["delta_bic"] = model.get("delta_bic")
    evidence["thinned_delta_bic"] = model.get("thinned_delta_bic")
    evidence["bootstrap_p"] = test.get("p_value")
    # forced modes always "select" their system, so the BIC itself must favour it too;
    # --sex-model both selects the two-system model, which stands for each of them
    chosen = sex_summary.get("selected") in (system, "both")
    favoured = chosen and model.get("delta_bic", 0) < 0
    evidence["bic_selected"] = favoured
    # with R replicates the smallest p-value is 1 / (1 + R): too few cannot reject anything
    enough = 1 / (1 + bootstrap.get("replicates", 0)) < BOOTSTRAP_ALPHA
    evidence["model_support"] = bool(
        favoured
        and model.get("thinned_delta_bic", 0) < 0
        and (not enough or test.get("p_value", 1) < BOOTSTRAP_ALPHA)
    )
    return evidence, regions


def _has_depth(evidence: dict[str, Any]) -> bool:
    return bool(evidence["sex_limited_bp"] or evidence["hemizygous_bp"])


def _call(evidence: dict[str, dict[str, Any]]) -> tuple[str | None, str, str]:
    """The called system (None without one), the verdict and why."""
    supported = [
        s for s in SYSTEMS
        if _has_depth(evidence[s]) or evidence[s]["frequency_bp"] or evidence[s]["model_support"]
    ]  # fmt: skip
    if len(supported) == 2:
        return None, "ambiguous", "both XY and ZW have support"
    if supported:
        system = supported[0]
        name = system.upper()
        if _has_depth(evidence[system]):
            return system, name, f"blocks of {name} depth"
        if evidence[system]["model_support"]:
            return system, name, f"the genome-wide model supports {name}"
        return None, "ambiguous", (
            f"blocks of {name} frequencies only, without {name} depth or genome-wide support"
        )  # fmt: skip
    favoured = [s.upper() for s in SYSTEMS if evidence[s]["bic_selected"]]
    if favoured:
        return None, "ambiguous", (
            f"the BIC selects {favoured[0]}, but not on thinned sites or the bootstrap, "
            "and there is no block"
        )  # fmt: skip
    return None, "none", "no block and no genome-wide support for XY or ZW"


def _genome_sex(system: str | None, evidence: dict[str, Any]) -> tuple[str, str | None]:
    """Whether the reference holds sex-limited sequence, and the sex it then stands for."""
    if system is None:
        return "undetermined", None
    heterogametic = HETEROGAMETIC_SEX[system]
    # a heterogametic reference also has hemizygous windows (its X or Z), so test this first
    if evidence["sex_limited_bp"]:
        return "heterogametic", heterogametic
    if evidence["hemizygous_bp"]:
        return "homogametic", "female" if heterogametic == "male" else "male"
    return "undetermined", None


def infer_sex_system(
    windows: pd.DataFrame,
    sex_summary: dict[str, Any],
    min_block: int,
    threshold: float,
    region: str | None = None,
) -> dict[str, Any]:
    """The sex system (XY, ZW, none or ambiguous) and the sex of the reference genome.

    ``windows`` are those of the sex-linkage models, in genome order, ``sex_summary`` their summary
    (``summary.json["sex_model"]``). A block spans at least ``min_block`` bp, and a frequency block
    has ``post_freq_*`` of at least ``threshold``.
    """
    evidence, regions = {}, []
    for system in SYSTEMS:
        evidence[system], blocks = _evidence(windows, sex_summary, system, min_block, threshold)
        regions += blocks

    notes = []
    called, verdict, reason = _call(evidence)
    support = []
    if called is not None:
        own = evidence[called]
        if _has_depth(own):
            support.append("depth")
        if own["frequency_bp"] or own["model_support"]:
            support.append("frequency")
        if not own["model_support"]:
            note = f"the genome-wide model (BIC, thinned sites, bootstrap) does not support {verdict}"
            if own["sex_limited_bp"]:
                note += (
                    "; a B chromosome limited to one sex gives the same signal as "
                    f"{'Y' if called == 'xy' else 'W'} sequence"
                )
            notes.append(note)
    if sex_summary.get("mode") in SYSTEMS:
        notes.append(f"frequencies only tested {sex_summary['mode'].upper()} (--sex-model)")
    if region:
        called, verdict, support = None, "ambiguous", []
        reason = "not inferred with --region: depths are relative to the region"
        notes = []
    genome_sex, reference_sex = _genome_sex(called, evidence.get(called, {}))
    return {
        "system": verdict,
        "genome_sex": genome_sex,
        "reference_sex": reference_sex,
        "support": support,
        "reason": reason,
        "notes": notes,
        "min_block": min_block,
        "evidence": evidence,
        "regions": regions,
    }
