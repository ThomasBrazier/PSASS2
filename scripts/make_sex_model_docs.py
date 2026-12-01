"""Build docs/sex_model.html, the illustrated explanation of the sex-linkage model.

    uv run python scripts/run_sex_model_simulations.py   # the simulation tables, once
    uv run python scripts/make_sex_model_docs.py [--pdf]

The page is self-contained (inline SVG and CSS, no scripts). Its result figures come from the
tables of ``docs/simulation_results/`` and from a run of pypsass on a synthetic genome.
"""

from __future__ import annotations

import argparse
import base64
import html
import json
import logging
import platform
import tempfile
from collections.abc import Sequence
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from pypsass.analysis import Params, run_analysis
from pypsass.simulate import (
    DEPTH_DISPERSION,
    FREQUENCY_SHAPE,
    GenomeDesign,
    SiteDesign,
    simulate_genome,
)

ROOT = Path(__file__).resolve().parents[1]
THRESHOLD = Params().posterior_threshold

CSS = """
:root { --bg:#fbfbf9; --panel:#ffffff; --ink:#1d2226; --muted:#5d666e; --line:#dcdfe2;
  --xy:#0072b2; --zw:#d55e00; --auto:#7a7f85; --s1:#86b6e8; --s2:#2f7fc6; --s3:#0b3f73;
  --tint:#eaf2f9; color-scheme: light; }
@media (prefers-color-scheme: dark) { :root { --bg:#14171a; --panel:#1b1f23; --ink:#e8eaec;
  --muted:#a2abb3; --line:#333a41; --xy:#3d9bd8; --zw:#e8782a; --auto:#949aa0; --s1:#2b6ea8;
  --s2:#55a0dd; --s3:#b4d8f5; --tint:#1d2a35; color-scheme: dark; } }
* { box-sizing: border-box; }
body { margin:0; background:var(--bg); color:var(--ink);
  font:15px/1.6 Inter, system-ui, -apple-system, "Segoe UI", Roboto, sans-serif; }
main { max-width: 940px; margin: 0 auto; padding: 32px 16px 80px; }
h1, h2, h3 { font-family: "Space Grotesk", Inter, system-ui, sans-serif; line-height:1.25;
  text-wrap: balance; }
h1 { font-size: 30px; margin: 0 0 8px; }
h2 { font-size: 21px; margin: 48px 0 10px; padding-top: 14px; border-top: 1px solid var(--line); }
h3 { font-size: 16px; margin: 26px 0 6px; }
p, ul, ol { max-width: 70ch; }
a { color: var(--xy); }
code { font: 0.9em ui-monospace, "SF Mono", Menlo, Consolas, monospace; }
.lead { font-size: 17px; color: var(--muted); }
nav { font-size: 13px; display:flex; flex-wrap:wrap; gap: 4px 16px; margin: 16px 0; }
.scroll { overflow-x: auto; }
table { border-collapse: collapse; font-size: 13px; margin: 10px 0; min-width: 100%;
  font-variant-numeric: tabular-nums; }
th, td { text-align:left; padding: 5px 10px; border-bottom: 1px solid var(--line);
  vertical-align: top; }
th { font-weight: 600; }
figure { margin: 18px 0; background: var(--panel); border: 1px solid var(--line); padding: 12px; }
figure svg, figure img { display:block; width:100%; height:auto; }
figcaption { font-size: 13px; color: var(--muted); margin-top: 8px; max-width: 80ch; }
svg text { fill: var(--ink); font: 12px Inter, system-ui, sans-serif; }
svg text.m { fill: var(--muted); font-size: 11px; }
.key { display:flex; flex-wrap:wrap; gap: 4px 18px; font-size: 12px; margin-bottom: 6px; }
.key i { display:inline-block; width: 18px; height: 3px; vertical-align: middle;
  margin-right: 6px; }
.eq { background: var(--panel); border-left: 3px solid var(--xy); padding: 8px 14px;
  overflow-x:auto; white-space: pre; font: 13px/1.8 ui-monospace, Menlo, Consolas, monospace; }
.note { background: var(--tint); padding: 10px 14px; max-width: 80ch; }
.two { display:grid; grid-template-columns: repeat(auto-fit, minmax(340px, 1fr)); gap: 14px; }
.two > figure { margin: 0; min-width: 0; }
@media (max-width: 480px) { .two { grid-template-columns: 1fr; } }
@media print {
  body { background: #fff; font-size: 12px; -webkit-print-color-adjust: exact;
    print-color-adjust: exact; }
  main { max-width: none; padding: 0; }
  nav { display: none; }
  h2, h3 { break-after: avoid; }
  figure, tr, .note, .eq { break-inside: avoid; }
  .scroll { overflow: visible; }
  table { font-size: 10.5px; }
  th, td { padding: 3px 6px; }
}
"""


def esc(text: object) -> str:
    return html.escape(str(text))


def table(header: Sequence[str], rows: Sequence[Sequence[object]]) -> str:
    head = "".join(f"<th>{c}</th>" for c in header)
    body = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in row) + "</tr>" for row in rows)
    inner = f"<thead><tr>{head}</tr></thead><tbody>{body}</tbody>"
    return f'<div class="scroll"><table>{inner}</table></div>'


def figure(body: str, caption: str) -> str:
    return f"<figure>{body}<figcaption>{caption}</figcaption></figure>"


def key(items: Sequence[tuple[str, str]]) -> str:
    return '<div class="key">' + "".join(
        f'<span><i style="background:var({c})"></i>{esc(name)}</span>' for name, c in items
    ) + "</div>"  # fmt: skip


def svg(width: int, height: int, body: str, label: str) -> str:
    return (f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="{esc(label)}">'
            f"{body}</svg>")  # fmt: skip


def text(x: float, y: float, s: str, anchor: str = "middle", muted: bool = False) -> str:
    cls = ' class="m"' if muted else ""
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}"{cls}>{esc(s)}</text>'


def line(x1: float, y1: float, x2: float, y2: float, colour: str = "--line", width: float = 1,
         dash: str = "") -> str:  # fmt: skip
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'style="stroke:var({colour})" stroke-width="{width}"{extra}/>')  # fmt: skip


def box(x: float, y: float, w: float, h: float, lines: Sequence[str],
        colour: str = "--auto") -> str:  # fmt: skip
    out = (f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="3" fill="none" '
           f'style="stroke:var({colour})" stroke-width="1.5"/>')  # fmt: skip
    top = y + h / 2 - (len(lines) - 1) * 8 + 4
    return out + "".join(text(x + w / 2, top + i * 16, s, muted=i > 0) for i, s in enumerate(lines))


def arrow(x1: float, y1: float, x2: float, y2: float) -> str:
    angle = np.arctan2(y2 - y1, x2 - x1)
    head = " ".join(
        f"{x2 - 7 * np.cos(angle + d):.1f},{y2 - 7 * np.sin(angle + d):.1f}" for d in (-0.45, 0.45)
    )
    return line(x1, y1, x2, y2, "--muted") + (
        f'<polygon points="{x2:.1f},{y2:.1f} {head}" style="fill:var(--muted)"/>'
    )


def chart(
    series: Sequence[tuple[str, str, Sequence[float], Sequence[float]]],
    xlabel: str,
    ylabel: str,
    label: str,
    width: int = 440,
    height: int = 280,
    xlim: tuple[float, float] = (0, 1),
    ylim: tuple[float, float] = (0, 1),
    xticks: Sequence[float] | None = None,
    hline: float | None = None,
    diagonal: bool = False,
    points: bool = True,
) -> str:
    """A line chart; ``series`` are (name, colour token, x, y)."""
    left, right, top, bottom = 48, 12, 10, 40

    def sx(v: float) -> float:
        return left + (v - xlim[0]) / (xlim[1] - xlim[0]) * (width - left - right)

    def sy(v: float) -> float:
        return height - bottom - (v - ylim[0]) / (ylim[1] - ylim[0]) * (height - top - bottom)

    body = ""
    for v in np.linspace(*ylim, 5):
        body += line(left, sy(v), width - right, sy(v))
        body += text(left - 6, sy(v) + 4, f"{v:g}", "end", True)
    for v in xticks if xticks is not None else np.linspace(*xlim, 5):
        body += text(sx(v), height - bottom + 16, f"{v:g}", muted=True)
    body += text((left + width - right) / 2, height - 6, xlabel, muted=True)
    body += (f'<text class="m" transform="translate(12 {(height - bottom + top) / 2}) rotate(-90)" '
             f'text-anchor="middle">{esc(ylabel)}</text>')  # fmt: skip
    if hline is not None:
        body += line(left, sy(hline), width - right, sy(hline), "--muted", 1, "4 4")
    if diagonal:
        body += line(sx(xlim[0]), sy(ylim[0]), sx(xlim[1]), sy(ylim[1]), "--muted", 1, "4 4")
    for name, colour, xs, ys in series:
        pairs = [(a, b) for a, b in zip(xs, ys, strict=True) if np.isfinite(b)]
        path = " ".join(f"{sx(a):.1f},{sy(b):.1f}" for a, b in pairs)
        body += (
            f'<polyline points="{path}" fill="none" style="stroke:var({colour})" stroke-width="2"/>'
        )
        if points:
            body += "".join(
                f'<circle cx="{sx(a):.1f}" cy="{sy(b):.1f}" r="4" style="fill:var({colour});'
                f'stroke:var(--panel)" stroke-width="1.5"><title>{esc(name)}: {a:g}, {b:.3g}'
                "</title></circle>"
                for a, b in pairs
            )
    return svg(width, height, body, label)


# --- schematics ---


def pipeline_schematic() -> str:
    b = box(10, 10, 170, 46, ["VCF allele counts", "AD, both pools"])
    b += box(10, 190, 170, 46, ["BAM depth", "windows"])
    b += box(230, 10, 180, 46, ["Biallelic SNP sites", "over-dispersion estimate"])
    b += box(460, 10, 180, 46, ["EM: M0, XY, ZW, both", "model choice by BIC"], "--xy")
    b += box(690, 10, 200, 46, ["Site likelihoods", "geometric mean per window"], "--xy")
    b += box(230, 190, 180, 46, ["Relative depth", "per pool and window"])
    b += box(460, 190, 180, 46, ["Gaussian mixture", "depth classes"], "--zw")
    b += box(690, 90, 200, 40, ["posterior_frequency"], "--xy")
    b += box(690, 142, 200, 40, ["posterior_integrated"], "--s3")
    b += box(690, 194, 200, 40, ["posterior_depth"], "--zw")
    b += arrow(180, 33, 230, 33) + arrow(410, 33, 460, 33) + arrow(640, 33, 690, 33)
    b += arrow(180, 213, 230, 213) + arrow(410, 213, 460, 213) + arrow(640, 213, 690, 213)
    b += arrow(790, 56, 790, 90)
    b += arrow(640, 205, 690, 168) + line(700, 56, 660, 150, "--muted") + arrow(660, 150, 690, 160)
    return svg(900, 246, b, "Allele counts feed the frequency model and BAM depth the depth model; "
               "both feed the integrated posterior.")  # fmt: skip


def sampling_schematic() -> str:
    rng = np.random.default_rng(3)

    def dots(x: float, y: float, n: int, k: int, columns: int) -> str:
        flags = rng.permutation([1] * k + [0] * (n - k))
        return "".join(
            f'<circle cx="{x + (i % columns) * 15}" cy="{y + (i // columns) * 15}" r="5" '
            f'style="fill:var({"--zw" if f else "--auto"})"/>'
            for i, f in enumerate(flags)
        )

    b = text(90, 18, "Population") + text(90, 34, "frequency f of allele b", muted=True)
    b += dots(34, 56, 40, 12, 8)
    b += text(390, 18, "Pool: 2N chromosomes") + text(390, 34, "c of them carry b", muted=True)
    b += dots(346, 56, 20, 7, 7)
    b += text(690, 18, "Reads at the site") + text(690, 34, "n reads, k show b", muted=True)
    b += dots(624, 56, 30, 11, 10)
    b += arrow(170, 90, 320, 90) + text(245, 80, "c ~ Binomial", muted=True)
    b += arrow(470, 90, 600, 90) + text(535, 80, "k ~ Binomial(n, λ)", muted=True)
    b += text(450, 150, "λ = e + (c / 2N)(1 − 2e), with e the sequencing error", muted=True)
    return svg(800, 162, b, "Two sampling steps: chromosomes into the pool, then reads from it.")


def genome_schematic(design: GenomeDesign) -> str:
    total = (
        design.autosome_length
        + 40_000
        + sum((design.par_length, design.young_length, design.old_length))
    )
    scale = 860 / total

    def region(x: float, length: int, name: str, note: str, colour: str) -> tuple[str, float]:
        w = length * scale
        out = (f'<rect x="{x:.1f}" y="34" width="{w - 2:.1f}" height="28" '
               f'style="fill:var({colour})" fill-opacity="0.35"/>')  # fmt: skip
        out += text(x + w / 2, 53, name) + text(x + w / 2, 80, note, muted=True)
        return out, x + w

    body, x = region(20, design.autosome_length, "autosome", "depth F = M", "--auto")
    body += text(20 + design.autosome_length * scale / 2, 22, "chrA", muted=True)
    x += 40_000 * scale
    start = x
    for length, name, note, colour in (
        (design.par_length, "PAR", "autosomal", "--auto"),
        (design.young_length, "young", "XY sites", "--s2"),
        (design.old_length, "old", "male depth ½", "--s3"),
    ):
        part, x = region(x, length, name, note, colour)
        body += part
    body += text((start + x) / 2, 22, "chrS (XY or ZW)", muted=True)
    return svg(900, 90, body, "Synthetic genome: an autosome and a sex chromosome with a "
               "pseudo-autosomal region, a young and an old stratum.")  # fmt: skip


# --- results ---


def synthetic_tracks(design: GenomeDesign) -> tuple[str, dict]:
    """Run pypsass on the synthetic genome and draw the three posteriors along chrS."""
    with tempfile.TemporaryDirectory() as tmp:
        genome = simulate_genome(Path(tmp) / "genome", design)
        params = Params(window_size=20_000, output_resolution=5_000, pool_size_female=20,
                        pool_size_male=20)  # fmt: skip
        out = run_analysis(genome.vcf, "F", "M", genome.female_bam, genome.male_bam,
                           Path(tmp) / "out", params, plot=False, progress=False)  # fmt: skip
        windows = pd.read_csv(out.windows, sep="\t")
        summary = json.loads(out.summary.read_text())["sex_model"]
    w = windows[windows["contig"] == "chrS"]
    x = w["pos"] / 1000
    end = max(r.end for r in genome.regions if r.contig == "chrS") / 1000
    body = key([("XY", "--xy"), ("ZW", "--zw")])
    for name, prefix in (("Frequency", "post_freq"), ("Depth", "post_depth"),
                         ("Integrated", "post_joint")):  # fmt: skip
        body += chart(
            [(s.upper(), f"--{s}", x.tolist(), w[f"{prefix}_{s}"].tolist()) for s in ("xy", "zw")],
            "position on chrS (kb)", name, f"{name} posterior along chrS", width=900, height=170,
            xlim=(0, end), xticks=[0, 100, 200, 300, 400], hline=THRESHOLD, points=False,
        )  # fmt: skip
    return body, summary


def findings(directory: Path) -> str:
    """The main numbers of the study, computed from its tables."""
    null = pd.read_csv(directory / "null_windows.tsv", sep="\t")
    grid = pd.read_csv(directory / "grid.tsv", sep="\t")
    few = null[null.window_sites < 10]["above_0.5"].max()
    many = null[null.window_sites >= 10]["max"].max()
    cell = grid.groupby(["pool_sizes", "size_female", "depth"])
    power = cell["window_power_0.5"].mean().reset_index()
    large = power[(power.size_female >= 10) & (power.depth >= 20)]["window_power_0.5"]
    small = power[power.size_female == 5]["window_power_0.5"]
    false = grid[["window_false_xy_0.5", "window_false_zw_0.5"]].max().max()
    items = [
        f"Windows without sex-linkage: at most {many:.2f} with 10 sites or more; with 5 sites, "
        f"under {few:.1%} reach 0.5.",
        f"XY was selected in {(grid.selected == 'xy').sum()} of {len(grid)} runs of the pool "
        f"size × depth grid; the highest rate of false window calls there was {false:.1%}.",
        f"Fully gametologous windows reaching 0.5: at least {large.min():.0%} for N ≥ 10 and "
        f"depth ≥ 20, but only {small.min():.0%} to {small.max():.0%} for N = 5.",
        "π is close to the truth when sex-linked sites are one stretch and a minority; ρ is "
        "biased upwards.",
    ]
    return "<ul>" + "".join(f"<li>{item}</li>" for item in items) + "</ul>"


def depth_class_results(directory: Path) -> str:
    """The depth model on windows drawn directly."""
    d = pd.read_csv(directory / "depth_classes.tsv", sep="\t")
    keys = ["background_sd", "kind", "copy", "leakage", "noise", "class"]
    mean = d.groupby(keys, dropna=False)["share"].mean().reset_index()
    wide = mean.pivot_table(
        index=["background_sd", "kind", "noise"], columns="class", values="share", dropna=False
    ).dropna(how="all")
    rows = []
    for (sd, kind, noise), r in wide.iterrows():
        if kind.endswith("limited"):
            continue
        rows.append(
            [f"{sd:g}", kind, f"{noise:g}", f"{r['normal']:.1%}", f"{r['outlier']:.1%}",
             f"{r['x_hemi'] + r['z_hemi']:.1%}", f"{r['y_specific'] + r['w_specific']:.1%}",
             f"{r['duplicated']:.1%}"]
        )  # fmt: skip
    null = mean[mean.kind.str.startswith("null") & mean["class"].isin(["y_specific", "w_specific"])]
    worst = null.groupby(["background_sd", "kind", "noise"])["share"].sum().max()

    autosomal = mean[(mean.kind == "null autosomal") & mean["class"].isin(["x_hemi", "z_hemi"])]
    hemizygous = autosomal.groupby(["background_sd", "noise"])["share"].sum().max()

    limited = mean[(mean.kind == "male limited") & (mean["class"] == "y_specific")]
    limited = limited.groupby(["leakage", "copy"])["share"].mean()
    copies = sorted({c for _, c in limited.index})
    grid = [
        [f"{leak:g}", *[f"{limited.loc[(leak, c)]:.0%}" for c in copies]]
        for leak in sorted({leak for leak, _ in limited.index})
    ]
    return (
        "<h3>Depth classes</h3>"
        "<p>Windows whose class is the most probable one, over 3 replicates of 200 windows. "
        "The background sd is that of ln depth of the autosomal windows used in the fit.</p>"
        + table(["background sd", "scenario", "noise", "normal", "outlier", "hemizygous",
                 "sex-limited", "duplicated"], rows)
        + f"<p><b>False sex-limited calls reach {worst:.0%}</b> on windows without sex-linkage, "
        "where both pools have little depth and one has less than the other. Very noisy "
        f"autosomal windows are also called hemizygous, up to {hemizygous:.0%} of them.</p>"
        "<p>Male-limited sequence called <code>y_specific</code>, by the female pool's leftover "
        "depth (rows) and the male copy number (columns), averaged over the two backgrounds. The "
        "drops at leakage 0.1 and copy 0.2 are the cut-offs themselves, not statistical power.</p>"
        + table(["leakage \\ copy", *[f"{c:g}" for c in copies]], grid)
    )


def mismapping_results(directory: Path) -> str:
    """The whole pipeline on a male-limited contig with mismapped female reads."""
    d = pd.read_csv(directory / "mismapping.tsv", sep="\t")
    run = ["mismap_mapq", "mismap", "min_map_quality", "copy", "replicate"]
    shares = d.pivot_table(index=run, columns="sex_call", values="share", fill_value=0)
    mean = shares.groupby(level=run[:-1]).mean()
    calls = ["y_specific", "outlier", "z_hemizygous", "w_specific"]
    rows = []
    for (mapq, mismap, minimum, copy), r in mean.iterrows():
        mapq_text = "–" if mismap == 0 else f"{mapq:g}"
        rows.append(
            [mapq_text, f"{mismap:g}", minimum, f"{copy:g}",
             *[f"{r.get(c, 0):.0%}" for c in calls]]
        )  # fmt: skip
    return (
        "<h3>Mismapped reads</h3>"
        "<p>Share of the windows of the male-limited contig with each <code>sex_call</code> "
        "(3 replicates). Female reads are mismapped onto it at the given depth relative to the "
        "autosomes. The right answer is <code>y_specific</code>.</p>"
        "<ul><li>With mismapped reads of MAPQ 0, the filter at 20 recovers "
        "<code>y_specific</code> at copy numbers from 0.25.</li>"
        "<li>Mismapped reads of MAPQ 60 pass any filter. Enough of them leave the contig "
        "<code>outlier</code>, or give a <b>wrong</b> call: <code>z_hemizygous</code> or "
        "<code>w_specific</code>.</li></ul>"
        + table(["mismapped MAPQ", "mismapped depth", "--min-map-quality", "male copy", *calls],
                rows)
    )


def results(directory: Path) -> str:
    read = lambda name: pd.read_csv(directory / f"{name}.tsv", sep="\t")  # noqa: E731
    out = []

    null = read("null_windows")
    designs = sorted({(r.pool_size, r.depth) for r in null.itertuples()})
    colours = ["--s1", "--s2", "--s3", "--auto"]
    series = []
    for (size, depth), colour in zip(designs, colours, strict=False):
        d = null[(null.pool_size == size) & (null.depth == depth)].sort_values("window_sites")
        x = np.log10(d.window_sites)
        series.append((f"N={size:g}, depth {depth:g}", colour, x.tolist(), d.q999.tolist()))
    out.append("<h3>Choosing the threshold: windows without sex-linkage</h3>")
    out.append(figure(
        key([(s[0], s[1]) for s in series])
        + chart(series, "log10 sites per window", "99.9th percentile of max(P XY, P ZW)",
                "Null window posteriors fall as windows hold more sites", width=900,
                xlim=(0.6, 2.4), xticks=[0.7, 1.0, 1.4, 1.7, 2.3], hline=THRESHOLD),
        f"Dashed line: the default threshold, {THRESHOLD:g}. Windows without any sex-linked site.",
    ))  # fmt: skip
    out.append(table(
        ["N", "depth", "sites per window", "windows", "median", "99th", "99.9th", "max",
         "share ≥ 0.5"],
        [[f"{r.pool_size:g}", f"{r.depth:g}", r.window_sites, r.n_windows, f"{r.median:.2f}",
          f"{r.q99:.2f}", f"{r.q999:.2f}", f"{r.max:.2f}", f"{r._9:.2%}"]
         for r in null.itertuples()],
    ))  # fmt: skip

    share = read("share").groupby(["pool_size", "depth", "share"], as_index=False).mean()
    panels = []
    for column, threshold in (("power_0.5", 0.5), ("power_0.8", 0.8)):
        series = []
        for ((size, depth), d), colour in zip(
            share.groupby(["pool_size", "depth"]), colours, strict=False
        ):
            series.append((f"N={size}, depth {depth:g}", colour, d.share.tolist(),
                           d[column].tolist()))  # fmt: skip
        panels.append(figure(
            key([(s[0], s[1]) for s in series])
            + chart(series, "share of gametologous sites", "windows detected",
                    f"Detection at threshold {threshold}", xticks=[0.1, 0.3, 0.5, 0.8, 1.0]),
            f"Threshold {threshold}. Windows of 50 sites.",
        ))  # fmt: skip
    out.append("<h3>Power: how much of a window must be gametologous</h3>")
    out.append(f'<div class="two">{"".join(panels)}</div>')

    grid = read("grid")
    columns = ["true_pi_xy", "fit_pi_xy", "fit_rho", "site_auc", "window_power_0.5",
               "window_power_0.8", "window_false_xy_0.5"]  # fmt: skip
    mean = grid.groupby(["pool_sizes", "size_female", "depth"])[columns].mean()
    chosen = grid.assign(ok=grid.selected == "xy").groupby(
        ["pool_sizes", "size_female", "depth"]
    ).ok.mean()  # fmt: skip
    out.append("<h3>Pool size × depth</h3><p>20,000 sites with π<sub>XY</sub> = 0.05, ρ = 0.5; "
               "means of the replicates. Detection is on windows of 50 sites that are all "
               "gametologous; false calls on windows with none.</p>")  # fmt: skip
    for sizes in ("known", "unknown"):
        rows = []
        for (size, depth), r in mean.loc[sizes].iterrows():
            rows.append([size, f"{depth:g}", f"{chosen.loc[(sizes, size, depth)]:.0%}",
                         f"{r.fit_pi_xy:.3f} / {r.true_pi_xy:.3f}", f"{r.fit_rho:.2f}",
                         f"{r.site_auc:.2f}", f"{r['window_power_0.5']:.0%}",
                         f"{r['window_power_0.8']:.0%}",
                         f"{r['window_false_xy_0.5']:.1%}"])  # fmt: skip
        out.append(f"<h3>Pool sizes {sizes} to the model</h3>")
        out.append(table(["N", "depth", "XY selected", "π̂ / true", "ρ̂", "site AUC",
                          "detected, 0.5", "detected, 0.8", "false, 0.5"], rows))  # fmt: skip

    sweeps = read("sweeps")
    group = ["label", "pool_sizes", "pi_xy", "rho", "error", "phi0", "estimate_error"]
    rows = []
    for values, d in sweeps.groupby(group, sort=False):
        v = dict(zip(group, values, strict=True))
        selected = d.selected.value_counts()
        rows.append([v["label"], v["pool_sizes"], f"{v['pi_xy']:g}", f"{v['rho']:g}",
                     f"{v['error']:g}" + (" (fitted)" if v["estimate_error"] else ""),
                     f"{v['phi0']:g}", ", ".join(f"{k} ×{n}" for k, n in selected.items()),
                     f"{d.fit_pi_xy.mean():.4f} / {d.true_pi_xy.mean():.4f}",
                     f"{d.fit_rho.mean():.2f}", f"{d.error_fit.mean():.4f}"])  # fmt: skip
    out.append("<h3>One parameter at a time</h3><p>N = 20, depth 50, π<sub>XY</sub> = 0.05, "
               "ρ = 0.5, e = 0.001 unless stated.</p>")  # fmt: skip
    out.append(table(["sweep", "pool sizes", "π", "ρ", "e", "φ₀", "selected", "π̂ / true",
                      "ρ̂", "ê"], rows))  # fmt: skip

    curves = read("roc")
    calibration = read("calibration")
    names = list(dict.fromkeys(curves.design))
    panels = []
    for kind, xlabel, ylabel in (("roc", "false positive rate", "true positive rate"),
                                 ("pr", "recall", "precision")):  # fmt: skip
        series = []
        for name, colour in zip(names, colours, strict=False):
            d = curves[(curves.design == name) & (curves.curve == kind)].sort_values("x")
            series.append((name, colour, d.x.tolist(), d.y.tolist()))
        panels.append(figure(
            key([(s[0], s[1]) for s in series])
            + chart(series, xlabel, ylabel, f"Site {kind} curves", points=False),
            "Single sites, ranked by log B(XY) − log B(A).",
        ))  # fmt: skip
    series = []
    for name, colour in zip(names, colours, strict=False):
        d = calibration[(calibration.design == name) & (calibration.n_sites >= 20)]
        series.append((name, colour, d.predicted.tolist(), d.observed.tolist()))
    panels.append(figure(
        key([(s[0], s[1]) for s in series])
        + chart(series, "predicted probability of XY", "share that are XY",
                "Calibration of prior-weighted site posteriors", diagonal=True),
        "Prior-weighted site posteriors (bins of at least 20 sites). On the dashed line they are "
        "calibrated.",
    ))  # fmt: skip
    out.append("<h3>Single sites</h3>")
    out.append(f'<div class="two">{"".join(panels)}</div>')
    out.append(depth_class_results(directory))
    out.append(mismapping_results(directory))
    return "".join(out)


# --- the page ---

CASES = [
    ["A, autosomal", "f", "f", "null; also absorbs haploid, paralog and hemizygous sites"],
    ["XY1: X polymorphic, Y fixed a", "f", "f/2", ""],
    ["XY2: X polymorphic (a), Y fixed b", "1 − f", "1 − f/2", ""],
    ["XY3: Y polymorphic, X fixed a", "0", "f/2", "male-specific SNP when f is near 1"],
    ["XY4: Y polymorphic (a), X fixed b", "1", "1 − f/2", "male-specific SNP when f is near 1"],
    ["ZW1 to ZW4", "as the male column of XY", "as the female column of XY", "pools swapped"],
]
CHROMOSOMES = [
    ["autosomal", "Bin(2N<sub>F</sub>, f)", "Bin(2N<sub>M</sub>, f)"],
    ["XY1: X polymorphic, Y fixed a", "Bin(2N<sub>F</sub>, f)", "Bin(N<sub>M</sub>, f)"],
    ["XY2: X polymorphic, Y fixed b", "Bin(2N<sub>F</sub>, 1 − f)",
     "N<sub>M</sub> + Bin(N<sub>M</sub>, 1 − f)"],
    ["XY3: Y polymorphic, X fixed a", "0", "Bin(N<sub>M</sub>, f)"],
    ["XY4: Y polymorphic, X fixed b", "2N<sub>F</sub>",
     "N<sub>M</sub> + Bin(N<sub>M</sub>, 1 − f)"],
]
JOINT = [
    ["autosomal", "normal", "A", "no"],
    ["young XY (ZW)", "normal", "XY (ZW)", "XY (ZW)"],
    ["X- (Z-) hemizygous", "heterogametic pool halved", "mean of A and XY (ZW)", "XY (ZW)"],
    ["male- (female-) limited, y_specific (w_specific)", "one pool below 0.1, the other above 0.2",
     "mean of A and XY (ZW)", "XY (ZW)"],
    ["duplicated", "both doubled", "A", "no"],
    ["outlier", "uniform", "mean of A, XY, ZW", "no"],
]
DEPTH_TABLE = [
    ["normal", "1", "1", "Gaussian, mean log2 of the pair, covariance Σ"],
    ["X-hemizygous", "1", "0.5", "Gaussian"],
    ["male-limited (y_specific)", "&lt; 0.1", "&gt; 0.2, any", "uniform over this region"],
    ["Z-hemizygous", "0.5", "1", "Gaussian"],
    ["female-limited (w_specific)", "&gt; 0.2, any", "&lt; 0.1", "uniform over this region"],
    ["duplicated", "κ", "κ", "Gaussian"],
    ["outlier", "any", "any", "uniform over the rest of the range"],
]
TRACKS = [
    ["posterior_frequency", "allele counts at the window's SNPs",
     "hemizygous and sex-limited sequence, which has no SNP contrast; near 1/3 without signal"],
    ["posterior_depth", "relative depth of the two pools",
     "young sex-linked regions, where both gametologs map: it stays at 0"],
    ["posterior_integrated", "both",
     "frequencies weigh as one site, so a clear depth signal outweighs them"],
]
CALLS = [
    ["autosomal", "no evidence of sex-linkage", "not proof of autosomal inheritance"],
    ["xy_young", "frequencies favour XY, depth normal", "selected model, number of sites"],
    ["x_hemizygous", "male depth about half", "mappability and multimapping in the male pool"],
    ["y_specific", "male-limited depth", "B chromosome; contamination or mis-sexed individuals"],
    ["xy_partially_diverged", "XY frequencies and XY depth", "whether the sites and the depth "
     "come from the same stretches of the window"],
    ["conflict", "frequencies favour one system, depth the other", "the checklist below"],
    ["duplicated", "both pools above normal depth", "collapsed repeats or paralogs"],
    ["outlier", "depth fits no class", "mappability; copy number below 0.2 in a limited window"],
    ["uncertain", "best class below the threshold", "neighbouring windows"],
]
OPTIONS = [
    ["--min-map-quality", "20", "of the reads counted in depth; not of MAPQ, multimapping or "
     "callable bases"],
    ["--sex-model", "auto", "auto, xy, zw, both, off"],
    ["--pool-size-female / -male", "none", "diploid individuals; estimated (effective) if absent"],
    ["--sex-likelihood", "auto", "exact up to 200 individuals per pool, else beta-binomial"],
    ["--sequencing-error", "0.001", "e"],
    ["--estimate-error", "off", "fit e (biased upwards, see Limits)"],
    ["--overdispersion", "estimate", "φ₀"],
    ["--min-minor-reads", "2", "minor-allele reads over both pools for a site"],
    ["--min-model-sites", "5", "sites a window needs for a frequency posterior"],
    ["--posterior-threshold", f"{THRESHOLD:g}", "threshold of sex_call"],
    ["--bootstrap", "0", "replicates under the no-sex-chromosome model"],
]
OUTPUTS = [
    ["windows.tsv", "post_freq_*, log10_bf_*, post_depth_*, post_joint_*, depth_class, sex_call, "
     "d_x, d_y, dxy (and Z/W)"],
    ["sex_model_sites.tsv", "per site: counts, posteriors with and without the genome prior, "
     "best subtype, allele frequency on each gametolog"],
    ["summary.json → sex_model", "π, ρ, e, φ₀, log L, BIC and thinned BIC per model; selected "
     "model; effective pool size; depth mixture; bootstrap"],
    ["dashboard.html", "tracks posterior_frequency, posterior_depth, posterior_integrated; model "
     "table on the Summary sheet"],
    ["figure/", "sex_posteriors, sex_divergence"],
]  # fmt: skip
REFERENCES = [
    ("kafer", "Käfer J, Lartillot N, Marais GAB, Picard F (2021) Detecting sex-linked genes using "
     "genotyped individuals sampled in natural populations. <i>Genetics</i> 218: iyab053.",
     "10.1093/genetics/iyab053"),
    ("futschik", "Futschik A, Schlötterer C (2010) The next generation of molecular markers from "
     "massively parallel sequencing of pooled DNA samples. <i>Genetics</i> 186: 207–218.", None),
    ("schwarz", "Schwarz G (1978) Estimating the dimension of a model. <i>Ann Stat</i> 6: "
     "461–464.", "10.1214/aos/1176344136"),
    ("fawcett", "Fawcett T (2006) An introduction to ROC analysis. <i>Pattern Recognit Lett</i> "
     "27: 861–874.", "10.1016/j.patrec.2005.10.010"),
    ("davis", "Davis J, Goadrich M (2006) The relationship between Precision-Recall and ROC "
     "curves. <i>Proc 23rd Int Conf Machine Learning</i>: 233–240.", None),
    ("numpy", "Harris CR et al. (2020) Array programming with NumPy. <i>Nature</i> 585: 357–362.",
     "10.1038/s41586-020-2649-2"),
    ("scipy", "Virtanen P et al. (2020) SciPy 1.0: fundamental algorithms for scientific "
     "computing in Python. <i>Nat Methods</i> 17: 261–272.", "10.1038/s41592-019-0686-2"),
    ("sklearn", "Pedregosa F et al. (2011) Scikit-learn: machine learning in Python. <i>J Mach "
     "Learn Res</i> 12: 2825–2830.", None),
    ("pandas", "McKinney W (2010) Data structures for statistical computing in Python. <i>Proc "
     "9th Python in Science Conf</i>: 56–61.", "10.25080/Majora-92bf1922-00a"),
    ("htslib", "Bonfield JK et al. (2021) HTSlib: C library for reading/writing high-throughput "
     "sequencing data. <i>GigaScience</i> 10: giab007.", "10.1093/gigascience/giab007"),
    ("samtools", "Li H et al. (2009) The Sequence Alignment/Map format and SAMtools. "
     "<i>Bioinformatics</i> 25: 2078–2079.", None),
    ("msprime", "Baumdicker F et al. (2022) Efficient ancestry and mutation simulation with "
     "msprime 1.0. <i>Genetics</i> 220: iyab229.", "10.1093/genetics/iyab229"),
    ("slim", "Haller BC, Messer PW (2023) SLiM 4: multispecies eco-evolutionary modeling. "
     "<i>Am Nat</i> 201: E127–E139.", "10.1086/723601"),
]  # fmt: skip


def cite(*names: str) -> str:
    """Numbered links to entries of REFERENCES."""
    keys = [name for name, _, _ in REFERENCES]
    links = (f'<a href="#ref-{n}">{keys.index(n) + 1}</a>' for n in names)
    return "[" + ", ".join(links) + "]"


def references() -> str:
    items = []
    for name, text, doi in REFERENCES:
        link = f' <a href="https://doi.org/{doi}">doi:{doi}</a>' if doi else ""
        items.append(f'<li id="ref-{name}">{text}{link}</li>')
    return "<ol>" + "".join(items) + "</ol>"


def simulations(design: GenomeDesign, directory: Path) -> str:
    """The section on how the simulations are made, run and measured."""
    sites = SiteDesign()
    a, b = FREQUENCY_SHAPE
    runs = {
        name: len(pd.read_csv(directory / f"{name}.tsv", sep="\t"))
        for name in ("null_windows", "grid", "sweeps", "share")
    }
    parameters = [
        ["<code>n_sites</code>", sites.n_sites, "sites drawn, before filtering"],
        ["<code>size_female</code>, <code>size_male</code>",
         f"{sites.size_female}, {sites.size_male}", "diploid individuals per pool, N"],
        ["<code>depth</code>", f"{sites.depth:g}", "mean read depth per pool and site"],
        ["<code>pi_xy</code>, <code>pi_zw</code>", f"{sites.pi_xy:g}, {sites.pi_zw:g}",
         "shares of XY and ZW gametologous sites (the study uses π<sub>XY</sub> = 0.05)"],
        ["<code>rho</code>", f"{sites.rho:g}",
         "share of gametologous sites polymorphic on X (Z)"],
        ["<code>error</code>", f"{sites.error:g}", "probability e of reading the other allele"],
        ["<code>phi0</code>", f"{sites.phi0:g}", "extra over-dispersion φ₀ of the reads"],
        ["<code>clustered</code>", sites.clustered,
         "sex-linked sites in one stretch rather than scattered"],
    ]  # fmt: skip
    genome = [
        ["autosome <code>chrA</code>", f"{design.autosome_length:,} bp"],
        ["sex chromosome <code>chrS</code>",
         f"PAR {design.par_length:,} bp, young stratum {design.young_length:,} bp, "
         f"old stratum {design.old_length:,} bp"],
        ["SNP density", f"one drawn per {design.snp_spacing} bp, at distinct random positions"],
        ["pools", f"{design.size_female} females, {design.size_male} males"],
        ["mean depth", f"{design.depth:g}; halved in the heterogametic pool in the old stratum"],
        ["young stratum", f"{design.gametolog_share:.0%} of SNPs gametologous, ρ = "
         f"{design.rho:g}"],
        ["reads", f"{design.read_length} bp, MAPQ 60, e = {design.error:g}"],
        ["system, seed", f"{design.system.upper()}, {design.seed}"],
    ]  # fmt: skip
    experiments = [
        ["<code>null_windows.tsv</code>", "no sex-linked site; (N, depth) = (5, 50), (10, 20), "
         "(20, 50), (50, 100); windows of 5, 10, 25, 50, 200 sites", "40,000", 1,
         runs["null_windows"], "2000"],
        ["<code>grid.tsv</code>", "N = 5, 10, 20, 50 × depth 10, 20, 50, 100; pool sizes given "
         "or not", "20,000", 3, runs["grid"], "1000 + replicate"],
        ["<code>sweeps.tsv</code>", "one at a time: π<sub>XY</sub> 0, 0.001, 0.01, 0.05; ρ 0.1, "
         "0.5, 0.9; e 0.001, 0.01 with e fixed or fitted; φ₀ 0, 0.02, with and without "
         "sex-linkage; sites scattered (π 0.05, 0.3) or in one stretch (π 0.3); pool sizes given "
         "or not", "20,000", 3, runs["sweeps"], "1000 + replicate"],
        ["<code>share.tsv</code>", "windows with 10, 30, 50, 80 or 100 % gametologous sites; "
         "(N, depth) = (10, 20), (20, 50), (50, 100). Parameters are fitted on a first set of "
         "sites (π<sub>XY</sub> = 0.05), then applied to 400 new windows of 50 sites",
         "20,000 + 400 × 50", 3, runs["share"], "3000 + replicate"],
        ["<code>roc.tsv</code>, <code>calibration.tsv</code>", "(N, depth) = (10, 20), (20, 50), "
         "(50, 100); π<sub>XY</sub> = 0.05, pool sizes given", "60,000", 1, 3, "7"],
    ]  # fmt: skip
    software = [
        [f"Python {platform.python_version()}", "language of the simulator and of pyPSASS", "–"],
        [f"NumPy {version('numpy')}", "random draws (<code>numpy.random.default_rng</code>) and "
         "array computation", cite("numpy")],
        [f"SciPy {version('scipy')}", "numerics of the model fitted to the simulated data",
         cite("scipy")],
        [f"scikit-learn {version('scikit-learn')}", "ROC and precision-recall curves, area "
         "under them", cite("sklearn")],
        [f"pandas {version('pandas')}", "result tables", cite("pandas")],
        [f"pysam {version('pysam')} (SAMtools {pysam.__samtools_version__}, HTSlib)",
         "writes and indexes the synthetic BAM files", cite("htslib", "samtools")],
        [f"scikit-allel {version('scikit-allel')}", "reads the synthetic VCF in pyPSASS", "–"],
    ]  # fmt: skip
    return f"""
<p>The simulator is part of pyPSASS (<code>src/pypsass/simulate.py</code>). It has two levels:
independent sites, to test the estimation, and a small synthetic genome, to test the pipeline.
<b>No external population-genetic simulator is used.</b> There is no genealogy, linkage,
recombination, mutation or selection process, and no read is mapped. Coalescent
{cite("msprime")} and forward {cite("slim")} simulators could add these; neither was run.</p>

<h3>Independent sites (<code>simulate_sites</code>)</h3>
<p>Each site follows the generative model that is later fitted: the segregation types of SDpop
{cite("kafer")} and two successive samplings for pools, of chromosomes into the pool and of
reads from the pool {cite("futschik")}.</p>
<ol>
<li><b>Type.</b> Autosomal with probability 1 − π<sub>XY</sub> − π<sub>ZW</sub>; each XY (ZW)
subtype 1 to 4 with probability π(ρ/2, ρ/2, (1 − ρ)/2, (1 − ρ)/2). Subtypes 1 and 2 are
polymorphic on X (Z), 3 and 4 on Y (W). With <code>clustered</code>, the sex-linked sites are
moved to one stretch at the end.</li>
<li><b>Population frequency.</b> f ~ Beta({a:g}, {b:g}), a U-shaped distribution, redrawn
while outside [1/(4C), 1 − 1/(4C)], with C = N<sub>F</sub> + N<sub>M</sub>.</li>
<li><b>Chromosomes in each pool.</b> Binomial draws given the type: for an autosomal site,
2N<sub>F</sub> and 2N<sub>M</sub> chromosomes at frequency f; for XY subtype 1, the female pool
draws 2N<sub>F</sub> X at f, and only the N<sub>M</sub> male X chromosomes can carry the allele
(the Y are fixed for the other one). The other subtypes follow the table of <a
href="#data">segregation types</a>. This gives the pool frequencies x<sub>F</sub> and
x<sub>M</sub>.</li>
<li><b>Depth.</b> n ~ negative binomial with mean <code>depth</code> and shape
k = {DEPTH_DISPERSION:g} (variance = mean + mean²/k), independently for each pool and
site.</li>
<li><b>Reads.</b> With p = e + x(1 − 2e), the count of reads carrying the allele is
Binomial(n, p). If φ₀ &gt; 0, p is first drawn from a Beta distribution with parameters
p(1 − φ₀)/φ₀ and (1 − p)(1 − φ₀)/φ₀ (a beta-binomial).</li>
<li><b>Filter</b>, as pyPSASS does: at least 10 reads in each pool and 2 reads of the minor
allele over both pools. Fewer sites than <code>n_sites</code> therefore remain.</li>
</ol>
{table(["parameter", "default", "meaning"], parameters)}
<p>The frequency and depth distributions are choices made for this study, not estimates from
data.</p>

<h3>A synthetic genome (<code>simulate_genome</code>)</h3>
<p>A VCF and two BAM files that the whole pipeline analyses.</p>
{table(["feature", "value"], genome)}
<ul>
<li>The PAR and the autosome are autosomal. In the young stratum both gametologs are present,
and gametologous SNPs are drawn as above. In the old stratum the sex-limited copy is lost: the
heterogametic pool samples only N chromosomes of the shared copy, at half the depth.</li>
<li><code>AD</code> is written straight into the VCF, with depths drawn as above. Sites without
any read of the alternate allele are left out, as a variant caller would not report them.</li>
<li>BAM reads are placed uniformly, their number in a region drawn from a Poisson distribution
giving the mean depth. They carry placeholder sequences and only serve for depth. Their depth is
therefore drawn independently of the <code>AD</code> counts, unlike in real data.</li>
</ul>
{figure(
        genome_schematic(design),
        f"N = {design.size_female} per pool, depth {design.depth:g}, one SNP per "
        f"{design.snp_spacing} bp; {design.gametolog_share:.0%} of the young stratum's SNPs are "
        "gametologous.",
    )}

<h3>The study</h3>
<p><code>scripts/run_sex_model_simulations.py</code> runs the experiments below. A run is one
simulated data set (for <code>share.tsv</code>, one set of windows). The numbers of runs are
read from the result tables.</p>
{table(["table", "what varies", "sites", "replicates", "runs", "random seed"], experiments)}

<h3>Depth studies</h3>
<p>The studies above concern allele frequencies. Two more concern depth:</p>
<ul>
<li><b><code>depth_classes.tsv</code></b>: relative depths of windows drawn directly (log-normal
noise) and classified by the depth model, fitted with 5000 autosomal windows. Scenarios: autosomal
windows at three noise levels; windows where both pools, or one pool more than the other, have lost
depth (0.1 to 0.4, as filtered repeats would); hemizygous windows; and sex-limited windows over
copy numbers 0.1 to 2 and leftover depth 0 to 0.15 in the other pool.</li>
<li><b><code>mismapping.tsv</code></b>: <code>simulate_genome</code> with an extra contig
<code>chrB</code> (100 kb, depth only, no SNP) that only males have, run through the whole
pipeline. Female reads are mismapped onto it at 0 to 0.3 of the autosomal depth with MAPQ 0 or 60;
male copy number 0.1 to 1; <code>--min-map-quality</code> 0 or 20. Reads are placed at random, so
this tests the depth rules, not a read mapper.</li>
</ul>

<h3>How each data set is analysed and measured</h3>
<ul>
<li><b>Same code as a real run:</b> the over-dispersion is calibrated (with an effective pool size
when no pool sizes are given), the four models are fitted by EM, and one is selected by BIC
{cite("schwarz")}.</li>
<li><b>Windows</b> are 50 consecutive kept sites (other sizes where stated); a window posterior
is the normalised geometric mean of its site likelihoods.</li>
<li><b>Detection</b> is the share of windows with more than 90 % XY sites whose P(XY) reaches the
threshold (0.5 or 0.8). <b>False calls</b> are the same share among windows with no XY
site. In <code>share.tsv</code>, detection counts all the windows of a given share of gametologous
sites.</li>
<li><b>Single sites</b> are ranked by log B(XY) − log B(A) against the true type: area under the
ROC curve {cite("fawcett")} and average precision, which is informative when positives are rare
{cite("davis")}.</li>
<li><b>Calibration</b> compares the prior-weighted P(XY) of sites, in 10 bins of equal width,
with the share of sites that are truly XY.</li>
<li><b>Parameter recovery</b> compares the fitted π<sub>XY</sub> with the share of XY sites among
those kept, and the fitted ρ and e with the values used.</li>
</ul>
<p>These data follow the model's own assumptions. Good results show that the estimation works,
not that real data behave this way.</p>

<h3>Software</h3>
{table(["software", "role in the simulations", "reference"], software)}
<p>Versions are those installed when this page was built; the project locks them in
<code>uv.lock</code>. To reproduce the tables and the page:</p>
<div class="eq">uv run python scripts/run_sex_model_simulations.py --replicates 3 --processes 4
uv run python scripts/make_sex_model_docs.py</div>

<h3>References</h3>
{references()}
"""


# recorded while developing, with the first version of the estimator and likelihood
BEFORE = [
    ["20", "50", "XY, π̂ = 0.064", "no sex chromosome"],
    ["10", "50", "ZW, π̂ = 0.19", "no sex chromosome"],
    ["10", "20", "ZW, π̂ = 0.10", "no sex chromosome"],
    ["5", "100", "XY, π̂ = 0.03 (even with the new φ estimate, beta-binomial)",
     "no sex chromosome (exact sum)"],
]  # fmt: skip


def page(directory: Path) -> str:
    design = GenomeDesign()
    tracks, summary = synthetic_tracks(design)
    cases = base64.b64encode((ROOT / "figures/modelling_sex_linked_cases.svg").read_bytes())
    chosen = summary["models"][summary["selected"]]
    sections = [
        (
            "overview",
            "What it does",
            f"""
<p>pyPSASS compares one female and one male pool. For every window it now gives the posterior
probability of XY and of ZW linkage three ways: from <b>allele frequencies</b>, from <b>read
depth</b>, and from <b>both</b>. The frequency model adapts SDpop (Käfer et al. 2021) from
genotyped individuals to pool read counts.</p>
{figure(pipeline_schematic(), "The three posteriors and what each is computed from.")}
<div class="note"><b>Reading the tracks.</b> A frequency posterior has no prior, so a window
without any signal sits near <b>1/3</b>, not 0. The depth posterior stays at 0 in young
sex-linked regions, where both gametologs map. The threshold of <code>sex_call</code> is
{THRESHOLD:g}.</div>
""",
        ),
        (
            "data",
            "Pool data and segregation types",
            f"""
{figure(sampling_schematic(), "A pool read is two samplings away from the population frequency.")}
<p>Each SNP is autosomal, XY gametologous or ZW gametologous. A gametologous site has one copy
polymorphic and the other fixed, giving four subtypes. The table gives the expected frequency of
allele b in each pool.</p>
{table(["type and subtype", "female pool", "male pool", "note"], CASES)}
{
                figure(
                    f'<img alt="Expected pool frequencies and depths of each segregation case" '
                    f'src="data:image/svg+xml;base64,{cases.decode()}">',
                    "(A) Expected pool frequencies. Pools can only tell gametologous sites apart "
                    "from the "
                    "rest. (B) Expected relative depth. For sex-limited sequence the depth model "
                    "no longer uses the point drawn but a region: one pool below 0.1, the other "
                    "above 0.2.",
                )
            }
""",
        ),
        (
            "method",
            "The method",
            f"""
<p>Notation: N<sub>F</sub>, N<sub>M</sub> diploid individuals in the pools; for one SNP,
k reads of allele b among n reads of a pool; p̂ = k/n; e the sequencing error. The equations are
written for XY. ZW is computed as XY with the two pools swapped.</p>

<h3>1. Sites</h3>
<p>SNPs with at least <code>--min-depth</code> reads in both pools are reduced to their two most
read alleles over both pools (a the first, b the second). A site is kept if each pool has at least
2 reads of a or b, and the rarer of the two alleles has at least <code>--min-minor-reads</code>
reads over both pools. Counts come from the VCF's <code>AD</code> field.</p>

<h3>2. Over-dispersion</h3>
<p>The two pools of an autosomal site differ by more than read sampling, because each pool holds a
finite number of chromosomes. This excess is estimated before the model is fitted:</p>
<div class="eq">h = [p̂F(1 − p̂M) + p̂M(1 − p̂F)] / 2          estimate of p(1 − p)
c = 1/nF + 1/nM
φ_tot = median over blocks of 200 sites of
        Σ[(p̂F − p̂M)² − h·c] / Σ[h·(2 − c)],   then ÷ (1 − 2e)², kept in [0, 0.5]</div>
<p>With fewer than 5 blocks, one ratio over all sites is used. The median keeps a sex-linked
minority of the genome from inflating the estimate. If a pool size is missing, it is replaced by
an effective size 1/(2φ_tot), rounded and kept in [1, 10 000], and φ₀ = 0. With both sizes,
φ₀ = max(0, φ_tot − [1/(2N<sub>F</sub>) + 1/(2N<sub>M</sub>)]/2). A value given with
<code>--overdispersion</code> is used as it is.</p>

<h3>3. Plug-in allele frequencies</h3>
<p>f is computed from the reads for each site and subtype; it is not a free parameter. Each read
frequency is corrected for error, x̃ = (p̂ − e)/(1 − 2e), and the two pools are weighted by the
number of distinct chromosomes their reads are expected to see, w(C, n) = C·n/(C + n − 1).
Results are kept in [0, 1].</p>
<div class="eq">autosomal   wF = w(2N_F, nF),  wM = w(2N_M, nM)      f = (wF·x̃F + wM·x̃M)/(wF + wM)
XY          wF = w(2N_F, nF),  wM = w(N_M, nM/2)     (X reads of the males)
  XY1       f = [wF·x̃F + wM·2x̃M] / (wF + wM)
  XY2       f = [wF·(1 − x̃F) + wM·2(1 − x̃M)] / (wF + wM)
  XY3       f = 2x̃M
  XY4       f = 2(1 − x̃M)</div>

<h3>4. Likelihood of a site</h3>
<p>The number J of chromosomes carrying b in each pool of 2N chromosomes depends on the type:</p>
{table(["type", "female pool", "male pool"], CHROMOSOMES)}
<p>The exact likelihood sums over J (used up to 200 individuals per pool). BB(k; n, λ, φ) is the
beta-binomial of mean λ and intra-class correlation φ, a binomial when φ is 0:</p>
<div class="eq">λ(x) = e + x(1 − 2e)
P(k | n, type) = Σ_J P(J | type, f) · BB(k; n, λ(J/2N), φ₀)
M(type) = P(k_F | n_F, type) · P(k_M | n_M, type)</div>
<p>Larger pools use one beta-binomial per pool, with mean λ(E[J]/2N) and
φ = (1 − 2e)²·Var(J/2N)/[λ(1 − λ)] + φ₀. The four subtypes of a system are then summed, ρ being
the share of sites polymorphic on X:</p>
<div class="eq">B_A  = M(A)
B_XY = Σ_l α_l · M(XY_l),     α = (ρ/2, ρ/2, (1 − ρ)/2, (1 − ρ)/2)</div>

<h3>5. Fit and model choice</h3>
<p>EM fits the type proportions π and ρ over all sites i, for four models: no sex chromosome
(A only), XY, ZW and both.</p>
<div class="eq">s_ij = π_j·B_ij / Σ_j' π_j'·B_ij'          probability that site i is of type j
a_il = α_l·M_il / B_i,XY                  probability of subtype l, given XY
π_j  = Σ_i s_ij / n_sites
ρ    = Σ_i s_i,XY·(a_i1 + a_i2) / Σ_i s_i,XY
BIC  = −2·ln L + k·ln n_sites</div>
<p>The EM stops once the relative change of the parameters has stayed below 10⁻⁴ for 10
iterations (at most 1000). k counts π and ρ of each system, one more for an estimated φ₀ and one
for an estimated e (<code>--estimate-error</code>, fitted numerically). BIC picks among the first
three models; the fourth is a diagnostic. Linked sites make BIC over-confident, so it is also
computed on one random site per window-sized block. <code>--bootstrap</code> draws autosomal read
counts from the fitted null model at the observed depths and refits; each p-value is
(1 + replicates at least as extreme)/(1 + replicates).</p>

<h3>6. Sites and windows</h3>
<div class="eq">post(j | site)    = B_j / Σ_j' B_j'                       (no genome-wide prior)
prior_post(j)     = π_j·B_j / Σ_j' π_j'·B_j'              (π of the selected model)
ℓ_j(window)       = mean of ln B_j over the window's sites
post(j | window)  = exp ℓ_j / Σ_j' exp ℓ_j'
log10 BF(XY)      = (ℓ_XY − ℓ_A) / ln 10</div>
<p>A window needs <code>--min-model-sites</code> sites (5). The geometric mean counts a window as
about one site, so linked sites cannot pile up into false certainty; it also keeps posteriors
moderate. With no sex chromosome selected, these posteriors still compare the three types with
each other.</p>

<h3>7. Gametolog frequencies and divergence</h3>
<p>For each site, the frequencies of b on the X and on the Y average the subtypes with weights
a_l, f_l being the plug-in frequency of subtype l:</p>
<div class="eq">f_X = a1·f1 + a2·(1 − f2) + a4
f_Y = a2 + a3·f3 + a4·(1 − f4)
d_x = Σ 2·f_X(1 − f_X)·C/(C − 1) / L_both        C = 2N_F + N_M
d_y = Σ 2·f_Y(1 − f_Y)·C/(C − 1) / L_both        C = N_M
dxy = Σ [f_X(1 − f_Y) + f_Y(1 − f_X)] / L_both</div>
<p>The sums run over the window's model sites. L_both (<code>n_callable_both</code>) counts the
bases with at least <code>--min-depth</code> reads in both pools, <b>reads of any mapping
quality</b>, as the sites themselves are counted from all the reads of the VCF. These values mean
something only in windows with gametologs.</p>

<h3>8. Depth</h3>
<p>The depth of a window counts reads of mapping quality <code>--min-map-quality</code> (20) or
more, outside duplicates, secondary and supplementary records. Without that filter, reads of
paralogs give depth to sequence that a pool does not have. Each pool's window depth is divided by
its median window depth, r, and the model uses y = (log2 r_F, log2 r_M), with r floored at 0.02.</p>
{table(["depth class", "female r", "male r", "density of y"], DEPTH_TABLE)}
<p>Inside a sex-limited region (one pool below 0.1, the other above 0.2) the background has
density 0, so that it does not compete with the sex-limited class. The proportions ω, the shared
covariance Σ and κ are fitted by EM on non-overlapping windows (at least 10):</p>
<div class="eq">r_wc = ω_c·g_c(y_w) / Σ_c' ω_c'·g_c'(y_w)
ω_c  = mean over windows of r_wc,                 kept ≥ 0.001, then rescaled
κ    = 2^(mean log2 depth of the duplicated class), kept in [2, 6]
Σ    = Σ_w Σ_(Gaussian c) r_wc·(y_w − μ_c)(y_w − μ_c)ᵀ / Σ r_wc</div>
<p>The standard deviations of Σ are kept ≥ 0.1 and its correlation within ±0.9. The EM starts
from ω = 0.88 for normal and 0.02 for each other class, and stops when the log likelihood no
longer increases (at most 500 iterations). Because of these bounds the likelihood need not rise at
every step, so the fit may stop short of the maximum.</p>
<p><code>post_depth_&lt;class&gt;</code> are r_wc with the fitted ω.
<code>post_depth_xy</code> adds X-hemizygous and male-limited, <code>post_depth_zw</code>
Z-hemizygous and female-limited.</p>

<h3>9. Integration and calls</h3>
<p>Each window gets a joint class c, with a depth class and a frequency term. Allele ratios and
total depth are taken as independent given the class, and the prior is <b>uniform</b> over joint
classes (the fitted ω are not used here):</p>
<div class="eq">post(c | window) ∝ L_freq(c) · g_(depth class of c)(y)
L_freq = exp ℓ_A, exp ℓ_XY or exp ℓ_ZW (section 6), or the mean of the ones listed
P(XY)  = sum over the XY classes</div>
<p>In windows with fewer than <code>--min-model-sites</code> sites, the young classes are dropped
and the frequency term is the same for all others: depth alone decides.</p>
{table(["joint class", "depth", "frequency term", "counts towards"], JOINT)}
<p><code>sex_call</code> is the most probable joint class if its group (all XY classes, all ZW
classes, or the class alone) reaches <code>--posterior-threshold</code>; otherwise
<code>autosomal</code> when the best class is autosomal and <code>uncertain</code> when not. Two
rules then override it, for each system whose frequency posterior reaches the threshold:
<code>xy_partially_diverged</code> if the depth posterior of the same system also does,
<code>conflict</code> if that of the other system does.</p>

<h3>10. Sex-linkage score</h3>
<p>A rank for finding candidate windows, not a probability. Fst, |log2 depth ratio| and the
densities of pool-specific SNPs and indels are each turned into a robust z-score over all windows;
negative values count as 0:</p>
<div class="eq">z = max(0, (x − median) / (1.4826·MAD))
score = sign · mean of the defined z</div>
<p>The sign is that of male-specific minus female-specific SNPs. When they are equal, depth
decides: towards the pool with the sequence where one pool is nearly without reads (the regions of
section 8) or the depths differ more than 4-fold; otherwise the pool with the lower depth is taken
as hemizygous (lower male depth: positive, XY-like). Positive when neither says anything.</p>
{table(["joint class", "depth", "frequency term", "counts towards"], JOINT)}
""",
        ),
        (
            "reading",
            "Reading the results",
            f"""
<h3>Three tracks</h3>
{table(["track", "what it uses", "what it cannot see"], TRACKS)}
<h3>The values of <code>sex_call</code></h3>
<p>Read ZW for XY where the system is swapped.</p>
{table(["sex_call", "meaning", "check before concluding"], CALLS)}
<h3>How far to trust a number</h3>
<ul>
<li>The threshold of {THRESHOLD:g} was calibrated on windows without sex-linkage using the
<b>frequency</b> posterior only. It is not established for the depth or integrated posteriors.</li>
<li>In a sex-limited region the depth posterior is close to 1 <b>by construction</b>: it states
that the window is inside the 0.1 / 0.2 cut-offs, not a calibrated probability.</li>
<li>When no sex chromosome is selected genome-wide (<code>m0</code>), window and site posteriors
only compare the three types with each other. They are weak evidence; the QC report and the
dashboard say so.</li>
<li>Male-limited sequence shows an association with males. It does not prove an XY pair: a
male-limited B chromosome gives the same depth.</li>
</ul>
<h3>When frequencies and depth disagree</h3>
<ol>
<li>Which model was selected genome-wide? Look at ΔBIC on the Summary sheet.</li>
<li>How many sites support the window (<code>n_sites_model</code>)?</li>
<li>Look at <code>depth_female</code> and <code>depth_male</code> themselves, not only their
ratio.</li>
<li>Look at <code>prop_multimap_*</code> and <code>avg_mapq_*</code>. They use all reads, so they
show what the mapping-quality filter removed. A pool with little depth and mostly multimapping
reads probably does not have the sequence.</li>
<li>Compare runs with different <code>--min-map-quality</code>, or with a <code>--mask</code> of
non-mappable sequence. Unmappable bases dilute depth, and a filter widens the spread of depth, so
that more windows are <code>outlier</code>.</li>
<li>Judge the whole contig or block, not single windows.</li>
</ol>
<p>Two more cautions: <code>--region</code> rescales depth to the median of the region, so do not
use it to test a depth signal; and <code>d_x</code>, <code>d_y</code>, <code>dxy</code> mean
something only in windows with gametologs.</p>
""",
        ),
        (
            "verdict",
            "The verdict: sex system and sex of the reference",
            """
<p>The last step turns the windows and the genome-wide fit into one answer: a system
(<code>XY</code>, <code>ZW</code>, <code>none</code> or <code>ambiguous</code>) and whether the
reference holds the sex-limited sequence (<code>heterogametic</code>, <code>homogametic</code> or
<code>undetermined</code>). It counts runs of consecutive windows of at least
<code>--sex-min-block</code> bp (default: two window sizes), because isolated windows occur without
sex-linkage, and BIC on linked sites is over-confident. The rules are listed in the <em>Sex
system</em> section of the README.</p>
<p>Its limits: the thresholds were not calibrated by simulation; a male-limited B chromosome is
reported as Y sequence (flagged in a note when the genome-wide model does not support XY); a
heterogametic reference whose Y windows are below 0.2 of the median depth is read as homogametic
or undetermined; and contigs shorter than the minimum block are ignored.</p>
""",
        ),
        (
            "use",
            "Options and outputs",
            table(["option", "default", "meaning"], OPTIONS)
            + table(["output", "content"], OUTPUTS),
        ),
        (
            "simulations",
            "How the simulations are generated",
            simulations(design, directory),
        ),
        (
            "results",
            "Results",
            f"""
<h3>The synthetic XY genome, analysed end to end</h3>
{
                figure(
                    tracks,
                    "chrS: PAR 0–100 kb, young stratum 100–250 kb, old stratum 250–400 kb. "
                    "Frequencies find the young stratum, depth the old one, the integrated "
                    "posterior both. "
                    "Dashed line: the threshold.",
                )
            }
<p>Selected model: <b>{summary["selected"].upper()}</b>, π̂ =
{chosen["pi"][summary["selected"]]:.3f}, ΔBIC = {chosen["delta_bic"]:.0f} against no sex
chromosome. Thinned to one site per window ({summary["n_thinned_sites"]} sites), ΔBIC is
{chosen["thinned_delta_bic"]:.1f}: with so few sites it no longer supports a sex chromosome.</p>
<h3>In short</h3>
{findings(directory)}
{results(directory)}
""",
        ),
        (
            "changes",
            "Where the method differs from the first proposal",
            f"""
<p>Simulation without any sex chromosome showed that the proposed estimator reported
sex-linkage. The fitted f absorbs about half of the variance between two pools, so the
over-dispersion came out too small and the sex-linked types absorbed the excess. The
beta-binomial approximation added false positives for small pools. Both were replaced.</p>
{
                table(
                    [
                        "N (not given)",
                        "depth",
                        "first proposal, no sex chromosome simulated",
                        "implemented",
                    ],
                    BEFORE,
                )
            }
<p>These "first proposal" values were recorded during development on 10,000 sites; the replaced
code is not kept, so the page cannot recompute them. Two other changes: the threshold default is
{THRESHOLD:g} rather than 0.8 (calibrated above), and the integrated posterior uses joint classes
rather than a decision table.</p>
""",
        ),
        (
            "limits",
            "Limits",
            """
<ul>
<li><b>ρ is biased upwards</b>, up to 1 when sites carry little information: Y-polymorphic sites
with rare alleles look autosomal. Do not read ρ as an estimate of Y diversity.</li>
<li><b>π is underestimated when sex-linked sites are a large share</b> of all sites, or are
scattered, because they inflate the over-dispersion estimate (see the sweeps).</li>
<li><b>Do not rely on <code>--estimate-error</code></b>: in the sweeps it fits e ≈ 0.023 when
the true value is 0.001. Keep the error fixed.</li>
<li><b>Small pools have little power</b>: with N = 5, fewer than two thirds of fully
gametologous windows reach 0.5, and π is overestimated at depth 10.</li>
<li>Haploid, paralog and hemizygous sites look autosomal in allele frequencies.</li>
<li>Both pools must come from one population; every library difference is confounded with sex.</li>
<li>The depth model assumes most windows are autosomal; with <code>--region</code> it is
unreliable.</li>
<li><b>Mismapping with high mapping quality</b> is removed by no filter and can still give a wrong
call (see the mismapping results).</li>
<li><b>Sex-limited sequence below 0.2</b> of the median depth in the pool that has it is left as
<code>outlier</code>.</li>
<li>The depth EM may stop before the maximum likelihood (section 8).</li>
<li><b>Not tested:</b> linkage (coalescent simulations), mapping bias on SNPs, mis-sexed
individuals,
unequal DNA contributions, and any real dataset with a known sex-determining region.</li>
</ul>
<p>The equations and the full discussion are in <code>modelling_sex_linked_sites.md</code>.</p>
""",
        ),
    ]
    nav = "".join(f'<a href="#{i}">{t}</a>' for i, t, _ in sections)
    body = "".join(
        f'<section id="{i}"><h2>{t}</h2>{content}</section>' for i, t, content in sections
    )
    return (
        '<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        f"<title>Sex-linkage model</title><style>{CSS}</style></head><body><main>"
        "<h1>The pyPSASS sex-linkage model</h1>"
        '<p class="lead">Which windows are XY or ZW linked, judged from two pools: the method, '
        "its outputs, and how it was tested.</p>"
        f"<nav>{nav}</nav>{body}</main></body></html>\n"
    )


def write_pdf(page_file: Path, pdf: Path) -> None:
    """Print the page to an A4 PDF in the light theme, with Chromium through playwright."""
    from playwright.sync_api import sync_playwright  # a development dependency

    footer = (
        '<div style="width:100%;font-size:8px;text-align:center;color:#666">'
        '<span class="pageNumber"></span> / <span class="totalPages"></span></div>'
    )
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        tab = browser.new_page(color_scheme="light")
        tab.goto(page_file.resolve().as_uri())
        tab.pdf(
            path=str(pdf), format="A4", print_background=True, display_header_footer=True,
            header_template="<span></span>", footer_template=footer,
            margin={"top": "14mm", "bottom": "16mm", "left": "13mm", "right": "13mm"},
        )  # fmt: skip
        browser.close()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", type=Path, default=ROOT / "docs/simulation_results")
    parser.add_argument("--output", type=Path, default=ROOT / "docs/sex_model.html")
    parser.add_argument(
        "--pdf", action="store_true", help="also write the page as a PDF (needs a Chromium)"
    )
    args = parser.parse_args()
    logging.disable(logging.WARNING)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(page(args.results), encoding="utf-8")
    print(f"wrote {args.output}")
    if args.pdf:
        pdf = args.output.with_suffix(".pdf")
        write_pdf(args.output, pdf)
        print(f"wrote {pdf}")


if __name__ == "__main__":
    main()
