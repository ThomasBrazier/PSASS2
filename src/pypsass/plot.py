"""Genome-wide plot of the window statistics."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

# Okabe-Ito pair, distinguishable under the common colour-vision deficiencies.
FEMALE, MALE, INK, MUTED = "#D55E00", "#0072B2", "#222222", "#6B6B6B"


def plot_windows(windows: pd.DataFrame, lengths: dict[str, int], path: Path) -> None:
    """Fst, pool-specific SNP counts and depth ratio along the concatenated contigs."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    offsets: dict[str, int] = {}
    total = 0
    for name, length in lengths.items():
        offsets[name] = total
        total += length

    fig, axes = plt.subplots(3, 1, figsize=(12, 8), sharex=True, facecolor="white")
    panels = (
        ("Fst", "Window Fst"),
        ("snps", "Pool-specific SNPs per window"),
        ("depth_ratio_log2", "log2 relative depth (female / male)"),
    )
    for ax, (_, ylabel) in zip(axes, panels, strict=True):
        ax.set_facecolor("white")
        ax.set_ylabel(ylabel, color=INK, fontsize=9)
        ax.tick_params(colors=MUTED, labelsize=8)
        ax.grid(axis="y", color="#E3E3E3", linewidth=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#BBBBBB")
        for k, (name, length) in enumerate(lengths.items()):
            if k % 2:
                ax.axvspan(offsets[name], offsets[name] + length, color="#F3F3F3", lw=0)

    def line(ax, df, col, color, label=None, width=1.0):
        x = df["pos"].to_numpy() + offsets[df["contig"].iloc[0]]
        # markers keep isolated windows (and short contigs) visible
        ax.plot(
            x, df[col].to_numpy(), color=color, linewidth=width, marker="o", markersize=2.5,
            label=label,
        )  # fmt: skip

    first = True
    for _, df in windows.groupby("contig", sort=False):
        line(axes[0], df, "fst", INK)
        line(axes[1], df, "female_snps", FEMALE, "Female-specific" if first else None, 1.8)
        line(axes[1], df, "male_snps", MALE, "Male-specific" if first else None)
        line(axes[2], df, "depth_ratio_log2", INK)
        first = False
    axes[2].axhline(0, color=MUTED, linewidth=0.8)
    if not first:
        axes[1].legend(frameon=False, fontsize=8, loc="upper right")

    axes[2].set_xlim(0, total)
    if len(lengths) <= 30:
        axes[2].set_xticks([offsets[n] + ln / 2 for n, ln in lengths.items()])
        axes[2].set_xticklabels(list(lengths), rotation=45, ha="right")
        axes[2].set_xlabel("Contig", color=INK, fontsize=9)
    else:
        axes[2].set_xlabel(f"Genome position ({len(lengths)} contigs)", color=INK, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
