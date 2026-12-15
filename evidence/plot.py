"""Render the README figure from archived scores. Optional dependency: matplotlib."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from check import check

ROOT = Path(__file__).resolve().parent


def plot():
    check()  # Refuse to plot if the inputs no longer match the preprints.
    with (ROOT / "fields.csv").open() as f:
        fields = list(csv.DictReader(f))
    with (ROOT / "pulses.csv").open() as f:
        pulses = [r for r in csv.DictReader(f) if r["method"] == "DKD" and r["dt"] == "0.0625"]
    fig = plt.figure(figsize=(12, 4.4), facecolor="white")
    ink = "#153040"
    slate = "#456070"
    teal = "#00776B"
    blue = "#305C9A"
    rng = np.random.default_rng(2026)
    panels = [
        ("I    Vertical gravity", "216 fields  ·  800–1,200 pc  ·  nominal noise",
         fields, "method", "e_out", "Relative force error (%)",
         [("Network", "network", slate), ("Extracted CVFM", "distilled", teal),
          ("Direct CVFM", "direct", blue), ("Matched CPU¹", "matched", slate)],
         [.01, .1, 1, 10, 100], (.012, 220), "¹ Direct fit with comparable CPU time."),
        ("II    Tidal forecasts", "48 launches  ·  clean fits  ·  DKD step of 0.0625 Myr",
         pulses, "model", "rms", "Forecast RMS (dimensionless)",
         [("Tide omitted", "omit", slate), ("Recovered tide", "partial", teal),
          ("Fixed form²", "fixed", blue), ("Known force", "cbe", slate)],
         [1e-6, 1e-5, 1e-4, 1e-3, 1e-2], (1.4e-7, .055), "² Only the amplitude is fitted. The spatial form is given."),
    ]
    for j, (title, setup, rows, key, col, xlabel, models, ticks, limits, note) in enumerate(panels):
        left = .022 + j*.505
        fig.text(left, .912, title, weight="bold", fontsize=15, color=ink)
        fig.text(left, .846, setup, fontsize=10.7, color=slate)
        ax = fig.add_axes([left+.125, .319, .262, .45])
        ax.set_xscale("log")
        ax.set_xlim(*limits)
        ax.set_xticks(ticks)
        if not j:
            ax.set_xticklabels([f"{s:g}" for s in ticks])
        ax.minorticks_off()
        ax.tick_params(axis="both", length=0, labelsize=10, colors=slate, pad=7)
        ax.set_ylim(-.46, 3.46)
        ax.set_yticks([])
        ax.grid(axis="x", color="#DCE5EA", lw=.85)
        ax.set_axisbelow(True)
        ax.set_xlabel(xlabel + "  ·  log scale", color=ink, labelpad=8, fontsize=10)
        for side in ax.spines.values():
            side.set_visible(False)
        for y, (label, method, color) in enumerate(reversed(models)):
            x = np.array([float(r[col]) for r in rows if r[key] == method])
            if len(x) != (48 if j else 216) or min(x) <= limits[0] or max(x) >= limits[1]:
                raise ValueError("Unexpected series")
            ax.scatter(x, y + rng.uniform(-.20, .20, len(x)), s=11, c=color, alpha=.40, lw=0)
            med = np.median(x)
            ax.scatter(med, y, marker="D", c=ink, edgecolor="white", s=59, lw=1.1, zorder=4)
            ax.text(-.04, y, label, va="center", ha="right", transform=ax.get_yaxis_transform(),
                    fontsize=10.1, color=ink)
            ax.text(1.05, y, f"{med:.2e}" if j else f"{med:.3f}%", va="center",
                    transform=ax.get_yaxis_transform(), color=ink, weight="bold", fontsize=9.5)
        fig.text(left, .082, note, fontsize=9.7, color=slate)
    fig.add_artist(plt.Line2D([.495, .495], [.06, .96], transform=fig.transFigure, color="#DFE7EA"))
    fig.savefig(ROOT.parent / "docs" / "comparisons.png", dpi=152)
    plt.close(fig)


if __name__ == "__main__":
    plot()
