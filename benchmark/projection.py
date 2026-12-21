"""Rebuild the long-edge projection from the sampled transverse extrema."""
import csv
import math
import sys
from pathlib import Path
from collections import defaultdict
from dataclasses import dataclass

import matplotlib.pyplot as plt
sys.path.append(str(Path(__file__).resolve().parents[1] / "scripts"))
import plotstyle as style


@dataclass(frozen=True)
class Slice:
    ky: float
    gap: float


def read_map(path):
    curves = defaultdict(list)
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            strain, ky = float(row["strain_percent"]), float(row["ky_frac"])
            valence, conduction = float(row["valence_eV"]), float(row["conduction_eV"])
            gap = 1000 * (conduction - valence)
            if (not math.isfinite(gap)
                    or not math.isclose(gap, float(row["gap_meV"]), rel_tol=0, abs_tol=1e-7)
                    or not 0 <= ky <= 1/6 or int(row["n_kx"]) < 2):
                raise ValueError(f"Inconsistent projected energies or sampling at {strain}%, ky={ky}")
            curves[strain].append(Slice(ky, gap))
    counts = {-0.5: 14, 0.0: 14, 0.5: 14, 1.0: 15}
    if set(curves) != set(counts):
        raise ValueError("Incomplete strain map")
    for strain, slices in curves.items():
        slices.sort(key=lambda s: s.ky)
        if (len(slices) != counts[strain] or len({s.ky for s in slices}) != len(slices)
                or slices[0].ky != 0 or slices[-1].ky != 1/6):
            raise ValueError(f"Incomplete or duplicated sampling at {strain}%")
    return curves


def boundary(slices):
    changes = [(a, b) for a, b in zip(slices, slices[1:]) if (a.gap < 0) != (b.gap < 0)]
    if len(changes) != 1:
        raise ValueError("Expected one resolved boundary on the sampled positive side")
    left, right = changes[0]
    if not left.gap < 0 < right.gap or not math.isclose(right.ky - left.ky, 1/384):
        raise ValueError("Unexpected boundary signs or sampling interval")
    return left, right


def plot_map(curves, path):
    """Compare the projected gaps and adjacent samples of opposite sign."""
    style.apply()
    styles = [(style.PURPLE, "o"), (style.BLUE, "s"),
              (style.RUST, "^"), (style.TEAL, "D")]
    fig, (ax, detail) = plt.subplots(1, 2, figsize=(7.65, 3.08),
                                    gridspec_kw={"width_ratios": [1.16, 1]})
    fig.subplots_adjust(left=.090, right=.98, wspace=.283, bottom=.185, top=.962)
    for panel, lower in ((ax, -190), (detail, -17)):
        panel.axhspan(lower, 0, color="#F0F3F6", zorder=0)
        panel.axhline(0, color=style.GRAY, lw=.7, ls="--")
        panel.set_xlabel(r"$q=k_y b/(2\pi)$")
        panel.set_ylabel(r"$E_{\rm g}^{\rm proj}(q)$ (meV)")
    for (eps, slices), (color, marker) in zip(sorted(curves.items()), styles):
        label = f"{eps:+g}%".replace("-", "−") if eps else "0%"
        ax.plot([s.ky for s in slices], [s.gap for s in slices],
                marker=marker, color=color, ms=3.6, mew=.8,
                mfc=color if marker in "o^" else "white", label=label)
        left, right = boundary(slices)
        detail.plot([s.ky for s in slices], [s.gap for s in slices],
                    marker=marker, color=color, ms=3.6, mew=.8,
                    mfc=color if marker in "o^" else "white")
        for sample in (left, right):
            detail.plot(sample.ky, sample.gap, marker="o", mfc="none", ms=7.4,
                        mec=color, mew=.8)
    style.panel(ax, "a")
    style.panel(detail, "b")
    ax.set(xlim=(-.005, .172), ylim=(-190, 415), yticks=range(-100, 401, 100),
           xticks=[0, 1/24, 1/12, 1/8, 1/6],
           xticklabels=[r"$\Gamma$", "1/24", "1/12", "1/8", "1/6"])
    style.minor(ax, 4, 4)
    ax.text(.94, .085, "Bulk overlap", ha="right", va="center", transform=ax.transAxes,
            color=style.GRAY, fontsize=9)
    ax.legend(ncol=2, loc="upper left", bbox_to_anchor=(.12, .985),
              columnspacing=.95, handlelength=1.45)
    detail.set(xlim=(.035, .105), ylim=(-17, 17), xticks=[.04, .06, .08, .10],
               yticks=[-15, -10, -5, 0, 5, 10, 15])
    style.minor(detail, 4, 5)
    style.save(fig, path)
    plt.close(fig)
