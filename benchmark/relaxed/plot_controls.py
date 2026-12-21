"""Fixed-cell WTe2 controls. The band windows contain only sampled eigenvalues."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.ticker import MultipleLocator
import numpy as np

BENCHMARK = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BENCHMARK))
sys.path.insert(0, str(BENCHMARK.parent / "scripts"))
import geometry
import plotstyle as style

R05, R10 = "R05-005", "R10-005"
SERIES = {
    R05: (style.BLUE, "o", "-", r"$R_{05}$"),
    "Z": (style.PURPLE, "v", (0, (2.4, 1.8)), r"$Z$ ($u_z$)"),
    "Y": (style.TEAL, "^", (0, (4, 1.6, 1, 1.6)), r"$Y$ ($u_y$)"),
    "H": (style.RUST, "s", "-", r"$H$ ($u_y,u_z$)"),
    R10: (style.INK, "D", (0, (4, 2.2)), r"$R_{10}$"),
}


def widths(ax, cases):
    """Horizontal pairs share the atomic positions. The diagonal changes both inputs."""
    gap = {k: v["indirect"] for k, v in cases.items()}
    sigma = [.005, .010]
    ax.set(xlim=(.00425, .01075), ylim=(5.7, 13.15), yticks=range(6, 14, 2),
           xticks=sigma, xticklabels=["0.005", "0.010"],
           xlabel=r"$\sigma_{\rm MV}$ (Ry)", ylabel=r"$E_{\rm g}^{\rm ind}$ (meV)")
    ax.yaxis.set_minor_locator(MultipleLocator(.5))
    ax.plot(sigma, [gap[R05], gap["R10-010"]], color=style.GRAY, lw=1, ls=(0, (4, 3)))
    for narrow, wide, shift in ((R05, "R05-010", .56), (R10, "R10-010", -.58)):
        color, symbol, _, name = SERIES[narrow]
        levels = [gap[narrow], gap[wide]]
        ax.plot(sigma, levels, color=color, lw=1.1)
        for x, y, relaxed in zip(sigma, levels, (narrow == R05, narrow == R10)):
            ax.plot(x, y, marker=symbol, ms=5.6, mew=1.1, mec=color,
                    mfc=color if relaxed else "white")
        ax.text(.0075, np.mean(levels) + shift, name, color=color, ha="center", va="center")
    ax.text(.0075, (gap[R05] + gap["R10-010"]) / 2, "Relaxed", color=style.GRAY,
            ha="center", va="center", bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    style.panel(ax, "a")
    ax.text(.96, .96, r"$\varepsilon_{xx}=+1.75\%$", transform=ax.transAxes,
            fontsize=9.2, ha="right", va="top")


def displacement(ax, xyz_bohr, shift_bohr):
    """R05 projected onto yz. Draw opposite scaled displacement vectors at Te3 and Te6."""
    cell = np.array([6.69915734235, 11.890948714, 37.794522493]) * geometry.BOHR
    xyz = np.asarray(xyz_bohr) * geometry.BOHR
    xyz -= (xyz[2] + xyz[5]) / 2
    xyz[:, 1] -= cell[1] * np.rint(xyz[:, 1] / cell[1])
    motif = np.array(["W", "W"] + ["Te"] * 4), xyz, cell
    species, positions, links = geometry.tile(motif, 1, 3)
    # End on complete W sites rather than clipping the next periodic Te image.
    keep = np.abs(positions[:, 1]) < 5
    remap = np.cumsum(keep) - 1
    contacts = remap[links[keep[links].all(axis=1)]]
    geometry.project(ax, (species[keep], positions[keep], contacts),
                     np.eye(3)[[1, 2, 0]], (11.9, 6.9))
    arrow = 1000 * np.asarray(shift_bohr) * geometry.BOHR
    for site, sign in ((2, 1), (5, -1)):
        origin = xyz[site, 1:]
        tip = origin + sign * arrow
        vec = ax.annotate("", xy=tip, xytext=origin, arrowprops=dict(
            arrowstyle="-|>", color=style.RUST, lw=1.7, mutation_scale=12,
            shrinkA=0, shrinkB=0))
        vec.arrow_patch.set_path_effects([
            patheffects.Stroke(linewidth=3.25, foreground="white"), patheffects.Normal()])
        ax.text(origin[0] - sign * .57, origin[1] - sign * .18, f"Te{site+1}",
                ha="right" if sign > 0 else "left", va="center", fontsize=9.2,
                path_effects=[patheffects.withStroke(linewidth=2.7, foreground="white")])
    for dx, dy, label in ((.88, 0, "$y$"), (0, .88, "$z$")):
        x, z = -5.42, -2.88
        ax.annotate("", xy=(x+dx, z+dy), xytext=(x, z),
                    arrowprops=dict(arrowstyle="->", lw=.9, color=style.INK,
                                    shrinkA=0, shrinkB=0, mutation_scale=8))
        ax.text(x+1.29*dx, z+1.29*dy, label, ha="center", va="center")
    ax.text(.98, .965, r"$\pm 10^3\,\mathbf{u}$", color=style.RUST,
            transform=ax.transAxes, ha="right", va="top")
    style.panel(ax, "b", x=.015)


def dispersion(ax, data, field):
    """Display matched points with straight guides, without fitting a dispersion."""
    curves = data["cuts"][field]
    conduction = field == "conduction"
    for name, (color, symbol, line, label) in SERIES.items():
        if not conduction and name in ("Y", "Z"):
            continue
        x, y = np.asarray(curves[name]).T
        ax.plot(x / data["ticks_per_reciprocal_vector"], y, color=color, ls=line,
                marker=symbol, mfc="white" if name in ("Z", "H", R10) else color,
                mew=.8, lw=1, ms=3.45 if conduction else 4, label=label)
    ax.set_xlabel(r"$k_x a/(2\pi)$")
    if conduction:
        ax.set(xlim=(.1427, .1568), xticks=[.144, .148, .152, .156],
               ylim=(5.82, 15.45), yticks=range(6, 16, 2),
               ylabel=r"$E_{125}(k_x)-E_{124}(\Gamma)$ (meV)")
    else:
        ax.set(xlim=(.129, .1348), xticks=[.130, .131, .132, .133, .134],
               ylim=(128.1, 132.75), yticks=range(129, 133),
               ylabel=r"$E_{125}(k_x)-E_{124}(k_x)$ (meV)")
    style.minor(ax, 4, 4)
    style.panel(ax, "c" if conduction else "d")
    ax.text(.5, .954, r"$k_y=0$", ha="center", va="top", transform=ax.transAxes)


def plot(data, xyz_bohr, path):
    if path.suffix.lower() != ".png":
        raise ValueError("Expected a PNG path")
    style.apply()
    fig, ((width, atoms), (cb, direct)) = plt.subplots(2, 2, figsize=(8.15, 5.57))
    fig.subplots_adjust(left=.083, right=.981, bottom=.102, top=.98, wspace=.26, hspace=.51)
    widths(width, data["cases"])
    displacement(atoms, xyz_bohr, data["Te3_yz_bohr"])
    dispersion(cb, data, "conduction")
    dispersion(direct, data, "direct")
    fig.legend(*cb.get_legend_handles_labels(), loc="center", bbox_to_anchor=(.53, .507),
               ncol=5, columnspacing=2.15, fontsize=9.6, handlelength=2.3)
    path.parent.mkdir(exist_ok=True, parents=True)
    style.save(fig, path, dpi=style.DPI, facecolor="white")
    plt.close(fig)
