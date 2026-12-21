"""Figures for the ICAP archive. References are local to that calculation."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MultipleLocator

from hamiltonian import DATA
import plotstyle as style


def bands(table, reference, destination):
    # The archive sampled 20 equal steps on each segment. Give the segments
    # their physical lengths using the reciprocal distances in inverse angstroms.
    corners = np.loadtxt(DATA / "wte2_band.labelinfo.dat", usecols=2)
    if len(table) != 81 or len(corners) != 5 or np.any(np.diff(corners) <= 0):
        raise ValueError("Unexpected archived k path")
    x = np.interp(np.arange(81), np.arange(0, 81, 20), corners)
    fig, (top, lower) = plt.subplots(2, 1, figsize=(7.4, 4.85), sharex=True,
                                    gridspec_kw={"height_ratios": [2, 1]})
    fig.subplots_adjust(left=.105, right=.984, top=.91, bottom=.069, hspace=.055)
    for letter, ax in zip("ab", [top, lower]):
        for tick in corners[1:-1]:
            ax.axvline(tick, lw=.6, color="#A7AFB6", zorder=0)
        # Leave endpoint symbols intact at Γ and Y.
        ax.set_xlim(-.006*x[-1], 1.006*x[-1])
        ax.axhline(0, lw=.6, color=style.GRAY, ls=(0, (4, 3)), zorder=0)
        style.panel(ax, letter, .018, .956)
        style.minor(ax, x=None)
    colors = (style.BLUE, style.RUST)
    for i, color in enumerate(colors):
        top.plot(x, table[:, 5+i]-reference, color=color, ls="none", marker="os"[i],
                 ms=3.7, mew=.85, mfc="white", zorder=3, label=f"QE {52+i}")
        top.plot(x, table[:, 7+i]-reference, color=color, lw=1.08, label=f"Wannier {26+i}")
        lower.plot(x, table[:, 9+i], color=color, lw=.95, marker="os"[i], ms=2.45)
    top.set_ylabel(r"$E-E_{\mathrm{ref}}$ (eV)")
    top.legend(ncols=4, loc="lower center", bbox_to_anchor=(.5, 1.005), fontsize=9.5,
               columnspacing=1.8)
    lower.set_ylabel(r"$E_{\mathrm{Wannier}} - E_{\mathrm{QE}}$ (meV)")
    lower.set_xticks(corners, [r"$\Gamma$", "X", "M", r"$\Gamma$", "Y"], fontsize=11)
    lower.set_ylim(-255, 90)
    residuals = table[:, 9:11]
    idx, pair = np.unravel_index(np.abs(residuals).argmax(), residuals.shape)
    delta = residuals[idx, pair]
    kx, ky = table[idx, 1:3]
    label = rf"${delta:+.1f}$ meV at $({kx:.2f}, {ky:g})$"
    lower.annotate(label, xy=(x[idx], delta), xytext=(32, 7),
                   textcoords="offset points", fontsize=9, color=colors[pair],
                   bbox=dict(fc="white", ec="none", pad=.32),
                   arrowprops=dict(arrowstyle="-", lw=.7, color=colors[pair]))
    style.save(fig, destination)
    plt.close(fig)


def optical(destination):
    values = np.loadtxt(DATA / "wte2-kubo_S_xy.dat")
    if (values.shape != (401, 3) or not np.isfinite(values).all()
            or values[0, 0] != 0 or np.any(np.diff(values[:, 0]) <= 0)):
        raise ValueError("Expected the three-column complex optical spectrum")
    energy, real, imag = values.T
    fig, ax = plt.subplots(figsize=(6.9, 3.03), layout="constrained")
    ax.axhline(0, lw=.6, color=style.GRAY)
    ax.plot(energy, real, color=style.BLUE)
    ax.plot(energy, imag, color=style.RUST, ls=(0, (4, 2)))
    ax.set(xlim=(0, energy[-1]), xlabel=r"Photon energy, $\hbar\omega$ (eV)",
           ylabel=r"$\sigma_{xy}^{\mathrm{sym}}$ (S cm$^{-1}$)")
    ax.xaxis.set_major_locator(MultipleLocator(.5))
    style.minor(ax, x=5)
    for curve, label, color in ((real, "Re", style.BLUE), (imag, "Im", style.RUST)):
        ax.annotate(label, (3.74, np.interp(3.74, energy, curve)), xytext=(0, -5),
                    textcoords="offset points", ha="center", va="top", color=color)
    ax.text(.96, .115, r"$\sigma_{xy}^{\mathrm{sym}} = (\sigma_{xy}+\sigma_{yx})/2$",
            transform=ax.transAxes, ha="right", fontsize=11)
    style.save(fig, destination)
    plt.close(fig)


def ribbon(records, destination):
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(7.45, 3.32))
    fig.subplots_adjust(left=.083, right=.968, bottom=.19, top=.975, wspace=.078)
    zoom = axes[1].inset_axes([.555, .285, .395, .38])
    zoom.set(xlim=(-109, -106.3), ylim=(96, 98), xticks=[-108, -107], yticks=[96, 97, 98])
    zoom.tick_params(labelsize=8, length=2.7, pad=2)
    for ax, letter, width in zip(axes, "ab", (30, 40)):
        subset = records[(records[:, 0] == width) & (abs(records[:, 1]) == .3)]
        for direction, color, marker in [(1, style.BLUE, "o"), (-1, style.RUST, "s")]:
            data = subset[direction * subset[:, 1] > 0]
            if len(data) == 0:
                raise ValueError("Missing ribbon levels")
            label = rf"$k_x a/(2\pi) = {direction*.3:+.2f}$"
            for panel in ([ax, zoom] if width == 40 else [ax]):
                panel.scatter(data[:, 2]*1000, data[:, 3]*100, facecolor="none",
                              edgecolor=color, s=14.5, lw=.77, label=label, marker=marker)
        style.panel(ax, letter, .04, .955)
        ax.text(.16, .95, f"{width} cells", transform=ax.transAxes, va="top")
        ax.set(xlim=(-315, 315), ylim=(-4, 109), xticks=[-300, -150, 0, 150, 300])
        ax.axvline(0, lw=.58, color=style.GRAY, ls=(0, (4, 3)), zorder=0)
        style.minor(ax, x=3)
    axes[1].legend(loc="upper right", fontsize=9, handlelength=1.1)
    axes[1].annotate("", xy=(-108, 97), xytext=(.17, 1), textcoords=zoom.transAxes,
                     arrowprops=dict(arrowstyle="-", color=style.GRAY, lw=.6,
                                     shrinkA=0, shrinkB=4))
    axes[0].set_ylabel("Weight in first three cells (%)")
    fig.supxlabel(r"$E-E_{\mathrm{ref}}$ (meV)", fontsize=10.5, x=.525, y=.023)
    style.save(fig, destination)
    plt.close(fig)


def render(results, destination, reference):
    style.apply()
    destination.mkdir(exist_ok=True, parents=True)
    bands(np.loadtxt(results / "path.tsv", skiprows=1), reference, destination / "bands.png")
    optical(destination / "optical.png")
    ribbon(np.loadtxt(results / "ribbon.tsv", skiprows=1), destination / "ribbon.png")
