# Relaxing the ions again at +1.75% short-axis strain

Why does doubling the smearing width **reduce** the sampled gap by nearly 4 meV when the same change at fixed coordinates **increases** it? The first comparison changes two things at once. Smearing affects the electronic occupations used to compute the potential and the forces that determine the relaxed coordinates.

| Density mesh | MV width (Ry) | Signed indirect gap (meV) | Minimum direct gap (meV) |
|---|---:|---:|---:|
| 18 × 9 × 1 | 0.005 | +11.047 | 128.691 |
| 18 × 9 × 1 | 0.010 | +7.384 | 129.421 |
| 24 × 12 × 1 | 0.005 | +11.336 | 128.570 |
| 24 × 12 × 1 | 0.010 | +7.497 | 129.273 |

Each row uses a separate relaxation. On **1,370 common momenta**, changing the density mesh at either width shifts the indirect gap by less than 0.30 meV. The larger difference between widths motivated a controlled comparison on the denser mesh.

## What changes when the ions move?

Call the two 24 × 12 geometries **R05** and **R10** after the smearing width used to relax them. At each geometry, compute a self-consistent potential at each width. All four searches share **1,387 momenta**. The table gives signed indirect gaps and their changes in meV. All changes use unrounded energies.

| Atomic coordinates | 0.005 Ry | 0.010 Ry | Change with width |
|---|---:|---:|---:|
| R05 | **+11.336** | +11.959 | +0.623 |
| R10 | +6.887 | **+7.497** | +0.610 |
| Change with geometry | −4.450 | −4.462 | |

![At +1.75% strain, changing the electronic width and relaxing the atoms shift the indirect gap in opposite directions. A side view shows the Te3 and Te6 displacements. The two momentum cuts resolve the conduction minimum and the minimum direct separation.](controls.png)

**(a)** Filled symbols mark the two relaxed structures at their own Marzari–Vanderbilt width (σ). Open symbols show the same coordinates at the other width. The dashed line joins the two relaxed cases. The lines guide the eye. For example, start from R05 at 0.005 Ry, change the width at fixed coordinates (+0.623 meV), then change the geometry at 0.010 Ry (−4.462 meV). The net change is **−3.839 meV**. The geometry effect outweighs the electronic effect and has the opposite sign.

**(b)** View along the short axis of R05. Blue spheres show W and gold spheres show Te. Arrows show the opposite displacements of Te3 and Te6 in H, **magnified 1,000 times**. The actual components on Te3 are +0.00167 Å along *y* and −0.00098 Å along *z*. The lattice is drawn at the original coordinates.

**(c)** At 0.005 Ry the valence maximum stays at Γ in each case. Subtracting that case’s own band 124 energy at Γ from band 125 makes the bottom of each curve its signed indirect gap. The 27 points per curve resolve the conduction minimum. Y and Z transfer only the indicated component of the Te displacement. H transfers both. Each case has its own self-consistent potential.

**(d)** Subtracting the two bands at the *same* momentum shows the direct separation. The 13 points per curve resolve a different minimum. The plot shows R05, H and R10 for clarity. Y and Z are tabulated below. The two panels use different momentum windows along *kᵧ* = 0. Symbols mark calculated values and straight segments join adjacent samples without a fit.

### How much can one Te pair explain?

Number the [sites](geometries.tsv) from 1 in the order W, W, Te, Te, Te, Te. For each site let Δr be its R10 position minus its R05 position. Use the *y* and *z* components of **u = (Δr₃ − Δr₆)/2**. Add the selected components to Te3 and subtract them from Te6. The pair midpoint, all *x* coordinates, the four other atoms and the cell stay fixed.

| Case at 0.005 Ry | Te3 shift in (*y*, *z*) in bohr | Indirect (meV) | Minimum direct (meV) | Indirect change from R05 (meV) |
|---|---|---:|---:|---:|
| R05 | (0, 0) | +11.336 | 128.570 | 0 |
| [Y](Te36-y.tsv) | (+0.00315533, 0) | +8.517 | 130.065 | −2.820 |
| [Z](Te36-z.tsv) | (0, −0.00185603) | +10.384 | 128.465 | −0.953 |
| [H](Te36-yz.tsv) | (+0.00315533, −0.00185603) | +7.567 | 129.966 | −3.769 |
| [R10](R10-005.tsv) | All sites at R10 | +6.887 | 129.566 | −4.450 |

Together the two displacements reproduce **84.7%** of the R05 → R10 indirect-gap change at **fixed 0.005 Ry**. The remaining **−0.680 meV** is unassigned. The ratio describes a change between two numerical settings at one strain. It does not measure the fraction of the strain response due to Te. The displacement amplitudes differ, so the table alone cannot rank derivatives with respect to *y* and *z*.

The mixed difference H − Y − Z + R05 is +0.0028 meV. The corresponding difference between the two width responses (R10 minus R05) is −0.0123 meV. Neither is resolved as a physical coupling under the [numerical checks below](#limits).

### Why can the direct and indirect gaps move in opposite directions?

The sampled valence maximum stays at Γ. The conduction minimum lies at *kₓ* = 460/3072 or 461/3072 along *kᵧ* = 0. These neighboring samples are close in energy. A change of the winning sample alone gives little evidence for a different valley.

At one common bulk momentum **k★ = (405/3072, 0)** in fractional reciprocal coordinates, define the local separation D = C(k★) − V(k★), where V and C denote bands 124 and 125. Subtracting the distances from those levels to the two extrema recovers the sampled indirect gap.

**g = D − [max V − V(k★)] − [C(k★) − min C]**

From R05 to H the local separation grows by **1.396 meV**. The valence and conduction offsets grow by **3.797** and **1.369 meV**, respectively. Their combined increase more than cancels the local opening. The fixed momentum matters here. At R10 with 0.005 Ry the minimum direct gap lies at 404/3072, one step away.

## Recompute the gaps

Run from the repository root with Python 3.10 or newer. These commands use only the standard library.

```sh
python3 -B benchmark/relaxed/reduce_gaps.py
python3 -B benchmark/relaxed/controls.py
python3 -B -m unittest discover -s benchmark/relaxed -v
```

The [first script](reduce_gaps.py) compares the four separately relaxed structures. The [second](controls.py) checks the coordinates and data inventory, intersects the momenta and recomputes the gaps, offsets and CPU comparison. Pass `--json` for full precision and the two momentum cuts (integer ticks and meV) or `--output build/benchmark/controls.png` to redraw the figure with the [plotting dependencies](../../requirements.txt).

- **Inputs.** Quantum ESPRESSO 7.5, PBE with spin-orbit coupling, [pseudopotential hashes](../inputs/pseudo.sha256), 90/360 Ry cutoffs, 124 electrons, 148 spinor bands and Marzari–Vanderbilt (MV) smearing. The orthogonal cell lengths are 6.69915734235, 11.890948714 and 37.794522493 bohr. The five added fixed-ion SCFs used an unshifted 24 × 12 × 1 mesh and a 10⁻¹¹ Ry electronic convergence threshold. Their forces are diagnostics.
- **Records.** The [checksums](SHA256SUMS) cover the band tables, [relaxed coordinates and forces](geometries.tsv), [CPU comparison](cpu-edges.tsv) and [seven 24 × 12 case records](controls.json). The latter include coordinates, forces in Ry/bohr in site order (*x*, *y*, *z*), energy, input and density hashes, and recorded numerical checks. The suffix 005 or 010 gives the **electronic** width in thousandths of a Ry. The crossed tables are [R05 at 0.010](R05-010.tsv) and [R10 at 0.005](R10-005.tsv).
- **Sampling.** Divide the integer coordinates by 393216 for fractional reciprocal coordinates at zero out-of-plane momentum. The 1,370-point intersection includes 1,152 representatives of a half-shifted 96 × 48 mesh. Only the 18 × 9 relaxation at 0.005 Ry lacks the next 17 points. R10 at 0.005 Ry has ten more local samples. For the seven denser cases the extrema agree on the 1,370 points, the 1,387 shared points and each full table.
- **Reduction.** Compute min C − max V and min(C − V) separately on each potential. Multiply eV differences by 1000 for meV. The replay uses saved tables. It cannot regenerate the densities, wavefunctions or raw logs.

### Inspect the five fixed-ion inputs

The [input generator](control_inputs.py) reconstructs each original SCF input from the relaxed endpoints and verifies its SHA-256 before printing. Choose `R05-010`, `R10-005`, `Y`, `Z` or `H`. For example, these commands print the H input and its first reconstructed band batch. Neither command launches QE.

```sh
python3 -B benchmark/relaxed/control_inputs.py H
python3 -B benchmark/relaxed/control_inputs.py H --bands 1
```

The band inputs regroup each table in sorted batches of up to 16 distinct momenta (88 batches for R10-005 and 87 for each other case). They reproduce the sample sets. The original adaptive searches used different batches and repeated Γ checks.

For an independent calculation, obtain and [verify the UPFs](../inputs/README.md#external-pseudopotentials) in `inputs/pseudo/` under a fresh run root. Give each SCF its own directory directly under that root. Verify convergence and the saved potential before making a separate subdirectory for each band batch. Inside each batch, copy the parent density, XML and UPFs into `scratch/PREFIX.save/` using the **batch** prefix from the generated input. Retain the original SCF files. The recorded time limits can stop a run early. Check the actual completion and convergence of each stage.

## Limits

All four relaxed structures met the 0.0001 Ry/bohr force-component criterion. Both narrow-width relaxations produced BFGS curvature warnings, and the denser one reported a large force correction. The two 24 × 12 relaxation monitors returned 2 and required review. Both QE runs returned zero. An earlier restarted Y calculation had 24 final-iteration eigenvalue warnings and was excluded. Only the fresh Y calculation enters this comparison.

The NVHPC GPU band logs recorded IEEE invalid, divide-by-zero and inexact flags after `JOB DONE` in all 435 batches. Their origin is unresolved. The saved levels are finite and ordered. Across the seven 24 × 12 cases the recorded maximum discrepancy against the 91 SCF anchor points per case was **0.02466 meV**. Repeated energies agreed within 10⁻⁹ meV. These diagnostics do not provide a total uncertainty bound.

A GNU CPU build of QE 7.5 printed no such flags in a [limited cross-check](cpu-edges.tsv). At 0.005 Ry, the largest difference across 30 band energies was **2.81 × 10⁻⁸ meV** or **2.92 × 10⁻⁸ meV** after referencing each spectrum to band 124 at Γ. This test covered R05, H and R10, bands 124 and 125, and *kₓ* = (0, 404, 405, 460, 461)/3072 at *kᵧ* = 0. Both builds read the same saved potentials. This comparison cannot validate the parent densities or explain the flags.

Finite sampling gives an upper bound on each gap for a fixed potential. An unsampled pocket could lower the indirect gap. Force tolerance, plane-wave cutoffs under tension and cell height still need sensitivity tests. The MV width controls numerical integration. These results establish neither a transition temperature nor a critical strain or a topological index at +1.75%.
