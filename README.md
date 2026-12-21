# Strain, topology and edge spin in monolayer 1T′-WTe₂

**How can the bands overlap by 47.57 meV and still support a nontrivial topological index?** At +1% short-axis strain, the two band edges occur at different momenta. The smallest separation between bands 124 and 125 at the same sampled momentum is **135.11 meV**.

Inversion parity and Wilson loops both support **ν = 1** for the lower band manifold. An ideal ribbon shows **local helical spin texture**. Spin and velocity reverse between time-reversed partners on the same edge. Tracking those states through the projected bulk overlap remains an open question.

[Strain controls](benchmark/relaxed/README.md#what-changes-when-the-ions-move) · [Bulk topology](#bulk-topology-at-1-strain) · [Edge localization](#edge-localization) · [Spin texture](#local-helical-spin-texture) · [Connectivity](#ribbon-connectivity) · [Reproduce](#reproduce-the-results) · [ICAP corrections](docs/corrections.md)

**Research contributions.** The original [ICAP 2025 study](docs/icap.md#conference-record) was a collaboration between Shahriar Pollob, Apu Das, Mohammad Dilwar Ali Alvee and M. Shahnoor Rahman. Pollob subsequently investigated the strain dependence of the electronic structure, bulk topology, edge localization and spin texture presented here.

## Strain and band overlap

Short-axis tension reduces both the overlap and the minimum direct separation. In the baseline PBE calculations with spin-orbit coupling (12 × 6 × 1 density mesh), the sampled **signed indirect gap** rises from **−124.16 meV** at zero strain to **−47.57 meV** at +1.0% and **+5.49 meV** at +1.75%. The **minimum direct gap** falls from 141.52 to 129.86 meV over the same interval.

![The indirect gap increases with short-axis strain while the minimum direct gap decreases. At +1.75% four separate ionic relaxations give positive sampled indirect gaps.](benchmark/results/strain-response.png)

**(a)** The indirect gap compares the conduction minimum and valence maximum anywhere in the sampled zone. Shading marks negative values, where the bands overlap. **(b)** The direct gap compares both bands at the same momentum before taking the minimum. **(c)** Each point uses a separate relaxation at +1.75%. The Marzari–Vanderbilt width σ sets the electronic smearing. Lines connect calculated points as a guide to the eye. [Numerical tables](benchmark/results/summary.md) · [Methods](benchmark/README.md) · [Convergence checks](docs/validation.md)

> **ICAP 2025 correction.** The [conference calculation](docs/icap.md) used a different structure and pseudopotentials. Its −298.2 meV path gap belongs to that archive. The original claims of a verified Z₂ index, helical edge states, quantized spin Hall conductivity and a 5 meV fit [were not established by the archived calculations](docs/corrections.md).

### Which axis is stretched?

The short lattice vector *a* has a reference length of 3.484070 Å. The applied strain is the fractional change in this length. The long vector *b* stays at 6.292419 Å and the cell height at 20 Å. The strained cells relax internally. The zero-strain coordinates pass the same force criterion. This constraint matters because a free sheet could contract in the transverse direction.

![Three views of unstrained monolayer WTe₂. The dashed cell contains two tungsten and four tellurium atoms. Strain is applied along the short axis a.](benchmark/results/structure.png)

**(a)** The dashed rectangle encloses one unstrained W₂Te₄ cell. The red arrow spans the short repeat along *x*. The fixed long axis lies along *y*, with *z* normal to the sheet. **(b, c)** The oblique and side views show the tungsten sites (blue) between the two tellurium layers (gold). [Reference coordinates](benchmark/inputs/final.tsv) · [Drawing code](benchmark/geometry.py)

The sampled valence maximum stays at Γ. The conduction minimum lies away from Γ and moves towards it under tension. The smallest direct separation occurs at a third momentum. This is why a single gap at Γ misses both trends.

| Self-consistent mesh | Indirect response | Minimum direct response |
|---|---:|---:|
| 12 × 6 × 1 | +80.81 | −6.26 |
| 18 × 9 × 1 | +81.82 | −6.60 |

Responses are in meV per percentage point of short-axis strain, calculated from the difference between +0.5% and −0.5% with local refinement of the band extrema.

**How robust is the positive value at +1.75%?** Four [separate relaxations](benchmark/relaxed/README.md) give **+7.38 to +11.34 meV** on 1,370 common momenta. On the 24 × 12 × 1 mesh, doubling the smearing width from 0.005 to 0.010 Ry lowers the gap by **3.84 meV** when each structure relaxes.

**What caused the drop?** Computing both widths at both geometries isolates the role of atomic motion. At either fixed geometry, the larger width *raises* the gap by 0.61–0.62 meV. Changing the coordinates at fixed width *lowers* it by 4.45–4.46 meV. At 0.005 Ry, moving just two Te atoms reproduces **3.77 of the 4.45 meV** decrease. [See the controlled comparison and displacement tests](benchmark/relaxed/README.md#what-changes-when-the-ions-move).

An unsampled pocket could lower any positive estimate. [Optimization warnings and floating-point flags](benchmark/relaxed/README.md#limits) also merit scrutiny. The **critical strain remains unresolved**. [Earlier fixed-position control](benchmark/mesh_width/README.md)

## Bulk topology at +1% strain

A direct gap throughout the Brillouin zone would separate the lowest 124 bands as a group at every momentum. That group can carry a Z₂ index even when there is no single energy inside the gap across the whole zone. Two calculations test the index for the +1% structure.

**Inversion parity.** Projecting inversion onto the lower 124 Quantum ESPRESSO spinors gives 30, 31, 31 and 31 odd-parity pairs at Γ, X, Y and M. The four factors multiply to −1, giving **ν = 1**. The 96 deeper bands omitted from the Wannier model contribute a factor of +1 at each point.

**Wilson loops.** The lowest 28 states of the 44-state Wannier model give odd crossing parity along both reciprocal directions at all three resolutions, with 48, 96 and 144 points per loop.

![Wilson phases on the finest mesh for loops along each reciprocal axis. The dashed line crosses the phase curves once in each panel.](benchmark/topology/wilson.png)

Each panel shows 28 phases over 73 transverse slices. An open circle marks the single crossing of the 0.47-cycle reference in each direction, giving odd parity in both panels. Changing the reference can change the count while leaving its parity odd. [Parity table, phase data and checks](benchmark/topology/README.md)

The index applies to this +1% structure. The sign change of the sampled indirect gap by +1.75% leaves the topology at that strain undetermined.

## Edge localization

An ideal long edge preserves momentum along the edge. At fixed parallel momentum *q*, a ribbon level can lie between the projected bulk bands even when the full spectrum overlaps. Here *q* = *kᵧb*/(2π) runs from 0 at Γ to 1/2 at Y along the positive half-zone. Ribbon energies use the +1% DFT reference of 1.97456 eV.

![Projected bulk gaps at four short-axis strains and the sampled intervals where each projected gap changes sign.](benchmark/results/overlap-map.png)

At zero strain the projected gap changes sign between *q* = 0.0781 and 0.0807. At +1.0% the crossing lies closer to Γ, between 0.0443 and 0.0469. Panel (b) magnifies the zero crossings. Rings mark the two adjacent samples with opposite signs for each strain. The lines are guides to the eye. [Projected extrema](benchmark/data/projected-extrema.tsv) · [Gap definition and analysis](docs/edge-study.md)

The ribbon uses a 44-state Wannier model tested against bulk DFT energies away from its training mesh. Within 0.30 eV of the reference, the RMS differences were **0.553 meV** for 722 valence levels and **0.533 meV** for 648 conduction levels. Edge termination and spin matrix elements require separate checks. [Model and selection criteria](docs/edge-study.md#model-and-selection-criteria)

![Fourteen ribbon levels at five surveyed momenta. The lower pair gains boundary weight smoothly across 49 momenta, with a close view near 50 percent.](benchmark/long_edge/localized-p010.png)

**(a)** At +1.0%, 14 levels at five of 15 sampled momenta meet the localization and isolation criteria in both 40-cell and 64-cell ribbons. The two sides nearly coincide in energy, so the levels appear as seven diamonds.

**(b)** Following the lower pair over 49 momenta shows how the classification changes. In the 64-cell ribbon the smaller of the two outer-three-cell weights grows smoothly from 48.19% to 61.26%. The 50% cutoff defines a selection rule. The scan alone cannot establish protected conduction or a helical branch. [Threshold tests](docs/edge-study.md#how-the-localization-rule-changes-the-result) · [Saved states and replay](benchmark/long_edge/README.md)

## Local helical spin texture

For each momentum pair, the calculation identifies the time-reversed partner by wavefunction overlap before comparing spin and velocity. The spin operators come from the underlying Quantum ESPRESSO spinors. The graphs show all three components in the 64-cell ribbon, with *y* along the long edge and *z* normal to the sheet.

![Spin components at positive and negative momenta on the two edges of the 64-cell ribbon for the lower and upper branches.](benchmark/spin/spin-texture.png)

The black marks flag samples that miss at least one requirement when both widths and both edges are tested. The shaded central intervals were outside the spin scan.

| Branch | Sampled momentum magnitudes | Passed all checks | What limited the count |
|---|---|---:|---|
| Lower | 1/12 to 1/6 | **33 of 35** | Two samples fell below the localization threshold |
| Upper | 1/8 to 1/6 | **14 of 17** | Three samples in the 40-cell ribbon failed partner, spin or tracking checks |

On the lower branch, spin and velocity reverse at all 35 sampled magnitudes. The 49-point localization scan above covers a smaller interval and answers a separate question. [All 208 paired observations, tests and exceptions](benchmark/spin/README.md)

![Lower branch on the left edge. Two states with nearly equal energy at opposite momenta have reversed longitudinal spin and group velocity.](benchmark/results/spin-velocity.png)

On the **left edge at q = ±3/32**, both levels lie 33.61 meV below the reference. From negative to positive momentum the longitudinal spin changes from −0.874 to +0.874 in units of ħ/2, while the group velocity reverses at nearly constant speed (1.18 × 10⁵ m/s). Circles mark the same pair in all three panels. [Dispersion and velocity check](benchmark/spin/README.md#dispersion-and-velocity)

## Ribbon connectivity

Can we follow either localized branch continuously from the valence bands to the conduction bands? The calculation resolves two groups of states at Y. Both visible arms of the lower group approach the valence continuum. Both arms of the upper group approach the conduction continuum.

![Projected bulk boundaries and selected ribbon levels from Γ to Y, with a close view of the overlap near Γ. Filled and open symbols denote the two tracked arms.](benchmark/connectivity/connectivity.png)

**(a)** Grey points show selected 64-cell ribbon levels. Blue and rust symbols show lower and upper pairs that meet the criteria at both widths. **(b)** Near Γ the shaded projected continua overlap. The identity of the tracked states through this region remains unresolved.

The corrected time-reversal test near Y compares opposite momenta, 95/192 and 97/192. It supports local pairing on the same edge. We have yet to demonstrate a continuous localized path between the bands, protection against backscattering or quantized spin Hall conductivity. [Tracking, corrected partner test and symmetry limits](benchmark/connectivity/README.md)

## Reproduce the results

From the repository root, check two results with the Python standard library alone. The first command should recover the **−3.839 meV** relaxed gap change at +1.75%. The second should give **ν = 1** from parity and both finest Wilson flows at +1%.

```sh
python3 -B benchmark/relaxed/controls.py
python3 -B benchmark/topology/replay.py
```

For the full test suite and all figures, use Python 3.13 on a CPU.

```sh
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/check_study.py
```

The [driver](scripts/check_study.py) checks the input records, recomputes gaps, displacements and projections, recounts the finest Wilson flows, tests the spin and ribbon records and rebuilds the archive comparisons. It writes the study figures to `build/benchmark/` and the ICAP figures to `build/figures/`. For print, run `python scripts/check_study.py --pdf` to also write all 12 figures to `build/print/`. The plots and labels use vector graphics. The shaded atomic models use raster rendering.

This replay starts from saved band energies, parity records, Wilson phases and ribbon observables. Fresh Quantum ESPRESSO and Wannier90 calculations require [additional inputs](benchmark/inputs/README.md) and [model files](benchmark/long_edge/README.md#recalculate-from-a-matching-model).
