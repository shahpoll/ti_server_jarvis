"""Recompute the +1.75% fixed-ion controls from compact WTe2 spectra.

Run with Python 3.10+ from the repository root. Only plotting needs Matplotlib.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import reduce_gaps as relaxed

HERE = Path(__file__).resolve().parent
STEP = relaxed.TICKS // 3072
A, B, C, D = "R05-005", "R05-010", "R10-005", "R10-010"
LABELS = (A, B, C, D, "Y", "Z", "H")
K_STAR = (405 * STEP, 0)
TABLES = {
    A: "24x12-005.tsv", B: "R05-010.tsv", C: "R10-005.tsv", D: "24x12-010.tsv",
    "Y": "Te36-y.tsv", "Z": "Te36-z.tsv", "H": "Te36-yz.tsv",
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def structures():
    """Reconstruct the input coordinates before XML rounding."""
    with (HERE / "geometries.tsv").open(encoding="ascii") as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["mesh"] == "24x12"]
    endpoints = {}
    for name, width in ((A, .005), (D, .010)):
        sites = [r for r in rows if float(r["width_Ry"]) == width]
        require([s["atom"] for s in sites] == ["W", "W"] + ["Te"]*4, "Site order")
        endpoints[name] = [[float(r[t+"_bohr"]) for t in "xyz"] for r in sites]
    r05, r10 = endpoints[A], endpoints[D]
    shifts = [(r10[2][i] - r05[2][i] - (r10[5][i] - r05[5][i])) / 2
              for i in range(3)]
    positions = {}
    for name in LABELS:
        xyz = [v[:] for v in (r10 if name in (C,D) else r05)]
        for i in {"Y": (1,), "Z": (2,), "H": (1,2)}.get(name, ()):
            xyz[2][i] += shifts[i]
            xyz[5][i] -= shifts[i]
        positions[name] = xyz
    return positions, shifts[1:]


def check_sites(cases):
    """Check the saved records against the two relaxed endpoints."""
    positions, shifts = structures()
    for name in LABELS:
        rec = cases[name]
        require(rec["bands_table"] == TABLES[name], f"Wrong band table for {name}")
        require(0 <= rec["max_scf_difference_meV"] < 0.025 and
                0 <= rec["max_repeat_meV"] < 1e-9, f"Review numerical checks for {name}")
        require(rec["mv_Ry"] == (.010 if name in (B,D) else .005), "Wrong electronic width")
        require(rec["fixed_ions"] == (name not in (A,D)), "Wrong geometry treatment")
        require(rec["qe_exit"] == 0 and rec["monitor_exit"] == (2 if name in (A,D) else 0),
                "Unexpected exit record")
        require(rec["scf_shared"] == 91 and rec["batches_with_terminal_flags"] ==
                rec["batches"] == (63 if name == C else 62), "Unexpected audit coverage")
        require(len(rec["force_Ry_bohr"]) == 18 and all(map(math.isfinite, rec["force_Ry_bohr"])),
                "Invalid forces")
        xyz = positions[name]
        atoms = rec["atoms_bohr"]
        require([s for s,_ in atoms] == ["W","W"] + ["Te"]*4 and
                all(math.dist(p, v) < 1.e-10 for p,(_,v) in zip(xyz, atoms)),
                f"Unexpected coordinates for {name}")
    require(len({cases[n]["density_sha256"] for n in LABELS}) == len(LABELS),
            "Repeated density identity")
    return shifts


def measure(table, points):
    """Compare extrema and the edge offsets at a single shared bulk momentum."""
    indirect, direct = relaxed._gaps(table, points)
    vb = max(points, key=lambda k: table[k][0])
    cb = min(points, key=lambda k: table[k][1])
    dm = min(points, key=lambda k: table[k][1]-table[k][0])
    v, c = table[K_STAR]
    local = 1000*(c-v)
    ov, oc = 1000*(table[vb][0]-v), 1000*(c-table[cb][1])
    require(abs(indirect-(local-ov-oc)) < 1.e-9, "Inconsistent offset decomposition")
    return dict(indirect=indirect, direct=direct, local=local, valence_offset=ov,
                conduction_offset=oc, extrema_ticks=[vb,cb,dm])


def paired_results(tables, core):
    shared = set.intersection(*(set(t) for t in tables.values()))
    require(len(core) == 1370 and len(shared) == 1387 and core < shared,
            "Unexpected common momentum sets")
    results = {}
    for name in LABELS:
        t = tables[name]
        require(len(t) == (1397 if name == C else 1387), "Unexpected table length")
        row = measure(t, shared)
        require(row == measure(t, core) == measure(t, set(t)),
                f"Inspect refinement sensitivity in {name}")
        results[name] = row
    return results


def cpu_check(rows, tables):
    """Compare the two builds on matching densities and signed k points only."""
    labels = {"R05": A, "R10": C, "H": "H"}
    keys = {(g, i, b) for g in labels for i in (0, 404, 405, 460, 461) for b in (124, 125)}
    matched = {}
    for row in rows:
        geom, i, band = row["geometry"], int(row["x_over_3072"]), int(row["band"])
        key = (geom,i,band)
        require(key in keys, "Unexpected or duplicate CPU edge")
        keys.remove(key)
        gpu = tables[labels[geom]][i * STEP, 0][band - 124]
        cpu, saved = float(row["CPU_eV"]), float(row["GPU_eV"])
        require(abs(saved-gpu) < 1.e-12 and math.isfinite(cpu), "CPU reference mismatch")
        matched[key] = (cpu, saved, row)
    require(not keys, "Incomplete CPU comparison")
    raw, referenced = [], []
    for (geom, _, _), (cpu, gpu, row) in matched.items():
        v_cpu, v_gpu, _ = matched[geom, 0, 124]
        rel_cpu = 1000 * (cpu - v_cpu)
        rel_gpu = 1000 * (gpu - v_gpu)
        delta = 1000 * (cpu - gpu)
        for column, value in (("CPU_minus_GPU_meV", delta),
                              ("CPU_relative_VGamma_meV", rel_cpu),
                              ("GPU_relative_VGamma_meV", rel_gpu),
                              ("relative_difference_meV", rel_cpu - rel_gpu)):
            require(abs(float(row[column]) - value) < 1.e-9, f"Inconsistent {column}")
        raw.append(abs(delta))
        referenced.append(abs(rel_cpu - rel_gpu))
    return max(raw), max(referenced)


def band_cuts(tables):
    """Extract two measured k_y=0 windows on the same five narrow-width potentials."""
    cuts = {}
    for name in (A, "Y", "Z", "H", C):
        table = tables[name]
        v_gamma = table[0, 0][0]
        require(v_gamma == max(v for v, _ in table.values()), "Valence maximum moved from Gamma")
        for field, lo, hi in (("conduction", 440, 480), ("direct", 397, 413)):
            points = sorted(k for k in tables[A] if k[1] == 0 and lo*STEP <= k[0] <= hi*STEP)
            require(all(k in table for k in points), "Incomplete band cut")
            # Use the same energy zero within each structure, never between potentials.
            samples = [[k[0], 1000 * (table[k][1] - (v_gamma if field == "conduction" else table[k][0]))]
                       for k in points]
            cuts.setdefault(field, {})[name] = samples
    return cuts


def calculate():
    relaxed._check_files(HERE)
    cases = json.loads((HERE/"controls.json").read_text(encoding="ascii"))
    require(set(cases) == set(LABELS), "Wrong case inventory")
    shift = check_sites(cases)

    def read(name):
        with (HERE/name).open(encoding="ascii", newline="") as stream:
            return relaxed._read_edges(stream)

    core = relaxed._common_points([read(file) for file in relaxed.CASES.values()])
    tables = {n:read(cases[n]["bands_table"]) for n in LABELS}
    require(all(len(tables[n]) == cases[n]["distinct"] for n in LABELS), "Receipt count")
    values = paired_results(tables, core)
    with (HERE/"cpu-edges.tsv").open(encoding="ascii") as f:
        cpu_error, relative_error = cpu_check(csv.DictReader(f, delimiter="\t"), tables)
    g = {n:r["indirect"] for n,r in values.items()}
    changes = dict(relaxed=g[D]-g[A], width_R05=g[B]-g[A], width_R10=g[D]-g[C],
                   geometry_005=g[C]-g[A], geometry_010=g[D]-g[B],
                   width_geometry=(g[D]-g[C])-(g[B]-g[A]),
                   y=g["Y"]-g[A], z=g["Z"]-g[A], yz=g["H"]-g[A],
                   yz_interaction=g["H"]-g["Y"]-g["Z"]+g[A], remainder=g[C]-g["H"])
    return dict(cases=values, changes_meV=changes, Te3_yz_bohr=shift,
                cuts=band_cuts(tables), ticks_per_reciprocal_vector=relaxed.TICKS,
                pair_fraction=changes["yz"]/changes["geometry_005"],
                max_cpu_delta_meV=cpu_error,
                max_cpu_relative_delta_meV=relative_error,
                max_anchor_delta_meV=max(r["max_scf_difference_meV"] for r in cases.values()))


def report(data):
    print("24 × 12 at +1.75%  |  1,387 common momenta  |  meV")
    print("Geometry-width   indirect    min direct")
    for n, row in data["cases"].items():
        print(f"{n:<15} {row['indirect']:+9.3f}    {row['direct']:10.3f}")
    d = data["changes_meV"]
    print(f"Both relaxed endpoints             {d['relaxed']:+.3f}")
    print(f"Width alone at R05 and R10         {d['width_R05']:+.3f}  {d['width_R10']:+.3f}")
    print(f"Geometry alone at 0.005, 0.010 Ry  {d['geometry_005']:+.3f}  {d['geometry_010']:+.3f}")
    print(f"Te3/Te6 y + z at 0.005 Ry          {d['yz']:+.3f}  ({data['pair_fraction']:.2%}"
          " of the geometry change at 0.005 Ry)")
    print(f"Remaining change                   {d['remainder']:+.3f}")
    print(f"Mixed y,z difference               {d['yz_interaction']:+.4f}  (unresolved)")
    print(f"Largest recorded SCF edge mismatch {data['max_anchor_delta_meV']:.4f}")
    print(f"Largest CPU/GPU difference         {data['max_cpu_delta_meV']:.3g}  (five points, three geometries)")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--json", action="store_true", help="Include offsets, extrema ticks and diagnostics")
    p.add_argument("--output", type=Path, help="Also draw the comparison as a PNG")
    args = p.parse_args()
    data = calculate()
    if args.output:
        from plot_controls import plot
        positions, _ = structures()
        plot(data, positions[A], args.output)
    if args.json:
        print(json.dumps(data, indent=2, allow_nan=False))
    else:
        report(data)


if __name__ == "__main__":
    main()
