"""Regression and rejection tests for the matched +1.75% controls."""
import csv
import json
import unittest
from copy import deepcopy

import controls as ctrl
import control_inputs as decks
from controls import A, B, C, D


def read_table(name):
    with (ctrl.HERE / name).open(encoding="ascii") as stream:
        return ctrl.relaxed._read_edges(stream)


class MatchedControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = ctrl.calculate()
        cls.cases = json.loads((ctrl.HERE / "controls.json").read_text(encoding="ascii"))
        cls.tables = {k: read_table(path) for k, path in ctrl.TABLES.items()}
        cls.core = set(read_table("18x9-005.tsv"))
        with (ctrl.HERE / "cpu-edges.tsv").open(encoding="ascii") as stream:
            cls.cpu = list(csv.DictReader(stream, delimiter="\t"))

    def test_gaps_and_locations(self):
        expected = {
            A: (11.336381, 128.569619, 460), B: (11.959018, 128.276038, 460),
            C: (6.886864, 129.565931, 461), D: (7.497205, 129.272860, 461),
            "Y": (8.516614, 130.065130, 461), "Z": (10.383872, 128.464652, 460),
            "H": (7.566915, 129.965936, 461),
        }
        for label, (gap, separation, x) in expected.items():
            with self.subTest(case=label):
                row = self.result["cases"][label]
                self.assertAlmostEqual(row["indirect"], gap, places=6)
                self.assertAlmostEqual(row["direct"], separation, places=6)
                self.assertEqual(row["extrema_ticks"][:2], [(0, 0), (x * ctrl.STEP, 0)])
        r10 = self.result["cases"][C]
        self.assertEqual(r10["extrema_ticks"][2], (404 * ctrl.STEP, 0))
        self.assertAlmostEqual(r10["local"], 129.569948, places=6)
        self.assertGreater(r10["local"], r10["direct"])

    def test_band_windows_use_measured_points_and_recover_extrema(self):
        ticks = self.result["ticks_per_reciprocal_vector"]
        self.assertEqual(ticks, 393216)
        for field, count, key in (("conduction", 27, "indirect"), ("direct", 13, "direct")):
            window = self.result["cuts"][field]
            self.assertEqual(set(window), {A, C, "Y", "Z", "H"})
            grid = [x for x, _ in window[A]]
            self.assertEqual(len(set(grid)), count)
            for label, samples in window.items():
                table = self.tables[label]
                self.assertEqual([x for x, _ in samples], sorted(grid))
                for x, y in samples:
                    v, c = table[x, 0]
                    reference = table[0, 0][0] if key == "indirect" else v
                    self.assertAlmostEqual(y, 1000 * (c - reference))
                self.assertAlmostEqual(min(y for x, y in samples),
                                       self.result["cases"][label][key])

    def test_band_windows_reject_wrong_reference(self):
        tables = dict(self.tables)
        tables["Z"] = tables["Z"].copy()
        tables["Z"][0, 0] = (-10., 1.)
        with self.assertRaisesRegex(ValueError, "Valence maximum"):
            ctrl.band_cuts(tables)

    def test_both_paths_between_relaxed_endpoints(self):
        d = self.result["changes_meV"]
        self.assertAlmostEqual(d["relaxed"], -3.839176, places=6)
        self.assertAlmostEqual(d["width_R05"] + d["geometry_010"], d["relaxed"])
        self.assertAlmostEqual(d["geometry_005"] + d["width_R10"], d["relaxed"])
        self.assertAlmostEqual(d["width_geometry"], -.012297, places=6)
        self.assertGreater(min(d["width_R05"], d["width_R10"]), 0)
        self.assertLess(max(d["geometry_005"], d["geometry_010"]), 0)

    def test_displacement_decomposition(self):
        d = self.result["changes_meV"]
        self.assertAlmostEqual(d["yz_interaction"], .002810, places=6)
        self.assertAlmostEqual(d["y"] + d["z"] + d["yz_interaction"], d["yz"])
        self.assertAlmostEqual(d["remainder"], -.680051, places=6)
        self.assertAlmostEqual(self.result["pair_fraction"], .84716293)
        cases = self.result["cases"]
        for key, diff in (("local", 1.396316), ("valence_offset", 3.797198),
                          ("conduction_offset", 1.368584)):
            self.assertAlmostEqual(cases["H"][key] - cases[A][key], diff, places=6)

    def test_displacement_keeps_other_sites_and_midpoint(self):
        for label, site, axis in (("Y", 2, 2), ("H", 5, 1), ("Z", 0, 0), (B, 4, 1)):
            cases = deepcopy(self.cases)
            cases[label]["atoms_bohr"][site][1][axis] += 1e-6
            with self.subTest(case=label), self.assertRaisesRegex(ValueError, "coordinates"):
                ctrl.check_sites(cases)

    def test_reject_mislabeled_cases(self):
        for field in ("bands_table", "density_sha256", "mv_Ry", "fixed_ions"):
            cases = deepcopy(self.cases)
            cases[B][field] = cases[A][field]
            with self.subTest(field=field), self.assertRaises(ValueError):
                ctrl.check_sites(cases)

    def test_missing_common_point(self):
        tables = dict(self.tables)
        tables["Z"] = tables["Z"].copy()
        tables["Z"].pop(ctrl.K_STAR)
        with self.assertRaisesRegex(ValueError, "momentum sets"):
            ctrl.paired_results(tables, self.core)

    def test_refinement_outside_shared_grid_cannot_silently_change_result(self):
        tables = dict(self.tables)
        tables[C] = tables[C].copy()
        extra = set(tables[C]) - set(tables[A])
        self.assertEqual(len(extra), 10)
        tables[C][extra.pop()] = (-100., -99.)
        with self.assertRaisesRegex(ValueError, "refinement"):
            ctrl.paired_results(tables, self.core)

    def test_all_input_digests(self):
        self.assertEqual(set(decks.PREFIX), {B, C, "Y", "Z", "H"})
        for name in decks.PREFIX:
            text = decks.scf(name, self.cases[name])
            self.assertIn("24 12 1 0 0 0", text)
            with self.assertRaisesRegex(ValueError, "digest"):
                decks.scf(name, dict(self.cases[name], mv_Ry=0.02))

    def test_band_inputs_cover_each_table_once(self):
        prefixes = set()
        for name in decks.PREFIX:
            points = sorted(self.tables[name])
            recovered = []
            last = 88 if name == C else 87
            for batch in range(1, last+1):
                text = decks.bands(name, self.cases[name], points, batch)
                prefix = text.split("prefix='")[1].split("'")[0]
                self.assertNotIn(prefix, prefixes)
                prefixes.add(prefix)
                self.assertIn("diago_thr_init=1.0d-9,diago_full_acc=.true.", text)
                header, klist = text.split("K_POINTS crystal\n")
                self.assertIn("calculation='bands'", header)
                count, *rows = klist.splitlines()
                self.assertEqual(len(rows), int(count))
                for line in rows:
                    x, y, z, weight = map(float, line.split())
                    self.assertEqual((z, weight), (0., 1.))
                    recovered.append(tuple(round(k * ctrl.relaxed.TICKS) for k in (x, y)))
            self.assertEqual(recovered, points)
            for invalid in (0, last+1):
                with self.assertRaisesRegex(ValueError, "batch"):
                    decks.bands(name, self.cases[name], points, invalid)

    def test_cpu_and_anchor_comparison(self):
        self.assertEqual(len(self.cpu), 30)
        self.assertAlmostEqual(self.result["max_cpu_delta_meV"], 2.81e-8, delta=1e-11)
        self.assertAlmostEqual(self.result["max_cpu_relative_delta_meV"], 2.92e-8, delta=5e-11)
        self.assertAlmostEqual(self.result["max_anchor_delta_meV"], .02465587)
        for rows in (self.cpu[:-1], self.cpu + self.cpu[:1],
                     [dict(self.cpu[0], relative_difference_meV="0.4")] + self.cpu[1:],
                     [dict(self.cpu[0], GPU_eV="0")] + self.cpu[1:]):
            with self.assertRaises(ValueError):
                ctrl.cpu_check(rows, self.tables)


if __name__ == "__main__":
    unittest.main()
