"""Tests for s3odd-lab (arXiv:2612.28583).  Exact checks only;
heuristics are checked for validity, not optimality."""

import itertools
import random
import unittest
from fractions import Fraction

from s3odd_lab.core import (
    all_forms,
    canonical,
    chords_cross,
    classification_check,
    compatibility,
    conflict_degrees,
    conflict_pairs,
    count_families_of_size,
    cut_heights,
    descending_runs,
    dihedral_images,
    ears,
    even_family,
    ex_formula,
    extremal_families,
    family_stats,
    form_family,
    form_orbits,
    forms_s3,
    greedy_maximal,
    is_ear,
    is_maximal,
    is_s3_free,
    local_search,
    page,
    saturation_number,
    tri_type,
    triangles,
)


class TestBasics(unittest.TestCase):
    def test_triangle_counts_and_types(self):
        for n in range(4, 14):
            T = triangles(n)
            self.assertEqual(len(T), n * (n - 1) * (n - 2) // 6)
            counts = [0, 0, 0]
            for t in T:
                counts[tri_type(t, n)] += 1
            self.assertEqual(counts[2], n)                 # ears
            self.assertEqual(counts[1], n * (n - 4))       # pages
            self.assertEqual(sum(counts), len(T))

    def test_ears_are_type2(self):
        for n in range(5, 12):
            self.assertEqual(len(ears(n)), n)
            for T in ears(n):
                self.assertTrue(is_ear(T, n))

    def test_chords_cross_alternation(self):
        n = 9
        self.assertTrue(chords_cross(0, 4, 2, 6, n))
        self.assertFalse(chords_cross(0, 4, 1, 2, n))
        self.assertFalse(chords_cross(0, 1, 3, 5, n))  # boundary edge
        # exhaustive: crossing iff endpoints alternate (Lemma 2.1)
        for a, b, c, d in itertools.permutations(range(n), 4):
            alt = (a < c < b < d) or (c < a < d < b)
            if a < b and c < d:
                self.assertEqual(chords_cross(a, b, c, d, n), alt)

    def test_forms_s3_examples(self):
        n = 9
        # share vertex 0, opposite sides 2-5 and 3-7 cross
        self.assertTrue(forms_s3((0, 2, 5), (0, 3, 7), n))
        # share two vertices: never S_3
        self.assertFalse(forms_s3((0, 2, 5), (0, 2, 7), n))
        # disjoint: never S_3
        self.assertFalse(forms_s3((0, 2, 4), (5, 6, 8), n))
        # share one vertex, opposite sides nested, no cross
        self.assertFalse(forms_s3((0, 2, 8), (0, 3, 5), n))

    def test_lemma22_ears_never_conflict(self):
        for n in range(5, 12):
            for E in ears(n):
                for T in triangles(n):
                    self.assertFalse(forms_s3(E, T, n))

    def test_lemma22_nonadjacent_books_compatible(self):
        n = 11
        for i in range(n):
            for j in range(n):
                if (i - j) % n in (0, 1, n - 1):
                    continue
                for qi in range(n):
                    for qj in range(n):
                        Ti, Tj = page(i, qi, n), page(j, qj, n)
                        if tri_type(Ti, n) == 1 and tri_type(Tj, n) == 1:
                            self.assertFalse(forms_s3(Ti, Tj, n))

    def test_lemma24_adjacent_books_threshold(self):
        # Pages T_{i-1}(x), T_i(y) conflict exactly when x < y in the
        # lift at v_i (Lemma 2.4), checked at i = 1.
        for n in (7, 9, 11):
            for x in range(3, n - 1):          # U_0 labels [3, n-2]
                for y in range(4, n):          # U_1 labels [4, n-1]
                    self.assertEqual(
                        forms_s3(page(0, x, n), page(1, y, n), n), x < y)


class TestConstructions(unittest.TestCase):
    def test_forms_size_free_and_z(self):
        for n in range(5, 22, 2):
            for kind, param, H in all_forms(n):
                self.assertEqual(len(H), ex_formula(n), (n, kind, param))
                self.assertTrue(is_s3_free(H, n), (n, kind, param))
                st = family_stats(H, n)
                self.assertEqual(st["z"], {"A": 0, "B": 1, "C": 2}[kind])
                # (p, z) trade of Proposition 8.1
                self.assertEqual(st["p"] + st["z"], st["m"] * st["N"])
                self.assertEqual(st["defect"], st["z"])

    def test_form_parameter_ranges(self):
        self.assertEqual([k for k, _, _ in all_forms(5)], ["A", "A"])
        kinds7 = [k for k, _, _ in all_forms(7)]
        self.assertNotIn("C", kinds7)
        self.assertIn("C", [k for k, _, _ in all_forms(9)])
        with self.assertRaises(ValueError):
            form_family(9, "C", 6)       # k must be odd
        with self.assertRaises(ValueError):
            form_family(9, "A", 9)       # t <= n-1
        with self.assertRaises(ValueError):
            form_family(8, "A", 3)       # odd n only

    def test_even_construction(self):
        for n in range(4, 20, 2):
            for parity in (0, 1):
                H = even_family(n, parity)
                self.assertEqual(len(H), ex_formula(n))
                self.assertTrue(is_s3_free(H, n))

    def test_ex_formula_values(self):
        self.assertEqual([ex_formula(n) for n in (5, 7, 9, 11, 13)],
                         [7, 16, 29, 46, 67])
        self.assertEqual([ex_formula(n) for n in (4, 6, 8, 10)],
                         [4, 12, 24, 40])


class TestExactSolver(unittest.TestCase):
    def test_extremal_odd(self):
        expected = {5: (7, 5), 7: (16, 35), 9: (29, 90), 11: (46, 165)}
        for n, (ex, count) in expected.items():
            res = extremal_families(n)
            self.assertEqual(res["ex"], ex)
            self.assertEqual(res["count"], count)
            self.assertEqual(len(res["families"]), count)
            for H in res["families"]:
                self.assertEqual(len(H), ex)
                self.assertTrue(is_s3_free(H, n))
                self.assertTrue(ears(n) <= set(H))

    def test_extremal_even_two_matchings(self):
        for n in (6, 8, 10, 12):
            res = extremal_families(n)
            self.assertEqual(res["ex"], ex_formula(n))
            self.assertEqual(res["count"], 2)
            self.assertEqual(set(res["families"]),
                             {frozenset(even_family(n, 0)),
                              frozenset(even_family(n, 1))})

    def test_extremal_n4(self):
        res = extremal_families(4)
        self.assertEqual((res["ex"], res["count"]), (4, 1))

    def test_classification_theorem13(self):
        for n in (5, 7, 9, 11):
            chk = classification_check(n)
            self.assertTrue(chk["equal"], n)
            self.assertEqual(chk["count"], chk["forms_union"])

    def test_count_families_of_size(self):
        # size ex counts the extremal families; smaller sizes known values
        self.assertEqual(count_families_of_size(7, 16)["count"], 35)
        self.assertEqual(count_families_of_size(7, 15)["count"], 301)
        self.assertEqual(count_families_of_size(9, 28)["count"], 1770)
        self.assertEqual(count_families_of_size(9, 9)["count"], 1)  # ears

    def test_saturation(self):
        expected = {5: 7, 6: 8, 7: 11, 8: 14}
        for n, sat in expected.items():
            size, example, _ = saturation_number(n)
            self.assertEqual(size, sat, n)
            self.assertEqual(len(example), sat)
            self.assertTrue(is_maximal(example, n))


class TestDihedral(unittest.TestCase):
    def test_orbit_structure_n9(self):
        orbits = form_orbits(9)
        self.assertEqual(len(orbits), 6)
        self.assertEqual(sum(g["orbit_size"] for g in orbits), 90)
        by_kind = {}
        for g in orbits:
            by_kind.setdefault(g["kind"], []).append(g)
        self.assertEqual(len(by_kind["A"]), 3)
        self.assertEqual(len(by_kind["B"]), 2)
        self.assertEqual(len(by_kind["C"]), 1)
        # extreme A orbit and the C orbit have a reflection stabilizer
        self.assertEqual(sorted(g["orbit_size"] for g in orbits),
                         [9, 9, 18, 18, 18, 18])

    def test_parameter_pairing(self):
        # A/B parameters pair as p <-> n+2-p, C as k <-> n+1-k
        for n in (11, 13, 15):
            for g in form_orbits(n):
                ps = g["params"]
                if g["kind"] in "AB":
                    self.assertTrue(
                        len(ps) == 1 or ps[0] + ps[1] == n + 2, (n, g))
                else:
                    self.assertTrue(
                        len(ps) == 1 or ps[0] + ps[1] == n + 1, (n, g))

    def test_canonical_invariant(self):
        n = 11
        H = form_family(n, "B", 6)
        can = canonical(H, n)
        for img in dihedral_images(H, n):
            self.assertEqual(canonical(img, n), can)
            self.assertTrue(is_s3_free(img, n))


class TestBookkeeping(unittest.TestCase):
    def test_cut_heights_and_runs_on_forms(self):
        for n in (9, 11, 13):
            m = (n - 1) // 2
            for kind, param, H in all_forms(n):
                h, ok = cut_heights(H, n)
                self.assertTrue(ok, (n, kind, param))
                dlen, nlen = descending_runs(h)
                self.assertEqual(len(dlen), m)          # r = m
                self.assertEqual(sum(dlen) + sum(nlen), n)
                st = family_stats(H, n)
                self.assertGreaterEqual(st["defect"], st["z"])  # z <= d
                self.assertTrue(all(s >= 0 for s in st["link_slack"]))

    def test_double_run_descending_except_A_endpoints(self):
        n = 13
        for kind, param, H in all_forms(n):
            h, _ = cut_heights(H, n)
            dlen, nlen = descending_runs(h)
            if kind == "A" and param in (3, n - 1):
                self.assertIn(2, nlen)
                self.assertNotIn(2, dlen)
            else:
                self.assertIn(2, dlen)

    def test_link_bound_random_maximal(self):
        rng = random.Random(3)
        for n in (9, 11, 13):
            for _ in range(30):
                H = greedy_maximal(n, rng)
                st = family_stats(H, n)
                self.assertTrue(all(s >= 0 for s in st["link_slack"]))
                # (2.3): 2p + 3z <= nN
                self.assertLessEqual(2 * st["p"] + 3 * st["z"],
                                     n * st["N"])
                h, ok = cut_heights(H, n)
                self.assertTrue(ok)
                dlen, _ = descending_runs(h)
                self.assertLessEqual(len(dlen), st["m"])   # r <= m
                self.assertLessEqual(st["p"], len(dlen) * st["N"])

    def test_conflict_degree_means(self):
        for n in (7, 9, 11, 13):
            deg = conflict_degrees(n)
            mean0 = Fraction((n - 2) * (n - 3), 2)
            self.assertEqual(deg["by_type"][0]["mean"], mean0)
            self.assertEqual(deg["by_type"][1]["mean"], mean0 * 2 / 3)
            self.assertEqual(deg["by_type"][2]["max"], 0)


class TestHeuristics(unittest.TestCase):
    def test_greedy_maximal_valid(self):
        rng = random.Random(11)
        for n in (9, 13, 15):
            H = greedy_maximal(n, rng)
            self.assertTrue(is_maximal(H, n))
            self.assertLessEqual(len(H), ex_formula(n))

    def test_local_search_valid_and_beats_greedy(self):
        rng = random.Random(5)
        best, fam, _ = local_search(13, rng, restarts=100)
        self.assertTrue(is_s3_free(fam, 13))
        self.assertEqual(len(fam), best)
        self.assertGreater(best, 45)          # greedy mean is ~47
        self.assertLessEqual(best, ex_formula(13))

    def test_compatibility_symmetric(self):
        T, adj = compatibility(9)
        for i in range(len(T)):
            self.assertFalse((adj[i] >> i) & 1)
            for j in range(len(T)):
                self.assertEqual((adj[i] >> j) & 1, (adj[j] >> i) & 1)


if __name__ == "__main__":
    unittest.main()
