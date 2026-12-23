import itertools
import random
import unittest

from rainbowpath.core import (
    INF, census_n4, classify_exception, complete_mask,
    complete_minus_matching, cycle_mask, degrees, destroy_search,
    edge_multiplicities, has_rainbow_ham, has_rainbow_ham_cycle,
    has_union_ham, identical, is_rainbow_panconnected,
    is_union_panconnected, join_clique_independent, mask_of, min_sigma2,
    one_factorisation, panconnected_violations, perfect_matchings_n4,
    rainbow_ham_pairs, rotated_join,
    rainbow_lengths, random_collection, sigma2, star_mask, union_lengths,
    brute_ham_pairs, brute_rainbow_lengths, count_rainbow_ham,
)


class TestSigma2(unittest.TestCase):
    def test_complete_is_inf(self):
        self.assertEqual(sigma2(complete_mask(5), 5), INF)

    def test_star(self):
        # leaves pairwise nonadjacent, degree 1 each
        self.assertEqual(sigma2(star_mask(4), 4), 2)
        self.assertEqual(sigma2(star_mask(6), 6), 2)

    def test_cycle(self):
        self.assertEqual(sigma2(cycle_mask(4), 4), 4)
        self.assertEqual(sigma2(cycle_mask(6), 6), 4)

    def test_join(self):
        # independent vertices have degree k, pairwise nonadjacent
        for n in range(4, 9):
            for k in range(1, n):
                self.assertEqual(
                    sigma2(join_clique_independent(n, k), n),
                    min(2 * k, INF) if n - k >= 2 else INF)

    def test_perfect_matching(self):
        for m in perfect_matchings_n4():
            self.assertEqual(sigma2(m, 4), 2)
            self.assertEqual(degrees(m, 4), [1, 1, 1, 1])


class TestDPvsBrute(unittest.TestCase):
    def test_random_small(self):
        rng = random.Random(12345)
        for n in (4, 5):
            for _ in range(60):
                coll = random_collection(n, rng.choice([0.25, 0.5, 0.75]), rng)
                self.assertEqual(rainbow_ham_pairs(coll, n),
                                 brute_ham_pairs(coll, n))
                for x in range(n):
                    for y in range(n):
                        if x != y:
                            self.assertEqual(
                                rainbow_lengths(coll, n, x, y),
                                brute_rainbow_lengths(coll, n, x, y))

    def test_identical_collection_rainbow_equals_union(self):
        # Any union path has <= n-1 edges, so distinct colours can always
        # be assigned when all graphs are identical.
        rng = random.Random(99)
        for n in (5, 6):
            for _ in range(30):
                m = random_collection(n, 0.45, rng)[0]
                coll = identical(m, n)
                self.assertEqual(is_rainbow_panconnected(coll, n),
                                 is_union_panconnected(coll, n))
                self.assertEqual(has_rainbow_ham(coll, n),
                                 has_union_ham(coll, n))
                for x in range(n):
                    for y in range(n):
                        if x != y:
                            self.assertEqual(rainbow_lengths(coll, n, x, y),
                                             union_lengths(coll, n, x, y))

    def test_complete_collection_count(self):
        # directed paths n! times colour assignments (n-1)!
        for n in (4, 5):
            coll = identical(complete_mask(n), n)
            import math
            self.assertEqual(count_rainbow_ham(coll, n),
                             math.factorial(n) * math.factorial(n - 1))
            self.assertEqual(len(rainbow_ham_pairs(coll, n)),
                             n * (n - 1) // 2)
            self.assertTrue(is_rainbow_panconnected(coll, n))


class TestExceptionsN4(unittest.TestCase):
    def test_three_matchings_no_rainbow_ham(self):
        coll = tuple(perfect_matchings_n4())
        self.assertEqual(min_sigma2(coll, 4), 2)
        self.assertFalse(has_rainbow_ham(coll, 4))
        # but the union is K4: colour, not density, is the obstruction
        self.assertTrue(has_union_ham(coll, 4))
        self.assertTrue(is_union_panconnected(coll, 4))
        self.assertFalse(is_rainbow_panconnected(coll, 4))

    def test_identical_exceptions(self):
        tri = mask_of(4, [(0, 1), (0, 2), (1, 2)])
        for m in [tri, star_mask(4)] + perfect_matchings_n4():
            coll = identical(m, 4)
            self.assertEqual(min_sigma2(coll, 4), 2)
            self.assertFalse(has_rainbow_ham(coll, 4))

    def test_census_headline_numbers(self):
        rows, exceptions = census_n4()
        self.assertEqual(rows[0]["total"], 64 ** 3)
        self.assertEqual(rows[2]["total"], 91125)
        self.assertEqual(rows[2]["no_ham"], 17)
        self.assertEqual(rows[3]["no_ham"], 0)
        self.assertEqual(rows[2]["union_only_pan"], 4203)
        self.assertEqual(rows[3]["union_only_pan"], 0)
        self.assertEqual(rows[4]["union_only_pan"], 0)
        self.assertEqual(sum(w for _, w in exceptions), 17)
        labels = {}
        for coll, w in exceptions:
            labels[classify_exception(coll)] = \
                labels.get(classify_exception(coll), 0) + w
        self.assertEqual(labels, {
            "identical triangle+isolated": 4,
            "identical star K1,3": 4,
            "identical perfect matching": 3,
            "three distinct perfect matchings (1-factorisation)": 6,
        })


class TestFamilies(unittest.TestCase):
    def test_join_threshold(self):
        # sigma2 = 2k; Hamiltonian path exists iff independent set can be
        # separated by the clique: n-k <= k+1.
        for n in range(4, 9):
            for k in range(1, n):
                coll = identical(join_clique_independent(n, k), n)
                self.assertEqual(has_rainbow_ham(coll, n), n - k <= k + 1,
                                 (n, k))

    def test_join_balanced_missing_pairs(self):
        # n=6, k=3: sigma2=6=n.  Independent vertices must be separated
        # by clique vertices, but clique-clique adjacency is allowed, so
        # I-I and I-C endpoint pairs work and exactly the 3 C-C pairs
        # are missing.
        coll = identical(join_clique_independent(6, 3), 6)
        self.assertEqual(min_sigma2(coll, 6), 6)
        pairs = rainbow_ham_pairs(coll, 6)
        self.assertEqual(15 - len(pairs), 3)
        for a, b in pairs:
            self.assertFalse(a < 3 and b < 3)

    def test_complete_minus_matching(self):
        for n in (5, 6, 7):
            coll = tuple(complete_minus_matching(n, s) for s in range(n - 1))
            self.assertTrue(has_rainbow_ham(coll, n))
            self.assertTrue(is_rainbow_panconnected(coll, n))

    def test_edge_multiplicities(self):
        coll = tuple(perfect_matchings_n4())
        self.assertEqual(edge_multiplicities(coll, 4), [1] * 6)


class TestPanconnected(unittest.TestCase):
    def test_violations_empty_iff_panconnected(self):
        rng = random.Random(7)
        for _ in range(40):
            coll = random_collection(5, 0.5, rng)
            self.assertEqual(not panconnected_violations(coll, 5),
                             is_rainbow_panconnected(coll, 5))

    def test_rainbow_pan_implies_union_pan(self):
        rng = random.Random(8)
        for _ in range(40):
            coll = random_collection(5, 0.5, rng)
            if is_rainbow_panconnected(coll, 5):
                self.assertTrue(is_union_panconnected(coll, 5))


class TestCycleAndSearch(unittest.TestCase):
    def test_rainbow_cycle(self):
        n = 6
        self.assertTrue(has_rainbow_ham_cycle(
            tuple([complete_mask(n)] * n), n))
        self.assertTrue(has_rainbow_ham_cycle(
            tuple([cycle_mask(n)] * n), n))
        # identical join K3+I3 alternates into a Hamiltonian cycle, but
        # K3+I4 (n=7) cannot: independent vertices need separators
        self.assertTrue(has_rainbow_ham_cycle(
            tuple([join_clique_independent(n, 3)] * n), n))
        self.assertFalse(has_rainbow_ham_cycle(
            tuple([join_clique_independent(7, 3)] * 7), 7))
        self.assertTrue(has_rainbow_ham_cycle(
            tuple(complete_minus_matching(n, s) for s in range(n)), n))

    def test_destroy_search_respects_floor(self):
        rng = random.Random(3)
        coll, score = destroy_search(5, 3, rng, steps=200,
                                     objective="pairs")
        self.assertGreaterEqual(min_sigma2(coll, 5), 3)
        self.assertEqual(score[0], 10 - len(rainbow_ham_pairs(coll, 5)))



class TestColourObstruction(unittest.TestCase):
    def test_factorisation(self):
        for n, ham in ((4, False), (6, False), (8, True), (10, True)):
            coll = one_factorisation(n)
            self.assertEqual(min_sigma2(coll, n), 2)
            self.assertEqual(has_rainbow_ham(coll, n), ham, n)
            self.assertTrue(has_union_ham(coll, n))

    def test_rotated_join_beats_identical(self):
        # same sigma2=4, but moving the missing edges between colours
        # turns no-Hamiltonian-path into panconnected
        ident = identical(join_clique_independent(6, 2), 6)
        rot = rotated_join(6, 2)
        self.assertEqual(min_sigma2(ident, 6), min_sigma2(rot, 6))
        self.assertFalse(has_rainbow_ham(ident, 6))
        self.assertTrue(is_rainbow_panconnected(rot, 6))

    def test_union_only_panconnected_n5(self):
        # sigma2 = 4 = (n + floor(n/2) - 2) - 1: union panconnected but
        # not rainbow panconnected, so the abstract's threshold cannot
        # be lowered at n=5
        from rainbowpath.core import join_with_independent
        coll = tuple(join_with_independent(5, {0, 1, 2})
                     for _ in range(3)) + \
            (join_with_independent(5, {1, 2, 3}),)
        self.assertEqual(min_sigma2(coll, 5), 4)
        self.assertTrue(is_union_panconnected(coll, 5))
        self.assertFalse(is_rainbow_panconnected(coll, 5))


if __name__ == "__main__":
    unittest.main()
