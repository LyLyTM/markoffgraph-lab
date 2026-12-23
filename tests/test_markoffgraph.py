import unittest
from collections import Counter

from markoffgraph.core import (
    all_nonzero_components,
    bfs_distances,
    components,
    components_mod,
    count_formula,
    degree_census,
    eccentricities,
    first_shell_deviation,
    fixed_involution_count,
    fixed_involution_factorization_oracle,
    fixed_involution_formula,
    is_solution,
    nonzero_solutions,
    primes_upto,
    rotation,
    rotation_orbits,
    s3_quotient,
    shell_sizes,
    sign_flip_orbits,
    solutions_bruteforce,
    solutions_fast,
    verify_baragar,
    vieta_neighbors,
    zero_coordinate_census,
)


class TestEnumeration(unittest.TestCase):
    def test_fast_matches_bruteforce_oracle(self):
        for p in primes_upto(50):
            if p < 5:
                continue
            self.assertEqual(sorted(solutions_fast(p)),
                             sorted(solutions_bruteforce(p)), p)

    def test_every_fast_solution_satisfies_equation(self):
        for p in (5, 13, 101):
            for t in solutions_fast(p):
                self.assertTrue(is_solution(t, p))

    def test_count_formula_primes_to_199(self):
        for p in primes_upto(199):
            if p < 5:
                continue
            self.assertEqual(len(solutions_fast(p)), count_formula(p), p)

    def test_count_formula_mod4_classes(self):
        # p = 1 (mod 4): p^2 + 3p + 1; p = 3 (mod 4): p^2 - 3p + 1.
        self.assertEqual(count_formula(13), 209)
        self.assertEqual(count_formula(7), 29)
        self.assertEqual(count_formula(101), 10505)
        self.assertEqual(count_formula(103), 10301)

    def test_edge_primes_2_and_3(self):
        self.assertEqual(len(solutions_bruteforce(2)), 5)
        self.assertEqual(solutions_bruteforce(3), [(0, 0, 0)])

    def test_zero_is_isolated(self):
        for p in (5, 7, 13):
            self.assertEqual(vieta_neighbors((0, 0, 0), p),
                             [(0, 0, 0)] * 3)


class TestBaragarConnectivity(unittest.TestCase):
    def test_connected_primes_to_199(self):
        for p in primes_upto(199):
            if p < 5:
                continue
            result = verify_baragar(p)
            self.assertTrue(result["connected"], p)
            self.assertEqual(result["reached"], result["nonzero"], p)

    def test_connected_large_prime_997(self):
        result = verify_baragar(997)
        self.assertEqual(result["nonzero"], 997000)
        self.assertTrue(result["connected"])
        self.assertEqual(result["ecc_333"], 23)

    def test_single_component_among_nonzero(self):
        for p in (5, 7, 11, 13, 29):
            comps = components(nonzero_solutions(p), p)
            self.assertEqual(len(comps), 1, p)

    def test_vieta_involutions_are_involutions(self):
        for p in (13, 29):
            for t in nonzero_solutions(p):
                for i, v in enumerate(vieta_neighbors(t, p)):
                    self.assertEqual(vieta_neighbors(v, p)[i], t)

    def test_vieta_moves_stay_inside_solution_set(self):
        for p in (13, 29):
            sols = set(nonzero_solutions(p))
            for t in sols:
                for v in vieta_neighbors(t, p):
                    self.assertIn(v, sols)


class TestDegreeAndFixed(unittest.TestCase):
    def test_fixed_formula_primes_to_199(self):
        for p in primes_upto(199):
            if p < 5:
                continue
            dist = fixed_involution_count(p)
            self.assertEqual(dist[1], fixed_involution_formula(p), p)
            self.assertEqual(dist[2], 0, p)
            self.assertEqual(dist[3], 0, p)

    def test_degree_census_shape(self):
        for p in (7, 13, 29, 101):
            census = degree_census(p)
            self.assertEqual(census[2], fixed_involution_formula(p), p)
            self.assertEqual(census[3],
                             len(nonzero_solutions(p)) - census[2], p)
            self.assertEqual(sum(census.values()),
                             len(nonzero_solutions(p)), p)

    def test_p5_is_3_regular(self):
        self.assertEqual(degree_census(5), Counter({3: 40}))
        self.assertEqual(fixed_involution_formula(5), 0)

    def test_factorization_oracle_matches(self):
        # Vertices fixed by one named involution: formula / 3 by symmetry.
        for p in primes_upto(101):
            if p < 5:
                continue
            self.assertEqual(fixed_involution_factorization_oracle(p) * 3,
                             fixed_involution_formula(p), p)


class TestZeroCoordinates(unittest.TestCase):
    def test_zero_coordinate_census(self):
        for p in primes_upto(101):
            if p < 5:
                continue
            census = zero_coordinate_census(p)
            self.assertEqual(census[3], 1, p)          # (0,0,0)
            self.assertEqual(census[2], 0, p)          # two zeros force third
            expected_one = 6 * (p - 1) if p % 4 == 1 else 0
            self.assertEqual(census[1], expected_one, p)
            # All-coordinates-nonzero count: p^2-3p+6 vs p^2-3p.
            expected_all = p * p - 3 * p + (6 if p % 4 == 1 else 0)
            self.assertEqual(census[0], expected_all, p)

    def test_all_nonzero_reading_fails_at_p5(self):
        comps = all_nonzero_components(5)
        self.assertEqual(sorted(len(c) for c in comps), [4, 4, 4, 4])

    def test_all_nonzero_connected_7_to_199(self):
        for p in primes_upto(199):
            if p < 7:
                continue
            comps = all_nonzero_components(p)
            self.assertEqual(len(comps), 1, p)


class TestMetricStructure(unittest.TestCase):
    def test_diameter_radius_small_primes(self):
        expected = {5: (5, 6), 7: (6, 6), 11: (10, 10), 13: (10, 12),
                    17: (10, 13), 19: (9, 12), 29: (12, 16)}
        for p, (radius, diameter) in expected.items():
            ecc = eccentricities(p)
            self.assertEqual(min(ecc.values()), radius, p)
            self.assertEqual(max(ecc.values()), diameter, p)

    def test_333_eccentricity(self):
        self.assertEqual(verify_baragar(13)["ecc_333"], 11)
        self.assertEqual(verify_baragar(29)["ecc_333"], 15)
        self.assertEqual(verify_baragar(101)["ecc_333"], 16)

    def test_shells_sum_to_nonzero_count(self):
        for p in (13, 101):
            self.assertEqual(sum(shell_sizes(p)),
                             len(nonzero_solutions(p)), p)

    def test_shell_tree_deviation(self):
        # Small p collides early; large p is tree-like for many shells.
        self.assertEqual(first_shell_deviation(29), (4, 18, 24))
        self.assertEqual(first_shell_deviation(499), (8, 369, 384))
        self.assertEqual(first_shell_deviation(997), (10, 1527, 1536))

    def test_bfs_distances_respect_edges(self):
        p = 29
        sols = nonzero_solutions(p)
        dist = bfs_distances(p, (3, 3, 3), set(sols))
        for t in sols:
            for v in vieta_neighbors(t, p):
                self.assertLessEqual(abs(dist[t] - dist[v]), 1)


class TestSymmetries(unittest.TestCase):
    def test_s3_quotient_orbit_sizes(self):
        for p in (5, 7, 13, 29, 101):
            q = s3_quotient(p)
            self.assertEqual(q["reached"], q["classes"], p)
            self.assertEqual(q["orbit_sizes"][1], 1, p)       # (3,3,3)
            self.assertEqual(q["orbit_sizes"][3], p - 2, p)   # two equal
            total = sum(size * n for size, n in q["orbit_sizes"].items())
            self.assertEqual(total, len(nonzero_solutions(p)), p)

    def test_sign_flip_orbits_all_size_4(self):
        for p in (5, 7, 13, 29, 101):
            orbits = sign_flip_orbits(p)
            self.assertEqual(set(orbits), {4}, p)
            self.assertEqual(orbits[4] * 4, len(nonzero_solutions(p)), p)

    def test_rotation_preserves_solutions(self):
        for p in (13, 29):
            sols = set(nonzero_solutions(p))
            for t in sols:
                self.assertIn(rotation(t, p), sols)

    def test_rotation_orbits_partition(self):
        for p in (5, 7, 13, 29):
            sizes = rotation_orbits(p)
            self.assertEqual(sum(sizes), len(nonzero_solutions(p)), p)
        self.assertEqual(len(rotation_orbits(5)), 2)
        self.assertEqual(max(rotation_orbits(5)), 30)
        self.assertEqual(len(rotation_orbits(101)), 56)
        self.assertEqual(max(rotation_orbits(101)), 1248)


class TestCompositeModuli(unittest.TestCase):
    def test_crt_count_product(self):
        # |solutions mod ab| = |solutions mod a| * |solutions mod b|
        # for coprime a, b, by CRT applied coordinatewise.
        for a, b in ((2, 5), (3, 5), (5, 7), (3, 7)):
            self.assertEqual(len(solutions_bruteforce(a * b)),
                             len(solutions_bruteforce(a)) *
                             len(solutions_bruteforce(b)), (a, b))

    def test_prime_powers_split(self):
        _, comps4 = components_mod(4)
        self.assertEqual(sorted((len(c) for c in comps4), reverse=True),
                         [4, 4, 4, 4, 1, 1, 1, 1, 1, 1, 1])
        _, comps25 = components_mod(25)
        self.assertGreater(len(comps25), 1)
        self.assertEqual(max(len(c) for c in comps25), 1000)

    def test_isolated_vertices_mod_8(self):
        _, comps = components_mod(8)
        isolated = sorted(c[0] for c in comps if len(c) == 1)
        expected = sorted(
            (x, y, z)
            for x in (0, 4) for y in (0, 4) for z in (0, 4)
            if (x, y, z) != (0, 0, 0))
        self.assertEqual(isolated, expected)

    def test_squarefree_coupling(self):
        # 10 = 2*5 and 35 = 5*7 split; 6, 15, 21 stay connected only
        # because mod 3 has the single solution (0,0,0).
        for n, expected_components in ((10, 3), (35, 3), (6, 1),
                                       (15, 1), (21, 1)):
            _, comps = components_mod(n)
            self.assertEqual(len(comps), expected_components, n)


if __name__ == "__main__":
    unittest.main()
