import unittest
from fractions import Fraction

from dynmincut.core import (
    all_graphs, cached_estimate, census_lambda, complete, connected,
    critical_edges, cycle_graph, degrees, fooling_distance, hitting_time,
    interval_certificate_census, karger_success, lam_of, lambda_change_distance,
    min_degree, mincut, multigraph_census, packing_census, partitions,
    path_graph, rebuild_policy_error, repair_stats, sampling_preservation,
    star_graph, stealth_fooling_distance, stoer_wagner, toggle_change_by_lambda,
    tree_packing, vertex_connectivity, witness_family,
)


class TestOracle(unittest.TestCase):
    def test_partition_count(self):
        for n in (2, 3, 4, 5, 6):
            self.assertEqual(len(partitions(n)), 2 ** (n - 1) - 1)

    def test_known_lambdas(self):
        self.assertEqual(lam_of(5, complete(5)), 4)
        self.assertEqual(lam_of(5, cycle_graph(5)), 2)
        self.assertEqual(lam_of(5, path_graph(5)), 1)
        self.assertEqual(lam_of(5, star_graph(5)), 1)
        self.assertEqual(lam_of(5, 0), 0)

    def test_stoer_wagner_matches_brute_force(self):
        for n in (4, 5):
            for g in all_graphs(n):
                self.assertEqual(stoer_wagner(n, g), lam_of(n, g))

    def test_lambda_le_min_degree(self):
        for g in all_graphs(5):
            self.assertLessEqual(lam_of(5, g), min_degree(5, g))

    def test_cycle_attains_min_cut_count_bound(self):
        for n in (4, 5, 6):
            self.assertEqual(len(mincut(n, cycle_graph(n))[1]),
                             n * (n - 1) // 2)

    def test_census_lambda_n4(self):
        c = census_lambda(4)
        self.assertEqual(c["lam_dist"], {0: 26, 1: 28, 2: 9, 3: 1})
        self.assertEqual(c["total"], 64)


class TestToggle(unittest.TestCase):
    def test_lambda_moves_at_most_one(self):
        for g in all_graphs(5):
            lam = lam_of(5, g)
            for e in range(10):
                self.assertLessEqual(abs(lam_of(5, g ^ (1 << e)) - lam), 1)

    def test_insert_never_decreases_delete_never_increases(self):
        for g in all_graphs(5):
            lam = lam_of(5, g)
            for e in range(10):
                lam2 = lam_of(5, g ^ (1 << e))
                if (g >> e) & 1:
                    self.assertLessEqual(lam2, lam)
                else:
                    self.assertGreaterEqual(lam2, lam)

    def test_delete_from_lambda_zero_never_changes(self):
        stats = toggle_change_by_lambda(5)
        self.assertEqual(stats[("delete", 0)][0], Fraction(0))
        self.assertEqual(stats[("delete", 4)][0], Fraction(1))

    def test_critical_edge_characterisations(self):
        c = critical_edges(5)
        self.assertTrue(c["characterisation_ok"])
        # toggle bijection: the two fractions are exactly equal
        self.assertEqual(c["delete_critical"], c["insert_critical"])
        self.assertEqual(c["delete_critical"], Fraction(53, 128))


class TestRepair(unittest.TestCase):
    def test_all_witnesses_repair_is_exact(self):
        # Theorem: keeping ALL minimum partitions makes one-toggle repair
        # exact, for both insert and delete.
        r = repair_stats(5, None)
        self.assertTrue(all(e == 0 for (_, e) in r["err"]))

    def test_single_witness_only_overestimates(self):
        r = repair_stats(5, 1)
        self.assertTrue(all(e >= 0 for (_, e) in r["err"]))
        ins_err = sum(c for (k, e), c in r["err"].items()
                      if k == "insert" and e > 0)
        del_err = sum(c for (k, e), c in r["err"].items()
                      if k == "delete" and e > 0)
        self.assertEqual((ins_err, del_err), (1346, 1112))

    def test_degree_bound_helps(self):
        plain = repair_stats(5, 1)["err"]
        bounded = repair_stats(5, 1, use_delta=True)["err"]
        err = lambda d: sum(c for (_, e), c in d.items() if e > 0)
        self.assertLess(err(bounded), err(plain) // 10)

    def test_more_witnesses_monotone(self):
        errs = []
        for k in (1, 2, 3):
            r = repair_stats(5, k)["err"]
            errs.append(sum(c for (_, e), c in r.items() if e > 0))
        self.assertEqual(errs, sorted(errs, reverse=True))

    def test_cached_estimate_is_upper_bound(self):
        for g in all_graphs(4):
            fam = witness_family(4, g, 1)
            for e in range(6):
                self.assertGreaterEqual(cached_estimate(4, g, fam, e),
                                        lam_of(4, g ^ (1 << e)))


class TestKarger(unittest.TestCase):
    def test_cycle_always_succeeds(self):
        for n in (4, 5, 6):
            self.assertEqual(karger_success(n, cycle_graph(n)), Fraction(1))

    def test_complete_graph_values(self):
        self.assertEqual(karger_success(4, complete(4)), Fraction(4, 5))
        self.assertEqual(karger_success(5, complete(5)), Fraction(31, 42))

    def test_bound_holds_n5(self):
        bound = Fraction(2, 5 * 4)
        for g in all_graphs(5):
            if lam_of(5, g) > 0:
                self.assertGreaterEqual(karger_success(5, g), bound)


class TestAdversary(unittest.TestCase):
    def test_fooling_distance_at_least_margin(self):
        for g in all_graphs(4):
            for margin in (1, 2):
                self.assertGreaterEqual(fooling_distance(4, g, margin), margin)

    def test_empty_graph_lambda_change_distance(self):
        # need a spanning tree: n-1 insertions to become connected
        self.assertEqual(lambda_change_distance(5, 0), 4)
        self.assertEqual(lambda_change_distance(5, complete(5)), 1)

    def test_stealth_impossible_for_complete(self):
        self.assertIsNone(stealth_fooling_distance(5, complete(5), 1))
        self.assertEqual(stealth_fooling_distance(5, cycle_graph(5), 1), 1)


class TestRandomWalk(unittest.TestCase):
    def test_hitting_times_exact(self):
        self.assertEqual(hitting_time(4, complete(4),
                                      lambda g: lam_of(4, g) == 0),
                         Fraction(512, 69))
        self.assertEqual(hitting_time(4, 0, lambda g: lam_of(4, g) >= 1),
                         Fraction(269, 53))
        self.assertEqual(hitting_time(4, cycle_graph(4),
                                      lambda g: lam_of(4, g) != 2),
                         Fraction(24, 17))

    def test_rebuild_period_one_is_exact(self):
        errs = rebuild_policy_error(4, 1)
        self.assertTrue(all(e == 0 and w == 0 for e, w in errs))

    def test_rebuild_error_grows_with_age(self):
        errs = rebuild_policy_error(4, 10)
        ages = [e for e, _ in errs[1:-1]]
        self.assertEqual(ages, sorted(ages))
        self.assertGreater(ages[-1], Fraction(3, 4))


class TestCertificates(unittest.TestCase):
    def test_packing_is_lower_bound(self):
        for g in all_graphs(5):
            self.assertLessEqual(tree_packing(5, g), lam_of(5, g))

    def test_packing_gap_census(self):
        self.assertEqual(packing_census(4), {0: 54, 1: 10})
        self.assertEqual(packing_census(5), {0: 801, 1: 222, 2: 1})

    def test_interval_certificate_widths(self):
        width = interval_certificate_census(5)
        self.assertEqual(width, {0: 5880, 1: 4022, 2: 338})
        self.assertEqual(sum(width.values()), 10240)

    def test_whitney(self):
        for g in all_graphs(5):
            self.assertLessEqual(vertex_connectivity(5, g), lam_of(5, g))
            self.assertLessEqual(lam_of(5, g), min_degree(5, g))

    def test_sampling_preservation_monotone_in_q(self):
        lo = sampling_preservation(4, Fraction(1, 4))["lam>=1"]
        hi = sampling_preservation(4, Fraction(3, 4))["lam>=1"]
        self.assertLess(lo, hi)
        self.assertEqual(sampling_preservation(4, Fraction(1))["all"],
                         Fraction(1))

    def test_multigraph(self):
        mg = multigraph_census(4, 2)
        self.assertEqual(sum(mg["lam_dist"].values()), 729)
        self.assertEqual(mg["p_change"], Fraction(14, 27))


if __name__ == "__main__":
    unittest.main()
