import unittest

import verify


class TestReversibleThresholdConversionBounds(unittest.TestCase):
    def test_theorem1_universal_bound_and_lyapunov(self) -> None:
        res = verify.verify_theorem1(seed=2026)
        self.assertGreaterEqual(res["checked_trajs"], 800)
        self.assertGreaterEqual(res["equality_cases"], 25)

    def test_theorem2_tree_characterization_and_dp(self) -> None:
        res = verify.verify_theorem2_and_dp(seed=2026)
        self.assertEqual(res["tree_f_checked"], 1680)
        self.assertEqual(res["dp_trees_checked"], 200)

    def test_theorem3_tightness_and_star_obstruction(self) -> None:
        res = verify.verify_theorem3()
        self.assertEqual(res["star_mins"], {4: 2, 5: 3, 6: 4, 7: 5})

    def test_turau_star_example_matches_universal_bound(self) -> None:
        # S_6 with f(c) = 5, f(leaf) = 1: sum f(v) = 5 + 1 = 6 = n, r_f(S_6) = 2
        n = 6
        adj = verify.adj_masks(n, [(0, i) for i in range(1, n)])
        f = [5, 1, 1, 1, 1, 1]
        self.assertEqual(verify.min_conversion_number(n, adj, f), 2)


if __name__ == "__main__":
    unittest.main()
