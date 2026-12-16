"""Exhaustive checks on synthetic rows. Run python -m unittest -v test_concordance."""

from fractions import Fraction
from itertools import chain, combinations, permutations, product
from math import comb
import unittest

from concordance import coverage_bounds, joint_counts, single_bounds


def legal_orders(n, known):
    """Enumerate every full order preserving the known subsequence."""
    for order in permutations(range(n)):
        if tuple(i for i in order if i in known) == known:
            yield order


def score_twice(values, order):
    """Direct pair enumeration, independent of the gap and bitset methods."""
    total = 0
    for i, j in combinations(order, 2):
        if values[i] < values[j]:
            total += 2
        elif values[i] == values[j]:
            total += 1
    return total


def direct_joint(first, second, known):
    return {
        (score_twice(first, order) // 2, score_twice(second, order) // 2)
        for order in legal_orders(len(first), known)
    }


class ExhaustiveChecks(unittest.TestCase):
    def test_2178_single_column_checks(self):
        # Five distinct ranks or every vector on three levels (including ties).
        rows = range(5)
        orders = [list(legal_orders(5, tuple(range(k)))) for k in range(6)]
        checks = 0
        for scores in chain(permutations(rows), product(range(3), repeat=5)):
            for k, allowed in enumerate(orders):
                counts = [score_twice(scores, order) for order in allowed]
                expected = Fraction(min(counts), 2), Fraction(max(counts), 2)
                self.assertEqual(single_bounds(scores, range(k)), expected, (scores, k))
                checks += 1
        self.assertEqual(checks, 2178)

    def test_248_joint_checks_and_coverage(self):
        checks = 0
        for n in range(2, 7):
            first = tuple(range(n))
            second = first[::2] + first[1::2][::-1]
            for k in range(n + 1):
                lower_counts = []
                for known in combinations(first, k):
                    pairs = joint_counts(first, second, known)
                    self.assertEqual(pairs, direct_joint(first, second, known), (n, known))
                    # The k anchors agree perfectly with the first column.
                    lower = comb(k, 2)
                    for x in first:
                        if x not in known:
                            r = sum(a < x for a in known)
                            lower += min(r, k - r)
                    self.assertEqual(min(a for a, b in pairs), lower)
                    lower_counts.append(lower)

                    # Forward and reverse checks coincide for k=0 and k=1.
                    reverse = known[::-1]
                    self.assertEqual(
                        joint_counts(first, second, reverse),
                        direct_joint(first, second, reverse),
                        (n, reverse),
                    )
                    checks += 2
                self.assertEqual(coverage_bounds(n, k), (min(lower_counts), max(lower_counts)))
        self.assertEqual(checks, 248)


class ExamplesAndValidation(unittest.TestCase):
    def test_separate_maxima_cannot_coexist(self):
        first, second, known = [1, 2, 3, 4], [1, 3, 2, 4], [0, 3]
        for scores in (first, second):
            self.assertEqual(single_bounds(scores, known), (3, 6))
        pairs = joint_counts(first, second, known)
        self.assertNotIn((6, 6), pairs)
        self.assertEqual({b - a for a, b in pairs}, {-1, 1})

    def test_half_credit_and_known_order(self):
        self.assertEqual(single_bounds([2, 2], []), (Fraction(1, 2), Fraction(1, 2)))
        self.assertEqual(single_bounds([1, 2, 3], [2, 1, 0]), (0, 0))

    def test_invalid_scores(self):
        for scores in ([], [0], [float("nan"), 0], [0, float("inf")]):
            with self.assertRaises(ValueError):
                single_bounds(scores, [])
        for scores in ([1, None], [False, 2], "12", {1, 2}):
            with self.assertRaises(TypeError):
                single_bounds(scores, [])
        with self.assertRaises(ValueError):
            joint_counts([1, 2], [1, 2, 3], [])
        with self.assertRaises(ValueError):
            joint_counts([1, 2], [3, 3], [])

    def test_invalid_indices(self):
        for known in ([0, 0], [-1], [2]):
            with self.assertRaises(ValueError):
                joint_counts([1, 2], [2, 1], known)
        for known in ([0.0], [True], {0, 1}, "01"):
            with self.assertRaises(TypeError):
                single_bounds([1, 2], known)

    def test_invalid_coverage(self):
        for n, k in ((1, 0), (3, -1), (4, 5)):
            with self.assertRaises(ValueError):
                coverage_bounds(n, k)
        with self.assertRaises(TypeError):
            coverage_bounds(4, True)


if __name__ == "__main__":
    unittest.main()
