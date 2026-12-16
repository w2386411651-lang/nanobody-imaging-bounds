"""Synthetic checks against direct pair counting and exhaustive completions."""
import unittest
from fractions import Fraction as F
from itertools import product

from paired_auc import interval_bounds, paired_bounds


def completions(labels):
    choices = [(0, 1) if t is None else (t,) for t in labels]
    for y in product(*choices):
        if 0 in y and 1 in y:
            yield y


def auc(scores, y):
    pos = [x for x, t in zip(scores, y) if t == 1]
    neg = [x for x, t in zip(scores, y) if t == 0]
    wins = sum(x > z for x in pos for z in neg)
    ties = sum(x == z for x in pos for z in neg)
    return (wins + F(ties, 2)) / (len(pos) * len(neg))


def brute(first, second, labels):
    # Enumerate score choices independently, but share the completed labels.
    gaps = [auc(a, y) - auc(b, y) for y in completions(labels)
            for a in product(*first) for b in product(*second)]
    return min(gaps), max(gaps)


def points(scores):
    return [(x, x) for x in scores]


class PairedAUCTests(unittest.TestCase):
    def test_all_three_row_binary_scores(self):
        columns = list(product((0, 1), repeat=3))
        for y in product((0, 1, None), repeat=3):
            if y in ((0, 0, 0), (1, 1, 1)):
                continue
            for a, b in product(columns, repeat=2):
                expected = brute([(x,) for x in a], [(x,) for x in b], y)
                self.assertEqual(paired_bounds(a, b, y), expected, (a, b, y))
                self.assertEqual(interval_bounds(points(a), points(b), y), expected,
                                 (a, b, y))

    def test_separate_extrema_can_suggest_a_false_reversal(self):
        a, b = [1, 3, 2, 4, 5], [3, 1, 2, 4, 5]
        y = [0, 1, None, None, None]
        naive = (min(auc(a, t) for t in completions(y))
                 - max(auc(b, t) for t in completions(y)))
        self.assertEqual(naive, F(-1, 3))
        expected = F(1, 3), F(1, 2)
        self.assertEqual(paired_bounds(a, b, y), expected)
        self.assertEqual(interval_bounds(points(a), points(b), y), expected)

    def test_closed_endpoints_and_ties(self):
        a = [("0.1", "0.2"), ("0.2", "0.3")]
        b = points([0, 0])
        self.assertEqual(interval_bounds(a, b, [0, 1]), (F(0), F(1, 2)))
        self.assertEqual(paired_bounds([".2", ".20"], [0, 1], [0, 1]),
                         (F(-1, 2), F(-1, 2)))

    def test_overlapping_intervals_and_missing_labels(self):
        a = [(-1, 1), (2, 3), (0, 2), (0, 0)]
        b = [(1, 2), (0, 1), (0, 2), (2, 2)]
        y = [0, 1, None, None]
        # Include internal grid points as well as both endpoints.
        grid = [[range(lo, hi + 1) for lo, hi in col] for col in (a, b)]
        self.assertEqual(interval_bounds(a, b, y), brute(*grid, y))

    def test_invalid_inputs(self):
        for a, b, y in [
            ([], [], []),
            ([0], [0], [None]),
            ([1, 2], [1], [0, 1]),
            ([1, 2], [1, 2], [0]),
            ([1, 2], [1, 2], [1, 1]),
            ([1, 2], [1, 2], [0, 2]),
            (["NaN", 2], [1, 2], [0, 1]),
            ([1, 2], [1, float("inf")], [0, 1]),
        ]:
            with self.subTest(a=a, b=b, y=y):
                with self.assertRaises(ValueError):
                    paired_bounds(a, b, y)
                with self.assertRaises(ValueError):
                    interval_bounds(points(a), points(b), y)
        with self.assertRaises(ValueError):
            interval_bounds([(1, 0), (2, 3)], points([0, 1]), [0, 1])


if __name__ == "__main__":
    unittest.main()
