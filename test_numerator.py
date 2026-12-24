"""Offline synthetic verification of the numerator counterexample mechanics."""
from fractions import Fraction as F
from itertools import product
import unittest

import numerator as n


class NumeratorTests(unittest.TestCase):
    def test_uniform_cap_and_projection(self):
        boxes = [((F(1), F(2)), (F(2), F(3))), ((F(2), F(4)), (F(1), F(2)))]
        lo, hi = n.limits(boxes)
        self.assertEqual((lo, hi), (F(1, 3), F(4)))
        for row in boxes:
            for a, c in product(*row):
                for tag in (0, 1, 2, None):
                    t = [n.latent(a, c, tag, high, lo, hi) for high in (0, 1)]
                    for s in t:
                        self.assertTrue(1 <= s/(a*a) <= 12)
                        self.assertTrue(F(4, 3) <= s/(c*c) <= 16)
                    if tag in (None, 1):
                        self.assertEqual(t[0], t[1])
        with self.assertRaises(ValueError):
            n.limits([((F(1), F(4)), (F(1), F(4))), ((F(2), F(2)), (F(2), F(2)))])

    def test_extrema_against_grid(self):
        # Include interior points as well as all endpoint combinations.
        boxes = [((F(i), F(i+1)), (F(5-i), F(6-i))) for i in (1, 2, 3, 4)]
        lo, hi = n.limits(boxes)
        tissue = [0, 1, None, 4]
        for high in (0, 1):
            scores = n.construct(boxes, tissue, high, lo, hi)
            grid = []
            for (a, c), tag in zip(boxes, tissue):
                x = (*a, sum(a)/2)
                z = (*c, sum(c)/2)
                grid.append(set(n.latent(u, v, tag, high, lo, hi) for u, v in product(x, z)))
            for incl in (0, 1):
                completions = list(n.completions(tissue, incl))
                vals = [n.auc(row, y) for row in product(*grid) for y in completions]
                self.assertEqual(n.extrema(scores, completions), [str(min(vals)), str(max(vals))])

    def test_ties_and_direction(self):
        self.assertEqual(n.auc([1, 2, 2], [0, 0, 1]), F(3, 4))
        rows = [(None, "2.0", "1.5", "1.0", "1.2")]
        self.assertEqual(n.directions(rows)["up_down"], 1)
        with self.assertRaises(ValueError):
            n.directions([(None, "1.0", "1.1", "1.0", "1.2")])


if __name__ == "__main__":
    unittest.main()
