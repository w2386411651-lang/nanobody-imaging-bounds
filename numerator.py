"""Verify two latent numerator explanations of the NM-01 table.

No individual data are written. This is a mathematical counterexample,
not an estimator of the original tumor counts. See NUMERATOR.md.
"""
import argparse
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from urllib.request import urlopen

from audit import URL, cell, read_tables

PIVOT = F(267, 25)


def limits(boxes):
    """Tight uniform span on each denominator when extreme rows differ."""
    ratios = [(a[0] / c[1], a[1] / c[0]) for a, c in boxes]
    lo = min(r[0] for r in ratios)
    hi = max(r[1] for r in ratios)
    if not any(i != j and u[0] == lo and v[1] == hi
               for i, u in enumerate(ratios) for j, v in enumerate(ratios)):
        raise ValueError("The two extreme ratios must be attainable on distinct rows")
    return lo, hi


def latent(a, c, tissue, high, lo, hi):
    """Squared T with B in [1, sqrt(hi/lo)] and L in [sqrt(lo*hi), hi]."""
    lower = max(a*a, lo*hi*c*c)
    upper = min((hi/lo)*a*a, hi*hi*c*c)
    if lower > upper:
        raise ValueError("Incompatible reference limits")
    if tissue is None or tissue == 1:
        t = max(lower, min(upper, PIVOT))
    else:
        t = upper if (tissue > 1) == high else lower
    if not (1 <= t/(a*a) <= hi/lo and lo*hi <= t/(c*c) <= hi*hi):
        raise ArithmeticError("Infeasible squared denominator")
    return t


def completions(tissue, inclusive):
    tagged = [None if x is None else int(x >= 1 if inclusive else x > 1) for x in tissue]
    for replacement in product((0, 1), repeat=tagged.count(None)):
        it = iter(replacement)
        yield [next(it) if t is None else t for t in tagged]


def auc(scores, labels):
    credit = [int(x > z) + int(x >= z)
              for x, p in zip(scores, labels) if p
              for z, q in zip(scores, labels) if not q]
    return F(sum(credit), 2 * len(credit))


def construct(boxes, tissue, high, lo, hi):
    """All four corners verify monotonicity at the two extreme corners.

    Monotonicity in the interior follows from the min/max expressions.
    """
    intervals = []
    for (a, c), tag in zip(boxes, tissue):
        scores = [latent(x, z, tag, high, lo, hi) for x, z in product(a, c)]
        if scores[0] != min(scores) or scores[-1] != max(scores):
            raise ArithmeticError("Wrong endpoints")
        intervals.append((scores[0], scores[-1]))
    return intervals


def extrema(intervals, assignments):
    # Each choice uses one feasible value per row for every pair containing it.
    values = [auc([t[int(y == up)] for y, t in zip(labels, intervals)], labels)
              for labels in assignments for up in (0, 1)]
    return [str(min(values)), str(max(values))]


def directions(rows):
    def change(early, late):
        l1, h1 = cell(early)
        l2, h2 = cell(late)
        if l2 > h1:
            return "up"
        if h2 < l1:
            return "down"
        raise ValueError("Direction not strictly separated after rounding")

    counts = {a+"_"+b: 0 for a, b in product(("up", "down"), repeat=2)}
    for _, c1, c2, a1, a2 in rows:
        counts[change(a1, a2)+"_"+change(c1, c2)] += 1
    return counts


def varying_cap_example(boxes, tissue):
    """Find a counterexample to re-fitting the cap separately on each table."""
    corners = [list(product(a, c)) for a, c in boxes]
    low = min(range(len(boxes)), key=lambda i: min(a/c for a, c in corners[i]))
    high = max(range(len(boxes)), key=lambda i: max(a/c for a, c in corners[i]))
    for x, z in product(corners[low], corners[high]):
        for labels in completions(tissue, False):
            chosen = [row[-1] if y else row[0] for row, y in zip(corners, labels)]
            chosen[low], chosen[high] = x, z
            ratios = [a/c for a, c in chosen]
            lo, hi = min(ratios), max(ratios)
            t = [latent(a, c, tag, False, lo, hi)
                 for (a, c), tag in zip(chosen, tissue)]
            if auc(t, labels) == F(32, 63):
                return "32/63"
    raise ArithmeticError("Missing table-specific counterexample")


def evaluate(rows):
    tissue = [row[0] for row in rows]
    boxes = [(cell(row[4]), cell(row[2])) for row in rows]
    lo, hi = limits(boxes)
    result = {"n": len(rows), "K_squared": str(hi/lo), "pivot": str(PIVOT),
              "refitted_cap_example_gt1": varying_cap_example(boxes, tissue),
              "change_blood_then_lung": directions(rows)}
    for high, name in enumerate(("low", "high")):
        # Freeze the rule before evaluating either cutoff or any missing labels.
        scores = construct(boxes, tissue, high, lo, hi)
        result[name] = {}
        for inclusive, key in enumerate(("gt1", "ge1")):
            y = list(completions(tissue, inclusive))
            if len(y) != 16:
                raise ArithmeticError("Expected sixteen completions")
            lower, upper = extrema(scores, y)
            if (high and F(lower) < F(2, 3)) or (not high and F(upper) >= F(1, 2)):
                raise ArithmeticError("The two constructions do not separate")
            result[name][key] = [lower, upper]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--xml", type=Path)
    src.add_argument("--download", action="store_true")
    args = parser.parse_args()
    if args.download:
        with urlopen(URL, timeout=45) as stream:
            raw = stream.read(1_000_000)
    else:
        raw = args.xml.read_bytes()
    result = evaluate(read_tables(raw))
    archive = Path(__file__).with_name("numerator.json")
    if result != json.loads(archive.read_text(encoding="utf8")):
        raise SystemExit("Aggregate results changed")
    print("PASS: verified both constructions for both cutoffs and all completions")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
