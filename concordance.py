"""Exact concordance counts with a partially known reference order.

Rows are aligned across measurements. Give the zero-based row indices with
known reference values in increasing reference order. All other rows can
appear anywhere in that order, including before and after the known rows.
Assume a strict reference order, even for unobserved values.

Scores are sequences of finite integers, floats or fractions. For a pair in
increasing reference order, increasing scores earn one point, decreasing
scores earn zero. Only the single-column calculation permits score ties.
Results describe possible totals, without assigning probabilities to orders.

Run `python concordance.py` to see a four-row synthetic example.
"""

from collections.abc import Sequence
from fractions import Fraction
from itertools import combinations
from math import comb, isfinite

Score = int | float | Fraction


def _scores(values: Sequence[Score]) -> tuple[Score, ...]:
    if not isinstance(values, Sequence) or isinstance(values, (str, bytes, bytearray)):
        raise TypeError("Supply scores as an ordered sequence of numbers")
    if len(values) < 2:
        raise ValueError("At least two rows are needed to form a pair")
    for x in values:
        if isinstance(x, bool) or not isinstance(x, (int, float, Fraction)):
            raise TypeError("Scores must be integers, floats or fractions")
        if isinstance(x, float) and not isfinite(x):
            raise ValueError("Scores must be finite")
    return tuple(values)


def _order(known_order: Sequence[int], n: int) -> tuple[int, ...]:
    if not isinstance(known_order, Sequence) or isinstance(known_order, (str, bytes, bytearray)):
        raise TypeError("Supply known_order as a sequence of row indices")
    order = tuple(known_order)
    for i in order:
        if isinstance(i, bool) or not isinstance(i, int):
            raise TypeError("Row indices must be integers")
        if not 0 <= i < n:
            raise ValueError(f"Row index {i} outside 0 through {n - 1}")
    if len(set(order)) != len(order):
        raise ValueError("Each row can appear at most once in known_order")
    return order


def _credit(x: Score, y: Score) -> int:
    """Twice the score for a pair, using integer arithmetic for half points."""
    return 1 + (x < y) - (x > y)


def _total(values: Sequence[Score]) -> int:
    return sum(_credit(x, y) for x, y in combinations(values, 2))


def single_bounds(
    scores: Sequence[Score], known_order: Sequence[int]
) -> tuple[Fraction, Fraction]:
    """Return the minimum and maximum attainable counts. A score tie earns 1/2.

    For each row x without a known reference, try every gap between known
    rows. Moving x right past a known score a changes its credit by sign(x-a).
    The improvement between any two gaps is therefore nondecreasing in x.
    Choosing the leftmost optimal gap places the maximizing gaps in increasing
    order of x and the minimizing gaps in decreasing order (allowing ties).
    Thus all gap optima can coexist with the best or worst order of the free
    rows among themselves. The calculation takes quadratic time in row count.
    """
    values = _scores(scores)
    order = _order(known_order, len(values))
    fixed = set(order)
    anchors = [values[i] for i in order]
    free = sorted(x for i, x in enumerate(values) if i not in fixed)

    lower = upper = _total(anchors)
    for x in free:
        # Start to the left of all anchors, then cross one at a time.
        gaps = [sum(_credit(x, a) for a in anchors)]
        for a in anchors:
            gaps.append(gaps[-1] + _credit(a, x) - _credit(x, a))
        lower += min(gaps)
        upper += max(gaps)
    lower += _total(free[::-1])
    upper += _total(free)
    return Fraction(lower, 2), Fraction(upper, 2)


def joint_counts(
    first: Sequence[Score], second: Sequence[Score], known_order: Sequence[int]
) -> set[tuple[int, int]]:
    """Return all attainable (first, second) counts under ONE reference order.

    Both score columns must be free of ties. Use only for small tables.
    The subset dynamic program can use exponential time and memory in the
    number of rows with missing reference values. Each prefix subset stores
    a bitset of attainable count pairs, with up to (1 + n choose 2)^2 bits.
    """
    columns = _scores(first), _scores(second)
    n = len(columns[0])
    if len(columns[1]) != n:
        raise ValueError("The two columns must have the same number of rows")
    if any(len(set(column)) != n for column in columns):
        raise ValueError("joint_counts requires distinct scores in each column")
    order = _order(known_order, n)

    # Only the immediate predecessor on the known chain needs to be checked.
    predecessor = [0] * n
    for earlier, later in zip(order, order[1:]):
        predecessor[later] = 1 << earlier
    below = [
        [sum(1 << j for j, y in enumerate(column) if y < x) for x in column]
        for column in columns
    ]

    # Bit a + base*b encodes a reachable pair (a, b). Appending a row adds
    # a fixed increment for each column, so one shift updates the whole set.
    base = comb(n, 2) + 1
    all_rows = (1 << n) - 1
    layer = {0: 1}  # Empty prefix with counts (0, 0).
    for _ in range(n):
        following = {}
        for prefix, reachable in layer.items():
            remaining = all_rows ^ prefix
            while remaining:
                bit = remaining & -remaining
                remaining ^= bit
                i = bit.bit_length() - 1
                if predecessor[i] and not (prefix & predecessor[i]):
                    continue
                a = (below[0][i] & prefix).bit_count()
                b = (below[1][i] & prefix).bit_count()
                extended = prefix | bit
                shifted = reachable << (a + base * b)
                following[extended] = following.get(extended, 0) | shifted
        layer = following

    result = set()
    bits = layer[all_rows]
    while bits:
        bit = bits & -bits
        bits ^= bit
        b, a = divmod(bit.bit_length() - 1, base)
        result.add((a, b))
    return result


def coverage_bounds(n: int, k: int) -> tuple[int, int]:
    """Return the worst and best guaranteed lower counts over anchor positions.

    Assume distinct scores on n rows and perfect concordance among k known
    rows. Each free score with r known scores below it contributes at least
    min(r, k-r). Placing free scores outside the known range or in a middle
    gap attains the two extremes. Both outputs are lower bounds for their
    respective placements.
    """
    if any(isinstance(i, bool) or not isinstance(i, int) for i in (n, k)):
        raise TypeError("n and k must be integers")
    if n < 2 or not 0 <= k <= n:
        raise ValueError("Require n >= 2 and 0 <= k <= n")
    fixed = comb(k, 2)
    return fixed, fixed + (n - k) * (k // 2)


if __name__ == "__main__":
    first = [1, 2, 3, 4]
    second = [1, 3, 2, 4]
    known = [0, 3]  # Only row 0 is known to precede row 3.
    print("Synthetic example with four rows and six pairs")
    for name, scores in (("First", first), ("Second", second)):
        low, high = single_bounds(scores, known)
        print(f"{name} column alone: {low} to {high}")
    pairs = joint_counts(first, second, known)
    print("Attainable (first, second) counts:", sorted(pairs))
    print("Can both columns reach six together?", (6, 6) in pairs)
