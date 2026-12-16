"""Finite-table bounds on paired AUC differences with shared missing labels.

Each subject has one label (0, 1 or None) and two scores, both oriented so
larger values predict 1. Endpoints are fractions. Ties earn half credit.
"""
from fractions import Fraction
from itertools import product


def _labels(labels, n):
    y = tuple(labels)
    if len(y) != n or n < 2 or any(t not in (0, 1, None) for t in y):
        raise ValueError("Provide one label (0, 1 or None) per row and at least two rows")
    if None not in y and len(set(y)) == 1:
        raise ValueError("AUC needs both classes")
    return y


def _number(x):
    try:
        return Fraction(str(x))
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("Expected a finite number") from exc


def _ranks(scores):
    """Twice the one-based midranks."""
    order = sorted(range(len(scores)), key=scores.__getitem__)
    ranks = [0] * len(order)
    start = 0
    while start < len(order):
        stop = start + 1
        while stop < len(order) and scores[order[stop]] == scores[order[start]]:
            stop += 1
        for i in order[start:stop]:
            ranks[i] = start + 1 + stop
        start = stop
    return ranks


def paired_bounds(first, second, labels):
    """Sharp min and max of AUC(first) - AUC(second), in O(n log n) time.

    Rows must be aligned. Missing labels are unrestricted. Completions with
    only one class are omitted. Scores can be integers or decimal strings.
    """
    a, b = (tuple(map(_number, col)) for col in (first, second))
    n = len(a)
    y = _labels(labels, n)
    if len(b) != n:
        raise ValueError("The score columns must have equal length")
    diffs = [s - t for s, t in zip(_ranks(a), _ranks(b))]
    base = sum(d for d, t in zip(diffs, y) if t == 1)
    free = sorted(d for d, t in zip(diffs, y) if t is None)
    endpoints = []
    known_pos = y.count(1)
    for seq in (free, reversed(free)):
        numerator = base
        p = known_pos
        if 0 < p < n:
            endpoints.append(Fraction(base, 2 * p * (n - p)))
        for d in seq:
            numerator += d
            p += 1
            if 0 < p < n:
                endpoints.append(Fraction(numerator, 2 * p * (n - p)))
    return min(endpoints), max(endpoints)


def _interval(value):
    lo, hi = map(_number, value)
    if lo > hi:
        raise ValueError("Interval lower endpoint exceeds upper endpoint")
    return lo, hi


def interval_bounds(first, second, labels):
    """Sharp difference bounds under independently variable closed intervals.

    Pass (low, high) per cell, with consistent ordering of rows in both
    columns. Exhaustive over m missing labels. Intended for small m only.
    """
    a, b = (tuple(map(_interval, col)) for col in (first, second))
    n = len(a)
    y = _labels(labels, n)
    if len(b) != n:
        raise ValueError("The score columns must have equal length")

    def extreme(col, positives, negatives, high):
        total = 0
        for i in positives:
            x = col[i][high]
            for j in negatives:
                z = col[j][1 - high]
                total += int(x > z) + int(x >= z)
        return total

    lo, hi = Fraction(1), Fraction(-1)
    for choices in product((0, 1), repeat=y.count(None)):
        free = iter(choices)
        completed = [next(free) if t is None else t for t in y]
        pos = [i for i, t in enumerate(completed) if t == 1]
        neg = [i for i, t in enumerate(completed) if t == 0]
        if not pos or not neg:
            continue
        den = 2 * len(pos) * len(neg)
        left = extreme(a, pos, neg, 0) - extreme(b, pos, neg, 1)
        right = extreme(a, pos, neg, 1) - extreme(b, pos, neg, 0)
        lo = min(lo, Fraction(left, den))
        hi = max(hi, Fraction(right, den))
    return lo, hi
