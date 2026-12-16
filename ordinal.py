"""Exact joint bounds for the two Xing imaging times, by ordered tie blocks.

Each completion induces an ordered partition of the missing labels into
blocks of equal tissue value. Each block either joins one observed tissue
level or sits in a gap. An observed level can accept just one block.
An open gap accepts as many distinct blocks as there are admissible
values, capped at the number of missing rows. Outer gaps include 0 or
100 when not already observed. Conversely every permitted placement is
realisable by choosing that many increasing levels in each gap. Thus no
representative grid, real-valued optimisation or observation weights are
needed. A single block placement is used for both imaging times.
"""
from itertools import combinations, product


def states(rows, integer=False):
    """Return (comparable tissue pairs, twice 1h wins, twice 2h wins)."""
    if any(len(r) != 3 for r in rows):
        raise ValueError("Use (pathology percentage or None, first score, second score)")
    known = sorted((r[0], i) for i, r in enumerate(rows) if r[0] is not None)
    unknown = [i for i, r in enumerate(rows) if r[0] is None]
    levels = sorted({y for y, i in known})
    if any(not (0 <= y <= 100 and int(y) == y) for y in levels):
        raise ValueError("Expected observed integer percentages from 0 through 100")
    m = len(unknown)
    # Odd slots are observed levels. Even slots are gaps, including
    # (possibly empty) gaps at either end.
    capacity = []
    for k in range(len(levels) + 1):
        lo = int(levels[k-1]) if k else -1
        hi = int(levels[k]) if k < len(levels) else 101
        if integer:
            capacity.append(min(m, hi - lo - 1))
        else:
            capacity.append(m if max(lo, 0) < min(hi, 100) else 0)
        if k < len(levels):
            capacity.append(1)

    # The argument order is increasing tissue value. Equal tissue pairs
    # never reach this function. On the image scale a tie earns one point.
    def tally(edges):
        n = a = b = 0
        for low, high in edges:
            x, y = rows[low], rows[high]
            n += 1
            a += int(x[1] <= y[1]) + int(x[1] < y[1])
            b += int(x[2] <= y[2]) + int(x[2] < y[2])
        return n, a, b

    fixed = tally((i, h) for (u, i), (v, h) in combinations(known, 2) if u != v)
    members = [[idx for k, idx in enumerate(unknown) if mask & (1 << k)]
               for mask in range(1 << m)]
    level_slot = {y: 2*k+1 for k, y in enumerate(levels)}
    # Scoring a block against all observed rows depends only on its slot.
    versus_known = [
        [tally((i, h) if level_slot[y] < slot else (h, i)
               for y, i in known if level_slot[y] != slot for h in block)
         for slot in range(len(capacity))] for block in members
    ]
    full = (1 << m) - 1
    moves = []
    for remaining in range(1 << m):
        earlier = members[full ^ remaining]
        choices = []
        block = remaining
        while block:
            choices.append((block, tally(product(earlier, members[block]))))
            block = (block - 1) & remaining
        moves.append(choices)

    result = set()

    def visit(remaining, start, used, n, a, b):
        if not remaining:
            result.add((n, a, b))
            return
        for slot in range(start, len(capacity)):
            taken = used if slot == start else 0
            if taken >= capacity[slot]:
                continue
            for block, (nc, ac, bc) in moves[remaining]:
                nk, ak, bk = versus_known[block][slot]
                visit(remaining ^ block, slot, taken + 1,
                      n + nc + nk, a + ac + ak, b + bc + bk)

    visit(full, 0, 0, *fixed)
    return result


def _selftest():
    # Four observed levels, an existing tie, two unknowns, and image ties.
    # One representative for each relative order of the two missing labels
    # in the wide gap suffices. Narrow gaps have zero integer capacity.
    toy = [(0, 1, 3), (1, 1, 0), (1, 7, 4), (99, 4, 0), (100, 2, 8),
           (None, 3, 2), (None, 1, 4)]
    for integer in (True, False):
        candidates = [0, 1, 2, 3, 99, 100]
        if not integer:
            candidates.extend([0.25, 0.75, 99.25, 99.75])
        brute = set()
        for a, b in product(candidates, repeat=2):
            data = [(t, *r[1:]) for t, r in zip([0, 1, 1, 99, 100, a, b], toy)]
            signs = [((t-u)*(x-y), (t-u)*(v-w))
                     for (t, x, v), (u, y, w) in combinations(data, 2) if t != u]
            brute.add((len(signs), *(sum(1 + (d[k] > 0) - (d[k] < 0) for d in signs)
                                      for k in range(2))))
        if brute != states(toy, integer):
            raise AssertionError("Ordered blocks disagree with direct enumeration")
