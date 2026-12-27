"""Simultaneous enumeration of assignments to two unlabeled component lists.

Vertices in the two lists use disjoint bits of one integer. A triple stores
two successive differences followed by their sum. Each interval contains
the smallest and largest nominal differences for the relevant ground span.
The calling program sets the common integer unit for the two lists.
"""
from collections import defaultdict
from itertools import combinations

from model import card


def blocks(x, offset, size):
    for ranks in combinations(range(len(x)), size):
        mask = sum(1 << (i+offset) for i in ranks)
        gaps = card(x, ranks)
        yield mask, gaps if size == 2 else (*gaps, sum(gaps))


def combine(a, b, size, width):
    """Match one candidate column in each list."""
    left = list(blocks(a, 0, size))
    right = list(blocks(b, len(a), size))
    for m, x in left:
        for n, y in right:
            if abs(x[0]-y[0]) > width:
                continue
            if size == 3 and (abs(x[1]-y[1]) > width or abs(x[2]-y[2]) > width):
                continue
            yield m | n, tuple((min(u,v), max(u,v)) for u, v in zip(x,y))


def hull(r, s):
    return min(r[0], s[0]), max(r[1], s[1])


def good(r, w):
    return r[1]-r[0] <= w


def walks(a, b, n, w, counts):
    """Yield every admissible ordered assignment, recording the prefix counts."""
    pool = list(combine(a, b, 3, w))
    ends = list(combine(a, b, 2, w))
    # A join of intervals of total range <= w uses equal or adjacent bins.
    bins = defaultdict(list)
    for m, (x, y, z) in pool:
        bins[x[0]//(w+1)].append((m, x, y, z))

    def grow(used, gaps, sums):
        counts[len(sums)] += 1
        if len(gaps) == n-1:
            # Append a disjoint double at each end. The two unused ranks
            # in the longer list can be assigned freely to the singletons.
            for m, (e,) in ends:
                if used & m:
                    continue
                first = hull(e, gaps[0])
                if not good(first, w):
                    continue
                for l, (f,) in ends:
                    if (used | m) & l:
                        continue
                    last = hull(f, gaps[-1])
                    if good(last, w):
                        counts['full'] += 1
                        yield (first,) + gaps[1:-1] + (last,), sums
            return
        idx = gaps[-1][0]//(w+1)
        for k in range(idx-1, idx+2):
            for m, x, y, z in bins[k]:
                if used & m:
                    continue
                merged = hull(gaps[-1], x)
                if good(merged, w):
                    yield from grow(used | m, gaps[:-1] + (merged, y), sums + (z,))

    for m, (x, y, z) in pool:
        yield from grow(m, (x, y), (z,))
