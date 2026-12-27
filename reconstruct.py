"""Reconstruct the gap word in Sections 2 and 4.

The decoders use unlabeled positions, with the original list identities
preserved. The nominal quantum numbers are used only for verifying results.
"""
from collections import Counter
from itertools import combinations

from model import lines, ground, scaled, U, raw


def pairs(x):
    return {(i, j): abs(x[i]-x[j]) for i, j in combinations(range(len(x)), 2)}


def components(x, y):
    """Graph components in x using shared distances witnessed in y."""
    witnessed = set(pairs(y).values())
    nb = [set() for _ in x]
    for (i, j), v in pairs(x).items():
        if v in witnessed:
            nb[i].add(j)
            nb[j].add(i)
    unseen = set(range(len(x)))
    while unseen:
        part = set()
        todo = [unseen.pop()]
        while todo:
            v = todo.pop()
            part.add(v)
            todo.extend(nb[v] & unseen)
            unseen.difference_update(nb[v])
        yield sorted((x[v] for v in part), reverse=True)


def deck(x, y):
    """Count successive-difference sequences within the inferred blocks."""
    c = Counter()
    for group in components(x, y):
        c[tuple(u-v for u, v in zip(group, group[1:]))] += 1
    return c


def words(c):
    """Enumerate vertex words, ignoring identities of parallel edges."""
    edges = Counter({v: m for v, m in c.items() if len(v) == 2})
    ends = sorted(v[0] for v, m in c.items() if len(v) == 1 for _ in range(m))
    assert len(ends) == 2

    def step(p, k):
        if k == 0:
            if sorted([p[0], p[-1]]) == ends:
                yield p
            return
        for (a, b), m in edges.items():
            if m and p[-1] == a:
                edges[a, b] -= 1
                yield from step(p+(b,), k-1)
                edges[a, b] += 1

    for start in sorted(set(ends)):
        yield from step((start,), sum(edges.values()))


def loss_each(x, y, n):
    """One deletion per list. Requires separation and strictly increasing gaps."""
    assert n >= 4 and len(x) == 3*n-3 and len(y) == 3*n-1
    c = deck(x, y)
    # A disconnected damaged triple in X leaves two isolated vertices.
    if c[()] == 2:
        c = deck(y, x)
    gaps = sorted({v for t in c if len(t) == 2 for v in t})
    if len(gaps) == n-1:
        return tuple(gaps)
    assert len(gaps) == n-2
    doubles = sorted(t[0] for t in c.elements() if len(t) == 1)
    assert len(doubles) == 3
    if doubles[0] < gaps[0]:
        return (doubles[0],) + tuple(gaps)
    return tuple(gaps) + (min(v for v in doubles if v > gaps[-1]),)


def rectangles(x):
    """Enumerate four-element sets admitting an additive relation."""
    out, defects = [], []
    for t in combinations(range(len(x)), 4):
        a, b, c, d = sorted(x[i] for i in t)
        delta = abs(a+d-b-c)
        if delta:
            defects.append(delta)
        else:
            out.append(t)
    return out, min(defects)


def verify():
    a, b = lines(0), lines(1)
    d = tuple(scaled(ground[i+1]-ground[i]) for i in range(1, 6))
    p, q = Counter(pairs(a).values()), Counter(pairs(b).values())
    assert len(p) == 110 and len(q) == 143
    print('Common differences and multiplicities:',
          sorted((v, p[v], q[v]) for v in set(p) & set(q)))
    assert len(set(p) & set(q)) == 9
    for s, (x, y) in enumerate(((a, b), (b, a))):
        assert list(words(deck(x, y))) == [d]
        print('Decoded gap word in list', s, d)
        rect, delta = rectangles(x)
        assert len(rect) == 5 and len(set(x)) == len(x)
        print('Rectangles (one-based ranks)', [tuple(i+1 for i in r) for r in rect])
        print('Min nonzero rectangle defect (MHz)', delta/U)
        # Test separation using the labels, independently of the decoders.
        other = set(pairs(y).values())
        labs = [z for _, f, z in raw(s)]
        assert all((labs[i] == labs[j]) == (v in other)
                   for (i, j), v in pairs(x).items())
        margin = min(abs(v-w) for (i, j), v in pairs(x).items()
                     if labs[i] != labs[j] for w in other)
        assert margin == (371, 733)[s]
        print('Cross margin for different upper levels on side', s, margin/U)
        for k in range(len(y)):
            assert list(words(deck(x, y[:k]+y[k+1:]))) == [d]
        print('One-sided erasures checked:', len(y))
    for k in range(len(a)):
        for l in range(len(b)):
            assert loss_each(a[:k]+a[k+1:], b[:l]+b[l+1:], 6) == d
    print('Simultaneous erasure pairs checked:', len(a)*len(b))
    demo = Counter([(1, 2), (2, 1), (1, 3), (3, 1), (1,), (1,)])
    assert set(words(demo)) == {(1, 2, 1, 3, 1), (1, 3, 1, 2, 1)}
    print('Euler ambiguity checked.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    verify()
