"""Synthetic line positions from Studer et al., EPJ A 56 (2020) 69.
Constants in MHz, Table 2 and Sec. 4.1. No intensity model in reconstruction.
"""
from fractions import Fraction as Q
from itertools import combinations

I = Q(7, 2)
J = Q(5, 2)
U = 980   # integer units per MHz, after an independent shift in each list


def levels(j, a, b):
    """First-order magnetic dipole and electric quadrupole energies divided by h."""
    p = I*(I+1)
    q = j*(j+1)
    out = {}
    for f in range(int(abs(I-j)), int(I+j)+1):
        k = f*(f+1)-p-q
        out[f] = a*k/2 + b*(3*k*(k+1)/4-p*q)/(2*I*(2*I-1)*j*(2*j-1))
    return out


ground = levels(J, Q('619.9'), -407)
upper = [levels(J, 500, -119), levels(I, Q('438.2'), -48)]


def raw(s):
    """List 0 is 452 nm and list 1 is 468 nm."""
    return sorted(((u-e, f, z) for z, u in upper[s].items()
                   for f, e in ground.items() if abs(z-f) <= 1), reverse=True)


def scaled(y):
    assert (y*U).denominator == 1
    return int(y*U)


def lines(s):
    data = raw(s)
    return [scaled(v-data[-1][0]) for v, _, _ in data]


def card(x, ranks):
    return tuple(x[i]-x[j] for i, j in zip(ranks, ranks[1:]))


def span(c):
    return max(c)-min(c)


def summary():
    d = [scaled(ground[f+1]-ground[f]) for f in range(1, 6)]
    print('Gaps', d, 'in MHz', [x/U for x in d])
    for s in (0, 1):
        x = lines(s)
        print('List', s, 'count', len(x), 'closest (MHz)', min(i-j for i,j in combinations(x, 2))/U)
        print('rank  F  G  energy (MHz)  shifted integer position')
        for i, (v, f, z) in enumerate(raw(s)):
            print(i+1, f, z, round(float(v), 5), x[i])
        for j in upper[s]:
            print('G', j, 'ranks', [i+1 for i, (_, f, z) in enumerate(raw(s)) if z == j])


if __name__ == '__main__':
    summary()
