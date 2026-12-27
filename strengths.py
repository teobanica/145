"""Independent angular-support and strength check for Section 6 using SymPy."""
from sympy import Rational
from sympy.physics.wigner import wigner_6j
from model import raw

for s, j in enumerate((Rational(5, 2), Rational(7, 2))):
    weights = {}
    for _, f, z in raw(s):
        w = wigner_6j(Rational(5, 2), f, Rational(7, 2), z, j, 1)
        weights[f, z] = (2*f+1)*(2*z+1)*w**2
    assert min(weights.values()) > 0 and sum(weights.values()) == 8
    for key in (min, max):
        p = key(weights, key=weights.get)
        print('List', s, key.__name__, p, weights[p])
    scale = (12600, 336)[s]
    print('Rows F, columns G = F-1, F, F+1. Multiplier', scale)
    for f in range(1, 7):
        print(f, [scale*weights.get((f,z), 0) for z in range(f-1, f+2)])

# Also check the support and sum rules used for the other four isotopes.
from isotopes import DATA, positions
for row in reversed(DATA):
    mass,n,*_ = row
    i=Rational(n,2)
    for s,j in enumerate((Rational(5,2),Rational(7,2))):
        ws=[]
        for f,g,x in positions(row,s):
            f,g=Rational(f),Rational(g)
            ws.append((2*f+1)*(2*g+1)*wigner_6j(Rational(5,2), f, i, g,j,1)**2)
        assert all(w>0 for w in ws) and sum(ws)==n+1
        print(mass,s,'positive components',len(ws),'weight sum',sum(ws))
