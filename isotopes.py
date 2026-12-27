"""Transcription from Studer et al., EPJ A (2020) 56:69, Tables 2 and 3.
Values in MHz. Each transition lists shift, lower A, upper A, upper B.
Lower B is shared. Only 147Pm has freely adjusted upper B constants.
"""
from fractions import Fraction as Q
from itertools import product, combinations

# mass, twice nuclear spin, ground B, (452), (468)
DATA = [
    (147, 7, -407, (0, 620.3, 500.0, -119), (0, 619.4, 438.2, -48)),
    (146, 6, 8, (226, 429.8, 347.1, 2), (-164, 429.7, 302.6, 1)),
    (145, 5, -135, (344, 1255.7, 1011.7, -40), (-216, 1254.8, 886.8, -16)),
    (144, 10, 131, (594, 329.0, 265.2, 39), (-384, 322.0, 227.6, 15)),
    (143, 5, -47, (737, 1368.9, 1104.0, -14), (-495, 1363.9, 964.8, -6)),
]

def basis(i2,j2):
    i,j = Q(i2,2),Q(j2,2)
    p,q = i*(i+1),j*(j+1)
    out={}
    for f2 in range(abs(i2-j2),i2+j2+1,2):
        f=Q(f2,2)
        k=f*(f+1)-p-q
        out[f]=(k/2,(3*k*(k+1)/4-p*q)/(2*i*(2*i-1)*j*(2*j-1)))
    return out

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def positions(row,s,ratio=None):
    mass,i2,b,*scans=row
    delta,al,au,bu=map(lambda x:Q(str(x)),scans[s])
    if ratio is not None:
        au=al/Q(str(ratio))
    l,u=basis(i2,5),basis(i2,5+2*s)
    for f,g in product(l,u):
        if abs(f-g)<=1 and f+g>=1:
            yield f,g,delta+dot(u[g],(au,bu))-dot(l[f],(al,b))
