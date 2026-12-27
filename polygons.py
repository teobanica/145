"""Exact projection of the competing 144Pm assignments at 24.5 MHz.

All row supports are given in the paper. Each support with 8 letters
selects a square system for the primal parameters. A transposed solve
proves each supporting inequality. No floating point oracle is used.
"""
from collections import Counter
from isotopes import Q, dot, basis
from law144 import enumerate_ranks, X, Y, UNIT

LIMIT = Q(49,2)
alphabet = dict(zip("ABCDEFGHIJKLMNOPQRS",
                     (2,5,14,18,21,24,27,33,35,38,41,47,53,56,57,59,62,65,67)))
cycles = {
    1: """CFGILPQR CFGILNPR CFGILMNR CFIJLMNR CFJLMNRS CEFJLNRS ACEFJLNS
          ACEJLNPS ACEJNPRS ACEFJNPR ACEFJPQR ACEFHJPQ ACEFHJQR ACDEHJQR
          ACDHJLQR ACDHIJLR ABCDHILR BCDEHILR BCEFHILR BCFGHILR CFGHILQR""",
    2: """CFGHILQR CFGILPQR CFGILNPR CFGILMNR CFIKLMNR ACFKLMNR
          ACFKLNPR ACFGKNPR ACFGKPQR ACFGHKQR ACEFHKQR ACEFHIKR
          ACDEHIKR ACDHIKLR ABCDHILR BCDEHILR BCEFHILR BCFGHILR"""}


def solve(A,y):
    # A has full column rank, with redundant equations allowed.
    rows=[list(map(Q,r))+[Q(t)] for r,t in zip(A,y)]
    n=len(rows[0])-1
    for j in range(n):
        k=next(i for i in range(j,len(rows)) if rows[i][j])
        rows[k],rows[j]=rows[j],rows[k]
        r=rows[j]=[x/rows[j][j] for x in rows[j]]
        for k,b in enumerate(rows):
            if k!=j and b[j]:
                rows[k]=[u-b[j]*v for u,v in zip(b,r)]
    assert all(not any(r) for r in rows[n:])
    return [r[-1] for r in rows[:n]]


def data(ranks):
    mat,vals=[],[]
    l=basis(10,5)
    u=[l,basis(10,7)]
    for s,i,j in sorted(ranks):
        a,b=l[Q(3,2)+i]
        x,y=u[s][Q(3,2)+j]
        mat.append([1-s,s,-a,-b,(1-s)*x,(1-s)*y,s*x,s*y])
        vals.append(Q((X,Y)[s][ranks[s,i,j]-1],UNIT))
    return mat+[[-x for x in r] for r in mat], vals+[-x for x in vals]


def primal(A,b,support):
    idx=[alphabet[c] for c in support]
    w=solve([A[i] for i in idx],[b[i] for i in idx])
    assert all(dot(row,w)<=v for row,v in zip(A,b))
    return w


def dual(A,b,support,obj):
    idx=[alphabet[c] for c in support]
    w=solve(list(zip(*(A[i] for i in idx))),obj)
    assert min(w)>=0 and max(w)>0
    return dot(w,[b[i] for i in idx])


def increasing(v):
    for j,a,b in [(5,v[2],v[3]),(5,v[4],v[5]),(7,v[6],v[7])]:
        z=[a*t+b*q for t,q in basis(10,j).values()]
        assert all(m<n for m,n in zip(z,z[1:]))


def certified(ranks):
    p,q=ranks[0,2,3],ranks[1,3,3]
    A,b=data(ranks)
    if q==9:
        key={1:"BCEIJLO",2:"ABCEILO"}[p]
        # Maximize -error subject to signed constraints.
        val=-dual([r+[-1] for r in A],b,key,[0]*8+[-1])
        print('Excluded p, q and lower bound',p,q,val)
        assert val>LIMIT
        return None
    assert q==10
    c=[v+LIMIT for v in b]
    Bmin=-dual(A,c,{1:"ACEJLP",2:"ACEKLP"}[p],[0,0,0,-1,0,0,0,0])
    assert Bmin>100
    # Impose only the ratio at 468 nm, eliminating the last variable.
    t=Q(48,407)
    M=[r[:3]+[r[3]+t*r[7]]+r[4:7]+[-1] for r in A]
    key={1:"ACEFHJLR",2:"ACFGHKLR"}[p]
    v=primal(M,b,key)
    assert v[-1]==-dual(M,b,key,[0]*7+[-1])<LIMIT
    increasing(v[:7]+[v[3]*t])
    print('p, B lower bound, 468-only optimum and parameters',p,Bmin,v[-1],float(v[-1]),v[:-1])
    keys=cycles[p].split()
    points=[]
    for key in keys:
        v=primal(A,c,key)
        increasing(v)
        points.append((v[5]/v[3],v[7]/v[3]))
    assert len(set(points))==len(keys)
    for k,(x,y) in enumerate(points):
        X1,Y1=points[(k+1)%len(points)]
        a,d=Y1-y,x-X1
        h=a*x+d*y
        assert all(a*u+d*v<h for u,v in points if (u,v) not in [(x,y),(X1,Y1)])
        # a*BX + d*BY - h*Bl <= 0, strictly so under strict residual bounds.
        assert dual(A,c,keys[k],[0,0,0,-h,0,a,0,d])==0
    print('Polygon',p,'vertices',len(points))
    for k in (0,1):
        col=[v[k] for v in points]
        print('Range',k,min(col),max(col),float(min(col)),float(max(col)))
    print('Coordinates', ' '.join('(%0.8f,%0.8f)'%(x,y) for x,y in points))
    return points


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    count=Counter()
    for assignment in enumerate_ranks(count):
        certified(assignment)
    assert count['strip']==4

