"""Exact minimum error of sharing a single increasing lower ladder.
Upper energies are free. The labeled upper bound is analytic.
"""
from collections import Counter
from math import lcm
from isotopes import DATA, Q, positions
from joint import combine, hull, walks


def verify_144(x,y):
    # All numbers here in units of 1/8400 MHz.
    f = [0,9478462,21352954,36376662,54089980,75179860]
    blocks = [
        [(6,10),(3,7,12),(1,8,14),(2,9,15),(4,11,16),(5,13)],
        [(9,),(5,11),(1,7,13),(2,10,15),(3,12,17),(4,14,18),(6,16),(8,)]]
    assert all(a<b for a,b in zip(f,f[1:]))
    for s,data in enumerate((x,y)):
        assert sorted(k for t in blocks[s] for k in t)==list(range(1,len(data)+1))
        upper = []
        for j,t in enumerate(blocks[s],1-s):
            rows=[i for i in range(1,7) if abs(i-j)<=1]
            assert len(t)==len(rows)
            v=[4*data[k-1]+f[i-1] for i,k in zip(rows,t)]
            upper.append(min(v)+172725)
            assert all(abs(z-upper[-1])<=172725 for z in v)
        assert all(a<b for a,b in zip(upper,upper[1:]))


def repair(row):
    mass,i2,b,x,y=row
    fmax=Q(i2+5,2)
    diff=abs(Q(str(x[1]))-Q(str(y[1])))
    labeled=diff*(2*fmax-1)/4
    r=labeled if mass!=144 else Q(329,16)
    X,Y=[sorted([v for f,g,v in positions(row,s)],reverse=True) for s in (0,1)]
    U=lcm(*(z.denominator for z in X+Y+[4*r]))
    X,Y=[[int(z*U) for z in L] for L in (X,Y)]
    W=int(4*r*U)-1
    counts=Counter()
    if mass==144:
        assert U==2100 and W==172724
        for match in walks(X,Y,6,W,counts):
            raise AssertionError('unexpected completion')
        assert counts=={1:1152,2:12654,3:21955,4:3802}
        verify_144(X,Y)
    else:
        triples=list(combine(X,Y,3,W))
        def dfs(mask,prev,k):
            counts[k]+=1
            if k==4:
                raise AssertionError('unexpected path')
            for m,(v,w,z) in triples:
                if mask&m:
                    continue
                h=hull(prev,v) if prev else v
                if h[1]-h[0]<=W:
                    dfs(m|mask,w,k+1)
        dfs(0,None,0)
    print(mass,len(X),len(Y),'labeled',labeled,'free',r,'units',U,
          'cutoff',W,'prefixes',[counts[k] for k in range(1,5)],flush=True)


if __name__=='__main__':
    for row in reversed(DATA):
        repair(row)

