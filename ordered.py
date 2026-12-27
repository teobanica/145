"""Sharp joint radii for two classes of upper ladders.
Class 1: strictly increasing, arbitrary shape.
Class 2: two-constant Hamiltonian, no monotonicity assumption.

Run with Python 3.9+ next to model.py, with assertions enabled.
All comparisons in the enumeration are in integer units of 1/980 MHz.
Boundary witnesses use multiples of this grid to avoid floating point.
"""
from collections import Counter
from itertools import combinations

from model import ground, lines, scaled, span

X, Y = lines(0), lines(1)
E = [scaled(ground[f]-ground[1]) for f in ground]
R = 190305
H = 18879309


def columns(data, size):
    """First and last rows of a column, successive differences, used ranks."""
    for q in combinations(range(len(data)), size):
        gaps = [data[i]-data[j] for i, j in zip(q, q[1:])]
        if size == 3:
            gaps.append(sum(gaps))
        mask = sum(1 << i for i in q)
        yield q[:2], q[-2:], gaps, mask


def paired(size, W):
    """Possible choices for a column of both spectra, before row tests."""
    right = list(columns(Y, size))
    for a,b,x,m in columns(X, size):
        for c,d,y,n in right:
            if abs(x[0]-y[0]) > W:
                continue
            if size == 3 and (abs(x[1]-y[1]) > W or abs(x[2]-y[2]) > W):
                continue
            bounds = [(min(i,j), max(i,j)) for i,j in zip(x,y)]
            yield a+c, b+d, bounds, m | (n << 16)


def hull(r, s):
    return min(r[0],s[0]), max(r[1],s[1])


def indices(bits):
    """Iterate the indices in a set encoded as an integer bit mask."""
    while bits:
        bit = bits & -bits
        yield bit.bit_length()-1
        bits ^= bit


def disjoint(left, right):
    """For each left column, record the right columns not sharing a rank."""
    contain = [0]*34
    for j,col in enumerate(right):
        for r in indices(col[3]):
            contain[r] |= 1<<j
    universe = (1<<len(right))-1
    for col in left:
        conflict = 0
        for r in indices(col[3]):
            conflict |= contain[r]
        yield universe ^ conflict


def links(left, right, W, ordered):
    """For consecutive columns test the range at the shared gap.
    For ordered ladders also compare ranks in both shared rows.
    """
    for _,last,bounds,_ in left:
        p,q,r,s = last
        lo,hi = bounds[1 if len(bounds)==3 else 0]
        mask = 0
        for j,(first,_,new,_) in enumerate(right):
            l,h = new[0]
            if hi-l>W or h-lo>W:
                continue
            if ordered and (p<=first[0] or q<=first[1]
                            or r<=first[2] or s<=first[3]):
                continue
            mask |= 1<<j
        yield mask


def assignments(counts, physical, W=None):
    """Enumerate assignments in the two competing classes."""
    if W is None:
        W = H//82 if physical else R-1
    tri = list(paired(3,W))
    dbl = list(paired(2,W))
    successors = list(links(tri,tri,W,not physical))
    tails = list(links(tri,dbl,W,not physical))
    starts = [0]*len(tri)
    for k,bits in enumerate(links(dbl,tri,W,not physical)):
        for i in indices(bits):
            starts[i] |= 1<<k
    tt = list(disjoint(tri,tri))
    td = list(disjoint(tri,dbl))
    dd = list(disjoint(dbl,dbl))

    def grow(path, free, ends):
        # free and ends are precisely all triples and doubles avoiding
        # the ranks already used in path.
        first,last = path[0],path[-1]
        counts[len(path)] += 1
        if len(path)<4:
            for j in indices(successors[last] & free):
                yield from grow(path+[j], free & tt[j], ends & td[j])
            return
        left = starts[first] & ends
        right = tails[last] & ends
        if not (left and right):
            return
        for k in indices(left):
            for l in indices(right & dd[k]):
                core = [dbl[k]] + [tri[v] for v in path] + [dbl[l]]
                resid = (1<<34)-1
                for item in core:
                    resid ^= item[3]
                small,big = [i-16 for i in indices(resid)]
                pair = [[(r[0][i],r[0][i+1]) if j in (0,5) else
                         (r[0][i],r[0][i+1],r[1][i+1])
                         for j,r in enumerate(core)] for i in (0,2)]
                bounds = [r[2] for r in core]
                gaps = [hull(a[1 if len(a)==3 else 0],b[0])
                        for a,b in zip(bounds,bounds[1:])]
                sums = [g[2] for g in bounds[1:-1]]
                if not physical:
                    # For existence of an ordered row assignment it suffices
                    # to give the larger remaining rank to the left singleton.
                    if big>pair[1][0][0] and small<pair[1][-1][1]:
                        counts['complete'] += 1
                        yield gaps,sums,None
                    continue
                # For unrestricted two-constant ladders try both placements.
                counts['complete'] += 2
                if not fits(0,pair[0]):
                    continue
                for r,t in ((big,small),(small,big)):
                    blocks = [pair[0],[(r,)]+pair[1]+[(t,)]]
                    if fits(1,blocks[1]):
                        counts['strip'] += 1
                        yield gaps,sums,blocks

    for j in range(len(tri)):
        yield from grow([j], tt[j], td[j])


def T(j):
    return j*(j+1)//2


def rows(j):
    return [i for i in range(1,7) if abs(i-j)<=1]


def cells(s, blocks):
    return {(i,j): r for j,t in enumerate(blocks,1-s)
            for i,r in zip(rows(j),t)}


def fits(s, blocks):
    """Eliminate a,b from the same-row strips, independently in each list."""
    x = (X,Y)[s]
    ranks = cells(s,blocks)
    strips = []
    lo, hi = None, None
    for i in range(1,7):
        for j,k in combinations([q for h,q in ranks if h==i],2):
            # For a+b*z the allowed interval is [L/d, U/d].
            d = (T(k)-T(j))*328
            z = T(k)+T(j)
            v = (x[ranks[i,k]]-x[ranks[i,j]])*328
            L, U = v-2*H, v+2*H
            for y,l,u,c in strips:
                # L/d - u/c <= b*(z-y) <= U/d - l/c
                p, q, m = L*c-u*d, U*c-l*d, (z-y)*d*c
                if m<0:
                    p,q,m = -q,-p,-m
                if m==0:
                    if p>0 or q<0:
                        return False
                    continue
                if lo is None or lo[0]*m < p*lo[1]:
                    lo = p,m
                if hi is None or hi[0]*m > q*hi[1]:
                    hi = q,m
                if lo[0]*hi[1] > hi[0]*lo[1]:
                    return False
            strips.append((z,L,U,d))
    return True


def exclude(blocks):
    # Seven signed line weights give zero identically for the model.
    selected = [(0,1,1,-54),(0,3,2,105),(0,3,3,-51),(0,4,3,-5),
                (0,4,5,5),(1,1,2,54),(1,3,2,-54)]
    rank = [cells(s,t) for s,t in enumerate(blocks)]
    assert [rank[s][i,j]+1 for s,i,j,w in selected] == [6,13,8,14,3,2,13]
    for i in range(1,7):
        assert sum(w for _,k,_,w in selected if k==i)==0
    for s in (0,1):
        for h in range(3):
            assert sum(w*T(j)**h for q,_,j,w in selected if q==s)==0
    assert sum(abs(w) for _,_,_,w in selected)==328
    assert sum(w*(X,Y)[s][rank[s][i,j]] for s,i,j,w in selected)==-H


def audit(physical):
    counts = Counter()
    for gaps,sums,blocks in assignments(counts, physical):
        graph = [{i} for i in range(6)]
        valid = True
        for step,intervals in [(1,gaps),(2,sums)]:
            for i,(lo,hi) in enumerate(intervals):
                j = i+step
                z = E[j]-E[i]
                if lo <= z:
                    graph[i].add(j)
                if z <= hi:
                    graph[j].add(i)
                if step == 1 and not lo <= z <= hi:
                    valid = False
        for i in range(6):
            reached = {i}
            for _ in range(3):
                reached = set.union(*(graph[v] for v in reached))
            if len(reached)<6:
                valid = False
        if valid:
            counts['pass'] += 1
        else:
            assert physical
            exclude(blocks)
            counts['excluded'] += 1
    print('Enumeration, unrestricted two-constant case',physical,dict(counts))
    if physical:
        assert counts == {1:4264,2:337479,3:4494005,4:4959512,
                          'complete':37638,'strip':480,'pass':472,'excluded':8}
    else:
        assert counts == {1:2819,2:62295,3:221418,4:60863,'complete':506,'pass':506}


def physical_witness():
    # Units of 1/(328*980) MHz.
    e = [0,425022400,1103620530,1930566258,2940953106,4050627120]
    params = [(1549857729,173545814,-371940),(1896144669,146025600,-118736)]
    blocks = [
        [(6,10),(4,7,13),(1,8,14),(2,9,15),(3,11,16),(5,12)],
        [(8,),(5,11),(2,7,13),(1,10,15),(3,12,17),(4,14,18),(6,16),(9,)]]
    gaps = [y-x for x,y in zip(e,e[1:])]
    assert gaps[0]>0 and all(i<j for i,j in zip(gaps,gaps[1:]))
    for s,x in enumerate((X,Y)):
        assert sorted(k for t in blocks[s] for k in t)==list(range(1,len(x)+1))
        c,a,b = params[s]
        upper = []
        for j,t in enumerate(blocks[s],1-s):
            upper.append(c+a*T(j)+b*T(j)**2)
            assert len(rows(j))==len(t)
            assert all(abs(upper[-1]-e[i-1]-328*x[r-1])<=H
                       for i,r in zip(rows(j),t))
        assert all(i<j for i,j in zip(upper,upper[1:]))
    err = gaps[1]-328*(E[2]-E[1])
    print('Two-constant witness second gap error',err,'radius in MHz',H/(328*980))
    assert err-2*H==1006304


def witness():
    e = [0,5086608,13378926,23475150,35793520,49292830]
    blocks = [
        [(6,10),(5,7,13),(1,8,14),(2,9,15),(3,11,16),(4,12)],
        [(9,),(5,11),(2,7,13),(1,10,15),(3,12,17),(4,14,18),(6,16),(8,)]]
    gaps = [y-x for x,y in zip(e,e[1:])]
    assert gaps[0]>0 and all(i<j for i,j in zip(gaps,gaps[1:]))
    for s,x in enumerate((X,Y)):
        assert sorted(k for t in blocks[s] for k in t)==list(range(1,len(x)+1))
        upper, widths = [], []
        for j,t in enumerate(blocks[s],1-s):
            rows = [i for i in range(6) if abs(i+1-j)<=1]
            assert len(rows)==len(t)
            v = [4*x[k-1]+e[i] for i,k in zip(rows,t)]
            widths.append(span(v))
            upper.append(min(v)+R)
            assert all(abs(z-upper[-1])<=R for z in v)
        assert all(i<j for i,j in zip(upper,upper[1:]))
        print('Ordered witness, upper levels and widths:',upper,widths)
    err = gaps[1]-4*(E[2]-E[1])
    print('Second gap error',err,'radius in MHz',R/3920)
    assert err==489474 and err>2*R


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    witness()
    physical_witness()
    audit(False)
    audit(True)
