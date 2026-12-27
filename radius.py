"""Sharp nominal-radius certificate. Requires only Python 3.9+.

An edge i->j is accepted if some nominal difference for this span is
no greater than the true span. A reverse edge uses a bound from above.
The edge weights for the resulting error bounds are all 2 epsilon.
"""
from joint import walks
from collections import Counter
from model import U, ground, scaled, lines, span

R = 38079  # radius in units of 1/980 MHz
D = tuple(scaled(ground[i+1]-ground[i]) for i in range(1,6))
S = tuple(i+j for i,j in zip(D,D[1:]))
edges = [(i,i+l) for l in (1,2) for i in range(6-l)]

def audit():
    # Nominal observations have integer differences, so diam < 4R is exact.
    counts = Counter()
    for gaps,sums in walks(lines(0),lines(1),6,4*R-1,counts):
        dist = [[0 if i==j else 9 for j in range(6)] for i in range(6)]
        for (i,j),(lo,hi),z in zip(edges,gaps+sums,D+S):
            if lo <= z: dist[i][j] = 1
            if z <= hi: dist[j][i] = 1
        assert all(lo<=z<=hi for (lo,hi),z in zip(gaps,D))
        for k in range(6):
            for i in range(6):
                for j in range(6):
                    dist[i][j] = min(dist[i][j],dist[i][k]+dist[k][j])
        diam = max(map(max,dist))
        assert diam <= 3
        counts['diam',diam] += 1
    print('Prefix counts, full assignments, diameter:',dict(counts))
    assert counts == {1:1838,2:33902,3:99265,4:26752,'full':232,('diam',3):232}

def witness():
    # Alternative lower levels and 1-based ranks within descending lists.
    f = [0,1322697,4282995,7710870,7799037,9767835]
    blocks = [
        [(5,7),(6,9,15),(4,11,16),(3,12,13),(1,2,8),(10,14)],
        [(3,),(5,11),(9,12,17),(4,14,18),(6,15,16),(1,2,10),(7,13),(8,)]]
    assert all(x<y for x,y in zip(f,f[1:]))
    for s,groups in enumerate(blocks):
        x = lines(s)
        assert sorted(k for t in groups for k in t)==list(range(1,len(x)+1))
        widths=[]
        for j,t in enumerate(groups,1-s):
            rows=[i for i in range(6) if abs(i+1-j)<=1]
            assert len(rows)==len(t)
            v=[x[k-1]+f[i] for k,i in zip(t,rows)]
            widths.append(span(v))
            # Twice the selected upper energy, so half-units remain exact.
            u2=max(v)+min(v)
            assert all(abs(u2-2*f[i]-2*x[k-1])<=2*R for k,i in zip(t,rows))
        print('Witness widths',s,widths)
        assert max(widths)==2*R
    h=[v-scaled(e-ground[1]) for v,e in zip(f,ground.values())]
    assert abs(f[4]-f[3]-D[3])>2*R and span(h)>6*R
    print('Error oscillation',span(h),'radius (MHz)',R/U)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    witness()
    audit()
