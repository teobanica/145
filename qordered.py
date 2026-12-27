"""Sharp quotient-only radius for increasing upper ladders.

Run beside model.py and ordered.py with assertions enabled.
All frequencies below are integers in units of 1/980 MHz.
"""
from collections import Counter

from ordered import E, X, Y, assignments, rows, span

LIMIT = 54719


def audit():
    counts = Counter()
    certified = 0
    for gaps, sums, _ in assignments(counts, physical=False, W=4*LIMIT-1):
        # An edge i -> j of cost c bounds h_j - h_i by c + 2 epsilon.
        # Start each vertex with a zero loop.
        outgoing = [[(i,0)] for i in range(6)]
        for step,intervals in [(1,gaps),(2,sums)]:
            for i,(lo,hi) in enumerate(intervals):
                j = i + step
                d = E[j] - E[i]
                outgoing[i].append((j,lo-d))
                outgoing[j].append((i,d-hi))

        # Shortest walks with at most three steps. Negative costs
        # are allowed because the number of steps is fixed.
        for start in range(6):
            dist = {start: 0}
            for _ in range(3):
                new = {}
                for i,u in dist.items():
                    for j,v in outgoing[i]:
                        z = u+v
                        if j not in new or z<new[j]:
                            new[j] = z
                dist = new
            assert len(dist)==6 and max(dist.values())<=0
        certified += 1
    assert counts=={1:3772,2:149804,3:920533,4:439102,'complete':3134}
    assert certified==3134
    print('Ordered quotient check, prefixes and completions',dict(counts))
    print('All ordered pairs have a path of at most 3 steps of cost <= 0 in',certified,'assignments')


def witness():
    # Endpoint assignment supplied by Claude.
    e = [0,868308,3315620,6394780,9778769,9868467]
    blocks = [
        [(7,9),(6,8,14),(1,10,15),(2,11,16),(3,12,13),(4,5)],
        [(10,),(7,11),(1,5,13),(3,12,17),(4,14,18),(6,15,16),(8,9),(2,)]]
    assert all(a<b for a,b in zip(e,e[1:]))
    for s,x in enumerate((X,Y)):
        assert sorted(k for t in blocks[s] for k in t)==list(range(1,len(x)+1))
        upper = []
        for j,t in enumerate(blocks[s],1-s):
            assert len(t)==len(rows(j))
            v = [x[k-1]+e[i-1] for i,k in zip(rows(j),t)]
            upper.append(min(v)+LIMIT)
            assert all(abs(z-upper[-1])<=LIMIT for z in v)
        assert all(a<b for a,b in zip(upper,upper[1:]))
        print('Upper ladder',s,upper)
    osc = span([a-b for a,b in zip(e,E)])
    assert osc==3350186 and osc>6*LIMIT
    print('Oscillation at the endpoint',osc,'versus',6*LIMIT)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    witness()
    audit()
