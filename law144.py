"""Sharp distances of the 144Pm fitted lists to two-constant competitors.

This script checks explicit integer identities. No optimization package is
needed. Run next to isotopes.py and joint.py with assertions enabled.
"""
from collections import Counter
from itertools import combinations

from isotopes import DATA, Q, positions
from joint import combine, good, hull

ROW = next(row for row in DATA if row[0] == 144)
UNIT = 2100
LIMIT = 51450                 # 24.5 MHz in 1/2100 MHz
WIDTH = 4*LIMIT - 1           # strict inequality on the integer differences


def grid(v):
    assert (UNIT*v).denominator == 1
    return int(UNIT*v)


X, Y = [sorted((grid(v) for f,g,v in positions(ROW,s)), reverse=True)
        for s in (0,1)]


def z(j):
    # Eight times T(F)=F(F+1)/2 for F=j+3/2.
    return (2*j+3)*(2*j+5)


def fits(ranks,s):
    """Same-row strips for a+b*(z(j)+z(k)) at closed error 24.5."""
    strips = []
    x = (X,Y)[s]
    for i in range(1,7):
        for j,k in combinations(sorted(j for p,h,j in ranks if p==s and h==i),2):
            v = x[ranks[s,i,k]-1]-x[ranks[s,i,j]-1]
            d = z(k)-z(j)
            strips.append((z(k)+z(j),Q(v-2*LIMIT,d),Q(v+2*LIMIT,d)))
    lo, hi = [], []
    for (a,l,h),(b,r,t) in combinations(sorted(strips),2):
        if a==b:
            if l>t or r>h:
                return False
        else:
            lo.append((r-h)/(b-a))
            hi.append((t-l)/(b-a))
    return max(lo) <= min(hi)


def unpack(columns):
    """Each bit mask records both spectra at one upper column."""
    out = {}
    for j,m in enumerate(columns):
        for s,(offset,n) in enumerate(((0,len(X)),(len(X),len(Y)))):
            rows = [i for i in range(1,7) if abs(i-j)<=1 and (s or 1<=j<=6)]
            ranks = [r+1 for r in range(n) if m & (1<<(offset+r))]
            assert len(ranks)==len(rows)
            out.update({(s,i,j):r for i,r in zip(rows,ranks)})
    return out


def enumerate_ranks(count):
    triples = list(combine(X,Y,3,WIDTH))
    doubles = list(combine(X,Y,2,WIDTH))

    next_triples = {b: [(m,y) for m,(x,y,_) in triples if good(hull(b,x),WIDTH)]
                    for b in {y for m,(x,y,z) in triples}}
    next_doubles = {b: [m for m,(x,) in doubles if good(hull(b,x),WIDTH)]
                    for b in {v for m,(x,y,z) in triples for v in (x,y)}}

    def grow(path,used,start,end):
        count[len(path)] += 1
        if len(path)<4:
            for m,y in next_triples[end]:
                if not used&m:
                    yield from grow(path+[m],used|m,start,y)
            return
        for a in next_doubles[start]:
            if used&a:
                continue
            for b in next_doubles[end]:
                if (used|a)&b:
                    continue
                rest = [1<<i for i in range(34) if not ((used|a|b)&(1<<i))]
                assert len(rest)==2
                for c,d in (rest,rest[::-1]):
                    count['full'] += 1
                    ranks = unpack([c,a]+path+[b,d])
                    if fits(ranks,0) and fits(ranks,1):
                        count['strip'] += 1
                        yield ranks

    for m,(x,y,_) in triples:
        yield from grow([m],m,x,y)


# For each rank of X(2,3) give a linear combination of fitted frequencies.
# Each entry is (list,lower index,upper index,signed integer coefficient).
# Each pair of combinations covers both possibilities for Y(3,3).
FREE = {
  1: (Q(19863655,895856), [
      (0,2,1,16380), (0,2,3,-39865), (0,5,4,3510),
      (0,6,5,37037), (0,5,6,-17062), (1,3,2,-18018),
      (1,2,3,23485), (1,3,4,18018), (1,6,5,-37037), (1,5,6,13552)]),
  2: (Q(1287,56), [
      (0,2,1,91), (0,3,4,-550), (0,6,5,693), (0,5,6,-234),
      (1,2,1,-91), (1,3,4,550), (1,6,5,-693), (1,5,6,234)])}
LAW = {
  1: (Q(12883871,561608), [
      (0,2,1,10647), (0,2,3,-25025), (0,6,5,26026), (0,5,6,-11648),
      (1,3,4,18480), (1,5,4,-18480), (1,4,5,15048), (1,6,5,-15048)]),
  2: (Q(36036,1543), [
      (0,2,1,91), (0,3,4,-550), (0,6,5,693), (0,5,6,-234),
      (1,3,4,165), (1,5,4,-165), (1,4,5,594), (1,6,5,-594)])}


def lower_bound(w,ranks,quadratic):
    radius,coeff = w
    for s in (0,1):
        for k in range(3):
            assert sum(v*z(j)**k for p,i,j,v in coeff if p==s)==0
    if quadratic:
        for k in range(3):
            assert sum(v*z(i)**k for p,i,j,v in coeff)==0
    else:
        for h in range(1,7):
            assert sum(v for p,i,j,v in coeff if h==i)==0
    total = sum(v*(X,Y)[p][ranks[p,i,j]-1] for p,i,j,v in coeff)
    assert Q(abs(total),UNIT*sum(abs(v) for p,i,j,v in coeff)) == radius
    return radius


def poly(c,j):
    return c[0]+c[1]*z(j)+c[2]*z(j)**2


def witness(ranks,quadratic):
    # Integer parameters in units of 1/den MHz.
    if quadratic:
        den = 37740057600
        ground = [poly((0,1465564916242,232720593),i) for i in range(1,7)]
        upper = [(67055332493520,1199848407898,116141977),
                 (19927945073550,1097917125870,-24251025)]
    else:
        den = 120403046400
        ground = [101423051376355,233848313528307,406746104615139,
                  620078889739507,875196860804835,1176659908880115]
        upper = [(149913023741280,3836928000682,324775213),
                 (0,3507753210730,-109380275)]
    assert all(x<y for x,y in zip(ground,ground[1:]))
    for s in (0,1):
        assert all(poly(upper[s],j)<poly(upper[s],j+1) for j in range(1-s,6+s))
    return max(abs(Q(poly(upper[s],j)-ground[i-1],den)-Q((X,Y)[s][r-1],UNIT))
               for (s,i,j),r in ranks.items())


def midpoint():
    # The labeled optimum is attained within the two-constant class.
    def T(f):
        return f*(f+1)/2
    for row in DATA:
        m = Q(row[1]+5,2)
        for s in (0,1):
            worst = max(abs((1-1/m)*T(g)+m/2-T(f)) for f,g,v in positions(row,s))
            assert worst == m-Q(1,2)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    midpoint()
    count = Counter()
    seen = set()
    for ranks in enumerate_ranks(count):
        pair = ranks[0,2,3],ranks[1,3,3]
        seen.add(pair)
        for quadratic,bounds in ((False,FREE),(True,LAW)):
            lower = lower_bound(bounds[pair[0]],ranks,quadratic)
            assert lower>=bounds[1][0]
            print('ranks',pair,'ground quadratic',quadratic,'bound in MHz',lower)
            if pair==(1,10):
                assert witness(ranks,quadratic) == lower
    print(dict(count))
    assert seen == {(1,9),(1,10),(2,9),(2,10)}
    assert count == {1:1695,2:32950,3:108824,4:32885,'full':26,'strip':4}
