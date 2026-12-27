"""Restore both quadrupole ratios from the displayed 147Pm constants.
The inputs remain the published decimal fits for every isotope.
"""
from isotopes import DATA, Q, positions, basis
from law144 import enumerate_ranks, X, Y, UNIT
from collections import Counter

changes = {143:(-195,195), 144:(-298,300), 145:(-36,35),
           146:(-4,4), 147:(-37,37)}


def T(f):
    return f*(f+1)/2


def attain(row):
    mass,n,B,left,right = row
    m = Q(n+5,2)
    A = (Q(str(left[1]))+Q(str(right[1])))/2
    ground = [A*t+B*q for t,q in basis(n,5).values()]
    assert all(x<y for x,y in zip(ground,ground[1:]))
    for s,scan in enumerate((left,right)):
        b = B*Q((119,48)[s],407)
        delta = A-Q(str(scan[1]))
        alpha = Q(changes[mass][s],100)
        upper = basis(n,5+2*s)
        ladder = [(Q(str(scan[2]))+alpha)*t+b*q for t,q in upper.values()]
        assert all(x<y for x,y in zip(ladder,ladder[1:]))
        errors = [alpha*(T(g)-T(m-1))+(b-scan[3])*(upper[g][1]-upper[m-1][1])+
                  delta*(T(m)-m+Q(1,2)-T(f)) for f,g,v in positions(row,s)]
        assert max(errors)==-min(errors)==abs(delta)*(m-Q(1,2))
        print('mass, list, upper A shift, attained',mass,s,alpha,max(errors))


def lower(ranks):
    ground = basis(10,5)
    upper = [ground,basis(10,7)]
    cells = [(0,1,2),(0,5,6),(0,6,5),(1,3,4),(1,4,5),(1,5,4),(1,6,5)]
    assert [ranks[t] for t in cells]==[3,5,16,3,4,17,18]
    # The identities are affine in t. Checking two values is sufficient.
    for t in (Q(0),Q(1,3)):
        a,b=(33*t-22)/13,-Q(22,13)-198*t/91
        weights=[Q(1),Q(11,5),-Q(16,5),a,b,-a,-b]
        actual = sum(w*Q((X,Y)[s][ranks[s,i,j]-1],UNIT)
                     for w,(s,i,j) in zip(weights,cells))
        rows=[]
        for s,i,j in cells:
            l,r=ground[i+Q(3,2)]
            u,v=upper[s][j+Q(3,2)]
            rows.append((1-s,s,-l,-r,(1-s)*u,(1-s)*v,s*u,s*v))
        result=[sum(w*z for w,z in zip(weights,col)) for col in zip(*rows)]
        assert result==[0,0,0,-33*t/25,0,Q(33,25),0,0]
        assert actual==Q(37523,100)-4323*t/25
        norm=sum(map(abs,weights))
        assert norm==Q(856,65)-66*t/91
        assert actual>Q(49,2)*norm
        print('t, weighted input, norm, quotient',t,actual,norm,actual/norm)


if __name__=='__main__':
    for row in DATA:
        attain(row)
    count=Counter()
    for ranks in enumerate_ranks(count):
        lower(ranks)
    assert count['strip']==4

