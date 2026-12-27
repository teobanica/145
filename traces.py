"""Produce the TikZ coordinates of the synthetic 147Pm example.

The plot is compressed by keeping a data point whenever a straight
segment would miss the signal by more than 0.001 or the residual by
more than 0.00006. The certification in inside.py uses every sample.
"""
from inside import scan, P, S
from pathlib import Path


def select(y, tol):
    def split(a,b):
        if b<=a+1:
            return [a]
        d=(y[b]-y[a])/(b-a)
        e,k=max((abs(y[i]-y[a]-d*(i-a)),i) for i in range(a+1,b))
        if e<=tol:
            return [a]
        return split(a,k)+split(k,b)
    return split(0,len(y)-1)+[len(y)-1]


def points(y,scale,tol):
    return ' '.join('(%0.2f,%0.4f)'%(i/100,scale*y[i]) for i in select(y,tol))


def curves():
    nominal = [0]*20+[a*S for a in (60,5,80,10)]+[S]*34
    v=Path(__file__).with_name('profile_witnesses.txt').read_text().splitlines()[0]
    for s in (0,1):
        a,_ = scan(nominal,s)
        b,_ = scan(list(map(int,v.split())),s)
        unit=(12600,336)[s]*P*S
        u=[x/unit for x in a]
        w=[(y-x)/unit for x,y in zip(a,b)]
        assert max(u)<2 and max(map(abs,w))<.020
        yield points(u,1,0.001),points(w,50,.00006)


if __name__=='__main__':
    for s,(profile,residual) in enumerate(curves()):
        print((452,468)[s],'nm, nominal signal and 50 times residual')
        print(profile)
        print(residual)

