"""Five independent exact profile witnesses for the 147Pm sample intervals.

Use Python 3.9+ with NumPy and model.py, voigt.py, profile_witnesses.txt.
All checks use integers. Each row gives the shifts of 20 levels (ground,
X, Y in ascending label order), then sigma_X, gamma_X, sigma_Y, gamma_Y,
then the 16 and 18 multipliers of the nominal weights in descending
nominal frequency order. All 58 entries are in units of 10^(-7).
"""
from pathlib import Path
import numpy as np
from model import raw
from voigt import WEIGHTS

S = 10**7
P = 10**9
D = 1960*S
ERROR = 700  # in 1/P for the final cubic interpolation of each kernel


def kernel(s, g):
    """Integer grid by the Poisson formula, with sigma and gamma in 1/S."""
    def gaussian(m):
        b = 10**40
        d = (2*s*s) << 50
        y = b-(m*m*S*S*b+d-1)//d
        for k in range(50):
            y = y*y//b
        return y*P//b
    u = np.array([gaussian(m) for m in range(-900,901)], dtype=np.int64)
    v = np.array([(113*g*S*P)//(355*(g*g+m*m*S*S))
                  for m in range(-901,13903)], dtype=np.int64)
    # The Cauchy lattice sum is < 2 and the Gaussian is bounded by 1.
    # All products are positive or zero, so every partial sum is < 2*P^2.
    return (np.convolve(v,u,mode='valid')//P).tolist()  # distances -1,...,13002


def interpolate(k, d):
    """Cubic interpolation at d/D from the surrounding 4 values."""
    h, r = divmod(abs(d),D)
    assert h <= 13000
    return (-r*(D-r)*(2*D-r)*k[h]
            + 3*(D+r)*(D-r)*(2*D-r)*k[h+1]
            + 3*(D+r)*r*(2*D-r)*k[h+2]
            - (D+r)*r*(D-r)*k[h+3])//(6*D**3)


def scan(z, s):
    sig, gam = z[20+2*s:22+2*s]
    assert (57,76)[s]*S <= sig <= (63,84)[s]*S
    assert (4,8)[s]*S <= gam <= (6,12)[s]*S
    k = kernel(sig,gam)
    out = [0]*1001
    total = 0
    for p,(x,f,g) in enumerate(raw(s)):
        h = z[g+(5,12)[s]] - z[f-1]
        assert abs(h)<=200*S and (x*D).denominator==1
        center = int(x*D)+1960*h
        mult = z[(24,40)[s]+p]
        low = 0 if (s,f,g)==(0,2,2) else 9*S//10
        assert low<=mult<=11*S//10
        w = mult*WEIGHTS[s][f-1][g-f+1]
        total += w
        for n,t in enumerate(range(-6500,3501,10)):
            out[n] += w*interpolate(k,t*D-center)
    return out, total


def verify():
    nominal = [0]*20+[a*S for a in (60,5,80,10)]+[S]*34
    base = [scan(nominal,s) for s in (0,1)]
    params = Path(__file__).with_name('profile_witnesses.txt').read_text().splitlines()
    assert len(params)==5
    for i, row in enumerate(params):
        z = list(map(int,row.split()))
        assert len(z)==58
        gap = z[i+1]-z[i]
        assert gap==(-365335169,317897297,-140692998,119220726,-85178889)[i]
        e = []
        for s in (0,1):
            a,c = base[s]
            b,d = scan(z,s)
            scale = (12600,336)[s]*P*S
            assert c==8*S*(12600,336)[s] and 10*d<=11*c
            err = max(abs(x-y) for x,y in zip(a,b)) + ERROR*(c+d)
            assert 50*err<scale
            e.append((10**6*err+scale-1)//scale)
        assert max(e)<=19970
        print('gap',i+1,'signed error in units of 1/10^7 MHz',gap,
              'ordinate bounds in millionths',e)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    verify()
