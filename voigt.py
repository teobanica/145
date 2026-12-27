"""Directed integer enclosures for a local intensity experiment on 147Pm.
Requires NumPy and model.py. All certificate operations use integers.
The profile is the convolution of a unit-height Gaussian with a unit-area
Cauchy kernel. Widths are sigma and Lorentzian HWHM in MHz.
The angular weights are the scaled entries from Section 6. Positions
retain their nominal F,G assignment. Their prior radius is explicit.
The inputs model an ideal synthetic scan. No experimental counts enter.
"""
from functools import lru_cache

import numpy as np
from model import raw

P = 10**8               # kernel fixed point
Q = 1960                # centers in units per MHz
MAX = 13000
ERR = 300               # total kernel error in 1/P at integer distances
WEIGHTS = [[(0,2250,4050),(4050,50,6400),(6400,875,7425),
            (7425,4563,6912),(6912,11638,4550),(4550,22750,0)],
           [(42,81,45),(45,125,110),(40,154,198),
            (30,162,312),(18,143,455),(7,91,630)]]


def gaussian(m, sigma):
    # Lower estimate of P exp(-m^2/(2 sigma^2)).
    b, k = 10**40, 50
    divisor = (2*sigma*sigma) << k
    s = b - (m*m*b + divisor-1)//divisor
    for _ in range(k):
        s = s*s//b
    return s*P//b


@lru_cache(None)
def kernel(sigma, gamma):
    assert 57 <= sigma <= 84 and 4 <= gamma <= 12
    # Truncate the unit trapezoidal sum at |m|=900. Use pi < 355/113.
    # After scaling, ERR includes the Poisson alias bound, truncation,
    # approximation of both factors and the final integer quotient.
    g = np.array([gaussian(m,sigma) for m in range(-900,901)], dtype=np.int64)
    v = np.arange(-900,MAX+901,dtype=np.int64)
    l = (113*gamma*P)//(355*(gamma**2+v*v))
    # Sums of terms >= 0, at most 1801 * P * (P/12) < 2^63.
    return np.convolve(l,g,mode='valid')//P


def envelope(sigma, gamma):
    a,b = sigma*19//20, sigma*21//20
    c,d = gamma*4//5, gamma*6//5
    # The kernel increases in sigma. Linear interpolation in gamma
    # adds a maximum second-order error (d-c)^2 / (8*a^2).
    er = ERR + ((d-c)**2 * P + 8*a*a-1)//(8*a*a)
    lo = np.minimum(kernel(a,c),kernel(a,d)) - er
    hi = np.maximum(kernel(b,c),kernel(b,d)) + er
    # Outward monotone envelopes.
    lo = np.minimum.accumulate(np.maximum(0,lo))
    hi = np.maximum.accumulate(hi[::-1])[::-1]
    return lo,hi


def samples(s):
    sig,gam = [(60,5),(80,10)][s]
    data = raw(s)
    t = np.arange(-6500,3501,10,dtype=np.int64)*Q
    assert all((x*Q).denominator == 1 for x,f,z in data)
    x = np.array([int(x*Q) for x,f,z in data],dtype=np.int64)
    weights = np.array([WEIGHTS[s][f-1][z-f+1] for v,f,z in data],dtype=np.int64)
    den = (12600,336)[s]
    assert weights.sum() == 8*den
    k = kernel(sig,gam)
    # Bound exact synthetic samples by interpolating between adjacent
    # integer distances. Use the same second-derivative estimate.
    h,r = divmod(abs(t[None,:]-x[:,None]),Q)
    val = ((Q-r)*k[h]+r*k[h+1])//Q
    err = ERR + 1 + (P+8*sig*sig-1)//(8*sig*sig)
    lower = weights @ (val-err)
    upper = weights @ (val+err)
    # Row and column nodes for the two spectra, sharing the six ground levels.
    i = np.array([f-1 for v,f,z in data])
    j = np.array([z+(5 if s==0 else 12) for v,f,z in data])
    return t,x,weights,den,lower,upper,i,j,envelope(sig,gam)


def refine(R, args, noise, missing, percent):
    t,x,w,den,lower,upper,i,j,(lo,hi) = args
    # Intensities in units 1/(100*den*P). Noise in 1/1000.
    measlo = 100*(lower-den*noise*(P//1000))
    meashi = 100*(upper+den*noise*(P//1000))
    cmin = (100-percent)*w
    cmax = (100+percent)*w
    if missing and den==12600:
        cmin[w==50] = 0
    a = (x-R[j,i])[:,None]
    b = (x+R[i,j])[:,None]
    lef,rig = a-t,t-b
    near = np.maximum(0,np.maximum(lef,rig))//Q
    far = (np.maximum(-lef,-rig)+Q-1)//Q
    assert far.max() <= MAX
    m = cmin[:,None]*lo[far]
    M = cmax[:,None]*hi[near]
    # Intersect admissible contributions with the residual after
    # subtracting all other components at their extremal values.
    L = measlo-M.sum(axis=0)+M
    H = meashi-m.sum(axis=0)+m
    for p in range(len(x)):
        # L <= amplitude*V forces |distance| < one plus last admissible
        # integer distance. H supplies a complementary inner exclusion.
        outer = np.searchsorted(-hi*cmax[p],-L[p],side='right')*Q
        inner = np.maximum(0,np.searchsorted(-lo*cmin[p],-H[p])-1)*Q
        left = max(a[p,0],(t-outer).max())
        right = min(b[p,0],(t+outer).min())
        end_low,end_high = t-inner,t+inner
        Lcut = end_high[(end_low < left)&(left < end_high)]
        Hcut = end_low[(end_low < right)&(right < end_high)]
        if len(Lcut):
            left = max(left,Lcut.max())
        if len(Hcut):
            right = min(right,Hcut.min())
        assert left <= x[p] <= right
        R[i[p],j[p]] = right-x[p]
        R[j[p],i[p]] = x[p]-left


def close(R):
    for k in range(len(R)):
        np.minimum(R,R[:,k,None]+R[k,None,:],out=R)


def test(W, radius=100, noise=20, missing=True, percent=10):
    R = np.full((20,20),10**9,dtype=np.int64)
    np.fill_diagonal(R,0)
    for _,_,_,_,_,_,i,j,_ in W:
        R[i,j] = R[j,i] = radius*Q
    close(R)
    # A matrix entry R[i,j] bounds shift(j)-shift(i) from above.
    for count in range(10):
        old = R.copy()
        for args in W:
            refine(R,args,noise,missing,percent)
        close(R)
        if np.array_equal(old,R):break
    if (radius,noise,missing,percent)==(200,20,True,10):
        # Four individual bounds needed for a dipole/quadrupole corollary.
        spans = (R[2,0],R[2,4],R[5,4],R[4,5])
        assert spans == (1753*70,5517*14,983*56,977*56)
        print('R(3,1), R(3,5), R(6,5), R(5,6) in 1/1960 MHz:', *spans)
    e = np.arange(5)
    errors = np.array([R[e,e+1],R[e+1,e]])
    print('radius, noise/1000, missing, %',radius,noise,missing,percent)
    print('Upper and negative lower endpoints in units of 1/1960 MHz',errors)
    print((errors.max(axis=0)+Q-1)//Q)
    return errors


def check_widths():
    # V(D)/V(0) crosses half-height between D and D+1 MHz.
    for sig,gam in [(60,5),(80,10)]:
        k = kernel(sig,gam)
        d = int(np.count_nonzero(2*k>=k[0]))-1
        assert 2*(k[d]-ERR)>k[0]+ERR
        assert 2*(k[d+1]+ERR)<k[0]-ERR
        print('Nominal FWHM strictly between',2*d,'and',2*d+2,'MHz')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    W = [samples(s) for s in (0,1)]
    check_widths()
    cases = [
        # Per-line radius, ordinate allowance/1000, weakest free, weight tolerance in %.
        ((100,20,False,10),[90,79,46,42,29]),
        ((100,20,True,10),[90,79,46,42,29]),
        ((100,20,True,50),[134,145,91,92,58]),
        ((200,20,False,10),[90,79,46,42,29]),
        ((200,20,True,10),[90,79,46,42,29]),
        ((200,10,True,10),[79,69,40,36,25]),
        ((200,50,True,10),[123,111,71,65,42]),
        ((200,20,True,25),[107,104,70,64,42]),
        ((200,20,True,50),[134,219,91,107,58]),
        ((500,20,True,10),[90,82,47,42,29]),
        ((1000,20,True,10),[91,116,61,48,29]),
        ((2000,20,True,10),[92,144,62,49,30]),
    ]
    for args,expected in cases:
        errors = test(W,*args)
        assert np.array_equal((errors.max(axis=0)+Q-1)//Q,expected)
