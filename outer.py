"""Refinement by common line amplitudes and common widths for 147Pm.
Use Python 3.9+ with numpy, model.py and voigt.py, and assertions enabled.
All comparisons use integers. No sampling of the unknown parameters.
"""
import numpy as np
from voigt import ERR, MAX, P, Q, close, kernel, refine, samples


def narrow(args, a, c):
    """Width box [a,a+1] by [c,c+1], with integer endpoints."""
    er = ERR + (P + 8*a*a - 1)//(8*a*a)
    lo = np.minimum(kernel(a,c),kernel(a,c+1)) - er
    hi = np.maximum(kernel(a+1,c),kernel(a+1,c+1)) + er
    lo = np.minimum.accumulate(np.maximum(0,lo))
    hi = np.maximum.accumulate(hi[::-1])[::-1]
    return args[:-1]+((lo,hi),)


def tighten(R,args,cmin,cmax):
    """One simultaneous update of all lines of a fixed width box."""
    t,x,w,den,lower,upper,i,j,(lo,hi) = args
    measlo = 100*(lower-den*20*(P//1000))
    meashi = 100*(upper+den*20*(P//1000))
    a = (x-R[j,i])[:,None]
    b = (x+R[i,j])[:,None]
    lef,rig = a-t,t-b
    near = np.maximum(0,np.maximum(lef,rig))//Q
    far = (np.maximum(-lef,-rig)+Q-1)//Q
    assert far.max() <= MAX
    m = cmin[:,None]*lo[far]
    M = cmax[:,None]*hi[near]
    L = measlo-M.sum(axis=0)+M
    H = meashi-m.sum(axis=0)+m
    assert np.all(H>=m) and np.all(L<=M)
    for p in range(len(x)):
        l,r = a[p,0]//Q,b[p,0]//Q
        y = np.arange(l,r+1,dtype=np.int64)
        ind = (abs(t-x[p])<=300*Q)
        # Each candidate center in [y,y+1] has distance in [k,k+1].
        d = (t[ind]//Q)[None,:]-y[:,None]
        k = np.maximum(d-1,-d)
        A,B = lo[k+1],hi[k]
        assert A.min()>0 and B.min()>0
        C = np.maximum(cmin[p],np.max(L[p,ind]//B,axis=1))
        D = np.minimum(cmax[p],np.min((H[p,ind]+A-1)//A,axis=1))
        keep = C<=D
        assert keep.any()
        yl,yr = y[keep][[0,-1]]
        R[i[p],j[p]] = min(R[i[p],j[p]],(yr+1)*Q-x[p])
        R[j[p],i[p]] = min(R[j[p],i[p]],x[p]-yl*Q)
        cmin[p],cmax[p] = C[keep].min(), D[keep].max()


def run():
    # Initial directed matrix from the original 10 updates.
    R = np.full((20,20),10**9,dtype=np.int64)
    np.fill_diagonal(R,0)
    W = [samples(s) for s in (0,1)]
    for _,_,_,_,_,_,i,j,_ in W:
        R[i,j] = R[j,i] = 200*Q
    close(R)
    for _ in range(10):
        for args in W:
            refine(R,args,20,True,10)
        close(R)
    groups = []
    for args,(a,b,c,d) in zip(W,[(57,63,4,6),(76,84,8,12)]):
        w = args[2]
        cmin = 90*w
        if a==57:
            cmin[w==50] = 0
        cmax = 110*w
        groups.append([(R.copy(),narrow(args,e,g),cmin.copy(),cmax.copy())
                       for e in range(a,b) for g in range(c,d)])
    for step in range(5):
        for group in groups:
            for B,args,c0,c1 in group:
                np.minimum(B,R,out=B)
                close(B)
                assert np.all(B.diagonal()==0)
                tighten(B,args,c0,c1)
                close(B)
                assert np.all(B.diagonal()==0)
            # Width boxes cover all models, so the max of their matrices
            # is a valid unconditional matrix before feeding the other list.
            np.minimum(R,np.max([b[0] for b in group],axis=0),out=R)
            close(R)
        e = np.arange(5)
        print('step',step+1,'upper and negative lower bounds, units 1/1960 MHz')
        print(np.array([R[e,e+1],R[e+1,e]]))
    return R


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    R = run()
    print(R[:6,:6])
    e = np.arange(5)
    assert R[e,e+1].tolist()==[68432,104818,41888,35350,21392]
    assert R[e+1,e].tolist()==[109928,89222,44352,31290,23688]
    assert (R[4,2],R[2,4],R[2,5],R[2,0])==(75642,55678,75110,83510)
