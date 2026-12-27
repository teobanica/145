"""Descriptive comparisons under an independent-error approximation.

Reported errors in Table 2, Studer et al. (2020). The summaries and
the printed ratio share data. Their difference is not a two-sample test.
"""
from math import hypot, sqrt
from isotopes import DATA

# Lower A at 452 and 468, upper A at 468, all in MHz.
err = {143:(2.5,2.9,2.3), 144:(1.2,5.6,4.6), 145:(1.1,1.5,1.3),
       146:(2.2,4.0,2.4), 147:(1.4,1.7,1.5)}


def summarize():
    weight=total=0
    for mass,_,_,x,y in reversed(DATA):
        s,t,u=err[mass]
        a,b,c=x[1],y[1],y[2]
        gap=abs(a-b)/hypot(s,t)
        r=b/c
        dr=hypot(t,r*u)/c
        weight+=1/dr**2
        total+=r/dr**2
        print(mass, 'scaled difference, 468 ratio, propagated error',gap,r,dr)
    mean=total/weight
    sigma=1/sqrt(weight)
    print('weighted ratio, scale, difference / combined scale',mean,sigma,
          (1.455-mean)/hypot(sigma,.010))


if __name__=='__main__':
    summarize()
