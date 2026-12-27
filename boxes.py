"""Sharp conversion from deterministic parameter intervals to bottleneck errors.
Nominal centers are from Section 6. The corners also attain the sorted bound.
"""
from itertools import combinations
from model import Q, levels, I, J, raw, span


def coeffs(s):
    j = (J, I)[s]
    return [(-levels(J,1,0)[f], -levels(J,0,1)[f],
             levels(j,1,0)[g], levels(j,0,1)[g]) for _,f,g in raw(s)]


def compute(s, separate):
    lower = [Q('0.7'), 18]
    drift = Q(0)
    if separate:
        lower[0] = (Q('1.4'), Q('1.7'))[s]
        drift = (Q('0.4'), -Q('0.5'))[s]
    radii = lower + [[Q('1.4'),15],[Q('1.5'),13]][s]
    c = coeffs(s)
    val = max((abs((a[0]-b[0])*drift) +
               sum(abs(x-y)*r for x,y,r in zip(a,b,radii)))/2
              for a,b in combinations(c,2))
    sign = -1 if drift<0 else 1
    delta = [drift+sign*radii[0], -sign*18, -sign*radii[2], sign*radii[3]]
    data = [u for u,f,g in raw(s)]
    perturbed = sorted((u+sum(a*b for a,b in zip(row,delta))
                         for u,row in zip(data,c)), reverse=True)
    attained = span([a-b for a,b in zip(perturbed,data)])/2
    print(('combined','separate')[separate],(452,468)[s],val,float(val),
          'corner',*[str(x) for x in delta])
    assert val == attained
    return val


if __name__ == '__main__':
    combined = [compute(s,False) for s in (0,1)]
    separate = [compute(s,True) for s in (0,1)]
    assert combined == [Q(1977,70), Q(4549,140)]
    assert separate == [Q(257,7), Q(332,7)]
    print('Margins', Q(38079,980)-max(combined), Q(190305,3920)-max(separate))

