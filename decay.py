"""Timescale check using the half-lives and ratios adopted in Studer et al. Table 1.
The two-hour and 19-day columns refer to isolated radioactive survival only.
"""
import math
halves = {143:265,144:363,145:17.7*365.25,146:5.53*365.25,147:2.6234*365.25}
initial = {143:2.00,144:3.8,146:1.74}
relative = {143:17.2,144:35.2,146:18.7}

def survival(mass,days):
    return math.exp(-math.log(2)*days/halves[mass])

if __name__ == '__main__':
    for m in halves:
        f=1-survival(m,2/24)
        print(m,'loss over 2h in ppm',1e6*f,'loss over 19d in percent',100*(1-survival(m,19)))
        assert 8*f<0.00175
    pred={m:n*survival(m,19) for m,n in initial.items()}
    for m in initial:
        print(m,'restricted shares in percent, predicted and RIMS',
              100*pred[m]/sum(pred.values()),100*relative[m]/sum(relative.values()))

