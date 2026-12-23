"""Paired readout sensitivity and finite-block controls."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import binom
from scipy.special import entr
from study import count, fi, h
import gate


def ratio(p, m, vis):
    z = gate.prob(p + 1j*1e-18, m, .001)
    slope2 = vis**2 - (1-2*p)**2
    return slope2 * np.sum((z.imag*1e18)**2/z.real) / (16*(1-2*m)**2*vis**2)


def peak(m, vis):
    grid = np.linspace((1-vis)/2, .5, 161)
    y = np.array([ratio(p, m, vis) for p in grid])
    best = max(y)
    for i in range(1, len(y)-1):
        if y[i-1] <= y[i] >= y[i+1]:
            res = minimize_scalar(lambda p: -ratio(p, m, vis), method='bounded',
                                  bounds=(grid[i-1], grid[i+1]), options={'xatol': 1e-11})
            best = max(best, -res.fun)
    return best


rows = []
for vis in (1., .998, .995):
    crossing = brentq(lambda m: peak(m, vis)-1, .01, .15)
    for m in (.01, .03, .05, .07, .10, .15):
        rows.append([vis, m, peak(m, vis), crossing])
pd.DataFrame(rows, columns=['visibility','m','ratio','crossing']).to_csv('readout.csv', index=False)

# True safe-bin mass. The cost is monotone in each count. For each
# first bin, sum all admissible second bins by a single binomial CDF.
def safe(n):
    w = max(1, int(np.sqrt(n)/np.log2(n+1)))
    end = np.minimum(np.arange(0,n+1,w)+w-1,n)
    z = np.minimum(end/n, .5)
    cost = n*(entr(z)+entr(1-z))/np.log(2)
    idx = np.searchsorted(cost, n-10*np.log2(n+1)-cost, side='left')
    pc = brentq(lambda p: h(p)+h(.1)-1, 1e-12,.5,xtol=1e-15)
    pk = np.diff(np.r_[0., binom.cdf(end,n,pc)])
    return n, w, pk @ np.r_[0.,binom.cdf(end,n,.1)][idx]


pd.DataFrame([safe(n) for n in (60,10000,1000000)],
             columns=['n','width','safe_mass']).to_csv('safe.csv', index=False)
d = pd.read_csv('joint.csv')
rows = []
for row in d[(d.n==16)&(d.m==.1)&(d.a=='0')].itertuples():
    g = np.array([0])
    for col in map(int,row.columns.split()):
        g = np.r_[g,g^col]
    rows.append([row.draw,fi(count(16),g,.04,.1)[0,0]])
assert len(rows)==20
pd.DataFrame(rows,columns=['draw','R11']).to_csv('paired.csv', index=False)
