"""One shortest CNOT word per invertible map. Grid diagnostic only."""
from collections import deque
import numpy as np
import pandas as pd
from study import count
import gate

x = np.arange(16)
wt = count(4)
moves = [(i,j,x^(((x>>i)&1)<<j)) for i in range(4) for j in range(4) if i!=j]
# Each row contains the coefficients of p^k (1-p)^(4-k) for one output.
queue = deque([(x, np.eye(5)[wt], '')])
seen = {tuple(x)}
coeff, words = [], []
while queue:
    mapping, a, word = queue.popleft()
    coeff.append(a)
    words.append(word)
    for i,j,perm in moves:
        nxt = perm[mapping]
        if tuple(nxt) in seen:
            continue
        seen.add(tuple(nxt))
        b = a[perm]
        b = .999*b+.001*sum(b[x^k] for k in [0,1<<i,1<<j,(1<<i)+(1<<j)])/4
        queue.append((nxt,b,(word+' '+str(i+1)+str(j+1)).strip()))
assert len(words)==20160
coeff = np.array(coeff)
dist = wt[x[:,None]^x]
vis = .998
k = np.arange(5)
p = np.linspace((1-vis)/2,.5,501)[:,None]
basis = p**k*(1-p)**(4-k)
dbasis = basis*(k-4*p)/(p*(1-p))
rows = []
for m in [.01,.03,.05,.055,.06,.07]:
    a = (m**dist*(1-m)**(4-dist)) @ coeff
    gain = (vis**2-(1-2*p)**2)/(16*(1-2*m)**2*vis**2)
    # Exclude the identity, which reaches the local limit at quadrature.
    best = (-1,None,None)
    for start in range(1,len(a),256):
        block = a[start:start+256]
        score = ((block @ dbasis.T)**2/(block @ basis.T)).sum(axis=1)*gain.T
        i,j = np.unravel_index(np.argmax(score >= score.max()-1e-13),score.shape)
        if score[i,j] > best[0]+1e-12:
            best = (score[i,j],start+i,j)
    value,i,j = best
    gate.c = [(int(u)-1,int(v)-1) for u,v in words[i].split()]
    z = gate.prob(p[j,0]+1e-18j,m,.001)
    assert abs(value-gain[j,0]*np.sum((z.imag*1e18)**2/z.real))<1e-10
    rows.append([m,words[i],p[j,0],value])
pd.DataFrame(rows,columns=['m','word','p','ratio']).to_csv('scan.csv',index=False)
