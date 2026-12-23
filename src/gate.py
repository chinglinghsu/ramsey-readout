import numpy as np
from study import count,vals
from scipy.optimize import brentq
c=[(0,1),(1,2),(1,3),(2,0),(3,0),(0,1)]
def prob(p,m,eps):
 x=np.arange(16);k=count(4)
 s=p**k*(1-p)**(4-k)
 for i,j in c:
  s=s[x^(((x>>i)&1)<<j)]
  s=(1-eps)*s+eps*sum(s[x^b] for b in [0,1<<i,1<<j,(1<<i)+(1<<j)])/4
 for i in range(4):s=(1-m)*s+m*s[x^(1<<i)]
 return s
def eff(p,m,eps):
 z=np.array([p,m,eps]);a=prob(*z)
 v=np.array([np.imag(prob(*(z+1j*1e-18*t)))/1e-18 for t in np.eye(3)])/np.sqrt(a)
 v[0]*=np.sqrt(p*(1-p)/4)
 return [np.linalg.norm(v[0]-q.T@np.linalg.lstsq(q.T,v[0],rcond=None)[0])**2 for q in [v[1:2],v[1:]]]
