"""Run in a fresh directory with Python 3.10+ NumPy SciPy. Fixed seed."""
import numpy as np, scipy, sys,csv
from scipy.optimize import brentq
from scipy.special import ndtr
rng=np.random.default_rng(20261223)
def h(p):return -p*np.log2(p)-(1-p)*np.log2(1-p)
def v(p):return p*(1-p)*np.log2(1/p-1)**2
def draw(n):
 a=np.array([0])
 while a.size<2**n:
  b=rng.integers(2**n)
  if not (b==a).any():a=np.r_[a,a^b]
 assert len(np.unique(a))==len(a)
 return a
def count(n):return np.array([i.bit_count() for i in range(2**n)])
def fi(k,a,p,m):
 n=k[-1];w=p**k*(1-p)**(n-k)
 s=np.zeros((3,len(k)));s[0,a]=w;s[1,a]=w*(k-n*p)/np.sqrt(n*p*(1-p))
 for i in range(n):
  u=s.reshape(3,-1,2,1<<i)
  delta=u[:,:,::-1,:]-u
  u+=m*delta
  u[2]+=delta[0]*np.sqrt(m*(1-m)/n)
 assert np.max(abs(s.sum(axis=1)-[1,0,0]))<1.e-9
 f=s[1:]/np.sqrt(s[0]);return f@f.T
def vals(M):
 x,y=np.linalg.eigvalsh(M);e=M[0,0]-M[0,1]**2/M[1,1] if M[1,1]>1e-14 else M[0,0]
 assert x>=-1e-10 and y<=1+1e-10
 return np.array([M[0,0],M[0,1],M[1,1],x,y,e])
def xy(p,m):
 c=1-2*p;s=np.sqrt(1-c*c);b=1-2*m
 a=s*np.sqrt(1-b*b*c*c);d=c*np.sqrt(1-b*b*s*s)
 return b*b/(a+d)**2,a/(a+d)
def limit(m,a):
 pc=brentq(lambda p:h(p)+h(m)-1,1e-10,.5)
 u=np.sqrt([v(pc),v(m)]);z=np.linalg.norm(u);u/=z
 f=np.exp(-a*a/2)/np.sqrt(2*np.pi)
 return ndtr(a)*np.eye(2)+np.outer(u,u)*f*(f/ndtr(-a)-a),z
def settings(n):
 for m,a in [(.03,0),(.1,0),(.25,0),(.1,-1),(.1,1)]:
  L,z=limit(m,a);b=1-h(m)-a*z/np.sqrt(n)
  if 0<b<1:yield str(a),brentq(lambda x:h(x)-b,1e-12,.5),m,L
 for p in [.04,.24]:yield 'fixed',p,.1,(1. if p<.1 else 0.)*np.eye(2)
