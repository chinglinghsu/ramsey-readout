"""v0.4: one-block TV to uniform, center offsets, and analytic rates."""
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.special import ndtr
from scipy.optimize import brentq
from study import count
import gate
rows=[]
d=pd.read_csv('joint.csv')
for n in (8,12,16):
 k=count(n)
 for r in d[(d.n==n)&(d.m==.1)&(d.a=='0')].itertuples():
  a=np.array([0])
  for c in map(int,r.columns.split()):a=np.r_[a,a^c]
  w=np.zeros(len(k));w[a]=r.p**k*(1-r.p)**(n-k)
  for i in range(n):
   w=(1-r.m)*w+r.m*w[np.arange(len(w))^(1<<i)]
  assert abs(w.sum()-1)<1e-11
  if n==8 and r.draw==0:
   v=np.array([np.sum(r.p**k*(1-r.p)**(n-k)*r.m**k[a^i]*(1-r.m)**(n-k[a^i])) for i in range(256)])
   assert max(abs(w-v))<1e-14
  rows.append((n,r.draw,abs(w-1/len(w)).sum()/2))
t=pd.DataFrame(rows,columns=['n','draw','TV'])
print(t.groupby('n').TV.agg(['mean','sem']))
t.to_csv('tv.csv',index=False)
def pair(d,m,e,v):
 return np.concatenate([gate.prob((1-v*np.cos(2*(d+s*.19787)))/2,m,e)/2 for s in (-1,1)])
def ratio(d,check=False):
 z=np.array([d,.1,.001,.998]);I=np.eye(4)
 D=np.array([pair(*(z+1j*1.e-18*u)).imag*1.e18 for u in I])
 if check:
  B=np.array([(pair(*(z+u))-pair(*(z-u)))/2e-6 for u in I*1e-6])
  assert abs(D-B).max()<1.e-8
 f=D/np.sqrt(pair(*z))
 def proj(A):return np.linalg.norm(f[0]-A@np.linalg.lstsq(A,f[0],rcond=None)[0])**2/(16*.64*.998**2)
 return np.array([proj(f[1:3].T),proj(f[1:].T)])
x=np.linspace(0,.06,121)
z=np.array([ratio(i,True) for i in x])
assert np.allclose(z,[ratio(-i) for i in x])
print(z[[0,20,40,60,100]])
print('crossing',brentq(lambda i:ratio(i)[1]-1,0,.06))
pd.DataFrame(dict(offset=x,known_V=z[:,0],unknown_V=z[:,1])).to_csv('offset.csv',index=False)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'pdf.fonttype':42})
blue,red,green='#1f5882','#b84c29','#087668'
fig,ax=plt.subplots(1,2,figsize=(10,3.5),layout='constrained')
a=np.linspace(-3,3,241)
ax[0].plot(a,ndtr(a),color=green,label='Zero-bit TV limit / recovery')
ax[0].plot(a,.5+0*a,color=blue,label='Fixed-length coefficient')
ax[0].plot(a,ndtr(a)/2,color=red,label='Expected-length coefficient')
ax[0].set(xlabel='Window coordinate a',ylabel='Limit or leading coefficient',title='A   Vanishing simulation error',ylim=(-.04,1.05))
ax[0].legend(loc='upper left',fontsize=8)
ax[1].plot([0,.5],[.5,.5],color=blue,label='Fixed length')
ax[1].plot([.5,1],[0,0],color=blue,lw=4)
ax[1].scatter([.5],[.5],edgecolor=blue,facecolor='white',zorder=5)
ax[1].plot([0,.5,1],[.25,0,0],color=red,ls='--',label='Expected length')
ax[1].scatter([.5],[0],color=blue,zorder=6)
ax[1].set(xlabel='Allowed asymptotic TV error',ylabel='Bits divided by log₂ n',title='B   Critical arc (a = 0)',ylim=(-.04,.59))
ax[1].legend(loc='center right',fontsize=8)
for t in ax:t.grid(axis='y',alpha=.2)
fig.savefig('window.pdf')
