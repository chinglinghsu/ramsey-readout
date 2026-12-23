import numpy as np,pandas as pd,matplotlib.pyplot as plt
import gate
from study import limit
from scipy.optimize import brentq,minimize_scalar
from scipy.special import ndtr
d=pd.read_csv('joint.csv')
assert len(d)==1772
s=d.groupby(['n','a','p','m'])[['MAP','decoder','flag','low','high','eta','compressed_eta']].agg(['mean','sem'])
s.to_csv('grouped.csv')
blue,red,green='#1f5882','#b84c29','#087668'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'pdf.fonttype':42})
fig,ax=plt.subplots(1,2,figsize=(10,3.6),layout='constrained')
a=np.linspace(-3,3,301);p0=ndtr(a);f=np.exp(-a*a/2)/np.sqrt(2*np.pi)
for y,key,col,lab in [(p0,'low',blue,'Smaller / recovery limit'),(p0+f*(f/ndtr(-a)-a),'high',green,'Larger')]:
 ax[0].plot(a,y,c=col,label=lab)
 sub=d[(d.n==16)&(d.m==.10)&(d.a!='fixed')].groupby('a')[key].mean()
 ax[0].scatter(sub.index.astype(float),sub,c=col,s=28)
ax[0].set(xlabel='Window coordinate a',ylabel='FI fraction',title='A   Generalized eigenvalues',ylim=(-.03,1.04))
ax[0].legend(loc='lower right',fontsize=8)
for m,c in [(.03,blue),(.10,green),(.25,red)]:
 q=d[(d.m==m)&(d.a=='0')].groupby('n')
 for field,ls in [('eta','-'),('compressed_eta','--')]:
  ax[1].errorbar([8,12,16],q[field].mean(),yerr=q[field].sem(),color=c,ls=ls,marker='o',ms=4,label=f'm = {m:.2f}' if ls=='-' else None)
ax[1].set(xticks=[8,12,16],xlabel='Probes per block',ylabel='Effective phase fraction',title='B   Full and compressed data at criticality',ylim=(.05,.67))
ax[1].legend(ncol=3,loc='upper center',fontsize=8)
for t in ax:t.grid(axis='y',alpha=.2)
fig.savefig('joint.pdf');plt.close()
# Field action in polynomial bases. Verify the orbit of 1 for all nonzero
# multipliers by checking the cycle of the generator x (primitive polynomials).
from study import count,fi,vals,h
rng=np.random.default_rng(30261223)
records=[]
for n,poly,N in [(8,0x11d,160),(12,0x1053,96),(16,0x1100b,20)]:
 M=1<<n
 def shift(a):
  a=a<<1
  return a^poly if a>=M else a
 a=1;orbit=set()
 for _ in range(M-1):orbit.add(a);a=shift(a)
 assert a==1 and len(orbit)==M-1
 wt=count(n);pc=brentq(lambda p:h(p)+h(.1)-1,1e-12,.5)
 for i in range(N):
  a=int(rng.integers(1,M));y=np.array([0]);b=a
  for j in range(n):
   y=np.r_[y,y^b];b=shift(b)
  assert len(np.unique(y))==M
  records.append([n,a,*vals(fi(wt,y,pc,.1))])
field=pd.DataFrame(records,columns=['n','multiplier','R11','R12','R22','low','high','eta'])
field.to_csv('field.csv',index=False)
print(field.groupby('n')[['low','high','R11']].agg(['mean','sem']))
fig,ax=plt.subplots(1,2,figsize=(10,3.55),layout='constrained')
out=[]
for seq,col,lab in [('12 23 34 41 12',blue,'Five CNOTs'),('12 23 24 31 41 12',red,'Six CNOTs')]:
 gate.c=[(int(x[0])-1,int(x[1])-1) for x in seq.split()]
 # Use the stochastic matrix at p-independent input basis populations.
 e=.001
 def eta(p,V):
  z=gate.prob(p+1j*1.e-18,.1,e)
  return (V**2-(1-2*p)**2)*np.sum((z.imag*1e18)**2/z.real)/16
 print(lab,'single and paired',gate.eff(.04,.1,e),eta(.04,1))
 # Independent symmetric finite differences in four physical parameters.
 def paired(x):
  phase,m,eps,V=x
  return np.concatenate([gate.prob((1-V*np.cos(2*(phase+s*np.arcsin(.2))))/2,m,eps)/2 for s in [-1,1]])
 x=np.array([0,.1,e,1.])
 D=np.array([(paired(x+u)-paired(x-u))/2e-6 for u in 1e-6*np.eye(4)])
 F=(D/paired(x))@D.T
 assert np.max(abs(F[0,1:]))<1e-8 and abs(F[0,0]/16-eta(.04,1))<1e-8
 pgrid=np.linspace(.001,.09,181)
 ax[0].plot(pgrid,[eta(p,1) for p in pgrid],c=col,label=lab)
 def peak(V):
  # Find all local peaks on a grid, then refine each bracket.
  grid=np.linspace((1-V)/2,.5,81)
  y=np.array([eta(p,V) for p in grid])
  best=max((v,p) for v,p in zip(y,grid))
  for i in range(1,len(grid)-1):
   if y[i-1]<=y[i]>=y[i+1]:
    r=minimize_scalar(lambda p:-eta(p,V),bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-11})
    best=max(best,(-r.fun,r.x))
  return best[0]/(.64*V**2),best[1]
 Vgrid=np.linspace(.985,1,61)
 ratios=[]
 for V in Vgrid:
  r,p=peak(V);ratios.append(r);out.append([lab,V,p,r])
  if round(V,6) in [.99,.995,.998,1]:print(V,p,r)
 print('break-even V',brentq(lambda V:peak(V)[0]-1,.985,1))
 ax[1].plot(100*Vgrid,ratios,c=col,label=lab)
pd.DataFrame(out,columns=['circuit','visibility','p','ratio']).to_csv('visibility.csv',index=False)
for t,k in zip(ax,[.64,1.]):
 t.axhline(k,ls=':',color='black',label='Local limit');t.grid(axis='y',alpha=.2);t.legend(fontsize=8,loc='lower right')
ax[0].set(xlabel='Excitation probability p',ylabel='Paired phase FI / (4n)',title='A   Symmetric settings, unit visibility',ylim=(.36,.735))
ax[1].set(xlabel='Visibility (%)',ylabel='Peak FI / local limit',title='B   Visibility and the gain per probe',ylim=(.83,1.11))
fig.savefig('circuits.pdf')
