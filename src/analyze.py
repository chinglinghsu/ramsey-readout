import ctypes as ct, numpy as np, csv
from study import draw, count, settings, vals, fi
from scipy.special import xlogy
from fractions import Fraction
fun=ct.CDLL('./libtypes.so').types
ptr=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
fun.argtypes=[ct.c_int,ptr,ptr];fun.restype=None
def run(n,N,out):
 M=1<<n
 k,j=np.indices((n+1,n+1)).reshape(2,-1)
 # Exponentiate minus the profiled cost. Fractions provide exact tie handling.
 a=[Fraction(t**t*(n-t)**(n-t),n**n) if 2*t<=n else Fraction(1,2**n) for t in range(n+1)]
 cost=[a[i]*a[l] for i,l in zip(k,j)]
 ranks={c:i for i,c in enumerate(sorted(set(cost),reverse=True))}
 rank=np.array([ranks[x] for x in cost])
 for it in range(N):
  G=draw(n).astype(np.int32);C=np.zeros((len(k),M),dtype=np.int32)
  fun(n,G,C)
  assert (C.sum(0)==M).all()
  Cf=C.astype(float)
  if it==0:
   wt=count(n)
   for y in range(min(M,20)):
    assert np.array_equal(np.bincount(wt*(n+1)+wt[y^G],minlength=len(k)),C[:,y])
  order=rank.argsort()
  def choose(order,score):
   col=np.arange(M);z=np.full(M,-1,dtype=int)
   missing=col
   for r in order:
    ok=C[r,missing]>0
    z[missing[ok]]=r
    missing=missing[~ok]
    if not len(missing):break
   return z,col
  z,col=choose(order,rank)
  ties=np.zeros(M,dtype=int)
  for i,r in enumerate(rank):ties+=C[i]*(r==rank[z])
  lab=np.where(ties==1,z,len(k))
  for tag,p,m,_, in settings(n):
   w=p**k*(1-p)**(n-k)*m**j*(1-m)**(n-j)
   D=np.array([w,w*(k-n*p)/np.sqrt(n*p*(1-p)),w*(j-n*m)/np.sqrt(n*m*(1-m))])@Cf
   P=np.array([np.bincount(lab,weights=d,minlength=len(k)+1) for d in D])
   def mat(Z):
    Z=Z[:,Z[0]>0];s=Z[1:]/np.sqrt(Z[0])
    return s@s.T
   F,R=mat(D),mat(P)
   assert np.allclose(F,fi(count(n),G,p,m),atol=1e-10,rtol=0)
   assert np.linalg.eigvalsh(F-R).min()>-1e-9
   best,_=choose((-w).argsort(),-w)
   S=w[best].sum();U=w[z[ties==1]].sum()
   assert U<=S+1e-10 and S<=1+1e-10
   out.writerow([n,it,' '.join(map(str,G[1<<np.arange(n)])),tag,p,m,S,U,P[0,-1],*vals(F),*vals(R)])
 print(n,N,flush=True)
with open('joint.csv','x',newline='') as f:
 out=csv.writer(f);keys=['R11','R12','R22','low','high','eta']
 out.writerow(['n','draw','columns','a','p','m','MAP','decoder','flag']+keys+['compressed_'+s for s in keys])
 for n,N in [(8,160),(12,96),(16,20)]:run(n,N,out)
