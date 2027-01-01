import numpy as np
N=5
R=1.0
K=6

def pentagon(offset=0.0): return np.mod(offset+2*np.pi*np.arange(N)/N,2*np.pi)
def distances(x):
 x=np.asarray(x); return 2*R*np.abs(np.sin((x[:,None]-x[None,:])/2))
def internal(x,k=K):
 d=distances(x); i,j=np.triu_indices(len(x),1)
 if np.any(d[i,j]<1e-10): return float('inf')
 return float(np.sum(d[i,j]**(-k)))
def external(x,n,alpha,lam): return float(-lam*np.cos(n*(np.asarray(x)-alpha)).sum())
def energy(x,n,alpha,lam,k=K): return internal(x,k)+external(x,n,alpha,lam)
def psi5(x): return complex(np.mean(np.exp(5j*np.asarray(x))))
def hessian(x,k=K,h=2e-5):
 x=np.asarray(x,float); m=len(x); H=np.zeros((m,m)); f=internal(x,k)
 for i in range(m):
  ei=np.eye(m)[i]*h; H[i,i]=(internal(x+ei,k)-2*f+internal(x-ei,k))/h**2
  for j in range(i):
   ej=np.eye(m)[j]*h
   v=(internal(x+ei+ej,k)-internal(x+ei-ej,k)-internal(x-ei+ej,k)+internal(x-ei-ej,k))/(4*h*h)
   H[i,j]=H[j,i]=v
 return H
def forced_mode(n):
 r=n%5
 if r==0: raise ValueError('No nonzero forced shape mode for n divisible by five')
 return min(r,5-r)
def stiffness(n,k=K):
 m=forced_mode(n); q=np.cos(2*np.pi*m*np.arange(5)/5); q-=q.mean(); H=hessian(pentagon(),k)
 return float(q@H@q/(q@q))
def lam_from_g(g,n,k=K): return float(g)*stiffness(n,k)
