import numpy as np
from scipy.optimize import minimize
from .model import energy,psi5

def rmsd(a,b,n):
    """Unlabelled configuration distance modulo C_n container rotations."""
    best=np.inf
    for seq in (np.asarray(b),np.asarray(b)[::-1]):
        for shift in range(5):
            aligned=np.roll(seq,shift)
            for rotation in range(n):
                d=np.angle(np.exp(1j*(np.asarray(a)-aligned-2*np.pi*rotation/n)))
                best=min(best,float(np.sqrt(np.mean(d*d))))
    return best

def minimise(seed,n,alpha,lam):
    f=lambda x:energy(x,n,alpha,lam)
    r=minimize(f,np.asarray(seed),method='L-BFGS-B',options={'maxiter':600,'ftol':1e-12,'gtol':1e-8})
    x=np.mod(r.x,2*np.pi)
    return {'angles':x,'energy':float(f(r.x)),'psi5':float(abs(psi5(x))),'success':bool(r.success)}

def minima(n,alpha,lam,seeds=20,rng=None,tol=.01):
    rng=np.random.default_rng(0) if rng is None else rng
    starts=[2*np.pi*rng.random(5) for _ in range(seeds)]
    starts += [2*np.pi*np.arange(5)/5+o for o in np.linspace(0,2*np.pi,5,endpoint=False)]
    found=[]
    for s in starts:
        c=minimise(s,n,alpha,lam)
        if np.isfinite(c['energy']) and not any(rmsd(c['angles'],v['angles'],n)<tol for v in found):
            found.append(c)
    return sorted(found,key=lambda z:z['energy'])

def linear_barrier(a,b,n,alpha,lam,samples=101):
    """Straight-path diagnostic only; not a minimum-energy saddle barrier."""
    best=np.inf
    for seq in (np.asarray(b),np.asarray(b)[::-1]):
        for shift in range(5):
            aligned=np.roll(seq,shift)
            for rotation in range(n):
                end=aligned+2*np.pi*rotation/n
                delta=np.angle(np.exp(1j*(end-a)))
                es=[energy(a+t*delta,n,alpha,lam) for t in np.linspace(0,1,samples)]
                best=min(best,max(es)-min(es[0],es[-1]))
    return float(best)
