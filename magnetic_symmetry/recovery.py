import numpy as np
from scipy.optimize import minimize
from .model import internal

def relax_after_release(theta,maxiter=2000):
 r=minimize(internal,np.asarray(theta),method='L-BFGS-B',options={'maxiter':maxiter,'ftol':1e-13})
 return {'angles':np.mod(r.x,2*np.pi),'energy':float(r.fun),'success':bool(r.success)}
