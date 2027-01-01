import numpy as np
from .model import psi5

def pentagon_displacements(theta):
    """Signed displacements after best-fit cyclic alignment to a regular pentagon."""
    angles=np.sort(np.mod(np.asarray(theta,float),2*np.pi))
    reference=2*np.pi*np.arange(5)/5
    offset=np.angle(np.mean(np.exp(1j*(angles-reference))))
    return np.angle(np.exp(1j*(angles-reference-offset)))

def star_edge_lengths(theta):
    """Chord lengths in pentagram connection order (i -> i+2 mod 5)."""
    a=np.sort(np.mod(np.asarray(theta,float),2*np.pi))
    return [float(2*abs(np.sin((a[(i+2)%5]-a[i])/2))) for i in range(5)]

def container_locked(theta,n,alpha,tol=0.05):
    wells=alpha+2*np.pi*np.arange(n)/n
    a=np.asarray(theta,float)
    nearest=np.min(np.abs(np.angle(np.exp(1j*(a[:,None]-wells[None,:])))),axis=1)
    return bool(np.all(nearest<tol))

def classify(found,n,alpha):
    if not found: return "optimisation_failed"
    if len(found)>1: return "competing_minima_candidate"
    m=found[0]
    if container_locked(m["angles"],n,alpha): return "container_locked"
    if m["psi5"]>.999: return "regular_pentagon"
    return "distorted_pentagon"
