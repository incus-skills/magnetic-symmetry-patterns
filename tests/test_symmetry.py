import numpy as np
from magnetic_symmetry.model import pentagon,internal,external

def test_internal_rotation_invariance():
 p=pentagon()
 for a in np.linspace(0,2*np.pi,13): assert np.isclose(internal(p),internal(p+a),rtol=1e-11)

def test_external_alpha_periodicity():
 x=np.array([.1,.8,1.7,3.,5.2])
 for n in (4,6,8): assert np.isclose(external(x,n,.23,1.7),external(x,n,.23+2*np.pi/n,1.7),atol=1e-12)
