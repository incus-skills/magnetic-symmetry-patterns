import numpy as np
from magnetic_symmetry.model import pentagon,internal,psi5,hessian,stiffness
from magnetic_symmetry.optimise import minimise

def test_regular_pentagon_reference():
    p=pentagon()
    assert abs(abs(psi5(p))-1)<1e-12
    rng=np.random.default_rng(42)
    for _ in range(30):
        assert internal(p)<=internal(2*np.pi*rng.random(5))+1e-8

def test_hessian_modes():
    eigenvalues=np.linalg.eigvalsh(hessian(pentagon()))
    assert abs(eigenvalues[0])<1e-3
    assert np.all(eigenvalues[1:]>0)

def test_forced_mode_stiffness_positive():
    assert all(stiffness(n)>0 for n in (4,6,8))

def test_zero_constraint_recovers_pentagon_from_multiple_seeds():
    rng=np.random.default_rng(7)
    for _ in range(5):
        result=minimise(2*np.pi*rng.random(5),6,0.0,0.0)
        assert result['success']
        assert result['psi5']>0.999
