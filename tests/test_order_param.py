import numpy as np
from magnetic_symmetry.model import pentagon,psi5

def test_psi5_regular_pentagon(): assert abs(psi5(pentagon())-1)<1e-12
