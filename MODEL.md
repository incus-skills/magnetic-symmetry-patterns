# Model

Five indistinguishable particles lie on a circle of radius R=1 with angular coordinates theta_i. The internal repulsion is E_int = sum_{i<j} d_ij^(-k), where d_ij = 2R|sin((theta_i-theta_j)/2)| and k=6. The external potential is U_n = -lambda sum_i cos(n(theta_i-alpha)), for n in {4,6,8}. The dimensionless coupling is g=lambda/kappa_n.

At the regular pentagon, the internal Hessian has one rotational zero mode and four shape modes. The external torque pattern is proportional to sin(n(2 pi j/5-alpha)); its discrete Fourier mode is m=min(n mod 5, 5-(n mod 5)). The code computes the Hessian Rayleigh quotient in the corresponding cosine subspace. Exact C5 symmetry makes the sine/cosine pair degenerate.

Psi5 = (1/5) sum_j exp(i 5 theta_j). This model is an angular repulsive-particle analogue, not a quantitative magnetic-dipole simulation: dipole orientations, vector fields and radial degrees of freedom are omitted.
