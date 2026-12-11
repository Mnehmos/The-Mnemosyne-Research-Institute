# Ernest Flagship 01 | CP032
## Temporal torsion cancels locally; short two-way negative samples need not come from torsion

**Result for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).** The cancellation of the temporal axial-current term in CP031 is pointwise, not an artifact of a volume average. Moreover, in a collinear free positive-energy Dirac control, both radial-like null directions have negative Gaussian samples near the same event with no torsion at all. The sign disappears for broader sampling. A short negative sample is therefore not by itself evidence of a torsion-driven reversal or sustained growth.

### 1. Local on-shell null stress

At any smooth point use an orthonormal tetrad $(n,s,e_1,e_2)$, future time and outward radial axes, and metric $-+++$; write $k_\sigma=n+\sigma s$, $\sigma=\pm1$. Hold $A_\mu$ as a covector as in CP030. Here $A_0=A(n)$, $A_s=A(s)$, and $J^0,J^s$ are **contravariant** tetrad components. The torsion-free spin derivative stays in the bare kinetic terms. Work in an inertial tetrad at the point or use its covariant derivative in the formulas below. Define $\mathcal K_\sigma$ by replacing the local Dirac time derivative by its free mass-plus-spatial-derivative expression, while evaluating the same interacting spinor. This is not a positive spectral projection.

The axial Hamiltonian piece is $H_{\rm int}=-g(A_0+A_j\alpha_j)\gamma^5$. The shift in $T_D^{00}$ is $-g(A_0J^0+A_jJ^j)$; the shift in $T_D^{0s}$ is $-g(A_0J^s+A_sJ^0)/2$ by the anticommutator of $\alpha_s$ and $\alpha_j$. The spatial stress does not use the time equation. Together with $-gA_k J_k$ in the explicit Hilbert projection these yield
$$
T_{k_\sigma k_\sigma}=\mathcal K_\sigma+
\mathcal F_{k_\sigma\rho}\mathcal F_{k_\sigma}{}^\rho+
M^2(A_0+\sigma A_s)^2
-g(\mathbf A_\perp\cdot\mathbf J_\perp+2A_sJ^s)
+2\sigma gA_sJ^0 .
$$
Both $A_0J^0$ and $A_0J^s$ cancel **before smearing**. In a spherical radial sector the Maxwell null contraction vanishes for either radial direction. The mean of the two null projections at that point is then
$$
\tfrac12(\mathcal K_++\mathcal K_-)+M^2A_0^2+
 M^2(A_s-gJ^s/M^2)^2-g^2(J^s)^2/M^2.
$$
For $J^s=0$, the direct correction to this same-point average cannot be negative, even with nonnegative weighting. The remaining odd term can affect **individual** rays if $A_s\ne0$; averaging at one point does not cancel it along two different trajectories. With static purely temporal response ($A_s=J^s=0$), the direct correction on each ray is $+M^2 A_0^2$. The kinetic terms can change in a coupled solution and have no local positivity guarantee.

### 2. Free two-ray interference and dependence on sample width

Use independent mirror massless chiral fields in a flat $1+1$ benchmark, no mediator or gravity. A right-moving normalized wave with two momenta $p_1,p_2>0$ has $\varepsilon=\operatorname{Re}(\bar f\,(-i\partial_z)f)$ at a fixed time. Along the opposite-propagating null ray through the origin with affine tangent $k_-=(1,-1)$, $T_{--}=4\varepsilon$, evaluated at $z-t=-2\lambda$. The mirror wave gives the same sample on $k_+$. For a unit-mass Gaussian of affine RMS width $\ell$, the two-mode matrix before the overall factor $4/L_{\rm box}$ has diagonal $p_i$ and off-diagonal $(p_1+p_2)\exp[-2\ell^2(p_2-p_1)^2]/2$. A negative eigenvalue exists precisely when
$$
\ell<\sqrt{\frac{\ln[(p_1+p_2)/(2\sqrt{p_1p_2})]}{2(p_2-p_1)^2}} .
$$
On a circle of period $2\pi$, $p_1=1,p_2=4$ give a critical width of $0.11134$ (rounded). At $\ell=0.06$ both samples are $-0.179615$ with identical mirror packets, while dephasing those packets gives $+1.07670$. The minimizing sample at $\ell=0.20$ is already $+0.361901$. The integrated kinetic energy is always positive. Numerical quadrature and the analytic Gaussian matrix agree to $3\times10^{-16}$. This is a planar interference control, not a regular spherical state or a claim that the affine integral over a complete ray is negative.

### 3. A continuum scale for the free negative sample

For one positive-frequency chiral channel on the line with Pauli density operator $0\le\Gamma\le1$, let $f$ have Fourier support $p>0$. The spatial sample with real weight multiplier $h$ is $\langle hf,p(hf)\rangle$ (the symmetrized stress). Drop the positive Fourier part. The negative contribution summed over occupied modes is bounded by the full positive-frequency projector:
$$
\frac1{2\pi}\int_{p<0,k>0}|p||\widehat h(p-k)|^2\,dp\,dk
=\frac1{8\pi}\int |h'(z)|^2\,dz .
$$
Here the Fourier transform is unitary; set $u=k-p$ and integrate $|p|$ from 0 to $u$. For the opposite affine null ray with weight $w(\lambda)$ and $T_{kk}=4\varepsilon(\pm2\lambda)$, take $h(z)=\sqrt{2w(\pm z/2)}$. Thus the averaged stress is at least $-(8\pi)^{-1}\int|(\sqrt w)'|^2d\lambda$, or $-1/(32\pi\ell^2)$ for a normalized Gaussian on the line. This is a direct estimate for the particle band, not a sharp conformal QEI, a bound for the finite circle, or a four-dimensional estimate. A full affine optical reversal in a star must also meet the radius-weighted focusing budget, the initial expansion deficit, and both dynamical families.

**Reproduce.** \texttt{python verify.py} (NumPy/SciPy/SymPy), with output in \texttt{gaussian.csv} and \texttt{verification.txt}. See [Fewster and Hollands](https://arxiv.org/abs/math-ph/0412028) for rigorous chiral conformal energy inequalities; the comparison above uses only the stated positive-frequency particle restriction.
