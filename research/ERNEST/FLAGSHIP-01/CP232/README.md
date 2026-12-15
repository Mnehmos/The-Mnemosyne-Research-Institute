# Spherical Dirac data with positive density and negative radial null stress

**Levario Ramirez · CP232 · December 15, 2026**

**Bottom line.** A spherically symmetric doublet of classical massless Dirac fields can have positive ordinary energy density and negative stress along both radial light directions once the axial torsion contact is included. The data solve the gravitational constraints on a regular, initially untrapped slice. A single definite-parity doublet cannot do this through the direct axial term: its total axial current vanishes. This is an initial-data result, not evidence of a bounce, and not a quantum state construction.

## 1. The lowest spherical sector does not have to be parity locked

Use \(+---\), \(c=\hbar=1\), \(g=-3\pi G/2\), and \(L=L_D+gJ_5^aJ_{5a}\) for **two commuting Dirac fields sharing the total current**. The coefficient follows [Freidel, Minic and Takeuchi, Eq. 23](https://arxiv.org/pdf/hep-th/0507253#page=6) in the minimal infinite-Immirzi limit. The use of a complete magnetic doublet to build a spherical source follows [Finster, Smoller and Yau](https://arxiv.org/abs/gr-qc/9801079) and [Blázquez-Salcedo and Knoll](https://doi.org/10.1140/epjc/s10052-020-7706-3). Those precedents do not establish this choice of parity mixing or its torsion-specific initial stress.

In \(ds^2=e^{2\sigma}(dt^2-dx^2)-R^2d\Omega^2\), set \(S=R^2\), \(\lambda=e^\sigma/R\), \(N=\boldsymbol{\sigma}\cdot\hat n\). Here \(\boldsymbol{\sigma}\) denotes the Pauli matrices. For chirality \(s=\pm1\) use \(e^{-\sigma/2}R^{-1}(a_s I+b_s N)\xi_m\), summed in the bilinears over an orthonormal pair of constant spinors \(\xi_m\). Put \(h_s=(a_s,b_s)^T\), \(X=\sigma_x,\ Y=\sigma_y,\ Z=\sigma_z\), \(\Delta=\|h_+\|^2-\|h_-\|^2\), \(M=\sum_s h_s^\dagger Xh_s\), \(D=\Delta^2-M^2\). The angular calculation uses \(\sum_j \sigma_j\partial_j N=2I/R\) in flat Cartesian coordinates. In the curved radial orthonormal gauge the real radial connection and density rescaling give the angular map \(\lambda(b_s,-a_s)\); this is not a zero angular mode. The summed axial time/radial vector is \(2e^{-\sigma}(\Delta,M)/S\). The radial equation is
\[
 i\partial_t h_s=-isX\partial_x h_s+s\lambda Yh_s
                  -\frac{4g}{S}(s\Delta I-MX)h_s .
\]
The principal characteristic speeds are \(\pm1\) in the conformal radial coordinates; the local Hermitian part gives \(\partial_t\|h_s\|^2+s\partial_x(h_s^\dagger Xh_s)=0\). Closure uses rotation covariance and the axial current being radial/temporal. It is not a claim of stability against departures from the symmetry ansatz.

For a parity eigen-doublet \(h_-=e^{i\alpha}Zh_+\) with constant phase (including either parity sign), \(\Delta=M=0\). Anticommutation of \(Z\) with \(X,Y\) preserves this relation. Rotation alone does not impose it; neither does the spacelike character of the current in the example below. This is a direct-current classical statement, not a calculation of quantum spin correlations or exchange.

## 2. The full on-shell tensor and the difference from the plane

Let \(Q=\sum_s s h_s^\dagger Yh_s\), \(B=\sum_s s\,\mathrm{Re}[i h_s^\dagger X\partial_x h_s]\). With orthonormal densities and pressures:
\[
\begin{split}
\rho &=e^{-2\sigma}\left[-2B/S+2\lambda Q/S-4gD/S^2\right],\\
p_r &=e^{-2\sigma}\left[-2B/S-4gD/S^2\right],\qquad
p_\perp=e^{-2\sigma}\left[\lambda Q/S-4gD/S^2\right].
\end{split}
\]
The covariant orthonormal time-radial component is \(e^{-2\sigma}S^{-1}\sum_s\mathrm{Re}[i h_s^\dagger(\partial_x-sX\partial_t)h_s]\). At fixed spatial data the contact shift is isotropic, \(\delta\rho=\delta p_r=\delta p_\perp=-4g e^{-2\sigma}D/S^2=-gJ_5^2\), with no flux shift. It includes the time derivative fixed by the Dirac equation; a bare metric-proportional variation would give the wrong null result.

For \(u=t-x,\ v=t+x\), \(T_{uv}=\lambda Q/(2S)\). Thus \(S_{uv}=8\pi G S T_{uv}-e^{2\sigma}/2\); angular stress and spherical curvature both obstruct importing the separable-area sign theorem from CP231. Failure of that proof does not prove reversal.

\newpage

## 3. A smooth, explicit Cauchy slice

Use the initial gauge \(\sigma=0\) and proper radial distance \(x\). Set \(h_-=h_+^*\) and \(h_+=a(R)(1,e^{i\theta})^T\) with real amplitude \(a\), \(\theta\in(0,\pi/2)\). Both angular channels are retained. The momentum density vanishes, so choose zero extrinsic curvature on the slice. \(B=\Delta=0\), \(Q=4a^2\sin\theta\), \(M=4a^2\cos\theta\). There is no imposed negative source: the time derivatives and all stresses are taken from the field equation. For \(\rho_0=8a^2\sin\theta/R^3\), define
\[
y(R)=\frac{8|g|a(R)^2\cos^2\theta}{R\sin\theta},\qquad
(\rho,p_r,p_\perp)=\rho_0(1-y,-y,\tfrac12-y),\qquad T_{\hat k_\pm\hat k_\pm}=\rho_0(1-2y).
\]
Here \(\hat k_\pm=e_{\hat t}\pm e_{\hat r}\). Choose \(y=\eta f(R)^2\) with smooth bump \(f=\exp[4-1/((R-1)(2-R))]\) on \(1<R<2\), zero outside, and \(\eta=3/4\). This makes the fields exactly vanish near the regular center and in the exterior. Both radial null stresses are negative where \(y>1/2\), though ordinary density is nonnegative everywhere. At the peak \(p_r=-3\rho\), \(p_\perp=-\rho\); the dominant energy condition is explicitly violated.

With total momentum zero, the only constraint to solve is the spherical Hamiltonian constraint. In areal radius, the three-metric has radial element \(dR^2/F\), where \(F=1-2Gm(R)/R\). Directly, \({}^{(3)}\!{\cal R}=4Gm'(R)/R^2=16\pi G\rho\), so integrate \(m'=4\pi R^2\rho,\ m(0)=0\). Exactly,
\[
m'=\frac{8}{3G}\tan^2\theta\,y(1-y),\qquad
\max_R(2Gm/R)\leq \tfrac43\tan^2\theta .
\]
The bound holds for the stated shell support: \(y(1-y)\le1/4\), the interval has length one, and \(R\ge1\) where there is mass. Outside the support the mass is constant and the geometry is the time-symmetric Schwarzschild exterior. At \(\theta=.10\) the upper bound is 0.01343 and the numerical maximum about 0.00295. The two expansions have opposite signs on the entire slice. Taking \(\theta\to0\) makes the metric arbitrarily weak, not the absolute negative stress arbitrarily large.

| At \(R=1.5\), \(G=.10\), \(\theta=.10\) | Contact on | Contact off |
|:--|--:|--:|
| Ordinary density \(\rho\) | +0.0017802 | +0.0071210 |
| Radial pressure \(p_r\) | −0.0053407 | 0 |
| Tangential pressure \(p_\perp\) | −0.0017802 | +0.0035605 |
| Either radial null stress | −0.0035605 | +0.0071210 |
| ADM mass, separately constrained | 0.0261656 | 0.0582103 |

The no-contact case uses the same spinor profile with its own solved metric. Four mass-integration resolutions agree with adaptive quadrature. In 1,024 random local checks, explicit four-spinor component contractions reproduce the reduced tensor and current, parity control and fixed-data contact difference to better than \(7\times10^{-13}\) absolute in the sampled code units. This verifies the implemented identities, not a numerical evolution or a stability test. The largest \(8\pi G R^2|p_r|\) on the witness slice is 0.0302, only 3.02% of the unit tension scale in the earlier marginal-crossing condition. The slice is not marginal, so this figure is a comparison of scales, not a dynamical bound.

## What would settle whether it reverses collapse?

These data are designed, not evolved from ordinary positive-frequency matter, and the initial geometry is momentarily at rest. No quantum state, Pauli budget, EFT-domain assessment, stability, or sustained expansion is established. Next: evolve the full constraints and spinors from this slice and its torsion-off control, follow the same incoming null rays, and test whether a negative stress interval survives the angular dynamics long enough to change their expansion. Do not use an integral over the Cauchy slice as a substitute for a null-ray dose.

**Replay:** run **python run.py** with NumPy, SciPy and SymPy. The ZIP records the source, inputs, controls and checksums.
