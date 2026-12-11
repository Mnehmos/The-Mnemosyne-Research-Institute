---
title: "Ernest Flagship 01 · Checkpoint 018"
subtitle: "A contracting benchmark reverses one null expansion, not both"
date: "2026-12-11"
---

**Result.** With the dynamical fermion source coupled to its homogeneous gravitational field, transient negative null stress turned an almost marginal outgoing ray from convergence to expansion. The ingoing ray from the same sphere continued converging. This is not an anti-trapped sphere or a bounce. The model remains homogeneous with a finite comoving regulator, not a stellar interior matched to an exterior.

## Affine focusing and the weighted stress

Use CP017's canonical mass-source and mode Hamiltonian with the matched homogeneous pressure, and couple it to standard flat Friedmann gravity on the contracting branch $H=-\sqrt{8\pi G\rho/3}$. With cosmic time $t$, $r=a\chi$ and $\dot\chi=\pm1/a$ for a radial ray, choose $k^0=dt/d\lambda=1/a$. The areal radius has
$$
r'=\frac{Hr\pm1}{a},
\qquad
r''=-4\pi G r T^{\rm affine}_{kk},
\qquad
\Delta r'=-4\pi G\int\chi(\rho+P)\,dt.
$$
Primes here are affine derivatives. The factors are important: $T^{\rm affine}_{kk}=(\rho+P)/a^2$ and $d\lambda=a\,dt$. For a separate example of affine normalization in FLRW, see [Eq. (33) of this FLRW calculation](https://cpc.ihep.ac.cn/article/doi/10.1088/1674-1137/ac1e83).

Let $C=pM/(6E^2)$ and $\mathcal B=\int C s_y\,d\nu$, as in CP017. Differentiate with physical momentum $\dot p=-Hp$ and $d\nu\propto a^{-3}$. With $Q=H(3C+pC_p)-(\dot\chi/\chi)C$ and
$$
L=\frac{\dot j^2}{g^2}+\int e_p\left(1+\frac{p^2}{3E^2}\right)d\nu
          -\dot j\int C_M s_y\,d\nu ,
$$
the exact optical stress integral is
$$
\int\chi(\rho+P)\,dt
=[\chi\mathcal B]+\int\chi\left(L+\int Qs_y\,d\nu\right)dt.
$$
If $\kappa=1-g\sqrt{\int C_M^2/E\,d\nu\,/2}>0$, CP017 gives $L\ge\kappa(\dot j^2/g^2+\rho_f)$. Completing the square with $s_y^2\le 2e_p/E$ yields the lower bound
$$
\int\chi(\rho+P)\,dt \ \ge\
[\chi\mathcal B]-\int\frac{\chi}{2\kappa}\int \frac{Q^2}{E}\,d\nu\,dt.
$$
Therefore neither a flat unweighted impulse nor endpoint coherence alone fixes curved-ray focusing. The added cost depends on both expansion and the null direction. The inequality is scoped to the paired homogeneous regulator, away from a central caustic where the positive weight $\chi$ vanishes.

## One-way reversal, measured directly

Use $8\pi Gm^2=2.5\times10^{-6}$, $g=0.45$, $K=8m$ and the instantaneous vacuum at the initial scalar displacement; integrate eight nominal oscillator periods. At any instant the critical outgoing comoving label is $\chi_c(t)=-1/(aH)-\int_0^t dt'/a$. Its derivative is $\dot H/(aH^2)$. Therefore a short interval with $\rho+P<0$ can move the critical label outward even though the background remains contracting. The code selects a ray between two measured critical labels and compares both directions starting from the same sphere.

| $\Omega/m,\ j_0/m$ | Outgoing $r'$ at start | Outgoing $r'$ at end | Ingoing $r'$ at end |
|:---|---:|---:|---:|
| $1,\ 0.001$ | $-8.46\times10^{-6}$ | $+8.46\times10^{-6}$ | $-2.0000$ |
| $3,\ 0.001$ | $-1.19\times10^{-5}$ | $+1.19\times10^{-5}$ | $-2.0000$ |
| $3,\ 0.05$ | $-1.66\times10^{-6}$ | $+1.66\times10^{-6}$ | $-2.0004$ |

These spheres were deliberately chosen near the cosmological marginal radius, beginning with both expansions negative at the witness interval; the test is not formation from untrapped stellar data. The largest optical closure error across the full runs is $1.83\times10^{-9}$ in dimensionless $r'$; the weighted split closes to $5.28\times10^{-6}$ relative to $\max(1,|\int\chi(\rho+P)\,dt|_{\max})$, improving roughly fourfold on time refinement. The ingoing sign is not a numerical inference: $Hr-1<0$ everywhere on the contracting flat branch for $r>0$. With this vacuum subtraction, total density is positive except in the inert vacuum, so the flat Friedmann background cannot cross into expansion.

**Decision.** This benchmark can no longer serve as a candidate for sustained two-way expansion. Inhomogeneous Einstein–Cartan dynamics and covariant quantum matching are not ruled out. Run `OPENBLAS_NUM_THREADS=1 python check_cp018.py` with NumPy/SciPy to reproduce the ray budgets and witness tables. [Assignment: Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
