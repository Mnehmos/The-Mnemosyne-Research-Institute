---
title: "CP240 | A conserved-charge limit on broad collapse reversal"
date: "16 December 2026 UTC"
---

**KISS.** A sharply negative reading at one point cannot tell us how much of a collapsing shell can turn around. In the classical massless Dirac model, the angular spinor term that can open the inward light expansion along outward-going rays is limited by a conserved positive norm. This gives a bound on the **width of the initial launch region** that can acquire two-way expansion within a given time. The bound needs only regular geometry and nonnegative enclosed mass along the tested rays, not a frequency cutoff. It does not prohibit a turn on one ray, or resolve arbitrarily near-trapped initial data.

## 1. Exact integrated cross-ray estimate

Use the CP233/238 spherical conformal metric \(ds_4^2=e^{2S}(-dt^2+dx^2)+R^2d\Omega^2\), with \(x\) proper radius on the time-symmetric launch slice \(S=0\). Set \(F=e^{-2S}(R_x^2-R_t^2)\), \(m=R(1-F)/(2G)\), and \(B_\pm=R_t\pm R_x\). The signs of \(B_\pm\) agree with affine slopes \(D_\pm=e^{-2S}B_\pm\), but cross-ray magnitudes are not interchangeable. Let \(h_+,h_-\) be the rescaled two-component spinors, \(n=|h_+|^2+|h_-|^2\), and \(Q=2\operatorname{Im}(\bar h_{+,1}h_{+,2}-\bar h_{-,1}h_{-,2})\). Then \(|Q|\le n\). The stress difference is \(2e^{-S}Q/R^3\) in the no-contact model. The mixed Einstein equation gives
\[
 (\partial_t+\partial_x)B_-
 =(\partial_t-\partial_x)B_+
 =\frac{8\pi G e^S Q}{R^2}-\frac{e^{2S}(1-F)}{R}.
\]
This is the exact sourced relation on the evolving geometry. Standard quasi-local mass convention: [Hayward, Eq. (4)](https://arxiv.org/pdf/gr-qc/9408002#page=4). The massless Einstein–Dirac collapse context is [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007); their critical-collapse analysis is not a proof of this launch-width bound.

Each rescaled spinor satisfies \(\partial_t |h_\pm|^2+\partial_x j_\pm=0\), \(j_\pm=\pm h_\pm^\dagger Xh_\pm\), with \(X\) exchanging the two components. This follows directly from the Hermitian angular potential and constant principal matrix in the Dirac evolution; \(|j_\pm|\le |h_\pm|^2\). On a causal interval \([a+t,b-t]\), total reduced norm is no larger than \(N_0=\int_a^b n(0,x)\,dx\). This follows by differentiating the moving integral: the boundary terms are \((j-n)_{\rm left}-(j+n)_{\rm right}\le0\). No sign assumption on the ordinary density is used in this norm step.

Fix a launch interval \(I\) such that all rays \(x=s+t\), \(s\in I\), remain in this regular causal interval through \(T\). Defining \(Z(s,t)=B_-(t,s+t)-B_-(0,s)+\int_0^t e^{2S}(1-F)/R\,du\) along the ray, Tonelli and \(dx=ds\) at fixed time give
\[
 \int_I \sup_{0\le t\le T}[Z(s,t)]_+\,ds
 \le 8\pi G\int_0^T\!\!\int_{I+t}\frac{e^S}{R^2}n\,dx\,dt
 \le 8\pi G\,T N_0\,\sup_{\rm tube}\frac{e^S}{R^2}.
\]
The supremum is taken independently for each launch; no common turnover time is assumed. The incoming-ray analogue follows with \(I-t\) and \(B_+\). For outward rays launched with \(B_-(0,s)=-R_x(0,s)<0\), if \(m\ge0\) through each launch's first crossing, \(Z(s,t)\) there is at least \(R_x(0,s)\). Thus the set \(A\) of launches ever reaching \(B_->0\) obeys \(\int_A R_x(0,s)ds\le 8\pi G T N_0\sup(e^S/R^2)\). If \(R_x\ge v_0>0\), divide by \(v_0\) to bound its proper width. Every two-way opening on those rays must first meet this inward-sign condition, so the same bound applies to its launches. This is not a one-ray no-go; it weakens as \(R_x\to0\), and needs regular bounded coefficient and the mass assumption. The stronger, measured spatially weighted local norm integral can replace the global budget.

\newpage

## 2. Initial multi-launch cost on reconstructed geometry

On the time-symmetric launch slice with zero flux, \(S=S_t=R_t=0\), the derivative of the affine slope along its own ray is \(d_{\rm own}=-8\pi G R\rho+8\pi G Q/R^2\). The opposite slope along the same ray has derivative \(d_{\rm cross}=d_{\rm own}-2R_{xx}\) at the slice. This follows either by differentiating the slopes or by using the mixed equation and the Hamiltonian constraint. In particular a stationary compactness minimum, \(F_x=0\) and \(R_x>0\), gives the CP238 equality of these derivatives, not a new premise away from that point.

If both derivatives must be at least \(d_0\ge0\) throughout \(I\), the Hamiltonian constraint yields the exact pointwise condition
\[
 8\pi G Q \ \ge\ R(1-F)+R^2[d_0+2(-R_{xx})_+] .
\]
Indeed \(8\pi G R\rho=(1-F)/R-2R_{xx}\); taking the smaller of own and cross derivatives leaves precisely the inward curvature penalty. On an initially near-compact interval \(R\ge R_0\) and \(F\le f<1\), integration and \(|Q|\le n\) then give
\[
 |I|\,[R_0(1-f)+R_0^2d_0]\ \le\ 8\pi G N_0 .
\]
Unlike the finite-time launch count, this necessary condition for uniform **initial** improvement remains nontrivial when \(F\to0\). It concerns the actual constrained slice, not arbitrary independent choices of \(Q,\rho,F\). It does not guarantee such an interval exists or persists. If bounded second derivatives do hold, the local CP238 Taylor argument can still be applied sphere by sphere.

## 3. Executed checks and failure conditions

I used the exact CP238 copy of CP233's coupled solver, switched contact off, and tested its smooth time-symmetric analytic profiles (theta 0.35 and 0.65) and vacuum. Tested 251, 501 and 1,001 launches in each direction, \(I=[1.45,2.45]\), \(T=0.12\), grid spacings 0.004, 0.002 and 0.001, RK4 step one quarter of spatial spacing. These controls are not the positive-reference CP237 near-marginal family. The code reconstructs \(Q\) independently from the raw spinor components, integrates opposite-family slope changes directly, and independently checks the shrinking-domain charge flux and spatial mass gradient.

| Profile | Finest cross-ledger residual | Integrated angular gain, incoming / outgoing | Global norm bound, incoming / outgoing |
|:--|--:|:--|:--|
| Vacuum | \(1.75\,10^{-11}\) | 0 / 0 | 0 / 0 |
| theta 0.35 | \(8.16\,10^{-11}\) | 0.00424645 / 0.00246826 | 0.02347419 / 0.01979090 |
| theta 0.65 | \(2.32\,10^{-10}\) | 0.02158409 / 0.01375405 | 0.06415170 / 0.05446120 |

The nonzero-profile cross-ledger defects decrease across all three resolutions; angular gains agree within \(10^{-9}\). Fine-grid charge-flux defects are below \(9\,10^{-16}\); mass-gradient defects are below \(4.3\,10^{-6}\) and are not monotone under refinement, so no mass convergence rate is claimed. No same-event two-way opening was sampled. Treating \(D_-\) as the coordinate derivative \(B_-\) on the **opposite** ray would omit a conformal transport term; using the CP239 flat single-ray form here would also miss the geometric term. Neither is used.

**Next discriminating experiment.** Rebuild the CP237 near-marginal positive-frequency profile and compute the actual first-crossing norm, mass and launch-weight ledgers. Compare their measured values against the global and local bounds before another expensive mode search. These conditions only screen launch bandwidth and local onset. They do not show collapse reversal, sustained expansion, ordinary stellar formation, or geodesic completeness.

**Reproduction.** NumPy and SciPy; run \`OPENBLAS_NUM_THREADS=1 python check.py > replay.json\` and compare to \`result.json\`. \`prior233.py\` is the exact CP238 blob 914d1e0b36f9f6abe3e77996979909a095191b31. See \`PREREG.md\`. Relevant scope and prior outcomes: [#14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14), [CP237](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/258), [CP238](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/259), [CP239](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/260).
