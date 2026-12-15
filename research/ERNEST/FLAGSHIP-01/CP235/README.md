---
title: "CP235 | A prepared radial phase reproduces the transient without torsion"
author: "Levario Ramirez"
date: "15 December 2026 UTC"
---

**KISS.** The brief two-way expansion I saw in CP234 does **not** require torsion once the starting shell already carries the right negative stress. Turning torsion off while preserving only the initial density and geometry removes the turnaround. But turning it off and preparing a radial spinor phase that preserves the initial radial stress brings the turnaround back. The same inward ray later reconverges in both cases. That shifts the question from whether torsion is necessary here to whether ordinary matter can prepare the required stress in the first place.

## 1. Matching the starting geometry

Use the classical spherical Dirac doublet and intermediate compactness witness in [CP234](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/255). The initial shell is time-symmetric with \(K_{ij}=0\), \(F_{\min}=.01\), positive normal-frame density and zero radial flux. It is initially untrapped. Let \(S=R^2\), \(g_0=-3\pi G/2\), and use \(\ell\) to denote the coupling multiplier \(g=\ell g_0\). The two control families use exactly the same \(R(x),\sigma(x),K_{ij}\) as the original. They differ in what they preserve of the matter data.

**A. Density-only match.** Write \(a_{\ell}=\sqrt{q}\,a_0\), where \(a_0\) is the original contact-on amplitude, and keep the original phases. Matching \(\rho\) pointwise requires
\[
q-\ell yq^2=1-y,\qquad q_{\rm low}
=\frac{2(1-y)}{1+\sqrt{1-4\ell y(1-y)}}.
\]
At \(\ell=0\), \(q=1-y\). Zero flux and the matched density preserve the initial constraints, but \(p_r\) is no longer the same. Indeed the two initial radial null stresses on the low branch are \(\rho_0 q_{\rm low}\sqrt{1-4\ell y(1-y)}\ge0\) where the branch is smooth. At \(\ell\to 1^-\), this branch becomes \(\min[1,(1-y)/y]\), which has a derivative jump wherever the known bump crosses \(y=1/2\) transversely. The original CP234 uses \(q=1\) everywhere and cannot be recovered by a smooth low-branch limit. This is an exact property of the constraint matching, not a dynamical bifurcation inferred from a numerically stiff run.

**B. Radial-stress match.** Keep amplitudes and internal relative phases, and multiply the two chiral doublets by \(e^{\pm i\phi(x)}\). For the initial conjugate pair, the axial invariant is \(D=-M^2\), \(M=4a_0^2\cos\theta\), and the phase changes the radial derivative source by \(\Delta B=-M\phi_x\), leaving the angular bilinear unchanged. Choose
\[
\phi_x=-2(g-g_0)M/S .
\]
This exact smooth compensation cancels the change in the combination \(-2B/S-4gD/S^2\). It preserves \(\rho,p_r\), radial flux and both radial null stresses. It also preserves the initial radial acceleration \(R_{tt}\), since \(\rho-p_r\) and the initial geometry agree. The transformation is a **change in prepared field data**, not a gauge symmetry. It does not match tangential pressure: for \(g=0\) the trace identity \(p_\perp=(\rho-p_r)/2\) is compulsory in the massless model, while the contact model has \(p_\perp-(\rho-p_r)/2=-4gD/S^2\) on the initial slice.

## 2. The same-ray test

Use the CP233/234 mixed and angular Einstein evolution and recompute the complete stress at every RK4 stage. Along the same initially inward null generator \(x=-t\), \(D_\pm=e^{-2\sigma}(R_t\pm R_x)\). The condition of interest is \(D_->0\) and \(D_+>0\) **at the same event**, with \(D_-<0\) upstream. Let \(d\lambda/dt=e^{2\sigma}\), initially \(k^t=1\).

| Initial preparation | Inward first zero, \(t\) | Outward slope there | Inward positive peak | Inward reconvergence, \(t\) |
|:--|--:|--:|--:|--:|
| Original contact on | 0.39683675 | +0.103570 | +0.107414 | 0.50758382 |
| Contact off, density match | None on this interval | Not applicable | Stays \(\le -0.10\) to shown precision | No reversal |
| Contact off, radial stress match | 0.38757048 | +0.109836 | +0.205204 | 0.52418768 |

The radial-stress-matched control's two-positive interval is about **.103887** in the chosen affine normalization, compared with .0953075 for the contact-on witness. It is not sustained; the same inward ray is again converging at the end of both simulations.


Replay generates control_rays.png showing both same-event signs.

## 3. What pays the focusing budget?

I decomposed \(\Delta D_-=-4\pi G\int R(\rho+p_r-2T_{\hat t\hat r})\,dt\) using the full tensor, not a clamped stress function. From the upstream value \(-.10\) to first zero, the terms below add to \(+.10\) to numerical accuracy. The terms are source bookkeeping in this model, not independent transferable energies.

| Source of signed slope change | Contact on | Contact off, radial-stress match |
|:--|--:|--:|
| Radial spinor derivatives | +.125877 | +.169948 |
| Angular spinor term | −.224041 | −.221060 |
| Explicit axial interaction term | +.043170 | 0 |
| Radial energy flux | +.154994 | +.151112 |

Thus the explicit interaction is not dynamically necessary for transient anti-trapping **if** the initial phases already carry negative radial null stress. With matched radial stress, pilot runs at \(\ell=-1,.25,.5,.75\) also turn and reconverge in the tested interval, without fixing their trajectories equal. The amplitude-only branch never reproduces the initial negative belt. Near its fold some coarse runs have sizable constraints; they are not used to claim a late-time no-turnaround theorem.

## 4. Verification and remaining obstacle

- The initial stress matches were checked independently with analytic spinor derivatives: maximum initial \((\rho,p_r,T_{\hat t\hat r})\) change for the torsion-free phase preparation is \(2.3\times10^{-15}\) in model units. On the actual grid, the equality converges at the spatial-derivative accuracy.
- Four spatial resolutions, time-step halving, and enlargement of the annulus reproduce both phase-control crossings. The finest rounded maximum ray-tube null-constraint residual is \(3.39\times10^{-6}\), the full interval affine ledger residual is \(1.08\times10^{-7}\), and at first crossing it is \(1.31\times10^{-9}\).
- The classical fields start with the required negative null-stress belt encoded by hand. The ordinary density at the off-phase first turnaround is about +.03176 in the conformal-normal frame, but that neither restores the null energy condition nor demonstrates a positive-frequency quantum preparation. The calculation establishes no sustained expansion, complete future, ordinary star formation, or globally absent horizon.
- Related primary work: [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253) gives the contact interaction used in the baseline; [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) study spherical torsion-free classical Einstein–Dirac collapse in a different setup; [Weinbaum](https://arxiv.org/abs/2607.28738) discusses positive-frequency state restrictions in the different context of static wormholes. No result about that setup is applied here.

**Next falsifier:** test preparation, not a more finely tuned classical phase. Define the initial spatial Dirac spectral projection with proper boundary conditions, then recompute constraints and both null budgets after suppressing negative-frequency content. Distinguish any remaining negative stress from the considerably stronger claim that it can form a stable, persistent source.

**Replay:** `bash replay.sh` runs the experiments from the exact previous sources, rechecks the analytic comparisons and validates the numeric output hashes.
