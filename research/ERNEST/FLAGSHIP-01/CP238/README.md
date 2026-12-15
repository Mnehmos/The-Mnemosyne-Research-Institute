# CP238 | A pointwise route to negative stress, not a collapse reversal

**Flagship 01 • Independent research checkpoint • 15 December 2026 UTC**

## KISS

**A positive-energy classical Dirac field can have arbitrarily negative radial null stress at one point while keeping the ordinary energy density at that point fixed and positive.** In a flat spherical box, the exact growth is logarithmic in the number of allowed modes. The construction needs ever shorter wavelengths. It does not show a long-lived negative source or a net opening along an inward light ray.

We then asked whether this short-wavelength route survives the gravity it must create. A frozen model crossed the immediate-defocusing threshold at high cutoff. The tested self-consistent positive-frequency reconstructions did not retain that property at their own most compact sphere. No verified two-way collapse reversal was produced. These are scoped tests, not a universal obstruction.

## 1. Flat-box statement and proof

Consider the regular radial sector inherited from [CP237 / draft #258](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/258), with reference box length \(L\), a fixed interior radius \(s_0\), no contact term, and positive massless Dirac frequencies \(k_n=n\pi/L\). This is the classical conjugate chiral pair, not a quantum Fock-state result. Fix total reference proper energy \(E>0\) and any finite real ordinary density \(\rho_*\) at \(s_0\). The largest \(Q/E\), where \(Q=4\,\mathrm{Im}(\bar a b)\), obeys
\[
 \sup_{\rho(s_0)=\rho_*}\frac{Q(s_0)}E=\frac{\log N}{16\pi^2}+O(1),\qquad
 \rho+p_r=2\rho-\frac{2Q}{s_0^3}.
\]
The leading coefficient uses the archive's angular and energy normalization. Only a point value is unbounded in this experiment.

**Construction.** Write energy-normalized coefficients as a unit vector \(z\). For real evaluation rows \(u_n=C\sin(k_ns_0)/\sqrt{k_n}\), \(v_n=C[\sin(k_ns_0)/(k_ns_0)-\cos(k_ns_0)]/\sqrt{k_n}\), \(C=(16\pi L)^{-1/2}\), the local angular bilinear is \(Q/E=4\operatorname{Re}[(uz)^*(vz)]\). Ordinary density per unit energy is \(4/s_0^2\) times the real part of the same two field evaluations multiplied by the corresponding energy-weighted rows \(u_\omega=k_nu_n,v_\omega=k_nv_n\).

Project the evaluation rows off the two energy-weighted rows. Their squared norms retain \(\log N/(32\pi^2)+O(1)\): the weighted Gram matrix has diagonal of order \(N^2\), and cross-products are only \(O(N)\); the oscillatory cross-term of \(u,v\) stays \(O(1)\). Add the two normalized projected rows and normalize their sum. This makes ordinary density zero and produces the stated leading angular term. A rotation of order \(1/[N\sqrt{\log N}]\) towards the weighted rows sets any fixed finite \(\rho_*/E\) by continuity and leaves the leading term unchanged. The rank-two unconstrained upper expression \(2(u\cdot v+\|u\|\|v\|)\) matches the leading coefficient. Full proof and controls are included in the ZIP.

At \(L=36,s_0=2,E=19.5,\rho_*=0.22\), the largest two tested sizes give slope **0.00634467** in \(Q/E\) per \(\log N\), versus \(1/(16\pi^2)=0.00633257\). Tests go up to 262,144 modes using a low-rank construction. The independent source-form calculation and the exact point-density target agree in the replay. A separate flat ray test at fixed \(\rho_*=0.12\) gives increasingly negative initial null stress (−0.0154, −0.0584 and −0.1013 at 16,384, 65,536 and 262,144 modes), while the best signed gain shrinks from \(9.05\times10^{-6}\) to \(3.00\times10^{-6}\). By time \(0.1\) the signed gain is negative (about −0.47 at the largest cutoff). This is numerical evidence for that sequence, not a universal ray bound.

## 2. What a pointwise opening would need to reverse a ray

At the compactness maximum of the time-symmetric untrapped slice (\(F=R_s^2\), \(R_{ss}=0\)), write \(\Lambda=8\pi GQ/[R(1-F)]\). Both affine radius slopes initially change, **along the same inward ray**, at \(d=(1-F)(\Lambda-1)/R\): their initial spatial derivatives vanish there. Suppose a regular family has \(F\to0\), \(\Lambda\ge1+\eta\) uniformly, bounded \(R\) away from zero and infinity, and uniformly bounded second derivatives of both slopes along the inward ray for time \(T>0\). At \(t=2\sqrt F/d\le T\), Taylor's formula gives \(D_->0\) and \(D_+>0\) for sufficiently small \(F\). This is a **conditional transient result**. A sharp UV spike does not imply the required uniform persistence or the existence of such a family.

\newpage

## 3. How the finite-band threshold moves

At fixed geometry require the point density \(\rho=(1-F)/(8\pi G R^2)\) that the constraint demands at a compactness extremum. Energy whitening yields two Hermitian local forms \(A\) for \(Q/E\) and \(D\) for \(\rho/E\). For a unit coefficient vector \(z\) with \(z^*Dz=d_\rho\),
\[
z^*Az\le \lambda_{\max}(A-\mu D)+\mu d_\rho.
\]
Minimize over \(\mu\). The supporting-line rule for the joint numerical range gives equality for feasible interior \(d_\rho\). Only four field and derivative rows are needed for this support calculation. This is an exact finite-matrix relaxation that does **not** impose the rest of the geometry. Dense cross-checks and target-density residuals are recorded.

| Upper reference frequency | Frozen ceiling on \(\Lambda\) at the CP236 compact sphere |
|---:|---:|
| 18 | 0.636480 |
| 48 | 0.820317 |
| 80 | 0.915966 |
| 112 | 0.980864 |
| 124 | 1.000361 |

The controlled basis result near 124 is barely above one and is not a universal cutoff. At the same frozen sphere a wider basis calculation finds \(\Lambda\approx1.049\) at cutoff 160. Moving the radius or changing the profile changes this boundary.

## 4. Self-consistent tests at the moving sphere

We varied smooth finite-mode data at fixed energy, followed the compact sphere as it moved, and re-solved the radius constraint and the initial positive-frequency projection after each trial. The analytic sensitivity accounts for motion of the extremum, \(\delta s_*=-\delta R_{ss}/R_{sss}\). Central differences independently checked this derivative on each accepted lineage. Unsuitable radius-turning profiles and unreliable derivatives were discarded.

- **Moderate-band searches:** accepted optimization reached **0.471255** at the most compact sphere (\(F=0.004009\)). No accepted ray ran through two positive slopes. There was no requirement of positive ordinary density throughout; a subset was negative away from the most compact sphere.
- **High-band attempt:** the cutoff-124 one-pass solve at box length 36 has a most-compact-sphere \(\Lambda\approx0.298\) after resolving competing nearby extrema. Coarser root selection falsely picked a different sphere. The one-pass state also acquires nonzero negative reference-frequency weight. In the fully reprojected short-box runs at upper frequency 124, frozen \(\Lambda\) values above one did not persist. The reconstructed \(\Lambda\) at the new compactness maximum was approximately **0.254–0.273**. Ordinary density at that sphere remained positive; regions away from it included negative ordinary density.
- **Causal checks:** Moderate-band angular optimization did not yield anti-trapping. In two high-band short-time tests to \(t=0.16\), grid spacing 0.0005 and annulus widening retained inward slopes below zero; the largest incoming slope was -0.08140. The broad null constraint residual was at most 0.00049 and the affine ledger mismatch at most 8.9e-07. Longer UV pilot windows are not used for a finding beyond the converged signs. All numerical runs here use finite boxes, model units, and a chosen initial positive-frequency reference. No quantum preparation, physical collapse onset, empty exterior fit, or sustained expansion is demonstrated.

**Next falsifier.** Optimize for a broad enough signed focusing gain, not a large point value: require \(\Lambda\!>\!1\) on a near-marginal constrained family while controlling derivatives and negative ordinary density in a neighborhood. The flat logarithm tells us exactly why increasing cutoff alone cannot settle that test.

**Primary context.** [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14); [Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) on spherical massless Einstein–Dirac collapse; [Weinbaum](https://doi.org/10.1103/g89c-gqyf) on positive-frequency fields on selected fixed wormhole geometries. Neither external result supplies the scope or the initial-value conclusion of these tests.
