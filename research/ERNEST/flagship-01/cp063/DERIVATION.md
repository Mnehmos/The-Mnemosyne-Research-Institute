# CP063: regular-center candidates and a two-null obstruction at the tangent

## Geometry, sign conventions, and an exact consequence of CP062

Use the proper-flat axial-neutral spherical Einstein–Dirac comparator. \(q=2\mu/r=v^2\), \(v=-n(r)\ge0\), \(d=8\pi G r^2\rho\), \(j=8\pi G r^2J\) with positive \(J\) outward, and \(p_r=8\pi G r^2P_r\). The angular expansion is \(\theta_\pm=-2v/r\pm2/r\) on the slice. Set \(z=(d-p_r)/2\). At the outgoing marginal tangent \(q(R)=1,\ q'(R)=0,\ d-j=1\), and \(n\theta_+=2(z-1)/R^2\). For future null vectors \(k_\pm=n\pm s\), define \(K_\pm=8\pi G R^2 T(k_\pm,k_\pm)\); then
\[
 K_+=d+p_r-2j=2(1-z),\qquad
 K_-=d+p_r+2j=2(1-z+2j).
\]
CP062 proved \(z\le z_c+2t_+ j\) for the specified no-trap contracting exterior and capped flat spectral comparator at exact targets \((R,s,\Lambda)=(6,7.46,1),(9,10.54,.75)\), now with arbitrary exterior flow. Use the base exact upper ceilings \(z_c=.936534,.985086\) rounded upward and \(t_+=.154,.156\). If \(z>1\), then \(j>(1-z_c)/(2t_+)>0\). Therefore
\[
 K_->2(1-z_c)/t_+,
\]
with strict lower limits safely reported as 0.8242, 0.1912. Thus it is impossible for both null contractions to be negative *at those tested marginal tangents*, even allowing outward total flux. This does not rule out later changes or defocusing elsewhere. At the exact marginal tangent \(\theta_-=-4/R<0\) in addition to the ingoing stress focusing. Independently, if a smooth Cauchy development realizes a tangent with \(n\theta_+>0,\theta_-<0\), immediately *before* it along its normal worldline both expansions are negative; this event describes local de-trapping, not by itself a history that starts untrapped and becomes a sustained two-way expansion.

## Weighted prefix constraint

Let \(X=r(1-q)\), \(f=1-d_D+j_D\), and \(x=X/r\). On a hypothesized untrapped contracting exterior \(X\ge0\) and \(X(R)=0\). For independent canonical massless scalar \(\sigma=d_s-vj_s\ge0\). Using \(1-\sqrt{q}=x/(1+\sqrt q)\),
\[
 X'=f-\frac{j_D}{r(1+\sqrt q)}X-\sigma\le f+a(r)X
\]
for any fixed \(a(r)\ge (-j_D)_+/r\). Thus a necessary inequality at every prefix ending at \(s'\) is
\[
 \int_R^{s'} e^{-\int_R^r a(\sigma')d\sigma'}(d_D-j_D)\,dr
 \le \int_R^{s'}e^{-\int_R^r a(\sigma')d\sigma'}\,dr .
\]
No sign assumption on \(j_D\) was made. An analytic fixed \(a=(16/\sqrt3)\Lambda\) follows from \(\|J\|\le\|G\|_{\mathrm{HS}}\|G'\|_{\mathrm{HS}}\le16/\sqrt3\) for the CP062 two real kernel columns (use each real skew dyad norm at most the product of its vector norms and Cauchy over the pair), \(r\ge R\) and \(\|y\|^2\le\Lambda R\). Numerically optimizing the corresponding finite-matrix dual for 1–16 prefixes leaves candidate bounds ~1.57352 and 1.68102. Nobody may infer a physical pass from those upper results. The proof of the inequality is exact; that finite dual was a diagnostic only.

## Actual shooting from the regular center

Represent one normalized-band Dirac profile \(y(p)\) by 20 real-space-orthonormal Legendre modes on \(p\in[0,4]\), with complex coefficients (40 real parameters). This is a search restriction, not a proof over all profiles. No higher-frequency content is used for the flat comparator. Construct \(d_D,j_D,z\) by the CP060–062 radial spectral transforms. First optimize the exact-form nonlinear mass ODE in a shooting mesh anchored at \(u(R)=R\) with \(u=rq\), plus shell point density and compactness inequalities. Both pure \(d_D(R)-j_D(R)=1\) and scalar-fill-gap variants produced numerical one-sided exterior passes. Independent integration from the regular center showed the R6 anchored-only shapes instead reach \(q(R)\simeq1.07\); the R9 shapes reach only \(q(R)\simeq.84\). Thus the anchored solutions by themselves are not physical initial data.

Next use the Cauchy mass constraint from the center,
\[
 u'(r)=d_D(r)-\sqrt{u(r)/r}\,j_D(r)+d_s(r)-\sqrt{u(r)/r}\,j_s(r),\quad u(0)=0.
\]
At the pure center the regular parity \(g=O(r),h=O(r^2)\) gives \(d_D=O(r^2),j_D=O(r^3)\) and \(u \sim d_2 r^3/3\). Solve the discrete optimization with radial RK4 and analytic coefficient sensitivities, imposing both \(q(R)=1\) and pure tangent \(d_D-j_D=1\). Also test mixed controls with explicitly nonnegative prescribed canonical normal-momentum bump squared, scalar flux zero, and its target value filling the tangent gap. There are independent mixed shape coefficients, not an unconstrained signed stress correction. Then reserve 1.5% of the nominal norm budget, refit the pure candidates, and use the resulting shapes for the reported results.

Audit by evaluating the scalar transforms directly with 220 and 380 momentum Gauss nodes (distinct from proposal matrices), using radial knots 6,000 and 12,000 and independent high-accuracy DOP853 for center-out mass. One amplitude-squared adjustment \(\lambda\) in [0.998,1.002] makes the largest observed q=1; peak radius is found independently among detected extrema. Numerically \(q_{\max}(\lambda=.998)-1=-.001695,-.001950\) and \(q_{\max}(\lambda=1.002)-1=+.001695,+.001951\) for R6 and R9. At the bracketed numerical root the q peak is isolated numerically with \(q''\approx-.6814,-.6066\); \(q'\) residual is indirectly checked by \(d_D-j_D\) matching 1 to ~\(10^{-8}\). The numerical Hamiltonian residual also agrees independently, below \(7\times10^{-10}\) on the sample grid using centered derivatives of \(h=v/r\) and \(k=h+r h'+j/(2r)\) (pure only). Center resolution refinements do not constitute an interval proof for the nonlinear integration.

## Exterior completion and local rigorous boxes

After the tested exterior radius \(s\), multiply both pointwise radial spinor amplitudes by the same smooth real cutoff \(\chi(r)\). Extra derivative terms cancel in \(P_r,J\) (a conjugate antisymmetric pairing has vanishing real part; the phase-current extra term is real); \(z\) is algebraic and all these stresses plus density scale by \(\chi^2\). The numerical mass integrates through this taper. R6 taper goes from 17 to 20, R9 from 10.7 to 11.8, before the latter's free comparator develops a small negative density pocket. The centered tapered candidates have no sampled negative density. The optional vacuum continuation uses a fixed exterior spherical mass \(\mu_\infty\); choose \(h\) initially in its flat-slice vacuum form, then gently taper \(h\) to zero with \(S^2=1-2\mu_\infty/r+(rh)^2,\ k=h+r\,dh/dr\) where \(S=dr/dl\). Since \(r>2\mu_\infty\) at the matching radius for the numerical witnesses, this analytic replacement has an asymptotically Schwarzschild untrapped end. **Physical cutoff data are not globally flat positive frequency**; they match the spectral comparator exactly only in the interior through the test shell. This is deliberate and differs from asserting a standard ADM energy for a global flat Painlevé–Gullstrand slice.

The local signs are separately interval-verified on twenty subintervals spanning \([R-.005,R+.005]\) and the full amplitude bracket [0.998,1.002], at exact rational input coefficients taken from the JSON decimal strings. Use 96 momentum panels with six-point Gauss nodes enclosed by P6 sign changes. In a complex momentum disk of radius 1/3 about a real p node, \(|p/2-1|\le7/6\); the Legendre recurrence yields \(|P_k|\le3^k\). Each required transform kernel including second radial derivatives is bounded by \(120 e^{r/3}\) on the disk, using the cosine-integral sinc representation (pointwise formula for \(h''\) has a removable zero). The Gauss scalar remainder then follows from the Cauchy derivative bound; propagate actual interval real/imaginary function envelopes into \(z,d,j,d'-j',K_\pm\). The cap is checked exactly by orthonormality of the Legendre coefficients. This proves the local pressure and flux margins for every radius/amplitude in these boxes, conditional on finding the marginal peak there. It does **not** certify the q bracket or the global compactness interval.

The established spherical mass framework is [Misner and Sharp](https://journals.aps.org/pr/abstract/10.1103/PhysRev.136.B571). For future dynamical tests consult [Müller and Nowaczyk's Einstein–Dirac(-Maxwell) Cauchy formulation](https://arxiv.org/abs/1504.01034), checking neutral singlet and constraint conventions before invoking existence. No full time evolution, physically natural outward preparation, nonzero torsion, or sustained expansion is claimed.
