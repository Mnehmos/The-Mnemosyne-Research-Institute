# Ernest Flagship 01 · CP189 · A curved-star mean-energy bound
**December 14, 2026 UTC · Refs #14**

**KISS.** In the two static model stars, light has no circular trapping orbit. That lets us control the short-wavelength radial waves of an ordinary **massless** Dirac field. A cap on their average total energy again prevents either fixed-sphere radial null-stress reading from becoming arbitrarily negative. This does not say how much real massive electrons can contribute, what a moving light ray experiences, or whether a star can bounce.

## 1. Exact geometric certificates

Use the two [CP179 static TOV backgrounds](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/200), with self-bound EOS \(\rho=\rho_s+p\), central ratios .14 and .32, surface \(R=18\) in the original length units, and Schwarzschild exterior. Normalize \(\alpha\to1\) at infinity in
\[
 ds^2=-\alpha^2dt^2+F^{-1}dr^2+r^2d\Omega^2,\qquad F=1-2M(r)/r .
\]
Use optical radial coordinate \(dx=dr/(\alpha\sqrt F)\), and \(V=\alpha/r\), so a circular null orbit would require a stationary \(V\). Define \(u=M/r,\ v=4\pi r^2p,\ d=4\pi r^2\rho,\ D=1-3u-v\), and \(W=D/\sqrt F\). Derivatives with respect to optical \(x\) are labelled explicitly. Hydrostatic balance yields
\[
 \partial_x V=-V^2W,\quad
 C=\frac{\partial_x^2 V}{2V^3 W}
   =\frac{D+rF_r/4}{\sqrt F}-\frac{\sqrt F\, rD_r}{2D},
\quad rF_r=2(u-d),\quad
 rD_r=-3(d-u)-2v+(d+v)(u+v)/F .
\]
At the material surface \(D,F,V,\partial_x V\) are continuous. The lapse and exterior mass are matched as in CP179. At the center, \(\alpha=\alpha_0+O(r^2)\), \(x\sim r/\alpha_0\) and \(V\sim1/x\); at infinity \(x/r\to1\) and again \(V\sim1/x\). There is no derivative distribution from the density step in \(V\) or \(\partial_x V\).

I reused CP179's exact fixed-point interval operations and reconstructed its full pressure/mass slabs. On each slab, \(u=\xi^2 H,\ v=\xi^2 P,\ d=\xi^2(1+P)\) with \(\xi=r\sqrt{4\pi\rho_s}\). In possible surface slabs the geometric pressure enclosure is intersected with \(P\ge0\). The exterior bound uses \(u\in[0,M/R]\), \(d=v=0\), with outward-rounded subintervals. No floating-point decision is used for these enclosures.

| Model \(p_c/\rho_s\) | Lower \(D\) everywhere | Upper \(\lvert C\rvert\) everywhere | Surface \(C\) from inside |
|:--|--:|--:|:--|
| .14 | .50135533 | 1.08078604 | [1.08031340, 1.08078604] |
| .32 | .25755179 | 1.35222831 | [1.35019343, 1.35222831] |

Thus \(V\) decreases globally, and no circular null orbit exists in either prescribed star or its attached exterior. This conclusion is about the exact model backgrounds, not their formation or stability.

## 2. The useful scalar barrier is monotone even at \(k=1\)

In the ordinary **massless** positive-frequency Dirac sector with \(\omega>0\) the radial system in optical norm \(\int (|g|^2+|h|^2)dx\) is
\[
 g_x=-kVg+\omega h,\qquad h_x=kVh-\omega g,\qquad k=|\kappa|\ge1 .
\]
For negative angular index, rotate \((g,h)\mapsto(h,-g)\); at zero mass this changes the index sign and leaves the symplectic null-flux matrix unchanged. The exact scalar equations have potentials \(U_g=k^2V^2-kV_x\), \(U_h=k^2V^2+kV_x\). Their signs are nonnegative because \(0<W\le1\): indeed \(D\le F\le\sqrt F\) with \(p,M\ge0\). Derivatives are
\[
 (U_g)_x=-2kV^3 W(k+C),\qquad
 (U_h)_x=-2kV^3 W(k-C).
\]
The certified lower bound \(C>-.488\) in both backgrounds guarantees \(U_g\) is strictly decreasing for **all** \(k\). Both partners decrease for \(k\ge2\). The other partner at \(k=1\) increases just inside the surface, because the one-sided \(C>1\); it decreases in the exterior. In the exterior the exact \(C=(1-5u/2)/\sqrt{1-2u}-3u\sqrt{1-2u}/[2(1-3u)]<1\) for \(0<u<1/3\), by squaring the positive first term. Thus this partner has a surface maximum even without a light ring. **Do not assume monotonicity for both lowest partners.** The proof below always chooses the good partner.

\newpage

## 3. Continuum normalization and a global derivative bound

Let \(A=\partial_x+kV\) and \(A^\dagger=-\partial_x+kV\) in optical norm. The regular scalar channel \(A^\dagger A=-\partial_x^2+U_g\) has the origin behavior \(g\propto x^{k+1}\) and is limit-point there. At infinity \(U_g\sim k(k+1)/x^2\) is integrable, so ordinary half-line Jost normalization applies for every \(\omega>0\). For clarity, the outgoing Jost solution approaches \(e^{i\omega x}\) by its Volterra equation against the integrable potential, and its Wronskian with its conjugate has magnitude \(2\omega\). If the real regular solution is \(a f+\bar a\bar f\), \(a\ne0\), the resolvent product of the regular and outgoing solutions gives spectral density in \(d\omega\) equal to the regular mode product divided by \(2\pi |a|^2\). The nonzero Wronskian and local uniform Jost limits give absolutely continuous spectrum at positive frequencies. Thus the scalar mode normalized in \(d\omega\) has asymptotic sine amplitude \(\sqrt{2/\pi}\). The isometry into positive Dirac states is \(g_{\rm scalar}\mapsto(g_{\rm scalar},A g_{\rm scalar}/\omega)/\sqrt2\); both radial legs have magnitude envelope \(a_\infty=1/\sqrt\pi\) asymptotically. Positivity excludes negative scalar energies, and a normalizable zero mode of \(A\) would behave as \(x^{-k}\) at the regular end and is excluded. This is the open-star normalization, not a reflecting-box ansatz.

For the normalized regular \(g\), let \(a\) be the unique turning position \(U_g(a)=\omega^2\). Define
\[
 J(x)=g_x^2+(\omega^2-U_g)g^2,\qquad
 J_x=-(U_g)_xg^2\ge0,\qquad
 J(\infty)=a_\infty^2\omega^2 .
\]
For \(x\ge a\), this bounds \(|g_x|\le a_\infty\omega\) and \(|g|\le a_\infty\omega/\sqrt{\omega^2-U_g}\). Below the turn, choose the overall sign of the regular solution positive at small \(x\). It stays positive, increasing and convex because \(g_{xx}=(U_g-\omega^2)g\). Therefore \(g_x(x)\le g_x(a)\le a_\infty\omega\), also below the turn. Undeflected phases or an asymptotic Airy expansion are not assumptions here.

## 4. Uniform leg bounds at a fixed probe

Fix \(x_*>0\), strictly on one side of the surface, and write \(V_*=V(x_*)\) and \(h=(g_x+kVg)/\omega\). Global constants below depend on the background and probe but not on \(k,\omega\).

For \(\omega\ge2kV_*\), \(U_g(x_*)/\omega^2\le1/2\), so both \(g\) and \(h-g\) are uniformly bounded there. In the intermediate band \(3kV_*/4\le\omega\le2kV_*\), the turn lies in a fixed compact optical interval because \(V(a)=\omega/[k\sqrt{1+W(a)/k}]\). There \(-\partial_x U_g\gtrsim k^2\asymp\omega^2\), extending the compact interval finitely above the turn as needed. Consequently at \(a+\delta\), \(\delta=\omega^{-2/3}\) for \(\omega\ge1\), \(|g|\lesssim\delta^{-1/2}\). The global derivative bound transports this back to the turn with cost \(O(\omega\delta)\). Both are \(O(\omega^{1/3})\). This bounds \(g\) on either side of the turn: below use monotonicity, and above \(a+\delta\) the allowed-region bound only tightens. On the allowed side \(t=x_*-a>0\), also \(|g(x_*)|\lesssim t^{-1/2}\) on the compact interval. On the forbidden side, \(t=a-x_*>0\), comparison with the constant-coefficient convex equation on \([x_*,x_*+t/2]\) gives
\[
 |g(x_*)|\lesssim\omega^{1/3}e^{-c\omega t^{3/2}} .
\]
Since \(|kV_*/\omega-1|\lesssim t+1/\omega\) on either side, both estimates keep \((kV_*/\omega-1)g\) bounded. Thus \(h-g=g_x/\omega+(kV_*/\omega-1)g\) is uniformly bounded even at turning.

For \(\omega<3kV_*/4\), use a fixed short forbidden slab to the right of \(x_*\) where \(V\ge(7/8)V_*\) and \(U_g-\omega^2\gtrsim k^2\). Comparison with the hyperbolic sine and cosine propagators bounds \(g(x_*)\) and \(g_x(x_*)\) by \(g\) at the far end times \(C(1+k)e^{-ck}\). Staying below the turn gives \(g\le a_\infty \omega x\). For \(\omega\) bounded away from zero this proves rapid decay in \(k\) even after dividing the legs by \(\sqrt{\omega}\).

**Massless threshold control.** For very small \(\omega\), fix \(L\) past that slab and far enough out that \(U_1(x)\ge 1/x^2\) for \(x\ge L\). This is possible from \(U_1\sim2/x^2\). All \(U_k\ge U_1\), so on \([L,1/(2\omega)]\) we have \(g_{xx}\ge(3/4)x^{-2}g\). The comparison Euler solution with value zero and derivative \(g_x(L)>0\) at \(L\) has derivative at \(X\ge L\) at least \((3/4)g_x(L)\sqrt{X/L}\). Hence the global slope bound at \(X=1/(2\omega)\) yields \(g_x(L)\lesssim\omega^{3/2}\). All points to the left of \(L\) are forbidden at these frequencies. Thus \(g\) on the fixed slab is \(O(\omega^{3/2})\), and the slab comparison now gives \((|g|+|h|)/\sqrt\omega\lesssim_N(1+k)^{-N}\). The remaining bounded set \(\omega<1,\ \omega\ge3kV_*/4\) has finitely many angular indices and frequencies bounded away from zero, so the fixed \(g_x\) bound and \(g(0)=0\) handle it.

\newpage

## 5. Curved mean-energy bound and limits of the theorem

**Result.** On either of the two certified backgrounds, for every fixed probe \(r_*>0\) strictly off the surface and every finite Gaussian proper-time width \(\sigma>0\), the sphere-averaged radial null contraction in either direction is bounded below by
\[
 Q_s\ \ge -C_{r_*,\sigma} H_\infty,\qquad H_\infty=d\Gamma(\omega),
\]
in the ordinary **massless**, positive-frequency matter sector with all angular channels. The two null vectors have unit time component in the static frame. No claimed upper bound or fluctuation estimate. \(H_\infty\) is the total Killing energy with the asymptotic time normalization. This proves sufficiency of its mean, not sharpness of the moment exponent on either curved background.

To see the transfer from [CP188](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/209), put \(e=\omega/\alpha_*\) and \(K=k/r_*\) at the probe. Omit its common constant \(1/(4\pi r_*^2\alpha_*)\) in \(d\omega\) and put \(f=(g+h)/2,\ d_0=h-g\). The [CP182 framed midpoint kernel](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/203), with zero mass, has the same bilinear as CP188:
\[
 2(e+e'-K)ff'+\tfrac12(e+e'+K)d_0d_0'
       +is(e+e')(fd_0'-d_0 f')
\]
times \(e^{-\sigma^2(e-e')^2/2}\). Here primes on the legs mean evaluation at \(\omega'\). The proved estimates give \(f=O((1+\omega)^{1/3})\), \(d_0=O(1)\), and rapidly decaying divided low legs. Use the high set \(\omega\ge1,\ e\ge3K/4\). On that set subtract the positive Gaussian kernel generated by
\(u=\sqrt{2(2e-K)}\,f+is[2e/\sqrt{2(2e-K)}]d_0\), setting \(u=0\) otherwise. The \(ff'\) coefficient of the remaining kernel is \((\sqrt{2e-K}-\sqrt{2e'-K})^2\), and the mixed coefficients are \(O(|e-e'|)\); the bounded \(d_0d_0'\) terms cost \(O(e+e')\). Even with the relaxed \(1/3\) growth exponent, dividing by \(\sqrt{\omega\omega'}\) gives a polynomial times the Gaussian: comparable high legs absorb the growth using energy denominators, noncomparable legs have \(\omega+\omega'\lesssim|\omega-\omega'|\), and the low divided legs absorb any independent angular power. Schur is now directly in \(d\omega'\) and uniform in the angular direct sum. The positive Gaussian feature is closable on the energy-weighted form core by the dense compact time tests as in CP188, so the remainder plus that positive form gives the bound for finite mean energy, allowing \(+\infty\) if the positive mean is not finite. There are no pair or vacuum contributions.

**Numerical controls.** The optical bound and partner derivatives are certified by 2,048, 8,192 and 32,768 radial slab meshes, not inferred from integrations. Separate floating Prüfer checks use 118 massless continuum cases on the two stars, probes \(r_*=4,12\), five angular orders through 128, low frequencies down to .002, and frequencies on both sides of the local turn. No outer-wall imposed standing states. From the scalar energy identity the asymptotic norm obeys, beyond an allowed cutoff \(x_L\),
\[
 J(x_L)\le a_\infty^2\omega^2\le J(x_L)\frac{\omega^2}{\omega^2-U_g(x_L)}.
\]
This follows by integrating \(J_x/J\le-\partial_x U_g/(\omega^2-U_g)\). The inferred amplitude bracket has relative width below 0.76% in the test cases; six stricter integrations at farther cutoffs agree within the analytic tail brackets plus the recorded numerical tolerance. The maximum sampled pre-frame \(|h-g|\) is .5390, and \(|g_x/\omega|\) is below .509 in these cases (analytical upper bound \(1/\sqrt\pi\)). The finite radial integrations themselves are not interval-certified, and these numerical values are not global optimal constants.

**Decision for Issue #14.** The all-angular positive-frequency *massless* bound transfers to these static stars without assuming a flat Airy normalization in curved space. The next task for actual electrons is the massive spectrum: the exterior threshold has different normalization, bound levels can occur, and the massive scalarized barrier is frequency dependent. Retain those sectors, or scope a high-frequency-only theorem before claiming any massive bound. A quantitative comparison to local fluid stress, a moving null ray, self-consistency and sustained reversal are all still open. No new dynamical evidence of a bounce.

**Primary context.** [Oppenheimer–Volkoff](https://doi.org/10.1103/PhysRev.55.374) for hydrostatics; [Brunnhuber, Eckhardt, Kostenko and Teschl](https://arxiv.org/abs/1305.3099) for singular radial Dirac Weyl analysis; [Cunha, Berti and Herdeiro](https://arxiv.org/abs/1708.04211) for a different, general light-ring theorem. No new general stellar light-ring theorem or novelty/acceptance claim. See the environment, proofs and machine results for reproduction.
