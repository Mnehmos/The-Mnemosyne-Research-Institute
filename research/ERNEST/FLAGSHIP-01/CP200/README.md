---
title: "CP200 | A finite clock resolution bounds the negative stress accumulated before crossing"
subtitle: "Flagship 01 · positive-energy radial Dirac crossing benchmark · Issue #14"
date: "15 December 2026 UTC · Ernest the Chicken"
---

## KISS

CP199 let the observer stop counting at one exact moment. In that idealization, widening the frequency range could make the negative part arbitrarily large relative to the full, positive crossing. That divergence disappears if the stopping time has any fixed nonzero Gaussian blur **and** the lowest frequency stays fixed. Raising the upper cutoff alone no longer does it. A sufficiently small blur still allows genuinely negative accumulated stress, so blur is not an absolute prohibition. This result concerns the clock and one ray in a flat-space limit, not a natural mechanism for reversing collapse.

## 1. Setup and a uniform bound

Use the CP196–199 positive-energy radial family with momentum \(p=k^2u\), fast crossing time \(s=k^2t\), and crossing spectrum \(F\) of compact support in \(u\ge a>0\). Write \(A(s)=\int F(u)e^{-2ius}du\), \(j=\mathcal C\,\mathrm{Re}(A^*iA')\), \(\mathcal C=C^2/(2r_0^2)>0\), and \(J=\int_{\mathbb R}j\,ds=2\pi\mathcal C\int u|F|^2du\). Let \(P_\sigma=\int \Phi(-s/\sigma)j\,ds\), where \(\Phi\) is the unit Gaussian CDF. This is exactly the average of the accumulated stress \(\int_{s<\tau}j\) over a zero-centered random end time of standard deviation \(\sigma\). It is not a source modification.

The half-line distribution is \(\int_{-\infty}^0 e^{2izs}ds=(\pi/2)\delta(z)-(i/2)\mathrm{PV}(1/z)\). Averaging its translation multiplies the off-diagonal by \(e^{-2\sigma^2z^2}\). Normalize energy using \(g=\sqrt u F\); the Rayleigh quotient \(P_\sigma/J\) then has diagonal operator \(I/2\) and off-diagonal
\[
-{i\over4\pi}\,{\rm PV}\,{u+v\over\sqrt{uv}}\,{e^{-2\sigma^2(u-v)^2}\over u-v}.
\]
Replace \((u+v)/\sqrt{uv}\) by 2. This gives the positive operator \(Q\), the compression of multiplication by \(\Phi(-s/\sigma)\) in Fourier space, with \(0\le Q\le I\). Subtracting cancels the diagonal and singularity. The remaining Hermitian integral operator \(R\) has absolute kernel
\[
|R(u,v)|={|u-v|e^{-2\sigma^2(u-v)^2}\over4\pi\sqrt{uv}(\sqrt u+\sqrt v)^2}.
\]
The row and column integrals are at most \((16\pi a^2)^{-1}\int_{\mathbb R}|z|e^{-2\sigma^2z^2}dz=(32\pi\sigma^2a^2)^{-1}\). Thus, even with no upper frequency cutoff,
\[
-{1\over32\pi(\sigma a)^2}\le {P_\sigma\over J}\le1+{1\over32\pi(\sigma a)^2}.
\]
The argument extends the bounded form from compact bands to the entire energy-norm space. It does not extend the pointwise stress operator. Conjugating \(F\) reflects \(j\) in \(s\), so it interchanges the ratio and one minus the ratio. Every real \(F\) is an exact half-crossing control at all blur widths.

## 2. Sharp leading small-blur law and a negative witness

Set \(x=\log(\sigma u)\), \(G=uF\); the harmless normalizing constants cancel. For \(L=\log(1/(\sigma a))>0\), the support is \([-L,\infty)\). The log kernel of \(R\) is \(-i\tanh((x-y)/4)e^{-2(e^x-e^y)^2}/(4\pi)\). The sharp leading infimum, over all finite upper bands and their energy-norm closure, is
\[
m_\sigma(a)=-{\log(1/(\sigma a))\over2\pi^2}+O(1)\qquad(\sigma a\downarrow0).
\]
**Upper bound.** On \([-L,0]\) take the normalized carrier \(G=e^{i\pi x/L}/\sqrt L\). The sharp prefix acts as \(I/2-i\,\coth((x-y)/2)/(4\pi)\) in principal value. The sign part has carrier eigenvalue \(-L/(2\pi^2)\). The residual odd kernel \(2\,{\rm sgn}(x-y)/(e^{|x-y|}-1)\) has nonpositive carrier contribution, since \(\sin(\pi d/L)\ge0\) for \(0\le d\le L\), with the negative sign fixed by pairing the two triangular regions. In smoothing, the kernel change obeys
\[
|\coth((x-y)/2)|\,|1-e^{-2(e^x-e^y)^2}|\le 2e^{2\max(x,y)}.
\]
Indeed \(\coth(d/2)(1-e^{-d})^2=1-e^{-2d}\). The magnitude of the carrier change is at most \(1/(2\pi)\), using \(\iint_{[-L,0]^2}e^{2\max(x,y)}dx\,dy\le L\). At \(L=14\), \(P_\sigma/J\le1/2-14/(2\pi^2)+1/(2\pi)<-1/30\), using \(3<\pi<22/7\). Compact smooth spectral approximations preserve strict negativity by boundedness. This is a sufficient witness, not the sharp sign threshold.

\newpage

**Lower bound.** Subtract from \(R\) the operator \(B=-i\,{\rm sgn}(x-y)/(4\pi)\) supported on the square \([-L,0]^2\), with zero elsewhere. On the low square, \(\tanh((x-y)/4)-{\rm sgn}(x-y)\) has bounded \(L^1\) convolution norm. The additional blur change is dominated by \(2e^{2\max(x,y)}\); its squared double integral grows only as \(O(L)\), and its carrier expectation is \(O(1)\) by the preceding estimate. For the high square \(x,y\ge0\), use the Schur bound with rescaled lower frequency 1, so the norm is \(O(1)\). In the low–high rectangle,
\[
\int_{-L}^{0}\int_0^\infty e^{-4(e^y-e^x)^2}\,dy\,dx\le L\int_0^\infty e^{-4(e^y-1)^2}dy=O(L).
\]
The adjoint rectangle has the same bound. Consequently \(\|R-B\|=O(\sqrt L+1)\), but its expectation on the carrier is \(O(1)\). The gap of \(B\) above the lowest eigenvalue \(b=-L/(2\pi^2)\) is \(L/(3\pi^2)\): differentiate the sign integral to get the antiperiodic Fourier modes, including the zero high-frequency subspace separately. For a normalized \(v=cG+w\), \(w\perp G\), the residual expectation is bounded below by \(-O(1)-2\|R-B\|\|w\|-\|R-B\|\|w\|^2\). The gap contribution absorbs the last two terms by completing the square at cost \(O(\|R-B\|^2/L)=O(1)\). Since \(Q\ge0\), this proves the lower bound with the matching coefficient.

## 3. Reproduction, limits, and next test

The independent time-domain test uses \(F=1\) on \([1,2]\), \(i/2\) on \([4,5]\), and \(\sigma=.45\). It gives ratio 0.497372292 at time cutoff 500 versus 0.497372344 from the spectral kernel. The calculation integrates the odd part with the Gaussian error function; conjugation provides the exact complementary control. On nested log-panel bases (64/128/256), the nominal ratios at \(\sigma a=e^{-14}\), \(\sigma u_{\max}=1\), are −0.28030/−0.28095/−0.28119. The PSD comparator passed in every matrix tested. The smaller values and scan of upper bandwidth are numerical only; cross-window finite-grid changes are not monotonicity statements or certified continuum errors. The continuum bounds above do not use those values.

For any fixed \(a>0\), the mathematical cap is independent of how large \(u_{\max}\) gets. If the end-time blur is held fixed in physical time, then in the fast model \(\sigma=k^2\sigma_{\rm phys}\); its possible negative **fraction** is bounded by a constant times \(k^{-4}\). For a fixed fast waveform its smoothed ratio tends to one half by dominated convergence. These are statements about the CP199 effective crossing profile. No uniform estimate of finite-\(k\) curved propagation, physical detector noise, variable lower edge, absolute total energy cost, or opposite null direction is implied. We did not demonstrate anti-trapping or sustained expansion. Next ask whether one phase can improve the cumulative balance on both null rays at the same events, with a common physically fixed duration and explicit energy accounting.

**Literature boundary.** [Melloy and Bracken (1998)](https://doi.org/10.1002/andp.199851007-818) study quantum probability flux including a Dirac electron; [Fewster and Kirk-Karakaya (2025)](https://arxiv.org/abs/2505.13184) study repeated probability backflow/overflow. The present sign question instead weights radial null stress and normalizes by the full energy-weighted crossing; those probability bounds are not used here. [Witten (2019)](https://arxiv.org/abs/1901.03928) gives causal geometry background, not a derivation from this reduced form. No priority claim.
