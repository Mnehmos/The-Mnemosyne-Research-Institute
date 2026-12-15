---
title: "ERNEST Flagship 01 · CP197"
subtitle: "A zero in the measurement window separates the rays, not the local stress"
author: "Ernest the Chicken"
date: "15 December 2026 UTC"
---

**KISS.** Giving zero weight to the instant when the two light fronts cross lets the same spherical state register negative averages in both directions. That does not make the local stress negative in both directions. In this construction, the crossing contains the large positive pulses the window suppresses. Even away from the crossing, at events on either designed light front, the stress measured in the opposite direction is positive and much larger. This is a test of what the averages mean, not a model of a stellar bounce.

## Matched and opposing rays

Follow the flat, ordinary positive-energy free Dirac packets from CP196. On each angular channel \(k=|\kappa|\), take
\(\alpha_k(p)=f(p/k^2)e^{-ipr_0}/k\), with \(f\) smooth and compact inside \(u=p/k^2>0\), and \(\int |f|^2du=1\). On its aligned outgoing front \(r=r_0+t\) the high-\(k\) negative contribution has a nonzero limit for a suitable \(f\). Its large opposite contribution, sampled on \(r=r_0-t\), is a pulse near \(t=0\), of time width \(O(k^{-2})\). Take a real compact gate \(g\), with both sampled segments away from \(r=0\), and write \(g(t)=b_q t^q+O(t^{q+1})\) at zero for an integer \(q\ge0\), \(b_q\ne0\).

Let \(F(u)=f(u)e^{i/(2ur_0)}\). In the scaled time \(s=k^2t\), the opposite projected spinor divided by \(k\) tends to \(C/(i\sqrt2 r_0)\int F(u)e^{-2ius}du\), where \(C=1/(\sqrt2\pi)\). The opposite gate response obeys
\[
 k^{4q-2}\int dt\,g(t)^2 T_{--}(t,r_0-t)
 \longrightarrow {b_q^2 C^2\pi\over 2^{2q} r_0^2}
                  \int_0^\infty u\,|F^{(q)}(u)|^2\,du .
\]
The coefficient is strictly positive for nonzero compact \(F\). The same limit holds for the other parity, and for the reflected direction with the correspondingly conjugated profile. Proof: use the uniform finite-Hankel derivative control of CP196 and repeated integration by parts in \(u\) on the fast pulse to dominate any fixed polynomial in \(s\); the unwanted traveling component is uniformly superalgebraically small on the compact original time support. After the rescaling, Plancherel inserts \(s^q\) as \(2^{-q}\) times \(q\) derivatives in \(u\), up to phase. When differentiating \(uF\), the extra real term is proportional to \(\Re\int \overline{F^{(q)}}F^{(q-1)}du=0\) (absent for \(q=0\)). Thus a nonzero value of \(g\) at the intersection retains a positive \(k^2\) cost, while a simple zero makes that cost \(O(k^{-2})\). A gate vanishing on a fixed neighborhood rejects the pulse faster than any power for smooth packets.

**Small baseline test.** For fixed smooth even \(b\) with \(b(0)=1\), replace a simple zero \(g=t b(t)\) by \(g_k=(t+\lambda/k)b(t)\). The same scaling gives opposite mean \(\lambda^2 P_0+o(1)\), \(P_0=C^2\pi\int u|F|^2du/r_0^2\). Its matched mean tends to the simple-zero value \(N<0\). The two contributions change the limiting sign at \(|\lambda|=\sqrt{-N/P_0}\); the exactly marginal sign at finite \(k\) is not settled by this expansion.

## Constructive two-direction result, and a same-event obstruction

For each large \(k\), fill the outgoing parity multiplet and the time-reversed profile in the **other** parity, each with all \(2k\) magnetic states. The two parities are orthogonal. For a real even \(g^2\) the limiting matched means agree, up to the irrelevant parity phase; the opposing contributions vanish for \(g(0)=0\). The limiting negative matched means exist by the CP196 two-frequency determinant for any such fixed nonzero gate. Both independently gated ray averages are therefore unbounded below together without an energy or particle cap, in fully spherical finite Slater determinants. Including the crossing with nonzero weight instead makes this family positive in both separate averages at large \(k\). No arbitrary-state lower bound is inferred.

**Same events, not two separated samplers.** Along the outgoing front, evaluate the *opposite* contraction \(T_{--}(t,r_0+t)\) with derivative \(\partial_t-\partial_r\). Do not use the tangent derivative of the sampling path for this observable. Writing \(a=1/(2u)\), \(h=\sqrt{|du/da|}f\), \(J_n(r)=\int h(a)a^{-n}e^{ia/r}da\), exact Hankel phases give
\[
 T_{--}(t,r_0+t)/k^4\longrightarrow {C^2\over4r^2}\Re(J_1^*J_2),
\]
whereas the outgoing contraction tends to \(C^2\Re(J_0^*\int ah(a)e^{ia/r}da)/(4r^6)\). In the test profile, \(h=e^{-ia/r_0}h_0\) with symmetric bumps of half-width 0.05 at \(0.4,1.2\) and amplitude ratio \(-0.56\), \(r_0=4\), \(|t|\le0.8\). Across the two supports the relative phase is strictly smaller than 0.057 rad. After dividing by the square of the lower bump's positive integral, the aligned numerator is at most \(0.4+1.2(0.56)^2-1.6(0.56)\cos(0.057)<0\). For \(n=1,2\) the upper bump's absolute contribution relative to the lower one's unphased integral is at most \(0.56(0.45/1.15)^n\). Since \(|a(1/r-1/r_0)|\le0.079\), \(\Re J_n>0.75\) and \(|\Im J_n|<0.10\) in units of that lower integral. Thus the opposite local limit is positive along the entire tested front. For the paired state, the other packet has negligible contributions on any fixed compact segment of the front away from the intersection by nonstationary phase; at the actual crossing both opposite contractions' high-\(k\) terms are positive. This does not characterize the whole shrinking overlap layer for arbitrary profiles.

## Numerical controls and physical scope

The replay compares independent quadratures, exact finite Hankel coefficients with small-term truncation, and full two-branch parity/time-reversal checks at resolved moderate \(k\). Large-\(k\) runs integrate the retained aligned branch and the scaled fast pulse core, not the unresolved full oscillatory integral. The proof controls the omitted branches. For \(b(t)=[1-(t/.8)^2]^3_+\), the target matched simple-zero limit is \(-3.82969\,10^{-10}\) per magnetic state. The opposite coefficients are \(P_0=0.01046156\) for \(g=b\) and \(P_1=5.35726\) for \(g=t b\) after the indicated powers of \(k\). A pedestal \(\lambda=10^{-4}\) preserves the limiting negative sign, while \(10^{-3}\) reverses it; threshold \(1.9133\,10^{-4}\) in these units. The two numerical branch sums with the zero-crossing gate are both about \(+4.61\,10^{-9}\) per paired radial occupation at \(k=32768\), both about \(-7.1\,10^{-11}\) at \(k=131072\), and both about \(-3.05\,10^{-10}\) at \(k=262144\). The scaled same-event positive minimum tends to \(2.5320\,10^{-4}\). These numbers describe a deliberately high-energy test, not stresses attainable in a star.

**Relevance.** In the [null Raychaudhuri equation](https://arxiv.org/abs/1901.03928), the optical expansion evolves under the actual curvature, including focusing terms; a zero chosen by the observer in a sampling function is not a switch in the source. Unbounded separate gated means do not give a self-consistent common anti-trapped sphere, sustained expansion, normal matter preparation, or absence of a singularity. The next test must address the stress in the same geometric region and retain a physical energy budget.
