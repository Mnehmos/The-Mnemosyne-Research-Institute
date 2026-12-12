# CP053 kernel and mesh allowance

For conserved massless spherical scalar data use the conventions of CP052:
\[
 B=m/r,\quad m'=4\pi r^2\rho,\quad A'=(m/r^2)+4\pi r\rho,\quad
 A(\infty)=0.
\]
Integration by parts gives the useful exact sign and normalization:
\[
 -A(r)=B(r)+2\int_r^\infty m'(s)/s\,ds.
\]
This implies \(-A(r)\ge B(r)\ge0\), with \(-A\) monotonically decreasing outward. Its central value \(K(t)=8\pi\int_0^\infty s\rho\,ds\) is the maximum magnitude of the metric coefficients at that time. A compact free scalar pulse of width W obeys \(K(t)\le 2E/(|t|-W)\) outside \(|t|>W\). At t=0 an actual pulse is entirely inside r<=W, hence K_peak >= 2E/W. Dividing gives a shape-uniform upper W/(|t|-W) on the fraction of peak lapse at large time, capped by 1. Use the maximum of this upper on each time mesh cell to weight the interpolation majorant and its analytic errors. The basis witness's distant lapse does not dominate its sampled central peak.

Let \(L_A,L_B\) be the radial bilinears for the normalized, freely evolved high and low envelopes with perturbation \(V=\{A,H_0\}/2-\{B,D\}/2\). Integrating the source rather than the metric gives
\[
 \frac{c}{G}=-i\int dt\int dr\,[L_A A+L_B B]
   = \int dt\int dm(s)\,\frac{2}{s}\,{\cal K}(t,s),\qquad
 {\cal K}=-i\left[\frac{s}{2}\int_s^R\frac{L_B-L_A}{r}\,dr
                         -\int_0^s L_A\,dr\right].
\]
The measure \(2\,dm/s=8\pi s\rho\,ds\) is nonnegative and integrates to \(K(t)\). If \(s\ge R\), extend the kernel by zero: the shell produces only a spatially uniform lapse inside the box, which has zero disjoint-band matrix element. The kernel equals the instantaneous Born amplitude per unit central lapse for a thin mathematical shell: \(A=-1,B=0\) inside it, \(A=-s/(2r),B=s/(2r)\) outside it. This thin shell is only a positive-measure building block, not proposed as ordinary conserved evolving matter. Hence for any phase and any allowed actual driver,
\[
 \operatorname{Re}(e^{-i\theta}c/G)\le
 K_{\rm peak}\!\int_{-T}^T\!\max\left\{0,\sup_s\operatorname{Re}(e^{-i\theta}{\cal K})\right\}dt .
\]
An angular mesh of \(n\) phases costs only a final factor \(\sec(\pi/n)\). This bound optimistically permits arbitrary nonnegative density with \(P_r=\rho\) at each time, so time-domain conservation need not be imposed to get the upper bound; every actual compact scalar maintains conservation.

## Error allowances used by envelope.py

For the time second derivative, take a common rotating frequency in the gap between the support of the two free energy bands. Let the spectral extrema be \(E_L^-,E_L^+,E_H^-,E_H^+\), and max momenta \(p_L^+,p_H^+\). For any normalized packet within a band the \(D\) derivative norm is bounded by \(p^+\): the upper sine block has the gradient norm exactly, and integration by parts of the lower Sturm–Liouville operator \(-\partial_r^2+2/r^2\) with \(h'(R)=-h(R)/R\) gives the bound, also for superpositions. For a unit shell the Hilbert space matrix-element bound is
\[
 V_*=(E_L^++E_H^+)/2+(p_L^++p_H^+)/4.
\]
Here \(|A|\le1, |B|\le1/2\). Two time derivatives are therefore bounded by \(V_*(E_H^+-E_L^-)^2\), expanding the derivative into products of the shifted frequency factors.

For radial derivatives define \(z=(L_B-L_A)/r\). Differentiation gives \(|{\cal K}_{ss}|\le (|z|+|L_A'|+|L_B'|)/2\). Mode derivative bounds follow from \(g\propto\sin(pr)\) and \(h\propto\cos(pr)-\operatorname{sinc}(pr)\), with \(\operatorname{sinc}(x)=\int_0^1\cos(ux)du\). For any undifferentiated mode component \(F(0)=0\), \(|(F/r)^{(j)}|\le\sup|F^{(j+1)}|/(j+1)\), directly from \(F/r=\int_0^1 F'(ur)du\). Distribute derivatives by the product rule to obtain the implemented bounds for \(L_A,z\) and \({\cal K}_{ss}\).

Each prefix/suffix integral uses composite Simpson with an optional terminal trapezoid. For integrand \(F\) the absolute quadrature allowance is \(Rh^4\sup |F^{(4)}|/180+h^3\sup |F''|/12\); propagate through the kernel at a cost \(R/2\) for \(z\). Connect neighboring radial and temporal nodes by linear interpolation; the separate second-derivative terms are \(h_s^2\sup |{\cal K}_{ss}|/8\) and \(h_t^2\sup |{\cal K}_{tt}|/8\). At each time node take the maximum over sampled radii and zero; its linear interpolation bounds the bilinearly interpolated phase projection. Integrating this linear majorant exactly gives the trapezoid used in envelope.py, plus the analytic allowances and angular secant. These are analytic quadrature and interpolation errors on a specified **finite-box** first-order model, not interval-certified roundoff. No omitted infinite-time tail is enclosed.
