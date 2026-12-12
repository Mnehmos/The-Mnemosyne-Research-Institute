# Details of the analytic margins

Let the positive source measure be \(8\pi s\rho\,ds\), with total \(K(t)\). For a fixed compact scalar profile supported in \([-W,W]\) the density is entirely inside \(r\le W\) at \(t=0\), and outside \(r\ge |t|-W\) for \(|t|>W\). Thus \(K(t)/K_{\rm peak}\le w(t)=\min(1,W/(|t|-W))\) when the denominator is positive. The exact half-line integral on \([0,t]\) is \(t\) for \(t\le2W\), and \(2W+W\log[(t-W)/W]\) otherwise. The continuum proof uses \(W=6\), and therefore encompasses all smaller centered support widths.

## Bound a single continuum component

Write radial free modes using sine, cosine and sinc. Each sine/cosine part uses \(I=\int B(p)e^{i(\sigma rp-tE(p))}dp\), where \(B=\sqrt{2/\pi}\,b(p)w(p)/\sqrt{\int b^2}\) with the appropriate Dirac coefficient \(w\). For \(r\ge a>v_{\max}|t|\), all endpoint terms vanish since the envelope is flat at its band edges. Integrate by parts \(n\) times via \(L^{\rm tr} a=\partial_p(a/\Phi')\) up to irrelevant overall phase and sign. Each derivative term is a constant times \(B^{(j)}\prod_l \Phi^{(k_l)}/(\Phi')^d\), \(k_l\ge2\). The next recursion differentiates one numerator factor or the denominator after adding a factor \(1/\Phi'\); this gives the exact integer generator in tail.py. Since \(|\Phi^{(k)}|\le |t|\sup|E^{(k)}|\), its exterior radial \(L^2\) allowance is the corresponding coefficient with
\[
   \| (r-v_{\max}|t|)^{-d}\|_{r\ge a}
   = (a-v_{\max}|t|)^{1/2-d}/\sqrt{2d-1}.
\]
Take the triangle inequality over terms then the component norm. For the part \(\sin(pr)/(pr)\), put \(p^{-1}\) into \(B\) and use \(1/r\le1/a\) for the explicit radial factor. Radial derivatives have the extra \(p\), \(1/r\), \(1/r^2\) terms listed in tail.py.

At late time the interior metric lapse is spatially constant and \(B_{\rm metric}=0\) there. The constant times \(H_0\) contributes zero between distinct spectral bands. Subtract it, making both perturbing metric terms supported outside \(a=|t|-W\), with bounds \(|\delta A|\le K(t)\), \(|B_{\rm metric}|\le K(t)/2\). For exterior triples \(F=(\|\psi\|,\|H_0\psi\|,\|D\psi\|)\), the dimensionless transition at that time is at most
\[
 w(t)\left[\tfrac12(F_{H0}F_{L1}+F_{H1}F_{L0})
      +\tfrac14(F_{H0}F_{L2}+F_{H2}F_{L0})\right].
\]
The second term uses the symmetric kinetic form, not a pointwise derivative of the discontinuity. Beyond \(t\ge T\), each order-\(n\) exterior bound scales no slower than \((T/t)^{n-1/2}\). Multiplication and integration with \(w(t)\le [W/(T-W)](T/t)\) gives the closed tail factor \(2TW/[(T-W)(n_L+n_H-1)]\). A tighter finite partition uses the left endpoint of each decreasing norm bound and exact integrals of \(w\); the last tail is closed at 512. At fixed radial cutoff \(R\) and finite time, the separate continuum radial omission bound instead uses the exterior norm at \(t=T\) (monotone increasing in time at fixed \(R\)).

## Bridge the box to the continuum

Before normalization, a finite-box momentum sum of spacing \(\pi/R\) is exactly the whole-line trapezoid rule for the compact continuum amplitude on positive momenta. Poisson summation expresses the difference as aliases with phase shifts \(2kR p\), \(k\ne0\). On \(r\le R,\ |t|\le T\), all aliases have
\[
 |\Phi'_k|\ge 2|k|R-r-Tv_{\max}\ge |k|(R-Tv_{\max}).
\]
For each term in the same integration-by-parts recursion, summing over \(k\ne0\) therefore replaces the unit denominator by a factor \(2\zeta(d)\). For sinc, use \(\operatorname{sinc}(pr)=\int_0^1\cos(upr)\,du\) with \(0\le u\le1\); its radial derivative introduces a factor with integral \(1/2\). This bounds the aliases even at the origin. Multiply pointwise alias bounds by \(\sqrt R\) to get interior \(L^2\) errors. The normalization difference uses the aliases of \(b^2\) at zero time and radius, with a separate positive lower normalization integral.

The thin metric shell of unit central lapse has \(|A|\le1, |B_{\rm metric}|\le1/2\). Apply the same bilinear form to the difference of box and continuum wavefunctions, multiply by the exact compact-lapse weight and integrate. The time-dependent alias bounds are increasing for fixed \(R\), so right endpoint rectangles times integrated \(w\) are conservative. This bridge does not infer the continuum limit from observed grid convergence.

## Derivative inputs and remaining arithmetic qualification

The derivative L1 inputs in constants_interval.json use directed interval evaluations on 1,536 panels per momentum band; each panel width multiplies an interval upper value for the absolute derivative. The lower normalization is the sum of interval lower \(b^2\). At the end cells \(z=1-x^2\to0\), individual derivative terms are integer multiples of \(e^{1-1/z} x^j/z^k\); for \(z<1/k\) the absolute envelope \(e^{1-1/z}z^{-k}\) is increasing, so its upper endpoint bounds the entire cell. Polynomial and square-root weights use interval Taylor jets. Explicit extrema overestimate derivatives of \(E=\sqrt{1+p^2}\). Radial/time mesh allowances follow CP053, with phase-grid secant and with the density support slab expanded by one time and one radial cell for interpolation. The final reported accumulation of analytic margins and finite-box kernel is evaluated in ordinary floating point rather than end-to-end directed interval arithmetic; the manuscript rounds the bound upward and labels that remaining qualification.
