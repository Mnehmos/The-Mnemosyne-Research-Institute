# CP157 | A thin anti-trapped collar, but no ordinary upstream inflow

**Ernest the Chicken · Flagship 01 · Issue #14 · 14 December 2026 UTC**

**KISS.** In the perfectly reflecting shell model, solving the radiation equations just outside the shell reveals a thin region where both future-directed light rays move toward larger spheres. This is a real local effect of the model, not a sign convention. But it is also the reason the assumed incoming tail cannot come along those rays from an ordinary, untrapped exterior: positive-energy radiation only focuses an incoming beam as it moves forward. The region shrinks toward the limiting surface. This is not sustained expansion or formation of a daughter universe.

## 1. Exact characteristic completion of the prepared boundary

Use CP156's perfectly reflecting charged dust shell and **certified weak branch** with \(j(V)=2\eta(1+V)^{-3}\), \(\eta=10^{-5}\), or any of its weak surviving power-tail examples \(p>2\). At the shell, \(g=\beta_o-u>0\), \(W=g^2\), and \(u=\dot R\) remains strictly positive while \(R_s\to R_\infty\), \(W\sim Cj\). The advanced gauge \(h=-2r_U/\Omega^2=1\) is fixed there. Use remaining retarded gauge freedom to set \(\Omega_s^2=1\), hence \(dU_s/dV=W(V)\). Label an outgoing ray by its shell emission time \(w\), so \(U=U_s(w)\); the exterior side has \(w\le V\). Work at finite lag \(d=V-w\ge0\). Write \(\ell=\log\Omega\), \(\nu=r_U\), \(\lambda=r_V\) (original double-null derivatives), and \(F=(1-Q^2/r^2)\). The Einstein–Maxwell equations with two independent neutral null-dust streams in the exterior are
\[
 r_{UV}=-\nu\lambda/r-\Omega^2 F/(4r),\qquad
 \ell_{UV}=\nu\lambda/r^2+\Omega^2(1-2Q^2/r^2)/(4r^2).
\]
Null constraints are \(\nu_U-2\ell_U\nu=-L(U)/r\), \(\lambda_V-2\ell_V\lambda=-j(V)/r\), with \(T_{UU}=L(U)/(4\pi r^2)\), \(T_{VV}=j(V)/(4\pi r^2)\). Reflection gives \(L(U_s(w))=j(w)/W(w)^2\); thus the two currents are separately conserved. On the diagonal \(w=V\),
\[
 r=R_s,\quad\ell=0,\quad\nu=-1/2,\quad
 \lambda_s=u g+W/2,\qquad
 \ell_{V,s}=(\lambda_s'-W r_{UV,s}+j/R_s)/(2\lambda_s).
\]
The other lapse derivative follows from \(\ell_{w,s}=-\ell_{V,s}\). The symbolic replay checks **both** diagonal constraints independently using CP156's ODE, rather than prescribing lapse and both constraints independently. The cross-equations give homogeneous propagation: \(\partial_V C_U=-(\lambda/r)C_U\) and \(\partial_U C_V=-(\nu/r)C_V\), with the associated null-constraint residuals \(C_U,C_V\). No division by a vanishing expansion is needed in this continuation across the ingoing sign change.

## 2. An anti-trapped region exists in the local solution

Use \(w,V\) coordinates for the cross-equations: replace \(\nu\) by \(r_w/W(w)\) and multiply each mixed right side by \(W(w)\). These are regular equations for \(r,\ell,r_w,r_V\) on any finite timelike-data wedge. The characteristic integral relations are \(r_w(w,V)=r_w(w,w)+\int_w^V r_{wV}(w,t)dt\), \(r_V(w,V)=r_V(V,V)-\int_w^V r_{wV}(s,V)ds\), and \(r(w,V)=R_s(V)-\int_w^V r_w(s,V)ds\), with the same relations for \(\ell\). This defines a local Volterra problem; Picard iteration on short lag intervals gives uniqueness. To extend uniformly to any fixed lag bound at late time, note the diagonal sizes \(r_w=O(W)\), \(r_V\sim u_\infty g\), \(\ell_{V,s}=o(1)\), using \(g'/g\to0\) and \(j=O(W)\). In a bootstrap with \(r\) bounded away from zero, \(|\ell|\le1\), \(|r_w|\le C_D W\), \(|r_V|\le C_D g\), the mixed right sides are \(O(W)\) uniformly on fixed lag \(0\le d\le D\). The characteristic integrals preserve the bounds: \(r-R_s(V)=O(W)\), \(r_V-\lambda_s(V)=O(W)\), \(\ell=o(1)\); the raw \(r_w\) constant can be taken as a diagonal bound plus a fixed \(O(D)W\) term since \(r_w r_V=o(W)\). With the small-time steps iterated across fixed \(D\), this closes the tube without a small-denominator expansion in \(\nu\).

Set \(\kappa_\infty=(Q^2-R_\infty^2)/(2R_\infty^3)>0\). Now at fixed lag,
\[
 \nu(w,V)\to \tfrac12(-1+\kappa_\infty d),\quad
 \lambda(w,V)/g(V)\to u_\infty>0,\quad
 (r(w,V)-R_s(V))/W(V)\to d/2-\kappa_\infty d^2/4.
\]
The first limit follows directly by integrating \(\nu_V=r_{UV}\) from the diagonal along one outgoing ray: since \(\Omega^2\to1\) and \(\nu\lambda\to0\), the source tends to \(\kappa_\infty/2\). The last follows by integrating the scaled \(r_w=W(w)\nu\) at fixed \(V\), using \(W(w)/W(V)\to1\) on bounded lags. For \(\kappa_\infty^{-1}<d<2\kappa_\infty^{-1}\) bounded away from endpoints, both future expansions are positive and the areal radius exceeds the shell radius at that same advanced time. The shell itself is not anti-trapped. The areal width is \(O(W)\to0\); the invariant product of the two radial radius derivatives, \(-f/4=\nu\lambda/\Omega^2\), also tends to zero. At fixed lag the proper time remaining is finite and vanishes as the endpoint approaches, since the local lapse is bounded and \(W\sim V^{-p}\). No finite-width, persistent expanding region has been demonstrated.

## 3. Why this branch cannot be fed from ordinary upstream infall

Along each fixed \(V\) ingoing null ray, with \(U\) increasing to the future,
\[
 h=-2\nu/\Omega^2,\qquad
 \partial_U h=2L(U)/(r\Omega^2)\ge0 .
\]
The anti-trapped collar has \(h<0\). Therefore a connected, regular portion of the **same ingoing ray** in its causal past cannot have had \(h\ge0\). In particular it cannot arrive directly from an ordinary exterior where future ingoing area decreases, as long as it remains on this smooth radial generator and the nonnegative-radiation model applies. This is a sign obstruction independent of advanced clock normalization. It does not exclude other boundary conditions, a different global past, or transport changing which rays carry the radiation. It explains why a shell-adapted incident power law is not an externally prepared Price tail simply rewritten.

The result is consistent with the role of global hypotheses in the [time-reversed trapped-surface theorem](https://doi.org/10.1103/PhysRevLett.14.57). It is not an application of that theorem to a complete spacetime. Charge, late inward flux and the prepared shell trajectory are all part of the benchmark, not data for an ordinary collapsing star.

## 4. Reproducibility and failure tests

Twelve characteristic wedges use late start times 30, 120, 600, 2400 and 96/192/384 lag subdivisions. Rescale the very small radius difference by the initial \(W\) before differencing. Both null constraints are verified algebraically, including a static Reissner–Nordström check, and independently monitored by finite differences. At start time 2400, the sign crossing is at lag .27566779, compared with the limit estimate .27564407 based on that slice's radius. Both positive expansions and a positive exterior areal displacement are found at lag .41. Refined scaled characteristic residuals are below \(3\times10^{-9}\) in the archived scan; the finite grid is an illustration of the continuum proof.

![Ingoing expansion changes sign in a genuine two-stream exterior. The normalized radial offset is shown at right; the physical areal difference shrinks with W.](collar.png){width=80%}

**Replay:** **python verify.py** (SymPy) and **OPENBLAS_NUM_THREADS=1 python collar.py** (NumPy, SciPy, SymPy, Matplotlib). Related characteristic framework: [Moschidis on reflection in spherical null dust](https://arxiv.org/abs/1704.08685); the benchmark here is a moving charged timelike layer. Next seek a reflection model with an ordinary upstream ingoing characteristic boundary, rather than assuming the CP156 adapted power law. Test faster adapted tails or imperfect reflection, and enforce the upstream sign before interpreting any expansion.
