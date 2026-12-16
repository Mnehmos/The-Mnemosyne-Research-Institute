# CP275: A standing-wave obstruction that complex states escape

**Levario Ramirez | 16 December 2026**  
**Scope:** Fixed periodic Dirac model. No regular stellar center, admissible collapse source, or evolved spacetime.

## Plain language

Earlier experiments established that pressure can change while the launch energy density and total particle number stay fixed. This test replaced the traveling reference with either of two standing waves. **A nearby real standing profile cannot make that change. A complex positive-frequency profile can:** a small component a quarter-cycle out of phase pays the energy cost without changing the pressure response at first order. The result persists after removal of the artificial half-period translation symmetry. It identifies a preparation constraint, not a way to reverse a star's collapse.

## 1. Setup and reference states

For fixed \(\mu=0\) or \(0.17\), put \(\gamma(x)=1+\lambda(\cos 2x+\mu\cos x)\) on the \(2\pi\)-periodic circle and \(H_\lambda=\left(\begin{smallmatrix}0&\partial_x+\gamma\\-\partial_x+\gamma&0\end{smallmatrix}\right)\). Use \(e_\lambda(\psi)=\operatorname{Re}(\psi^\dagger H_\lambda\psi)\), \(N=\overline{|\psi|^2}\), and \(B=\psi^\dagger\sigma_x\psi\), with normalized circle averages. Only positive spectral modes are used. Reality means fixed by componentwise conjugation in this real representation; a globally rephased real state is treated as equivalent.

CP274's \(\cos 3x\) did not couple the \(p=\pm1\) reference doublet. In this case the compressed first derivative onto that doublet has diagonal zero and off-diagonal \(v_1^\dagger\sigma_x v_{-1}/2=(1+i)/(2\sqrt2)\). The optional \(\cos x\) adds no doublet entry. The splitting slopes are therefore \(\pm1/2\). The real operator commutes with the reflection \(\sigma_x\psi(-x)\); each reflection sector contains a simple eigenvalue at \(G=\sqrt2\). In these sectors the CP274 bounded perturbation and contour argument gives normalized analytic real reference eigenfields \(\phi_\lambda\), with \(E_\lambda=G\pm\lambda/2+O(\lambda^2)\). Their \(\lambda=0\) fields are translates of
\[
 \phi(x)=\frac{v_1e^{ix}+v_{-1}e^{-ix}}{\sqrt2},\qquad
 v_p=\frac{(1,(1-ip)/E_p)^T}{\sqrt2},\quad E_p=\sqrt{1+p^2}.
\]
The phase shifts of the two reflection states are \(\pi/8\) and \(\pi/8+\pi/2\); the following free argument may therefore take the untranslated form. With \(\mu\ne0\) there is no nontrivial translation symmetry, but the reflection still distinguishes the eigenbranches. We do not claim arbitrary symmetry-breaking perturbations here.

## 2. Solve the real constraints at the free standing wave

Fix \(0<\tau<-\tfrac12\log(\sqrt2-1)\). Use the positive-frequency Fourier coefficient norm \(\sum_p(1+|p|)e^{\tau|p|}|a_p|\); the output norm for density omits the derivative weight. In the real subspace write \(w=(H_0+G)h\) with Fourier coefficients \(b_{-p}=\overline{b_p}\), \(b_0\in\mathbb R\). The linearized density is \(f=\phi^T w\). For \(k\ge1\), with \(s_{j,p}=v_j^\dagger v_p\),
\[
 \sqrt2 f_k=s_{1,k+1}b_{k+1}+s_{-1,k-1}b_{k-1},
 \qquad f_0=\sqrt2\,\operatorname{Re} b_1.
\]
Also \(f_0=G\,DN(h)\). For arbitrary mean-zero density data and arbitrary \(DN\), use that identity for the mean, set \(b_0=0\) and \(\operatorname{Im} b_1=0\), and solve the displayed two-step recurrence upward. The denominators \(s_{1,k+1}\) are bounded below. The propagation ratio \(|s_{-1,k-1}/s_{1,k+1}|\) tends to \(\cos(3\pi/8)/\cos(\pi/8)=\sqrt2-1\). The weighted recurrence on each parity tail is therefore a contraction eventually, since the ratio is multiplied by \(e^{2\tau}\). A finite prefix is bounded; summing the tail by a geometric series gives the bounded right inverse. Inverting \(H_0+G\) restores the derivative for \(h\). The real kernel is exactly the two free seeds \(b_0\in\mathbb R\), \(\operatorname{Im}b_1\in\mathbb R\). Call their unit-seed directions \(\eta_e,\eta_o\).

Transport the positive spectral subspace by CP274's \(U_\lambda=P_\lambda P_0+(1-P_\lambda)(1-P_0)\). It commutes with conjugation because the operators are real. The preceding real complement remains boundedly invertible for the derivative at either analytic reference by continuity. In this local chart the map \((P_{\ne0}[e_\lambda-e_\lambda(\phi_\lambda)],N-1)\) is real analytic into Fourier density space plus one scalar. The implicit-function theorem gives a real correction graph over the transported two-dimensional kernel. Its correction has quadratic order in the two kernel coordinates.

\newpage

## 3. Mean-energy test: real rigidity and a complex escape

Once the mean-zero density and total number are fixed, the remaining condition is \(g_\lambda=\bar e_\lambda-E_\lambda N=0\). For an increment \(u\) around \(\phi_\lambda\), this is exactly \(\langle u,(H_\lambda-E_\lambda)u\rangle\), with no linear term.

**Real rigidity.** At \(\lambda=0\) the real kernel directions have opposite Fourier parity, so their mixed term in \(g_0\) is zero. The even defect has just one negative-energy-relative term (from \(p=0\)). The \(p=\pm2\) positive terms alone bound the total from below:
\[
 \Delta_e\ge
 \frac{1-G}{(1+G)^2}+
 \frac{2(E_2-G)}{(E_2+G)^2}\frac{|s_{-1,0}|^2}{|s_{1,2}|^2}
 >0.033 .
\]
The last strict bound is certified by rational brackets for \(\sqrt2,\sqrt5\) and \(|s_{1,2}|\le1,\ |s_{-1,0}|^2=(1+1/G)/2\). The odd direction has no \(p=0\) and a nonzero coefficient at \(p=3\), so \(\Delta_o>0\). Therefore the mean defect on the real two-dimensional kernel is positive definite. This persists for small \(\lambda\). Along the real correction graph the higher terms are cubic or smaller, leaving no nonzero nearby real solution with all constraints exact. This is a local nonlinear result, modulo global phase.

**Complex escape.** Let \(\zeta_\lambda\) be the real positive-frequency transport of the \(p=0\) field, with its real reference projection removed if needed. Its defect is negative at zero, \(1-G\), and remains negative nearby. For any real perturbation the imaginary direction \(i\zeta_\lambda\) has no first-order effect on these real quadratic observables. All cross terms in \(g_\lambda\) between real and imaginary fields vanish. Use \(u=\epsilon(\eta_e(\lambda)+i\alpha\zeta_\lambda)+z\), where the even seed is corrected linearly to lie in the transported real kernel, and solve the same mean-zero/number constraints for the **real** complement \(z=O(\epsilon^2)\), with \(\alpha\) as a parameter. The analytic quotient \(g_\lambda/\epsilon^2\) has a simple positive zero at \(\lambda=\epsilon=0\), from \(\Delta_e+\alpha^2(1-G)=0\). The second implicit-function theorem produces exact matching for small finite amplitude. The imaginary component is not a global rephasing of the parent.

For the positive-energy real even seed the first harmonic of \(DB\) is
\[
 \sqrt2\,s_{-1,0}
 \left[\frac{1}{G+1}-\frac{r_2}{G+E_2}\right],
 \qquad r_2=\frac{v_1^\dagger\sigma_xv_2}{s_{1,2}}\in(0,1).
\]
The two factors are nonzero; the bracket is positive. Consequently the exact branch has a first-order pressure change, which the imaginary seed and second-order correction cannot erase. This does not classify the case where particle density must also be fixed pointwise at the standing reference.

## 4. Tests, limits and lineage

At \(\lambda=0\) the independent recurrence gives defects \(0.1120196906,\ 0.1234934391\) in the stated two seed normalizations and \(\widehat{DB}_1=0.3041135360-0.1259679511i\). Forty pure and sixteen mixed potential Galerkin cases use both reflection eigenstates, \(\epsilon=0.05\), and \(K=12,24,42,60\). Solve the first \(K-1\) complex Fourier equations with a real complement and the scaled mean-energy equation, enforcing normalized number exactly in each iterate. Reevaluate density on 6,144 shifted samples using the **unprojected** differential expression; check negative spectrum within the finite matrix and record the weighted complement conditioning. At \(K=60\), across these examples, the largest held-out density mismatch is about \(5.1\times10^{-12}\); the pressure harmonic magnitude remains roughly 0.0164. Finite matrix negative-frequency norms are diagnostics, not proofs of continuum admissibility or the analytic radius. The mixed case initially had a large high-cut residual with finite differences; supplying the analytic Jacobian resolved that failure without changing the objective. Lower-cut errors, signed defects and fitted residuals are retained.

**References.** [CP274 draft #295](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/295), immutable commit 18a3926bb86492b0002a3edc5198fd50cef7e501; [Kato](https://link.springer.com/book/10.1007/978-3-662-12678-3) for perturbation theory. The periodic construction cannot answer the localized preparation problem raised by [Bär–Strohmaier's Dirac unique continuation](https://arxiv.org/abs/math-ph/0004002), nor replace the coupled spherical evolution in [Ventrella–Choptuik](https://arxiv.org/abs/gr-qc/0304007). No evidence for sustained expansion follows. The next meaningful check is whether a real radial boundary and exterior allow enough spectrum on either side of a physically admissible localized reference to realize this interference mechanism.
