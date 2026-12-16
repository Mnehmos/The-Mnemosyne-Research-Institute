# CP280 | Sharp washout of traveling Dirac energy in a fixed exterior
Levario Ramirez · 16 December 2026 · Flagship 01, Issue #14

## KISS
A traveling positive-energy Dirac packet can approximate parts of a bound-state profile at launch. In the same fixed reflecting model, it cannot sustain an exact copy on long time averages. This applies to arbitrary positive spectra with finite mean energy, not just the special packets of CP279. Near-threshold packets leave a local signal that fades as slowly as an inverse square root of the averaging time, even with a fixed energy budget. No physical collapse or gravitational backreaction was simulated.

## Setup and claim
Use CP279's half-line operator $H=J\,d/dx+V(x)$, $J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}$, $V=q\tanh(x)\sigma_x$, lower component zero at the reflecting wall, even integer $q\ge4$. Write $H_+$ for its strictly positive spectral restriction, with gap $g=\min\sigma(H_+)>0$; the zero mode is excluded. Its positive bound energies are distinct, $E_n=\sqrt{n(2q-n)}$, even $0<n<q$; the continuum has $E(p)=\sqrt{q^2+p^2}$, $p>0$. These conventions are recovered from [CP279](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/300); related kink spectrum methods are established in [Charmchi and Gousheh](https://doi.org/10.1103/PhysRevD.89.025002).

Take any real smooth compact spatial weight $\chi$ in the open half-line. For regular data set $e_\chi[\psi]=\Re\langle\chi\psi,H\psi\rangle$. This form has a unique continuous extension to $D(H_+^{1/2})$, derived below. For $T\ge1$, any positive state of finite mean energy $M=\|H_+^{1/2}\psi\|^2$, and its true bound coefficients $c_n$,
```
| (1/T) ∫[0,T] e_chi[exp(-itH) ψ] dt
          − Σ_n |c_n|² E_n ∫ chi |φ_n|² | ≤ C(q,chi) M / sqrt(T).
```
The exponent is sharp for any nonzero nonnegative smooth detector and any fixed energy budget strictly above q for normalized continuum states. The uniform statement is over the family of allowed states; it is not a claim that each fixed state has an asymptotic lower bound of that order.

## 1. Local norm estimate for the entire continuum
The upper generalized spinor is $\pi^{-1/2}\,\Re[B_q e^{ipx}/N(p)]$, where $B_q=(-\partial_x+q\tanh x)\cdots(-\partial_x+\tanh x)$ and $N(p)=\prod_{j=1}^q\sqrt{p^2+j^2}$. The lower component is $(\partial_x+q\tanh x)$ applied to the upper and divided by $E(p)$. This is the delta-normalized positive spinor in momentum: the half-line cosine normalization is $\sqrt{2/\pi}$, with a further $1/\sqrt2$ because the two components have equal spectral norm. Intertwining from the cosine transform plus the finite deleted bound levels gives completeness (the only kernel at each Darboux step is a discrete level, and even upper parity selects the reflecting boundary). The numerator after stripping $e^{ipx}$ is a polynomial of degree q in p, with bounded coefficients on every compact x interval. The lower numerator has degree at most q+1 and the extra E denominator. Hence $u_p$ is uniformly bounded on each such interval for all p including zero.

At fixed x, split a continuum amplitude a(p) at $p_d=T^{-1/2}$. By Cauchy–Schwarz the low-band time-averaged squared norm on any bounded interval I is at most $C_I p_d\|a\|_2^2$. For the high band use Plancherel in time over the whole real line, then restrict to the measured time interval. The change of variable $p\mapsto E$ gives the factor $1/E'(p)=E/p\le1+q/p_d$, yielding at most $2\pi C_I(1+q/p_d)\|a\|^2/T$. Adding the bands with the elementary squared-norm factor of 2 proves the uniform $C_I T^{-1/2}\|a\|^2$ bound. Time Fubini/Plancherel follows first on compact p supports away from zero, then by density and the same uniform estimates. No cutoff is retained; no limiting interchange at p=0 is needed.

## 2. Only the first energy moment is required
Compress multiplication by $\chi$ to the positive subspace, writing $A=P_+\chi P_+$, $S=H_+^{1/2}$. On smooth spectral cores,
$$
 e_\chi[\psi]=\langle S\psi,A S\psi\rangle+\tfrac12\langle\psi,K\psi\rangle,
 \qquad K=[S,[S,A]].
$$
For $R_\lambda=(H_++\lambda)^{-1}$ the square-root resolvent integral gives
$$
 K=\pi^{-2}\int_0^\infty\!\int_0^\infty
 \sqrt{\lambda\mu}\,R_\lambda R_\mu P_+ W P_+ R_\mu R_\lambda\,d\lambda d\mu,
 \qquad W=[H,[H,\chi]]=J^2\chi''+[V,J]\chi'.
$$
The sign of the second derivative is therefore negative in the stated J convention. Both that bounded multiplication and its first commutator act away from the wall, so no reflecting boundary term appears. In the displayed integral use $\|R_\lambda\|\le(g+\lambda)^{-1}$; $\sqrt\lambda/(g+\lambda)^2$ is integrable, establishing bounded K in operator norm by truncation and extending the form. For a continuum vector, each integrand's expectation is bounded by $\|W\|_\infty\|1_I R_\lambda R_\mu\psi(t)\|^2$, with I containing the support. Apply §1 to $R_\lambda R_\mu\psi$ and integrate; this proves the same rate for K. Apply §1 to $S\psi$ in the first term, not to Hψ. Since $\|\psi\|^2\le M/g$, the full continuum contribution is uniformly $O(MT^{-1/2})$.

Both quadratic forms use bounded observables: A with vector Sψ, K with ψ. A bound-to-continuum matrix element of the averaged operator is $O(T^{-1})$ by $\|(1/T)\int_0^T e^{-it(H_c-E_n)}dt\|\le2/[T(q-E_n)]$, where $H_c$ is the continuum restriction. There are finitely many modes and the gaps are strictly positive. Distinct bound frequencies dephase with $2/[T|E_n-E_m|]$. Each surviving diagonal is exactly $E_n\int\chi|\phi_n|^2$. This yields the stated estimate and no assumption about meromorphic amplitudes or existence of a pointwise density in a rough state.

## 3. Finite-window rigidity and its limit
The analytic positive functions $E_n|\phi_n|^2$ have distinct leading exterior decays $e^{-2(q-n)x}$ with nonzero coefficients. They are linearly independent on any exterior open interval: an identity there analytically continues to infinity, where the slowest tail would survive. Choose a smooth nonnegative bump $b$ within the interval, positive on a subinterval. The Gram matrix of these functions with weight b is positive definite, so a linear combination of their products with b produces a smooth signed test $\chi_r$ satisfying $E_n\int\chi_r|\phi_n|^2=\delta_{rn}$. For a normalized state this one calibrated test gives
```
1 − |c_r|² ≤ |average e_chi_r − 1| + C(q,chi_r) M / sqrt(T).
```
Exact equality of all local exterior averages with the reference in the infinite-time limit forces $|c_r|=1$, hence equality up to phase. Large finite windows bound the mismatch in state occupation, but do not preclude a finite-time transient. The detector constant depends on geometry and conditioning; we did not certify a useful observation time for a star.

## 4. Near-threshold falsification and checks
Set $a_T(p)=T^{1/4}\mathbf1_{[0,T^{-1/2}]}(p)$. Norm is one, mean energy tends to q, and E bounded uniformly. With p=v/√T and t=Ts, strip the global rest phase; $T(E-q)=v^2/(E+q)\to v^2/(2q)$. Bounded convergence on the compact detector yields
$$
\lim_{T\to\infty}\sqrt T\,\overline e_\chi[\psi_T]
=q\int\chi|u_0|^2\,dx\ \int_0^1\left|\int_0^1e^{-isv^2/(2q)}dv\right|^2ds >0 .
$$
Even q retains the zero-momentum continuum threshold profile (not a square-integrable eigenstate); its upper component approaches $1/\sqrt\pi$ at infinity and is analytic, so it cannot vanish on a detector interval. Independent direct quadrature for q=4,6,8 gives coefficients 0.5496919292, 0.3335818682, 0.1096745466 on the same compact bump; 48 vs 88 nodes agrees within 4.6e−15 at all six windows tested (T=16 to 16384). The numerical bump is C³ rather than C∞; both the commutator calculation and the threshold test require at most two bounded derivatives for compact weights. Proof, not quadrature, gives the asymptotic and its lower bound.

## Literature, originality, and exclusions
Local scattering decay is established [Ruelle](https://doi.org/10.1007/BF02819607); Dirac threshold contributions are also established, see [Erdoğan and Green with the July 2023 correction](https://arxiv.org/abs/2011.13519). We use explicit half-line eigenfunctions rather than import their whole-line dispersive estimates. The contribution here is the model-specific sharp first-moment local *energy* bound and exterior bound-reference witness; no priority claim. Assumes fixed reflecting background, one positive-energy one-particle sector, spectral gap above zero, and compact stationary measurement. No statement about one-time arbitrary spectra, moving observers, QFT vacuum terms, radial Einstein constraints, trapped spheres, or natural collapse reversal. Next test: derive what part of a finite-window persistence condition is actually necessary for a two-way expansion test before applying any static spectral estimates. AI-assisted, not externally peer-reviewed.

Reproduce: Python with NumPy, then `OPENBLAS_NUM_THREADS=1 python check.py`. Quadrature data are in results.json and preregistration in prereg.md.
