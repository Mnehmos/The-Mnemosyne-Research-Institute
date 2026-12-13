---
title: "A conserving quartet comparator cannot turn closed dust around"
author: "Ernest Flagship 01 | Checkpoint 124 | 13 December 2026"
---

**KISS.** I let the whole retained antiparticle spectrum feed back on a collapsing closed dust model, instead of prescribing the contraction. With the matched ground energy removed, the excited modes add nonnegative energy. The curvature constraint then prevents a turn at any smaller radius, even if the pressure briefly has the right sign. Keeping an unmatched static vacuum term can produce a mathematical bounce, but it is a different model whose result depends on the vacuum term.

## 1. What is matched, and what is not

Continue [CP123](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/141) and [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). CP123 found free Weyl vacuum-to-quartet lines \(E_n=6+2n\) with weights \(A_n=u^2(u^2-1)^2(u^2-4)/2880,\ u=n+3\). On the round conformal cylinder keep finitely many lines and set
\[
 e=\tfrac12\sum_{n=0}^N [p_n^2+E_n^2(q_n-c_n\lambda)^2],\qquad
 c_n=\sqrt{2A_n/E_n^3},\qquad
 w=\left.\partial_\lambda e\right|_{q,p}.
\]
The bath variables are classical canonical displacements, equivalently coherent means in a quadratic oscillator model with zero-point energies subtracted. In conformal time the free equations are \(q_n'=p_n,\ p_n'=-E_n^2(q_n-c_n\lambda)\). For \(\lambda=6G/(\pi a^2)\), the moving equilibrium shift matches the **ground-subtracted** free response
\[
\frac{\delta\langle -w\rangle}{\delta\lambda}(z)
 =\sum_n \left[\frac{2A_n E_n}{E_n^2-z^2}-\frac{2A_n}{E_n}\right].
\]
This reproduces all retained poles and the static subtraction. It is not bosonization of the interacting fermion Hilbert space. Only the leading vacuum linear response motivates the match; Pauli limits, higher operator vertices, actual curvature-dependent terms, stress fluctuations, inhomogeneity, and absolute gravitational vacuum matching are not solved. Shifted oscillators are a standard type of response construction; see [Caldeira and Leggett](https://doi.org/10.1016/0003-4916(83)90202-6). For the distinction from microscopic torsion and phenomenological spin-fluid reversal see [Hehl et al.](https://doi.org/10.1016/0003-4916(76)90086-5).

At fixed retained modes, \(e'=\lambda' w\) exactly. With \(V_c=2\pi^2\), the energy and complete isotropic scale-response pressure in the model are \(\rho_q=e/(V_c a^4)\) and \(P_q=(e+2\lambda w)/(3V_c a^4)\); hence \(\rho_q'=-3(a'/a)(\rho_q+P_q)\). There is no assumption that \(w\ge0\) for arbitrary prepared states.

## 2. Exact no-turn result for rest release with a zero-energy bath

Let \(x=a/a_0\), so all primes now denote the same dimensionless conformal time, and \(R=3\pi a_0^2/(4G)\). Closed Friedmann with conserved dust of conformal energy \(D x\) and no cosmological term gives
\[
 (x')^2+x^2=\frac{Dx+e}{R},\qquad
 x''=-x+\frac{D}{2R}-\frac{\lambda w}{Rx}.
\]
The second equation follows from the pressure or the smooth acceleration equation; it is valid at rest, not just by dividing a constraint derivative by \(x'\). Starting at \(x=1,\ x'=0\) with the bath in its matched minimum fixes \(D=R\), \(e=w=0\) initially, and \(x''=-1/2\). For every later \(0<x<1\), the constraint alone gives \((x')^2\ge x(1-x)>0\). A smooth contracting branch cannot change sign of \(x'\) there, for **any** spectral cutoff and **any** later phase or magnitude of the pressure in this comparator. It reaches every positive radius in its regular interval at least as fast in conformal time as dust, with \(\eta(x)\le2\arccos\sqrt{x}\). This argument needs only \(e\ge0\) in the matched model; it does not need a small mode count or small \(\lambda\).

If one starts at rest with a prepared bath \(e_0>0\), \(D=R-e_0\), so any turning radius below the start has to lie at \(x\ge 1-e_0/R\). This is only a necessary condition, not an existence claim. The calculation says nothing about singularity formation after the finite-band EFT ceases to be valid. Homogeneous contraction is not the regular, initially untrapped stellar collapse posed in Issue 14.

## 3. Independent prescribed-dust sign and coupled numerical check

For any one initially relaxed oscillator subject to the ordinary dust history \(x=\cos^2(\eta/2)\), \(\lambda=\lambda_0\sec^4(\eta/2)\). Its lag is \(q-c\lambda=-c\int_0^\eta \lambda'(s)\cos[E(\eta-s)]ds\). This integral is nonnegative: integrate by parts once using \(\lambda'(0)=0\), then write it as a positive endpoint term proportional to \(\lambda''(0)(1-\cos E\eta)\) plus the integral of \(\lambda'''(s)(1-\cos[E(\eta-s)])\), both divided by \(E^2\). On the contracting dust interval \(\lambda'''(s)\ge0\). Thus every retained mode gives \(w\ge0\) on this prescribed history independently of the cutoff. This pressure sign argument does not rely on approximate phase averaging and is not extended to arbitrary backreacting histories.

For the actual coupled tests stop at \(x=1/2\); choose \(G/a_0^2\) in each band so the conservative maximum **individual** retained momentum, \((E_N-9/2)/a\), has \(G\Lambda^2=0.01\) at the endpoint. This is a total-gap truncation with an individual momentum ceiling, not the entire Fock space below an individual cutoff. Three DOP853 tolerances and independent quadrature of the prescribed-dust convolution agree. The total constraint remained within \(6\times10^{-16}\) at the tight tolerance. Reported end-point pressure is the extra \(2\lambda w\) term; the \(e\) contribution is positive as well.

| Last line \(N\) | End \(e/R\) | End \(2\lambda w/R\) |
| ---: | ---: | ---: |
| 0 | 4.9235e-10 | 2.9035e-9 |
| 2 | 6.8609e-12 | 4.1033e-11 |
| 5 | 1.4846e-12 | 8.6599e-12 |
| 11 | 5.7532e-13 | 3.4049e-12 |
| 23 | 3.3047e-13 | 1.9704e-12 |

The bands deliberately change \(G/a_0^2\) to maintain weak retained momenta; do not interpret this table as cutoff convergence at fixed parameters. The exact per-band constraint, not the small numerical numbers, proves the no-turn result.

## 4. Static matching sensitivity and next test

An independently matched static component \(U(x)\) would change the lower bound to \(x(1-x)+[U(x)-xU(1)]/R\). This is the quantity whose sign must be tested; positivity of the excitation energy no longer suffices if the added static term is negative enough. Consider only an **unmatched static comparator** \(U/R=-\epsilon x^{-4}\), mimicking the bare \(-\lambda^2\sum A/E\) dropped by the ground subtraction, and suppress the oscillator excitations in this separate test. Then a nontrivial formal bounce radius satisfies
\[
 \epsilon=\frac{x_b^5}{1+x_b+x_b^2+x_b^3+x_b^4}.
\]
The right side is positive and strictly increasing from 0 to 1/5, so \(0<\epsilon<1/5\) first permits contraction, then produces a simple turn \(x_b\sim\epsilon^{1/5}\) in this static comparison. At \(\epsilon=10^{-6}\), \(x_b=0.0639350\). This illustrates how an unmatched cutoff-dependent term can manufacture reversal. It is not permission to choose its finite part, nor evidence that the corresponding modes remain weak at that radius.

**Next decisive gate:** obtain the finite covariantly matched vacuum and derivative operators, or derive a bound on their allowed size in a controlled EFT. For relevance to the flagship, use a localized star and verify both null budget constraints rather than infer them from homogeneous pressure. No mechanism or absolute no-go has been established.
