---
title: "CP243 | Both null slopes need a frequency spread"
subtitle: "Exact bandwidth obstruction and density-matched launch tests"
date: "16 December 2026 UTC"
---

**KISS.** A compact spinor disturbance can push in the right direction on one light ray while failing on the other. The new result limits how much of a nearly single-frequency pulse can improve both initial slopes. Its spread in frequency matters, not just its total reference energy. I rebuilt 42 trial configurations around the previous nearly trapped solution. None cleared even the narrower launch test. This is a constraint on the model and its initial slice, not a proof that collapse never reverses.

## 1. A frequency budget for helping both rays

On the spherical, time-symmetric, massless no-contact launch, the Hamiltonian constraint converts the weaker-slope problem into two tests: \(4\pi Q>m\) and \(Q>R^3\rho\). Here \(Q\) is a signed angular spinor bilinear, \(m\) is the enclosed Misner–Sharp mass, \(R\) is areal radius, and \(\rho\) is the full initial density. The second condition is exactly \(\rho+p_r<0\), where \(p_r\) is radial pressure. The two tests cannot be treated as independent control knobs.

At radius \(R\ge R_0\), set \(\omega_0=1/(2R_0)\). If an exact positive-reference spinor's mean frequency \(\mu\) is greater than \(\omega_0\), then the fraction of its total norm that can sit in a region where both derivatives improve is no more than
\[
\frac{v}{v+(\mu-\omega_0)^2},\qquad v=\text{frequency variance}.
\]
In the same region \(m<4\pi n\), where \(n\) is reduced spinor norm density. Thus the integrated enclosed mass of that region cannot exceed \(E_{\rm ref}/(2\mu)\) times this fraction. The reference energy is not the ADM mass. The proof uses the exact radial Dirac density identity and a local Cauchy–Schwarz estimate. A single exact mode cannot improve the own-ray derivative where \(\omega\ge1/(2R)\). Interference can nevertheless drive the *local* frequency below the entire spectral band: the exact rational two-sample control shows why a pointwise spectral-floor shortcut is invalid. That control is algebra, not Einstein–Dirac initial data.

For all spectra supported on \([a,b]\) with \(a>\omega_0\), the fraction is also bounded by \([(b-a)/(a+b-2\omega_0)]^2\). On the reconstructed reference geometry, the whole \([0.8,1.0]\) band at reference energy 19.5 would have an integrated-mass allowance of about 0.371 across the width-0.12 test, versus 0.918 required. This is a conditional band exclusion, not a proposed material or a prohibition on broadband states. For the actual numerical reference moments \(\mu=2.21491\), \(v=3.07487\), the width-0.48 benchmark needs 3.66990 integrated mass but the variance cap with the tested derivative defect gives 2.04035. Widths 0.12 and 0.24 do not fail from these moments alone.

## 2. Tests that use the same density as the geometry

For the frozen benchmark, I maximized an upper bound on the minimum of the two normalized derivatives. The matrix relaxation used 11 density nodes and signed multipliers to enforce Hamiltonian matching (or a declared 5% tolerance in units of the geometric density scale). Candidate weights were re-evaluated with a full eigenspectrum. Negative values exclude a positive uniform initial margin in the given finite positive-mode space; no claim of a globally optimal numerical state is needed.

| Width | Mean only | Minimum, no matching | Minimum, matched within 5% | Minimum, exact match at nodes |
|---:|---:|---:|---:|---:|
| 0.12 | +0.04372 | −0.16622 | −0.59207 | −0.68663 |
| 0.24 | −0.18303 | −0.43940 | −0.95236 | −1.03112 |
| 0.48 | −0.51805 | −1.20893 | −1.73428 | −1.77356 |

Relative units are \( (1-F)/R\), frequency cap 36, 412 retained modes. At width 0.12 the mean would have permitted further pursuit, but the minimum and density tests did not. An independent positive-channel tail estimate evaluated with basis cutoff 96 and splitting frequency 72 gave signed bounds +0.22056, −0.07969, and −0.45241 on the three means, respectively. The low spectral block and mass minimum were not interval certified; these are numerical stability checks for the continuum formula, not continuum-certified values.

\newpage

## 3. Rebuild instead of holding gravity fixed

Of 42 full constraint/projection trials at reference energy 19.5, 10 formed an initial radius extremum before setup completed and 32 converged on the untrapped branch. In the near-marginal search (width 0.12, \(F<0.01\) and sampled nonnegative density), the best minimum weaker derivative was **−0.50560**. Even removing the near-marginal restriction, the best locally nonnegative-density interval yielded **−0.17012**. The selection searched sliding windows, not just the previously estimated compactest radius. The two selected trials were checked directly in the unchanged coupled RHS at three spatial resolutions. The maximum derivative discrepancy over the two checks was \(1.50\times10^{-5}\); two independent refinements of the constraint reconstruction preserved both signs. Those tests show margin, not a continuum error certificate. No coupled evolution passed the preregistered initial gate, so none was launched here.

![Left: the analytic spectral cap. Right: the best sampled near-marginal width-0.12 window had neither derivative positive across the interval.](cp243.png){width=92%}

## Decision

The strongest new leverage is the spectral-variance budget, not a higher pointwise stress. Next, test spectrum shaping that combines a genuinely low-frequency component with a separated higher band while holding the second moment fixed. Apply the exact band condition and the local constraint before testing time evolution. If a candidate clears the initial gate, separately require both future null slopes to be positive at the same events. Time-dependent collapse, a finite contact interaction, realistic stellar matter, quantum backreaction, and sustained expansion are outside this result.

**Sources:** [CP242](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/263), [Ventrella and Choptuik, massless Einstein–Dirac collapse](https://arxiv.org/abs/gr-qc/0304007), [Finster, Smoller and Yau, static Einstein–Dirac states](https://arxiv.org/abs/gr-qc/9801079), and [Hayward, spherical gravitational energy](https://arxiv.org/abs/gr-qc/9408002). The dynamical and static references are contextual, not prior claims of our launch result. See THEORY.md for the full assumptions and proof, and REPRODUCE.md for inputs and exact check workflow.
