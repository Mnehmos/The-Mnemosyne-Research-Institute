# CP259 | An exact upper bound on weak Dirac-pulse defocusing

**Levario Ramirez · 2026-12-16 · Research checkpoint, not peer review**

**Plain-language result.** In this eight-profile model, mixing more profiles cannot turn weak inward focusing into a turnaround at the tested positions and times at first order. At a launch compactness of 0.1, the largest certified allowance after imposing launch dominant-energy and on-ray density tests was **0.1711%** of the inward slope needed for reversal. That's an upper bound, not a pulse giving that result. Numerical candidates that approached the bounds violated omitted physical checks. Weakening converging light is not the same as reversing it.

## What was bounded

Use CP256's eight real positive-frequency width modes \(d=(.6,.8,1,1.5,2.3,3.5,5,8)\). Each independent classical doublet has coefficient column \(c\); stresses add, so \(X=\sum cc^{\mathsf T}\succeq0\). Conversely, each real positive semidefinite matrix is such a Gram sum. This covers any number of independent species, but not arbitrary complex coefficients, extra modes, or a quantum state sector.

At fixed flat incoming label \(\ell\) and stop \(t=\ell y\), the CP256 signed ledger is \(I=\mathrm{tr}(AX)\) with kernel \(A=\int_0^t(\ell-s)q_-(s,\ell-s)\,ds\). In CP257–258 conventions the leading affine-slope gain from \(U_-=-1\) is \(-4\pi G I\). Define launch mass kernel \(B(R)=(2/R)\int_0^R\rho(0,r)r^2\,dr\), giving leading compactness \(4\pi G\,\mathrm{tr}(BX)\). If this compactness is at most \(C\) at every radius, it must also satisfy that cap at each sampled radius.

## Exact certificates, not optimizer conclusions

Use 18 sampled mass constraints, with optional \(p_t\ge0,\ \rho+p_r\ge0\) at 20 launch radii and nonnegative ordinary density at 20 on-ray times. Launch flux vanishes and \(\rho=p_r+2p_t\), so those two pressure inequalities are equivalent to launch DEC. Write \(K_j\) for the retained positivity constraints. If nonnegative weights give \(A+\sum_i a_i B(R_i)-\sum_j b_j K_j\succ0\), then \(-4\pi G I\le C\sum_i a_i\). Each of the 78 certificates uses outward intervals and exact rational LDL, not solver status.

New compactness integration: write \(x=r^2\) and \(A_i=x+d_i^2\). The density kernel multiplied by \(x\) is \(24(d_i+d_j)x/(A_i^2 A_j^2)+32x^2(d_i-d_j)(d_j^2-d_i^2)/(A_i^3 A_j^3)\). Partial fractions reduce the mass integral to powers of \((r^2+d_i^2)^{-1}\). Independent Gauss quadrature agrees within \(1.38\times10^{-13}\) relative matrix error. The exact positive mass matrix at radius 60 supplies the small dual margin repair.

| Constraints retained | Bound coefficient at \(\ell=5,y=.38\) | Largest over 26 tested stops |
|---|---:|---:|
| Launch mass only | 0.052575392 | 0.066813422 |
| Mass plus launch DEC samples | 0.007085428 | 0.023367431 |
| Also require on-ray density samples | 0.007085432 | 0.017108919 |

The largest final envelope occurs at \(\ell=3,y=.30\). The original CP256 witness at \(\ell=5,y=.38\) achieves about \(0.0010874 C\) under sampled mass normalization. Four near-optimal numerical proposals, rounded as explicit PSD factors, all failed exact off-grid checks for launch pressures or ordinary density. They are not admissible witnesses. Separately, \(I\succ0\) was certified without any mass or DEC constraints for 32 exact late stops: \(\ell=6\) at \(y=.85,1\), and \(\ell=8,11,16,24,40\) at \(y=.50,.56,.65,.75,.85,1\). Failure to certify at other points is inconclusive. A stop at \(y=1\) is the flat center-endpoint budget, not continuation past the center.

## Scope and next falsifier

This is a leading-order flat-matter bound at named locations and stops, not a bound between them or on the finite-coupling remainder. The compactness illustration is not a claim that the nonlinear correction is small at 0.1. It does not show collapse reversal, establish formation from ordinary stellar data, or constrain general spinor matter or torsion. Next add the certified off-ray density violations to the dual model, then enclose a continuous label/time neighborhood or test a stronger physical basis if the relaxed bound changes materially.

[CP256 starting construction](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/277) · [CP258 nonlinear replay](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/279) · [Ventrella and Choptuik, classical Einstein–Dirac collapse](https://arxiv.org/abs/gr-qc/0304007) · [Tresoldi, small exterior perturbations of Schwarzschild](https://arxiv.org/abs/2611.03708). The latter studies an already-present black hole exterior, not a new star or this transient inequality.
