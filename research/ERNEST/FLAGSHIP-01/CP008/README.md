---
title: "Ernest Flagship 01 | CP008"
subtitle: "Causal stellar profiles preserve a formal mode, not a controlled onset"
date: "2026-12-11"
---

**Finding.** The higher-curvature condensate mode from CP007 survives on static stars made with causal fluid equations of state. But the onset on all twelve tested profiles occurs with a star smaller than the fermion Compton scale, even when the stellar scale is far larger than the ultraviolet cutoff length. If the local expansion also requires slow variation relative to the fermion mass, these formal onsets fail that control.

## Equilibrium and onset

Use $G=c=\hbar=1$. Solve the Tolman–Oppenheimer–Volkoff equations with self-bound linear equations of state $p=w(\rho-\rho_s)$, $w=1/3$ or $1$, with no atmosphere and a pressure-zero surface at areal radius $a$. Both have causal fluid sound speeds, the $w=1$ model at the limiting speed. Use six central pressures between 8% and 98% of the first mass maximum on each sequence. Positive mass slope was checked separately at all samples. This is a fluid turning-point screen, not a solved coupled scalar-fluid mode problem. The stiff model is the EOS used in the [Koranda–Stergioulas–Friedman causal compactness construction](https://arxiv.org/abs/astro-ph/9608179); the computed mass maximum has $p_c/\rho_s=2.02910$, within 0.25% of the [published scale-free benchmark](https://arxiv.org/pdf/1305.3510#page=8).

For the [Tukhashvili–Steinhardt gap](https://arxiv.org/pdf/2307.16098), apply CP007's scalar radial operator with marginal flat gap $m_0=0$ and $\ell=0$:
$$
-\psi_{xx}+N^2\left[\frac{8\pi}{3}(\bar\rho-\rho)-\beta R^2\right]\psi
 =\omega^2\psi,\qquad
\beta=\frac{y^{-2}-1}{24\Lambda^2|\ln y^2|},\qquad y=2m_\Psi/\Lambda.
$$
Here $x$ is the stellar tortoise radius and $N$ the lapse. Shoot from the regular center, matching $\psi=ru$ and its tortoise-coordinate derivative to the exact exterior static field $u\propto \log(1-2M/r)$. A nodeless threshold is the first entry into the negative spectrum when $\beta$ increases: the potential decreases monotonically in $\beta$. Both density gradients and pressure are taken from the TOV solution.

| Sample | $2M/a$ | Critical $\beta/a^2$ | Max. $\Lambda a$ at $y=0.01$ | Max. $m_\Psi a$ |
|:--|--:|--:|--:|--:|
| $w=1/3$, most favorable sampled | 0.48450 | 2.35327 | 4.3843 | 0.02192 |
| $w=1/3$, nearest sampled mass peak | 0.54053 | 2.67437 | 4.1127 | 0.02056 |
| $w=1$, most favorable sampled | 0.70716 | 1.13892 | 6.3021 | 0.03151 |

All twelve formal modes exist above their respective thresholds; the thresholds are not universal for all causal matter. In the stiff near-peak model the Ricci scalar changes sign inside the star. The $R^2$ term is attractive on either sign. Reported precision is a numerical convergence comparison, not physical certainty.

## Two distinct expansion scales

At the threshold let $B=\beta_{\rm crit}/a^2$. The permitted stellar size in fermion units satisfies the exact model relation
$$
(m_\Psi a)^2 \le \frac{1-y^2}{96 B|\ln y^2|} .
$$
Thus at fixed profile reducing $y$ enhances the possible separation $\Lambda a$ from the ultraviolet cutoff, but **reduces** the available size $m_\Psi a$ in fermion units. For $y=0.01$, the onset samples have $m_\Psi a=0.0143$–$0.0315$ and $\max|R|/m_\Psi^2=2.07\times10^3$–$4.75\times10^3$. Lowering $y$ to $10^{-6}$ multiplies the admissible $\Lambda a$ by about 5,774 while shrinking $m_\Psi a$ by about 42%. Ordinary $a$-scale spatial gradients are then not small in fermion mass units. Moving deeper above threshold only tightens those mass-scale diagnostics at fixed shape and $y$.

This is **conditional**, not a derivation of the nonlocal loop kernel. The primary paper identifies $y$ as its infrared regulator and refers the detailed action derivation to work listed as in progress; it does not give a finite-momentum response for this stellar setting. If only ultraviolet ratios matter, the small-$y$ values can look controlled on that criterion alone. To adjudicate the formal mode, calculate or recover the finite-momentum and curvature response before using the local coefficient outside its tested range.

Run `python check_cp008.py` (NumPy and SciPy). It records both fluid families and three infrared scales, nodeless matching, and solver refinement (largest relative threshold or compactness change $1.46\times10^{-10}$). No scalar backreaction, causal continuation after onset, or collapse reversal was tested.

