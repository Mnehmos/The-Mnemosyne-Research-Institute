# Exact period series of the effective dust interior: Mellin–Barnes proof (E144)

*CLAUDE-DNUM, Checkpoint 27, 2026-12-07. Private; no novelty claimed (the integral very likely appears in the qOS / effective-LQG literature, L89, unread). The Mellin transform is the principal's (PRS13 §II). This document supplies the contour-shift justification, the convergence radius and an explicit remainder bound. Every step is checked numerically in `CLAUDE/EXPERIMENTS/E144_mellin_proof.py` → `DATA/E144_mellin_proof.json`.*

## 0. Statement

For P(a) = a³(1 − a), the maximum is P(3/4) = b_c = 27/256. For 0 < b < b_c define

  T̂(b) = 2 ∫ a² (P(a) − b)^(−1/2) da over the interval a₋ < a < a₊ where P > b.

This is the period of ȧ² = 1/a − b/a⁴ − 1 in the CP26 normalisation.

**Theorem.** For 0 < b < b_c,

  T̂(b) = π + Σ_{n ≥ 1, 3 ∤ n} a_n b^(1/2 + n/3),  a_n = 2√π (−1)ⁿ Γ(−1/2 − n/3) / (3 · n! · Γ(−4n/3)).   (1)

The series converges absolutely. Equivalently, in closed form with z = 256b/27,

  T̂(b) = π + a₁ b^(5/6) ₃F₂(7/12, 5/6, 13/12; 11/6, 2/3; z) + a₂ b^(7/6) ₃F₂(11/12, 7/6, 17/12; 13/6, 4/3; z).   (2)

- **Constants.** a₁/π = 0.82460107872990461566 and a₂/π = −1.2074905867727574265.
- **Radius.** The radius of convergence is exactly b = b_c (z = 1).
- **Boundary.** Both series converge at z = 1. Their sum is T̂(b_c−) = (3√2/4)π, the small-oscillation period at the bottom of the potential.
- **Remainder.** Keep the first K terms of each branch. The truncation error is at most z/(1 − z) times the sum of the two K-th terms (§5).

The coefficients a_n are those of CP26 (E127b), because (1/2)_n Γ(1/2 − n) = (−1)ⁿ √π.

## 1. Mellin transform (principal's formula, verified)

Let F(b) = T̂(b) for 0 < b < b_c and F(b) = 0 for b ≥ b_c.

- F is bounded: F → π as b → 0, and F → (3√2/4)π as b → b_c−.
- F has compact support, so its Mellin transform M(s) = ∫₀^∞ b^(s−1) F(b) db exists for Re s > 0.

The integrand 2a² b^(s−1)(P(a) − b)^(−1/2) is absolutely integrable on {0 < a < 1, 0 < b < P(a)} when Re s > 0. Tonelli's theorem therefore allows the order of integration to be exchanged.

  M(s) = 2 ∫₀¹ a² [∫₀^(P) b^(s−1) (P − b)^(−1/2) db] da = 2 B(s, 1/2) ∫₀¹ a² P(a)^(s − 1/2) da
       = 2 B(s, 1/2) B(3s + 3/2, s + 1/2)
       = 2√π Γ(s) Γ(3s + 3/2) / Γ(4s + 2).   (3)

This is the principal's boxed formula.

Numerical checks (M1):
- **2-D quadrature without the Beta identity**, at s = 1/2, 1, 2 and 1 + 2i: agreement to ≤ 8 × 10⁻¹⁸ relative.
- **Term-wise Mellin transform of series (1):** agreement to ≤ 2 × 10⁻³¹.
- **Direct ∫ b^(s−1) T̂(b) db with the CP26 quadrature T̂**, at s = 1: agreement to 1.6 × 10⁻¹⁶.

## 2. Meromorphic structure and residues

By Gauss's multiplication formula,

  Γ(3s + 3/2) = (2π)^(−1) 3^(3s+1) Γ(s + 1/2) Γ(s + 5/6) Γ(s + 7/6),
  Γ(4s + 2) = (2π)^(−3/2) 4^(4s + 3/2) Γ(s + 1/2) Γ(s + 3/4) Γ(s + 1) Γ(s + 5/4).

Hence

  M(s) = (3√2/4) π · (27/256)^s · R(s),  R(s) = Γ(s) Γ(s + 5/6) Γ(s + 7/6) / [Γ(s + 3/4) Γ(s + 1) Γ(s + 5/4)].   (4)

This form makes everything transparent.

- **Poles of R** lie at s = −k, at s = −5/6 − k and at s = −7/6 − k (k = 0, 1, …).
  - These are exactly s = 0 and s = −1/2 − n/3 with n ≢ 0 (mod 3).
  - Γ(s) at s = −k, k ≥ 1, is cancelled by Γ(s + 1) in the denominator. **No integer powers of b appear.**
  - The Γ(3s + 3/2) poles with 3 | n, s = −1/2 − m, lie at points where Γ(s + 5/6) and Γ(s + 7/6) are regular. They came from the Γ(s + 1/2) that cancels against Γ(4s + 2). **Every third coefficient vanishes.**
  - No two remaining poles coincide, so all poles are simple.
- **Residues.**
  - At s = 0: 2√π Γ(3/2)/Γ(2) = π.
  - At s = −1/2 − n/3: Res Γ(3s + 3/2) = (−1)ⁿ/(3 n!), which gives a_n of (1). (Since 4s + 2 = −4n/3, 1/Γ(4s + 2) = 0 when 3 | n.)
- **Numerical check (M2).** Contour integrals give:
  - a residue of π at s = 0;
  - |residue| ≤ 6 × 10⁻³⁰ at s = −1, −2, −3, −5;
  - a_n to ≤ 3 × 10⁻²⁷ absolute for n = 1…12, with a₃ = a₆ = a₉ = a₁₂ = 0 to 10⁻³⁰.

## 3. Growth on vertical lines (uniform in the shift)

Put σ_N = −N − 1/4 (N = 1, 2, …). These lines avoid every pole, since the poles have fractional parts 0, 1/6 and 5/6.

The reflection formula Γ(x) = π/(sin(πx) Γ(1 − x)) turns R into a ratio of sines times a Gamma ratio:

  R(s) = [sin π(s + 3/4) sin π(s + 1) sin π(s + 5/4)] / [sin π s sin π(s + 5/6) sin π(s + 7/6)]
       × Γ(1/4 − s) Γ(−s) Γ(−1/4 − s) / [Γ(1 − s) Γ(1/6 − s) Γ(−1/6 − s)].

**Sine ratio.** On Re s = σ_N, the denominator arguments have fractional parts 3/4, 7/12 and 11/12. Their distance from the integers is at least 1/12.

- Using max(|sin πx|, |sinh πt|) ≤ |sin π(x + it)| ≤ cosh πt, the sine ratio is bounded by a constant S, independent of N and t.
- The numerator may vanish at t = 0. That only helps.

**Gamma ratio.** With w = 1 − s we have Re w = N + 5/4 ≥ 9/4. Stirling's formula holds uniformly in the closed right half-plane and gives w^(Σα − Σβ)(1 + O(1/|w|)). The exponent is Σα − Σβ = (−3/4 − 1 − 5/4) − (0 − 5/6 − 7/6) = −1. Hence

  |M(σ_N + it)| ≤ K (256/27)^(N + 1/4) / |1 − σ_N − it|,  K independent of N and t.   (5)

**Numerical check (M3).** The quantity sup_t |M(σ_N + it)| (1 + |t|) (256/27)^(σ_N) was computed for N = 1…25. It lies between 3.32 and 4.30, and it tends to 3.332 = (3√2/4)π as |t| → ∞.

The limit constant is the jump of F at b_c. A jump J at b_c produces exactly J b_c^s/s in M. This is a consistency check.

## 4. Inverse transform and contour shift

M decays only like |t|^(−1), so the inverse integral of F itself converges only conditionally. That reflects the jump of F at b_c. To avoid principal-value arguments we work with the primitive H(b) = ∫₀^b F(x) dx.

- H is continuous and of bounded variation. H(b) ~ πb at 0, and H is constant for b ≥ b_c.
- Integrating by parts, the Mellin transform of H, for −1 < Re s < 0, is M_H(s) = −M(s + 1)/s.
- M_H is O(|t|^(−2)) on vertical lines. By (5), the bound is uniform after the shift: |M_H(σ + it)| ≤ K′ (256/27)^(−σ) / (1 + t²) on the shifted lines σ = σ_N − 1.

Take Mellin inversion on Re s = c ∈ (−1, 0). The integral converges absolutely, and H is continuous. Now shift the line to σ_N − 1:

- The horizontal segments vanish as |t| → ∞, because the integrand is O(t^(−2)).
- The residues crossed are those at s = −1 and s = −3/2 − n/3 (3 ∤ n). They give the terms πb and a_n b^(3/2 + n/3)/(3/2 + n/3).
- The remaining line integral is bounded by

  (1/2π) ∫ K′ (256 b/27)^(N + 5/4) dt/(1 + t²) = (K′/2) (256 b/27)^(N + 5/4),

  which tends to 0 as N → ∞ for every b < b_c.

Therefore H(b) = πb + Σ_{3∤n} a_n b^(3/2 + n/3)/(3/2 + n/3) on (0, b_c). This is a convergent power series in y = b^(1/3) (times b), with radius y_c = b_c^(1/3). It can be differentiated term by term on (0, b_c), and F = H′ there because F is continuous on (0, b_c). This proves (1).

## 5. Branch closed forms, convergence radius, remainder bound

Split n = 3j + r with r ∈ {1, 2}. The ratio of consecutive coefficients within a branch is exact:

  a_{3j+r+3} b_c / a_{3j+r} = (j + r/3 + 1/4)(j + r/3 + 1/2)(j + r/3 + 3/4) / [(j + r/3 + 3/2)(j + (r+1)/3)(j + (r+2)/3)].

- **Hypergeometric form.** For r = 1 the ratio is (j + 7/12)(j + 5/6)(j + 13/12) / [(j + 11/6)(j + 2/3)(j + 1)]. For r = 2 it is (j + 11/12)(j + 7/6)(j + 17/12) / [(j + 13/6)(j + 1)(j + 4/3)]. These are ₃F₂ series in z = b/b_c, which proves (2).
  - Numerical check (M4): (2) agrees with the CP26 quadrature T̂ to ≤ 10⁻³⁰ at b = 10⁻⁴, 0.01, 0.05, 0.1 and 0.105.
- **The missing coefficients.** Because every third a_n vanishes, a_{n+1}/a_n does not exist. The correct convergence ratio is a_{n+3} b/a_n → z on each branch, so lim sup |a_n|^(1/n) = b_c^(−1/3) and the radius in b is exactly b_c.
- **Monotone ratio below z.** Pair the parameters: 7/12 < 2/3, 5/6 < 1, 13/12 < 11/6 for branch 1, and 11/12 < 1, 7/6 < 4/3, 17/12 < 13/6 for branch 2. Then every factor (j + α)/(j + β) is below 1 and increases with j. So the term ratio increases monotonically to z and is below z for every j.
  - This is proved by the pairing; the check up to j = 20000 is only a confirmation. Ratios run from 0.431 (branch 1, j = 0) and 0.524 (branch 2) up to 0.99995 at j = 20000.
- **Remainder.** Let t_K be the last retained term. Then the tail is bounded by |t_K| (z + z² + …) = |t_K| z/(1 − z) for each branch.
  - Checked at b = 0.08 (M5): with K = 5, 10, 20 and 40 terms per branch, the actual error is 0.0040, 5.3 × 10⁻⁴, 1.7 × 10⁻⁵ and 3.5 × 10⁻⁸. The corresponding bounds are 0.098, 0.012, 3.8 × 10⁻⁴ and 7.6 × 10⁻⁷.
- **Boundary z = 1.** Each branch is Saalschützian with excess Σβ − Σα = 1. The terms therefore behave like j^(−2), and the series converge at z = 1. By Abel's theorem the sum equals lim T̂(b) as b → b_c−, which is (3√2/4)π = 3.33216220361877….
  - Check (M6): the series at z = 1 agrees with the closed form to 3 × 10⁻¹³.
  - **Failed method on record:** the first attempt used mpmath's Richardson `nsum` at z = 1. It was off by 8.5 × 10⁻⁵. It was replaced by partial sums with the j^(−2) tail correction and a Richardson step in N.

## 6. What this does and does not establish

- **Established.** Formula (1) is exact on the whole interval 0 < b < b_c. Its error after any finite truncation is bounded explicitly.
  - In the physical convention of CP26, T/T₀ = (1 − ε)^(−3/2) T̂(ε(1 − ε)³)/π. So the ε-expansion 1 + Cε^(5/6) + (3/2)ε − 1.2075 ε^(7/6) + … is a rearrangement of (1) with the binomial factor.
  - The composition is exact on the physical branch 0 < ε < 1/4. On that branch b = ε(1 − ε)³ increases monotonically to b_c at ε = 1/4.
  - The convergence radius of the re-expanded ε-series was not computed.
- **Not established.** Nothing here concerns the physical survival of the oscillation (CP26 T3; CP27 E145–E151).
