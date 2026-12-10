# Gravitational redshift costs proper mass

**PRIVATE MANUSCRIPT v0.2 — 2026-12-06. Not for submission. No submission without explicit authorisation. No novelty is claimed:
the full texts of the closest prior work (Buchdahl 1959; Ivanov 2002; Visser 2003; Andréasson 2006, 2008; Karageorgis & Stalker 2008;
Brady, Louko & Poisson 1991) have not been read, because the session's network policy blocks arxiv.org.**

Authorship, affiliation and venue: to be decided by the principal. This version supersedes the outline `P02_draft_v0.1_PRIVATE.md`.
It is written so that every step can be checked by hand; the repository scripts listed in Appendix A are an independent check,
not part of the argument.

---

## Abstract

Consider a static, spherically symmetric, asymptotically flat spacetime without horizons, containing anisotropic matter that obeys
the dominant energy condition (DEC), possibly with distributional surface layers obeying the surface DEC, and surrounding either a
flat empty cavity or a regular centre. Let D be the ratio of the rate of a static clock at infinity to that of a clock in the
interior. We prove

  ln D ≤ (2√2 G/c²) ∫ dM_p / r,

where dM_p is the proper (locally measured) mass element. The proof is a calibration argument: we exhibit an explicit function
Φ(x, z) of the compactness x = 2Gm/(c²r) and the radial-pressure variable z = 8πGr²p_r/c⁴ such that dΦ/ds dominates the integrand
pointwise, with every sign condition reduced to explicit one-variable polynomial inequalities. Surface layers are handled exactly
by the Israel junction conditions: the jump of the calibration across a layer exceeds its contribution by Δx + (√2/2)(ŝ − P̂) ≥ 0.
The constant 2√2 is optimal: an explicit family (an isotropic stiff fluid p = ρ between two DEC shells) has
ln D/(2√2 ∫dM_p/r) = 1 − g/(S + 2√2(1 − 1/√3)), g = 0.6461…, where S is the number of e-folds of radius occupied by the fluid.
For a cavity of radius R_c the bound gives M_p ≥ c²R_c ln D/(2√2 G); the optimal cavity constant κ lies in [1/(2√2), 4/(5 ln 5)].

## 1 Introduction

Bounds of Buchdahl type limit the *surface* redshift of a static star at given compactness. Without a compactness assumption the
*central* redshift of anisotropic matter is unbounded, and the total (ADM) mass can stay bounded as D → ∞. We ask which resource
must grow with ln D. The answer we prove is the proper mass weighted by 1/r. The weighting is natural: it is the quantity that a
redshift accumulated over many e-folds of radius must pay for, and it makes the inequality scale-invariant.

We do not claim novelty. The closest results we are aware of (at abstract level only) are listed in §12.

## 2 Setting, normalisation and hypotheses

Units G = c = 1 except in the final statements. The metric is

  ds² = −N(r)² dt² + (1 − 2m(r)/r)⁻¹ dr² + r² dΩ²,

normalised by N → 1 as r → ∞. The matter tensor is T^a_b = diag(−ρ, p_r, p_t, p_t). Hypotheses:

- **(H1) Regularity.** ρ and p_t are piecewise continuous. m, N and p_r are continuous and piecewise C¹, except at finitely many
  radii carrying surface layers (H6).
- **(H2) No horizon.** x(r) := 2m(r)/r < 1 for all r.
- **(H3) Inner boundary.** Either (a) a flat empty cavity: m = 0 and T = 0 for r < R_c, and p_r(R_c⁺) = 0 unless a surface layer
  sits at r = R_c; or (b) a regular centre: m = O(r³) and p_r bounded as r → 0.
- **(H4) Asymptotic flatness.** x → 0 and r²p_r → 0 as r → ∞.
- **(H5) Dominant energy condition.** ρ ≥ |p_r| and ρ ≥ |p_t| wherever T is a function.
- **(H6) Surface layers.** At a radius R the metric is continuous and the extrinsic curvature jumps; the layer has surface energy
  density σ_s and surface pressure 𝒫 (Israel), with σ_s ≥ |𝒫| (surface DEC).

**Definitions.** The clock differential D := N(∞)/N_in, where N_in is the (constant) lapse in the cavity or N(0) at a regular
centre. The proper mass element is dM_p = 4πr²ρ (1 − x)^{−1/2} dr for the continuous part and 4πR²σ_s for a layer. Write
K_p := ∫ dM_p/r.

## 3 Structure equations

Einstein's equations for this metric give m′ = 4πr²ρ and N′/N = (m + 4πr³p_r)/(r(r − 2m)); ∇_aT^a_r = 0 gives the anisotropic
Tolman–Oppenheimer–Volkoff equation p_r′ = −(ρ + p_r)(m + 4πr³p_r)/(r(r − 2m)) + 2(p_t − p_r)/r. With s = ln r and

  x = 2m/r,  u = 8πr²ρ,  z = 8πr²p_r,  v = 8πr²p_t,

and a dot for d/ds, a direct substitution gives

  ẋ = u − x,  ż = 2v − (u + z)(x + z)/(2(1 − x)).  (3.1)

In these variables (H5) reads u ≥ 0, |z| ≤ u, |v| ≤ u, and the state space is 0 ≤ x < 1.

## 4 Two integral identities

**Lemma 1.** On every interval where (3.1) holds,

  d/ds ln[N(1 − x)^{−1/2}] = (u + z)/(2(1 − x)),  (4.1)

and dK_p/ds = u/(2√(1 − x)).

*Proof.* d ln N/ds = r N′/N = (x + z)/(2(1 − x)) after substituting m = xr/2 and 4πr³p_r = zr/2. Also
d/ds[−½ ln(1 − x)] = ẋ/(2(1 − x)) = (u − x)/(2(1 − x)). Adding gives (4.1). The second statement is the definition of dM_p with
4πr²ρ dr = (u/2) r ds. ∎

At both ends x → 0 (cavity wall or centre; infinity by (H4)), and N is continuous across layers. Integrating (4.1) over the
continuous parts and adding the layers (§8) therefore gives

  ln D = ½ ∫ (u + z)/(1 − x) ds,  K_p = ½ ∫ u/√(1 − x) ds,  (4.2)

where at a layer the integrals are understood distributionally (§8).

## 5 Main result

**Theorem.** Under (H1)–(H6), ln D ≤ 2√2 K_p, that is,

  ln D ≤ (2√2 G/c²) ∫ dM_p/r.

**Corollary (cavity).** In case (H3a), r ≥ R_c on the matter, so M_p ≥ c² R_c ln D/(2√2 G).

Equivalently ∫ L ds ≤ 0 with

  L := (u + z)/(1 − x) − 2√2 u/√(1 − x).

## 6 The calibration

Let k = √2/4, σ := √(1 − x) ∈ (0, 1] and

  Φ(x, z) = −k z/√(1 − x) + b(x),
  b(x) = x − ln(1 − x) + 3√2 √(1 − x) − √2(2 − x)/(4√(1 − x)) − 5√2/2,  b(0) = 0.  (6.1)

Equivalently b′(x) = 1 + 1/(1 − x) − (3√2/2)(1 − x)^{−1/2} − (√2/8) x (1 − x)^{−3/2}.

Define Ġ := Φ_x (u − x) + Φ_z ż − L, so that along any solution dΦ/ds − L = Ġ.

**Proposition 2.** Ġ ≥ 0 for every (x, z, u, v) with 0 ≤ x < 1, u ≥ 0, |z| ≤ u, |v| ≤ u.

*Proof.* Ġ is affine in v and in u separately, so we minimise in three steps.

*Step 1 (v).* v enters only through ż, and ∂Ġ/∂v = 2Φ_z = −√2/(2σ) < 0. The minimum over |v| ≤ u is at v = u.

*Step 2 (u).* With v = u, collect the terms linear in u: from Φ_x u, from Φ_z(2u − u(x + z)/(2(1 − x))) and from −L. Using (6.1),
the coefficient is exactly 1 (all dependence on x and z cancels). Hence, for fixed (x, z), Ġ is increasing in u, and the minimum
over u ≥ |z| is at u = |z| =: t.

*Step 3 (u = |z| = t, v = u).* Ġ becomes a quadratic A t² + B_± t + C in t ≥ 0, for z = ±t, with

  A = √2/(8σ³),
  B₊ = (1 − σ²)(√2 − 4σ)/(4σ³),   B₋ = (4σ³ + √2σ² + 4σ − √2)/(4σ³),
  C = (1 − σ²) h(σ)/(8σ³),  h(σ) := −8σ³ + 11√2σ² − 8σ + √2.

(i) *C ≥ 0.* h′(σ) = −24σ² + 22√2σ − 8 has roots σ = √2/4 and σ = 2√2/3. h(0) = √2, h(√2/4) = √2/8, h(1) = 12√2 − 16, and h
increases on (√2/4, 2√2/3). So min over [0, 1] of h is √2/8 > 0. Hence C = x·h(σ)/(8σ³) ≥ 0, with equality only at x = 0. In vacuum
(u = z = v = 0) Ġ = C ≥ 0.

(ii) *z = +t.* 4AC − B₊² = (1 − σ²)(√2σ − 1)²/(2σ⁴) ≥ 0. With A > 0 the quadratic is non-negative for every real t.

(iii) *z = −t.* σ³B₋ ∝ p(σ) := σ³ + (√2/4)σ² + σ − √2/4, which is strictly increasing with a single root σ₁ ≈ 0.29644. For σ ≥ σ₁,
B₋ ≥ 0 and the quadratic (with A > 0, C ≥ 0) is non-negative on t ≥ 0. For σ < σ₁ we use 4AC − B₋² = (1 − 7σ² − 2σ⁴)/(2σ⁴),
which is ≥ 0 iff σ² ≤ (√57 − 7)/4, i.e. σ ≤ σ₂ := ((√57 − 7)/4)^{1/2} ≈ 0.37075. Since p(σ₂) > 0, σ₁ < σ₂ and the two cases
cover (0, 1].

Hence Ġ ≥ 0. Equality forces t = |z| = u, v = u, and (ii) with √2σ = 1, i.e. x = z = u = v = ½. ∎

## 7 Proof of the theorem (no layers)

On each interval where the solution is C¹, ∫ L ds = [Φ] − ∫ Ġ ds ≤ [Φ]. Φ depends only on x and z, which are continuous (H1), so
the interval contributions telescope. At the inner end, x = z = 0 (cavity wall without a layer, by (H3a); regular centre: x → 0 and
z = 8πr²p_r → 0, by (H3b)); at infinity x, z → 0 by (H4). Since Φ(0, 0) = b(0) = 0, ∫ L ds ≤ 0. ∎

## 8 Surface layers

At a layer of radius R write q_± = √(1 − x_±) for the two sides, with x and z continuous on each side. The Israel conditions for the
metric of §2 give

  ŝ := 8πRσ_s = 2(q₋ − q₊),   P̂ := 8πR𝒫 = (1 + q₊² + z₊)/(2q₊) − (1 + q₋² + z₋)/(2q₋).  (8.1)

N is continuous, so by (4.1) the layer contributes 2 ln(q₋/q₊) to ∫(u + z)/(1 − x) ds; its proper mass is 4πR²σ_s = R(q₋ − q₊), so
it contributes 2(q₋ − q₊) to ∫u/√(1 − x) ds. Its contribution to ∫L is therefore 2 ln(q₋/q₊) − 4√2(q₋ − q₊).

**Lemma 3.** The calibration jump exceeds the layer's contribution by exactly

  J := [Φ] − (2 ln(q₋/q₊) − 4√2(q₋ − q₊)) = Δx + (√2/2)(ŝ − P̂),  Δx = x₊ − x₋.

*Proof.* In terms of q, b = (1 − q²) − 2 ln q + 3√2 q − √2(1 + q²)/(4q) − 5√2/2. By (8.1),
k(z₊/q₊ − z₋/q₋) = 2kP̂ − k[(1 + q₊²)/q₊ − (1 + q₋²)/q₋]. The bracket cancels the term −√2(1 + q²)/(4q) of b (note 2k = √2/2), so

  [Φ] = −(√2/2)P̂ + (q₋² − q₊²) + 2 ln(q₋/q₊) + 3√2(q₊ − q₋).

Subtracting the layer contribution gives J = Δx + √2(q₋ − q₊) − (√2/2)P̂ = Δx + (√2/2)(ŝ − P̂). ∎

Since σ_s ≥ 0 we have q₋ ≥ q₊ and Δx = q₋² − q₊² ≥ 0; the surface DEC gives ŝ ≥ P̂. Hence J ≥ Δx ≥ 0, and the inequality survives
every layer, embedded in matter or not, including a layer on the cavity wall (where x₋ = z₋ = 0 and Φ₋ = 0). Layers are strictly
sub-optimal unless massless. This completes the proof of the Theorem under (H6). ∎

## 9 Optimality of 2√2

**Proposition 4.** The constant 2√2 cannot be improved.

*Construction.* Take a flat cavity r < r₁; a layer at r₁ taking (x, z) from (0, 0) to (½, ½); the self-similar state
x = z = u = v = ½ (ρ = p_r = p_t = 1/(16πr²): an isotropic stiff fluid p = ρ, sound speed c, DEC with equality) on r₁ < r < r₂ = e^S r₁;
a layer at r₂ taking (x, z) from (½, ½) to (1 − q₊², 0); Schwarzschild outside. One checks that (½, ½) is a fixed point of (3.1).

*Layers.* Inner: q₋ = 1, q₊ = 1/√2, ŝ = 2 − √2, P̂ = √2 − 1, so P̂/ŝ = 1/√2 (surface DEC holds). Outer: q₋ = 1/√2, z₋ = ½, z₊ = 0;
by (8.1) the surface DEC holds iff q₊ ∈ [q_lo, 1/√3], where q_lo ≈ 0.21928 is the smaller root of 5q² − 4√2 q + 1 = 0. At q₊ = 1/√3
the outer layer is a tension layer with P̂ = −ŝ.

*Evaluation.* N is continuous and the envelope contributes exactly 1 per e-fold to ln D (by (4.1)), so ln D = S − ln q₊. The
proper-mass weights are 1 − 1/√2 (inner layer), S/(2√2) (envelope) and 1/√2 − q₊ (outer layer), so 2√2 K_p = S + 2√2(1 − q₊). Hence

  ln D/(2√2 K_p) = 1 − g(q₊)/(S + 2√2(1 − q₊)),  g(q) = 2√2(1 − q) + ln q.

g is concave, so its minimum over the admissible interval is at an endpoint: g(1/√3) = 0.64613 < g(q_lo) = 0.69080. With q₊ = 1/√3,
the ratio is 0.706, 0.942, 0.9936 and 0.99935 for S = 1, 10, 100 and 1000, and tends to 1. ∎

*Remarks.* (a) The bound is never attained: by Proposition 2 and Lemma 3 equality would require the stiff state on an infinite range of
s. (b) Smooth realisations exist: the causal isotropic equation of state p = ρ − ρ_s (a regular centre) gives ratios 0.40–0.968 as
ρ_c/ρ_s ranges over 10⁻¹–10¹⁵ (numerical; Appendix A). (c) Both the explicit family and the smooth family are radially unstable in
the regime where the ratio is close to 1 (§11).

## 10 The cavity constant

Define κ := inf GM_p/(c² R_c ln D) over cavity configurations. The Corollary gives κ ≥ 1/(2√2) ≈ 0.3536.

*Single shell.* For one layer at R_c with vacuum on both sides, M_p = R_c(1 − q₊) and D = 1/q₊, so κ_shell(D) = (1 − 1/D)/ln D. Its
derivative (ln D − D + 1)/(D² ln²D) is negative for D > 1. Since the surface DEC at the cavity wall requires q₊ ≥ 1/5 (from (8.1)
with z = 0: P̂ ≤ ŝ ⇔ 5q² − 6q + 1 ≤ 0), D ≤ 5 and κ_shell ≥ 4/(5 ln 5) ≈ 0.49707, attained at 2Gm/(c²R) = 24/25 with 𝒫 = σ_s.

Hence 1/(2√2) ≤ κ ≤ 4/(5 ln 5). The conjecture κ = 4/(5 ln 5) (proposed by the principal investigator) is **false**
(numerical, triple-checked; `MATH/kappa_DEC_counterexample.md`): an inner pressure-dominated layer held by a thin anisotropic
envelope with p_t ≈ ρ and a second layer gives κ = 0.494524 with every DEC margin ≥ 4×10⁻⁴ (0.494202 at saturation), so
1/(2√2) ≤ κ ≤ 0.494202. The exact value is open.
(CP23 update.) A closed-form constant-compactness envelope (principal's construction, independently verified) gives an
interval-certified κ = 0.4950723 (`MATH/kappa_DEC_closed_form_counterexample.md`). A three-layer version gives an
interval-certified 0.4941679 at saturation and 0.4943742 strictly inside, so 1/(2√2) ≤ κ ≤ 0.4941679. No barotropic causal fluid
realises any of these profiles (dp_r/dρ up to 4); whether a causal anisotropic material can is open. Prior art on maximum
redshift of anisotropic spheres (Bondi 1964 and successors) has not been read.

*Shell towers (proved).* For a layer between two vacua the surface DEC is equivalent to q₋q₊ ≥ 1/5. For any finite tower of
vacuum-separated DEC layers around the cavity, M_p ≥ (4/(5 ln 5)) R_c ln D, with equality only for the single saturated layer
(proof: `MATH/kappa_DEC_shell_towers_proof.md`, checked in E112). Hence the conjecture can fail only for configurations containing
continuous matter — and it does (above).

## 11 Stability (remarks; numerical, qualified)

The configurations that approach equality are not dynamically stable in the families examined: for p = ρ − ρ_s the first mass
maximum is at ρ_c/ρ_s = 3.02 (ratio 0.636), and radial unstable modes appear beyond it (1 for 3.05–137, 4 at 10⁶). For cavity shells
with a causal surface equation of state the stable range is 2Gm/(c²R) ≤ 0.844 (κ ≥ 0.652); for shells of collisionless particles,
collective radial stability requires 2Gm/(c²R) ≤ 0.469 (κ ≥ 0.773), although each particle's orbit is stable throughout. These are
statements about specific families, not a stability-restricted theorem.

## 12 Related work (not yet compared; no novelty claim)

Buchdahl (1959) bounds the compactness of isotropic stars; Ivanov (2002) and Andréasson (2008) treat anisotropic and shell
configurations; Karageorgis & Stalker (2008) sharpen bounds under pressure conditions; Visser (2003) discusses central redshift.
Brady, Louko & Poisson (1991) treat thin-shell stability. We have not read these papers in full; the comparison is the first item of
the pre-submission checklist.

## Appendix A — Independent verification record (repository)

| Item | Script | Result |
|---|---|---|
| (3.1), (4.1) from the Einstein tensor | E86 A | residual 0 |
| Step 2 slope = 1; A, B_±, C; discriminants | E86 B, E111 A | symbolic identities |
| h ≥ √2/8; σ₁ < σ₂ | E86 B (interval arithmetic) | certified |
| Lemma 3 (layers) | E93 A; test_cp20 | residual 0; 2×10⁵ random layers |
| Proposition 4 (explicit family) | E111 B | exact = numerical to 10⁻¹⁵ |
| Smooth family p = ρ − ρ_s | E86 E | ratios 0.40–0.968 |
| κ_shell; hybrid search | E94, E104 | 0.49707 exact; hybrid search run 2 in progress at v0.2 (run 1 invalidated, Appendix B) |
| Shell towers: κ ≥ 4/(5 ln 5) | E112 | proof + 1.6×10⁵ random towers, no violation |
| Stability | E95, E105 | as §11 |

## Appendix B — Failed methods (kept as warnings)

- E104 run 1: an unbounded local polish (Nelder–Mead) after a bounded global search left the admissible parameter box. Out-of-box points encode DEC-violating layers and score below the proved bound. Every admissibility constraint must be enforced inside the objective, not only by the optimiser's bounds.

A Hamilton–Jacobi–Bellman value function (E83 G) gave a spurious positive value through grid cutoff. Coarse direct collocation (E87 C)
gave configurations that violated the DEC on re-integration. The E104 search avoids this failure mode by building the DEC into the
parametrisation.

## Pre-submission checklist (all open)

- [ ] Full-text prior art read and compared (§12).
- [ ] Independent human check of §§6–9.
- [ ] Principal decisions: authorship, affiliation, venue.
- [ ] Explicit authorisation to submit.
