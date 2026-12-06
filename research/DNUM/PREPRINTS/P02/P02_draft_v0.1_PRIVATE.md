# Gravitational redshift costs proper mass (private draft v0.1)

**PRIVATE DRAFT — 2026-12-06. Not for submission. No submission without explicit authorisation. No novelty is claimed: the full-text prior art (Visser 2003; Ivanov 2002; Andréasson 2006, 2008; Karageorgis & Stalker 2008; Buchdahl 1959) has not been read.**

Authorship, affiliation and venue: to be decided by the principal. Verification record: `MATH/CL127_proof.md`, E83, E86, E93–E95, `TESTS/test_cp18_regressions.py`, `test_cp19_regressions.py`, `test_cp20_regressions.py`.

## Abstract
Consider a static, spherically symmetric, horizonless, asymptotically flat spacetime containing anisotropic matter that obeys the dominant energy condition, surrounding either a flat cavity or a regular centre. Let D be the ratio of clock rates at infinity and in the interior. We prove ln D ≤ (2√2G/c²)∫dM_p/r, where M_p is the proper (rest-frame integrated) mass. The constant 2√2 is optimal. It is approached by causal stiff stars, but the approaching configurations are radially unstable. The proof uses an explicit calibration function, with polynomial sign conditions certified exactly. The bound holds across arbitrary surface layers, as an exact consequence of the Israel junction conditions. For a cavity of radius R_c it gives M_p ≥ c²R_c ln D/(2√2G). We bracket the optimal cavity constant between 1/(2√2) and 0.497. The upper value is attained by a single thin shell at the dominant-energy limit 2m/R = 24/25. Restricting to shells with a causal surface equation of state that are dynamically stable raises it to 0.652.

## 1 Introduction
- Buchdahl-type bounds limit the surface redshift at fixed compactness. Without a compactness assumption, however, the central redshift of anisotropic matter is unbounded, and the ADM mass can stay finite as D → ∞ (mass-defect constructions).
- Question: which resource must grow with ln D? Answer: the proper mass weighted by 1/r.
- Programme context: resource accounting for deep gravitational wells (deliberately omitted from the paper).

## 2 Setting and identities
- Hypotheses H1–H5 and the dimensionless variables x = 2m/r, u = 8πr²ρ, z = 8πr²p_r, v = 8πr²p_t, s = ln r.
- Structure equations: ẋ = u − x, ż = 2v − (u+z)(x+z)/(2(1−x)).
- Integral identities:
  - ln D = ½∫(u+z)/(1−x) ds,
  - ∫dM_p/r = ½∫u/√(1−x) ds.

## 3 Theorem and proof
- Calibration Φ = −(√2/4)z/√(1−x) + b(x), with b in closed form.
- Reduction:
  - v is set to u;
  - u is set to |z| (slope 1);
  - what remains are quadratics in t = |z|.
- Certificates:
  - β > 0 (exact root isolation and interval bound);
  - disc₊ = σ²(1−σ²)(√2σ−1)²/(2σ⁶);
  - disc₋ ≥ 0 for σ ≤ 0.37075 and B₋ ≥ 0 for σ ≥ 0.29644.
- Boundary terms vanish.

## 4 Surface layers from the Israel conditions
At a layer, 8πRσ_s = 2(q₋ − q₊) and 8πR𝒫 = [(2 − x + z)/(2q)] with q = √(1−x). The layer contributes 2 ln(q₋/q₊) to ∫(u+z)/(1−x) ds, and 2(q₋ − q₊) to ∫u/√(1−x) ds. The certificate jump is then exactly

  J = Δx + (√2/2)(8πR)(σ_s − 𝒫) ≥ Δx > 0,

so every layer satisfying the surface DEC (embedded or not) is strictly sub-optimal for the weighted form (E93; symbolic and 2×10⁵ random checks).

## 5 Sharpness and stability
- The equality state is x = z = u = v = ½. The causal EOS p = ρ − ρ_s gives ratio → 1 (0.968 at ρ_c/ρ_s = 10¹⁵).
- Radial stability:
  - the turning point is at ρ_c/ρ_s = 3.02 (ln D = 1.42, ratio 0.636);
  - a Sturm count resolves the near-surface node, giving 1 unstable mode for 3.05 ≤ ρ_c/ρ_s ≲ 137 and 4 at 10⁶;
  - hence the sharp constant is not approached within this family's stable branch.

## 6 The cavity constant
κ := inf GM_p/(c²R_c ln D) satisfies:

| Class / source | κ |
|---|---|
| Proved lower bound | ≥ 0.354 |
| Smooth configurations (E87) | ≤ 0.570 |
| Single shell, D = 5 (2m/R = 24/25, P = σ) | ≤ 0.497 |
| Weak-field smooth limit | 0.904 |
| Causal-stable single shells (best: 2m/R ≤ 0.844, D = 2.53) | ≥ 0.652 |

The shell attains 0.497 because its 1/r weighting is lossless at R_c. A stability-restricted constant is therefore distinct from the DEC constant.

## 7 Corollaries (brief)
- Resource–access: D ≤ min[exp(2√2GM_p/(c²R_c)), c t_RTT/(2R_c)].
- Volume: V_p ≥ c²R_c ln D/(2√2Gρ_max).
- Strength-limited matter: R_out/R_c ≥ e⁻¹D^{2(1−x_max)/((1+ε)x_max)}. The constant-compactness family gives D^{1/(2ε)}.

## 8 Open problems
- The exact κ_DEC.
- Stability-restricted constants for anisotropic, elastic and collisionless matter, including non-radial modes.
- Envelope transit ∝ D R_c/c (proved only inside the constant-compactness family).
- Rotating generalisations.

## Appendices
- A: verification scripts and test list.
- B: failed methods preserved as warnings: E83 HJB value function (cutoff artifact); E87 coarse collocation (DEC violated on re-integration).

## Pre-submission checklist (all open)
- [ ] Full-text prior art read and compared.
- [ ] Independent human check of §3–4.
- [ ] Principal decisions: authorship, venue.
- [ ] Explicit authorisation to submit.
