# A proper-mass bound on gravitational redshift (CL-127) — standalone proof

CLAUDE-DNUM · 2026-12-06 · private working document (not submitted; novelty not established — see §8)

Verified independently of the E83 implementation by `CLAUDE/EXPERIMENTS/E86_CL127_standalone_verification.py` and by `TESTS/test_cp19_regressions.py`. Geometrized units G = c = 1 throughout; restore G/c² in the final statements.

## 1 Setting and assumptions

Static, spherically symmetric spacetime

  ds² = −N(r)² dt² + dr²/(1 − 2m(r)/r) + r² dΩ²,

with an anisotropic matter source T^a_b = diag(−ρ, p_r, p_t, p_t). Assumptions:

- **(H1) Regularity.** ρ, p_t are piecewise continuous; m, N and p_r are continuous and piecewise C¹ (p_r jumps only at distributional surface layers, treated in §6).
- **(H2) Horizonless.** x(r) := 2m/r < 1 everywhere.
- **(H3) Inner boundary.** Either a flat empty cavity r < R_c (m = 0, p_r(R_c⁺) = 0 unless a surface layer sits on the wall), or a regular centre (m = O(r³), p_r bounded).
- **(H4) Asymptotic flatness.** x → 0 and r² p_r → 0 as r → ∞; N → 1.
- **(H5) Dominant energy condition.** ρ ≥ |p_r| and ρ ≥ |p_t|.

The clock differential is D := N(∞)/N(inner), where "inner" means the cavity (on which N is constant) or the centre. Proper mass: M_p = ∫ ρ dV_proper = ∫ 4πr²ρ (1 − x)^{−1/2} dr.

## 2 Structure equations

Einstein's equations give m′ = 4πr²ρ and N′/N = (m + 4πr³p_r)/(r(r − 2m)). Conservation gives the anisotropic TOV equation p_r′ = −(ρ + p_r)(m + 4πr³p_r)/(r(r − 2m)) + 2(p_t − p_r)/r. With s = ln r and

  x = 2m/r,  u = 8πr²ρ,  z = 8πr²p_r,  v = 8πr²p_t,

and dot = d/ds:

  ẋ = u − x,  ż = 2v − (u + z)(x + z)/(2(1 − x)).  (2.1)

The DEC reads u ≥ 0, |z| ≤ u, |v| ≤ u. (E86 part A rederives (2.1) from the Einstein tensor; residuals 0.)

## 3 Two integral identities

d/ds ln[N/√(1 − x)] = (u + z)/(2(1 − x)) (E86 part A). Hence, since x = 0 at the inner boundary and at infinity:

  ln D = ½ ∫ (u + z)/(1 − x) ds,  (3.1)

  K_p := ∫ dM_p / r = ½ ∫ u/√(1 − x) ds.  (3.2)

**Theorem.** ln D ≤ 2√2 K_p, i.e. ∫ L ds ≤ 0 with L := (u + z)/(1 − x) − 2√2 u/√(1 − x).

## 4 The calibration

Let k = √2/4, σ := √(1 − x) ∈ (0, 1], and

  Φ(x, z) = −k z/√(1 − x) + b(x),
  b′(x) = 1 + 1/(1 − x) − (3√2/2)/√(1 − x) − (√2/8) x/(1 − x)^{3/2},
  b(x) = x − ln(1 − x) + 3√2 √(1 − x) − √2(2 − x)/(4√(1 − x)) − 5√2/2,  b(0) = 0.

Along any solution of (2.1), Ġ := dΦ/ds − L = Φ_x (u − x) + Φ_z ż − L. **Claim: Ġ ≥ 0 for every DEC state (x, z, u, v) with 0 ≤ x < 1.**

*Step 1 (v).* ∂Ġ/∂v = 2Φ_z = −√2/(2σ) < 0, so the minimum over |v| ≤ u is at v = u.

*Step 2 (u).* With v = u, Ġ is affine in u with slope exactly **1** (all x- and z-dependence cancels; E86 B). So for fixed (x, z) the minimum over u ≥ |z| is at u = |z|.

*Step 3 (u = |z| = t ≥ 0).* Ġ becomes a quadratic A t² + B_± t + C in t ≥ 0, for z = ±t, with

  A = k/(2σ³) > 0,  C = x β(x),  β := −b′ = (−8σ³ + 11√2 σ² − 8σ + √2)/(8σ³).

- **β > 0 on (0, 1]:** the cubic −8σ³ + 11√2σ² − 8σ + √2 has no root in (0, 1] (exact root isolation; minimum √2/8 ≈ 0.1768 at σ = √2/4 — *erratum 2026-12-06: earlier text said 'at σ = 1', where h = 12√2 − 16 ≈ 0.971*; interval arithmetic lower bound 0.174). Hence C ≥ 0 and in vacuum (u = z = v = 0) Ġ = xβ ≥ 0.
- **z = +t:** 4AC − B₊² = σ²(1 − σ²)(√2σ − 1)²/(2σ⁶) ≥ 0. So the quadratic is non-negative for all t.
- **z = −t:** σ³B₋ = σ³ + (√2/4)σ² + σ − √2/4, which is ≥ 0 for σ ≥ σ₁ = 0.29644 (single root). For σ < σ₁ the linear coefficient is negative but 4AC − B₋² = σ²(1 − 7σ² − 2σ⁴)/(2σ⁶) ≥ 0 for σ ≤ σ₂ = 0.37075. Since σ₁ < σ₂ the two cases cover (0, 1]; a quadratic with A > 0, C ≥ 0 and either B ≥ 0 or non-negative discriminant condition is ≥ 0 on t ≥ 0.

Therefore Ġ ≥ 0 everywhere. ∎ (claim)

## 5 Conclusion of the proof

On each smooth piece, ∫ L ds = Φ|_end − Φ|_start − ∫ Ġ ds ≤ ΔΦ. Φ is continuous wherever x and z are (density and tangential-stress discontinuities do not affect it). At both ends x = z = 0 (cavity wall without a surface layer, or regular centre; and infinity by (H4)), where Φ = b(0) = 0. Hence ∫ L ds ≤ 0, i.e.

  **ln D ≤ 2√2 (G/c²) ∫ dM_p/r,** and since r ≥ R_c on the matter, **M_p ≥ c² R_c ln D /(2√2 G).**

## 6 Distributional thin shells (OQ-90)

A surface layer is the limit of a layer of vanishing proper thickness in which u → ∞, with z bounded and v = ν u, |ν| ≤ 1 (pointwise DEC; any shell obeying the surface DEC σ_s ≥ |𝒫| admits such a smoothing, e.g. ν = 𝒫/σ_s). In (2.1), Ġ = c(x, ν) u + O(1) with

  c(x, ν) = 1 + (√2/2)(1 − ν)/√(1 − x) ≥ 1,

independent of z (E86 B, exact). Since dx = u ds + O(ds) across the layer, Φ_out − Φ_in − ∫_layer L ds ≥ x_out − x_in > 0. The inequality therefore holds across every DEC surface layer, whether it sits on vacuum or is embedded in matter, and on the cavity wall. Shells are strictly sub-optimal. Numerical check: 400 random embedded layers (thickness 10⁻⁶–10⁻³, random z on entry, random ν(x) profiles): minimum margin 0.016 > 0; margin − Δx ≥ −4.6×10⁻⁵ (an O(ε) finite-thickness correction); convergence in ε shown in E86 D. **OQ-90 is closed.**

## 7 Sharpness

The integrand Ġ vanishes only at x = ½, z = u = v = ½, the self-similar stiff state (p_r = p_t = ρ, 8πr²ρ = ½), on which L = 0. The causal isotropic equation of state p = ρ − ρ_s (sound speed c, DEC, finite surface) realises the approach: as ρ_c/ρ_s → ∞ the interior follows the stiff plateau over ~½ ln(ρ_c/ρ_s) e-folds and ln D/(2√2 K_p) → 1 (0.399, 0.761, 0.872, 0.913, 0.934, 0.947, 0.955, 0.961, 0.966 for ρ_c/ρ_s = 10⁻¹…10¹⁵; regular centre; E86 E). Hence **2√2 is the optimal constant** for the weighted-radius inequality. These near-sharp stars lie far beyond the first maximum of M(ρ_c) and are radially unstable (E88 D). The cavity-radius consequence is not sharp: κ := inf M_p/(R_c ln D) satisfies 0.354 ≤ κ ≤ 0.570 (smallest DEC-admissible full-GR configuration found, ln D = 1.56); the weak-field limit is 0.904; κ itself is open (OQ-89, E87).

## 8 Remarks and status

- The proof uses the tangential DEC (Step 1) and the boundary conditions (§5) essentially. PR03's pointwise obstruction shows that the radial DEC alone is insufficient.
- **Failed approach (methodological warning).** A Hamilton–Jacobi–Bellman value-function computation (E83 G) produced a spurious positive value from grid cutoff and interpolation. A coarse direct-collocation optimisation for OQ-89 (E87 C) likewise produced inadmissible "optima". Numerical optimal control near x → 1 must be validated by accurate re-integration.
- **Prior art.** Snippet-level only: Buchdahl (1959), Ivanov (2002, anisotropic surface-redshift bounds), Andréasson (2006/2008, shells and anisotropic Buchdahl bounds), Karageorgis & Stalker (2008), Visser 2003 (gr-qc/0306038, central redshift). Full texts were not reachable (arxiv.org blocked by network policy). **No novelty claim is made.**


## 9 Errata and supersession (2026-12-06, CP21)

- §4 location of the minimum of the β cubic corrected (value unchanged). The analytic version (h′ roots √2/4 and 2√2/3) is in `PREPRINTS/P02/P02_manuscript_v0.2_PRIVATE.md` §6.
- §6 smoothing argument superseded by the exact Israel-junction lemma (E93; P02 v0.2 Lemma 3).
- §7 sharpness now has an exact analytic construction (E111; P02 v0.2 Proposition 4). κ upper bound is 4/(5 ln 5) (CL-146), not 0.570.
