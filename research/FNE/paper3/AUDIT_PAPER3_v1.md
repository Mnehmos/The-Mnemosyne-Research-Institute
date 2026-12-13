# Audit of the uploaded Paper III v1 ("Energy moments and the cost of negative null stress"), 13 Dec 2026

Private verification record. Source: III.tex from FNE-Manuscripts-v1.zip.

## 0. What the upload contains

- The upload has three manuscripts: II.tex, III.tex, IV.tex, plus their PDFs and build.sh.
- **The FNE-006–011 source reports are still not present.** The v1 manuscripts are syntheses, not the reports.
- So claims that depend on those reports' own arguments, such as the Gaussian support classification at fixed mean
  energy, are audited here only as they appear in III.tex.

## 1. Normalization: reconciled

- v1 uses T(F) = ∫ :(i/2){ψ†M∂_kψ − …}: dF with k = (1, n) and M = 1 − α·n. For n = e_z this is **4 T_vv**, so k·P = 2a_P.
  Papers II and IV v1 use the same convention.
- The shared memory notation and my THEOREMS files use T_vv itself. Conversion rules:
  - deficits D: v1 = 4 × mine;
  - J_s: v1 = 16 × mine;
  - the pair density π/(4(2π)⁶)(k·P)⁴ b³(1/3 − b²/5) with k·P = 2a_P is my (2π)⁻⁶(π/30)a_P⁴ × 16 at b = 1.
- **The "‖w‖² = 16" discrepancy noted in THEOREMS_ENERGY §3 is resolved.** v1's C_w = ‖w‖²/(240π²) is
  16 × my ‖w‖²/(3840π²), which is exactly the 4T_vv factor squared. D₁ ~ √(2UC_w) τ⁻² is then identical to my
  R1.3 law. **Status: consistent.**
- **Action:** the shared notation file must state which normalization the manuscripts use. All three v1 manuscripts use
  4T_vv. My Table 1 constants must be multiplied by 4 before entering a v1-convention manuscript.

## 2. Theorem 1 (support classification for ⟨H^s⟩ ≤ U, s ≥ 1)

| row | v1 claim | check against independent work |
|---|---|---|
| full spacetime, timelike 3-plane | all s ≥ 1 | consistent with my Theorem C′ + Lemma N; the full-spacetime Schur/HS argument is the same as my R1.1 |
| timelike 2-plane ∋ k (includes the DSNEC u–v geometry) | all s ≥ 1 | consistent: my Theorem A gives the *rate*, √⟨P_u⟩ (√P_u even with no H^s budget). **v1 has no growth-law statement; Theorems A/B are additional to v1** |
| oblique timelike 2-plane | s ≥ 2 | not re-derived |
| timelike line | s ≥ 3 | consistent with the archive's Prop 6 necessity (worldline α = 3) and with Fewster–Osterbrink's "powers below 3 fail" for the scalar; sufficiency not re-derived |
| null, k ∥ radical | s > 1 + (3−d)/2 | not re-derived. For a null hyperplane (d = 3) the threshold is s > 1, i.e. **s = 1 fails**; agrees with the log law of §4 below |
| null, other k | s > 5 + (3−d)/2 | not re-derived |
| spacelike incl. point | s > 8 − d | d = 3 gives s > 5, which matches my R1.3 instantaneous result (s = 5 critical, log). The point (d = 0) gives s > 8, consistent with the IR/UV discussion (the UV tail ω^{7−s}) |

**Issue 1 (minor).** The necessity proof for the strict null/spacelike thresholds relies on "number costs stay bounded by
the endpoint estimates". That endpoint number bound is the crux and is only sketched (cube-block HS bounds). It is
plausible but should be marked as a sketch.

**Issue 2 (IR, the synthesis's point).** v1 defines J_s(I) over intervals and uses tails [1,∞). So v1 already avoids
the IR divergence that my original C1 statement had. **Status: v1 correct here; my original statement was the
erroneous one, now fixed in R1.2.**

## 3. Sharp coefficients (v1 §4)

- D₁(U) = 2√(UJ₁) + o(√U) as U ↓ 0, for fixed sampling. Consistent with C3 and with Paper IV's Gram bound.
  Note that v1 states this as small-U asymptotics, while my C3 is an additive O(M) statement. They are compatible.
- **Proposition (D_s ~ 2√(UJ_s) for every s ≥ 1 as J_s → ∞).** This is stronger than my R1.3, which leaves a factor
  2^{(s−1)/2} (4 at s = 5). v1's upper-bound proof splits hard and soft modes, and keeps only kets with exactly one hard
  particle of each species against the low-energy bra.
  - Assessment: the idea is sound. Restricting to a single hard pair is what removes the 2^{s−1} loss of the crude
    inequality (car).
  - The step "the low-bra contraction is bounded by ‖χ(p,q)‖ and ∫ω^s‖χ‖² ≤ U" needs ⟨H^s⟩ ≥ ∫ω^s‖χ‖². That holds
    because H ≥ E_p + E_q on that sector, together with the monotonicity of x^s.
  - **Status: PROOF-DRAFT (plausible, not yet re-derived line by line).** If it holds, my s = 5 coefficient window
    closes to exactly 2√(U C_w log(1/τ)) (v1 units).
- Gaussian time gate: D_s ~ √(2UC_wΓ((5−s)/2)) τ^{−(5−s)/2} for s < 5, and 2√(UC_w log(1/τ)) at s = 5.
  **Re-derived independently (R1.3); matches after the factor-16 conversion of J.**

## 4. Aligned null width (the square-root-log null-width divergence)

v1 claims D₁(U) ~ 2√(U log(1/ℓ) / (160 π^{7/2} √det Σ_qq κ^{5/2})).

I re-derived the arithmetic from v1's ρ:
- d⁴P = 2 dA dB₀ d²Z and k·P = 2A.
- The B₀ integral gives (2/15) log(1/ℓ).
- The prefactor is 2 · π (2A)⁴ /(4(2π)⁶) × 2/15 = A⁴/(60π⁵).
- The transverse Gaussian integral is π/√det Σ_qq · e^{−κA²}.
- ∫₀^∞ A⁴ e^{−κA²} dA = 3√π/(8κ^{5/2}).
- Product: log(1/ℓ) / (160 π^{7/2} √det Σ_qq κ^{5/2}). **The constant is reproduced exactly.**

The upper estimate needs the aligned number term to be uniformly bounded in ℓ (the "parallel cube bound at r = 0").
That was not re-derived. **Status: coefficient arithmetic VERIFIED; number-term uniformity PROOF-DRAFT.**

## 5. Scope section (v1 §5)

- "A fixed one-particle momentum cutoff alone suffices". Consistent with my B2, which gives the exact linear slope in
  the u–v geometry.
- "A cap of two particles leaves the trial state available". Consistent: a particle-number cap fails whenever the
  pair amplitude is not Hilbert–Schmidt. In the u–v Gaussian geometry B is HS, which is why my B1 finds a finite linear
  law there. **v1 should qualify the statement by geometry.**
- "Hard spectral cutoff on H controls all moments". True.

## 6. What v1 lacks that the independent work supplies

1. The √P law for the DSNEC (u–v) geometry under a P_u budget: exponent proven, constants within √3, and the
   particle/antiparticle factor. This is a separate, explicit rate theorem (THEOREMS_2D.md).
2. The particle-number linear law with an explicit constant, 0.963 of the Fragoso–Guo value per particle.
3. The Hardy-space Lieb–Thirring structure, and the conjecture on its sharp constant.
4. The trace-class versus energy-weighted pair estimate for nonsmooth f_u.

## 7. Recommended edits to Paper III v1

1. Add a section with the u–v √P rate theorem (converted to the 4T_vv convention: coefficients × 4).
2. Mark the endpoint number estimates and the hard/soft Proposition as requiring full proofs.
3. Qualify the "cap of two particles" sentence by geometry.
4. State the normalization explicitly in the abstract or in §1, since the archive and the shared memory use T_vv.
5. Cite Fewster–Kontou and Casini–Martinek alongside Fewster–Osterbrink.
