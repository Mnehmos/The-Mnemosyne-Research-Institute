# Audit of "Sampling regularity and fluctuations of free Dirac null stress" (Paper IV v1, 13 Dec 2026)

**Source.** IV.tex from FNE-Manuscripts-v1.zip, which is identical in content to FNE-Paper-IV-v1.pdf. It was read in
full.

**Comparison base.** My independent Paper IV derivation (P4_VERIFICATION_RECORDS.md, in the same folder). FNE-012–014,
T03 and U05 are still not available; the upload contained manuscripts only.

## 0. Conventions (all three v1 manuscripts agree with each other)

v1 uses:
- k = (1, n);
- the observable 4T_vv, with M = 1 − α·n = 2A;
- the measure d⁴P with no (2π)⁻⁴;
- b where I write β, and λ_p = k·p = 2a_p.

Its ρ_m = π(k·P)⁴ b³(1/3 − b²/5)/(4(2π)⁶) per d⁴P, for 4T_vv. My ρ is (ℓ·P)⁴ h/(16π) per d⁴P/(2π)⁴, for T_vv.
Converting with factor 16 in the observable, (k·P)⁴ = 16(ℓ·P)⁴ and (2π)⁻⁴ gives **identical** results.

The shared memory notation (T_vv, A, ℓ) differs from v1 (4T_vv, M, k). **Recommendation:** keep v1's convention for
the manuscripts and add a one-line conversion to the notation file.

## 1. Claim-by-claim

| v1 item | Verdict | How checked |
|---|---|---|
| Kernels (A), (B) incl. spin factor (λ_pλ_q/(E_pE_q))^{1/2} | AGREES | Equals 4× my Q and B; spin sum checked numerically to 6e-15 (p01) |
| ρ_m, eq. (rho) | AGREES (exact) | p01 lab-frame integral to 1e-14; C_T = 2/π⁴ |
| C_w = ‖w‖₂²/(240π²) | AGREES | Plancherel plus the massless limit π/(30(2π)⁶) |
| Pair bound \|pair mean\| ≤ 2√(J_s)‖ω^{s/2}a‖, (car) with 2^{s−1} | AGREES at s = 1 with my Lemma 3 | Same Gram/CAR argument. My record adds that **the constant 2 is optimal**, plus the exact small-E law 𝔣(E) = −2√(J₁E) + O(E). Neither is in v1. |
| Thm 1.1: w ∈ L², vacuum variance ⟺ g ∈ H² | AGREES | My Thm 2(a), independent two-sided bounds |
| Thm 1.2: W(ŵ) < ∞, fixed-energy bound ⟺ g ∈ H^{3/2} | **VERIFIED (proof read and key steps re-derived)**; stronger than mine | See §2 |
| Thm 1.3: finite-rank nonseparable sums | PLAUSIBLE; Gram-limit step read, not re-derived | — |
| General sufficient condition ∫W(F̂(ν,·))dν < ∞ plus J₁ < ∞, no mass lower bound | **VERIFIED** (§2) | — |
| Necessity argument (ball \|K\| ≤ Z, transfer ≤ 2Z) | AGREES; it is cleaner than mine | Mine needed a global two-sided S_f. v1 needs only bounded transfer, so it works for every w. |
| Prop (H^{1/2} least universal order; Yukawa has finite W but is not in H^{1/2}) | **VERIFIED** | H^{1/2} ⇒ W is elementary. For Yukawa, ∫_{shell j} \|ŵ\|² ≍ 2^{−j}, so W < ∞. |
| Sharpness for σ < 1/2: ŵ = (1+\|z\|²)^{−(3−β)/2}, 1 < β < 3/2, annulus/band trial, deficit ~ Q^{β−1} | AGREES with my Thm 8 | Independent construction (cap vs annulus), same exponents. γ = 3 − β, so Q^{2−γ}. Det: δ^{3+β} vs δ⁴, negative iff β > 1. |
| Bounded spatial windows (any w ∈ L^∞ ∩ L¹, Schwartz g ⇒ two-sided control; includes sharp-edged sets) | **VERIFIED at outline level** | The kernel is ∫g(t) e^{iht} M_w e^{−iht} dt with spin and derivative multipliers. The off-diagonal energy-band growth (1+\|j−k\|) is beaten by the decay of ĝ. Consistent with my p03 numerics (ball shell ratio decreasing like Λ^{−1.6}). |
| Gamma thresholds α > 2, α > 5/2; α = 9/4 exponential-mollified variance ~ C_w π ε^{−1/2}/√2 | AGREES | Re-derived: ∫ x^{−1/2}/(1+x²) = π/√2 |
| Box^{*n}: n = 2 fails the mean test logarithmically; n = 3 passes both | AGREES | \|sinc\|^{2n} ≍ ω^{−2n} on a fixed fraction of periods |
| Fixed spectral cap proposition (capped preparations ⟺ H²) | PLAUSIBLE; read only | — |
| sd_Ψ(T_ε) − √V_ε = O(√⟨H²⟩ + √⟨H⟩), uniform in ε | PLAUSIBLE | [P, P†] ≤ V_ε and the reduced-density bound ‖B†φ‖² ≤ (∫\|B\|²/E_p)⟨E⟩ were checked. The d Γ(A)² expansion was not re-derived. |
| Mass check J₀ ~ 2mJ₁ ~ πΓ(5/2)e^{−4m²τ²}/(24(2π)⁶τ⁵) ∫e^{−τ²z²}\|ŵ\|² | AGREES | Re-derived via u = ω² − z² − 4m², b³ ≈ u^{3/2}/(2m)³ |

## 2. Re-derivation of the v1 number-term estimate (the key new step)

1. **Split.** ½(λ + λ') = √(λλ') + ½(√λ − √λ')².
   - The √(λλ') part gives the kernel φ(p)φ(q)F̂(p − q) with φ = λ/√E. This is ≥ 0 for F ≥ 0 (Bochner).
   - Only the remainder R = ½(√λ − √λ')² needs control. **So the bound is one-sided by design.**
2. **R ≤ C|z|²/S, with z = p − q and S = E_p + E_q.**
   - First, |∇√λ|² = (2λ/E − m²/E²)/(4λ) ≤ 1/(2E).
   - If |z| ≤ S/4, the segment from p to q stays at energy ≥ S/4, because E is 1-Lipschitz. Hence
     (√λ − √λ')² ≤ 2|z|²/S.
   - If |z| > S/4, then (√λ − √λ')² ≤ |λ − λ'| ≤ 2|z| ≤ 8|z|²/S. ✓
3. **Fiber HS norm.** Use the unitary L²(d³p) → L²(dE dΩ), ψ ↦ (PE)^{1/2}ψ, and the surface-measure identity
   ∫∫δ³(z − p + q) dσ_P dσ_Q = 2πPQ/|z| on P − Q < |z| < P + Q. Then
   HS² = 2π EE' ∫ d³z |K|²/|z| ≤ (C/S²) ∫_{|z|<S} |z|³ |F̂(ν, z)|² ≤ C' W(F̂(ν,·))².
   I re-derived this, including the S < 1 case. ✓
4. **Young on the energy half-line** gives remainder ≥ −C⟨H⟩ with C ∝ ∫W(F̂(ν,·))dν. For product sampling this is
   W(ŵ)‖ĝ‖₁, and g ∈ H^{3/2} gives ĝ ∈ L¹. No mass lower bound is used. ✓

**Consequences for my own record.** v1 resolves three items I had left open:
- P4-O1: the Yukawa / γ = 2 endpoint is bounded;
- P4-O3: H^{1/2} alone suffices, since H^{1/2} ⇒ W < ∞;
- P4-O2: sharp-edged ball and box windows are bounded, via the bounded-window argument.

v1 also removes the m > 0 restriction of my Lemma 4. My envelope Theorem 7 is **superseded**: W is weaker than the
pointwise envelope and covers more windows.

## 3. Issues and suggested edits for v1

1. **Convention note.** Add one sentence giving T_vv, ℓ = k/2 and the (2π)⁴ factor between d⁴P and d⁴P/(2π)⁴, so
   readers can compare with the shared notation and the literature, where ⟨TT⟩ = C_T I/x⁸ and C_T = 2/π⁴.
2. **Optional additions from the independent derivation:**
   - (a) the constant 2 in the pair bound is optimal, and 𝔣(E) = −2√(J₁E) + O(E) exactly as E → 0;
   - (b) h(b) = 2/15 − x²/4 + O(x³) with x = 4m²/P², so there is no O(m²) term;
   - (c) the massless C_T check;
   - (d) moving detectors f_t(t)w(x − vt) keep both thresholds;
   - (e) d_u unsampled spatial directions shift both thresholds by d_u/2;
   - (f) the vacuum-coherence signal-to-noise ratio is ≤ √(2E/m)(1 + o(1)), using J₁ ≤ J₀/(2m), and v1's mass check
     shows this is asymptotically attained.
3. **Theorem 1.2 wording.** "exactly when g ∈ H^{3/2}" holds for every U > 0 under W(ŵ) < ∞. The necessity half uses
   only ŵ ≠ 0 near 0, so state that it holds for every probability density w.
4. **"Divergence concentrated exclusively at spatial momenta escaping every ball is outside the necessity argument".**
   Good that this is stated. Consider giving an example or saying it is open.
5. **Bounded-window paragraph.** Write out the unitary-averaging step, ĝ(E − E') = ∫ g(t) e^{iEt} e^{−iE't} dt, so
   the block bound is visibly ‖g‖₁‖w‖_∞ times the derivative factor.

**Verdict.** No mathematical error found in the parts re-derived. The core theorems of v1 independently agree with my
derivation, and v1 is stronger on the spatial side. Recommend v1 as the base manuscript, with the additions in item 2.
