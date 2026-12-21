# Audit of Paper III: resource-constrained inequalities (13 Dec 2026)

**Audited sources** (branch `claude/fne-paper3` at de8436c):
- `research/FNE/paper3/manuscript/PAPER3_DRAFT.md` (v0.3);
- `THEOREMS_2D.md`, including revision R1;
- `THEOREMS_ENERGY.md`, including revision R1.

**Auditor.** This session, Claude lineage. The sources were also produced in the Claude lineage, so this is an
**internal adversarial cross-check, not independent peer review**. Nothing here promotes a claim beyond PROVEN-INTERNAL.

**Standard.** Analytical arguments were checked line by line. Numerics (`code/a02`, `a03`) are used only as
cross-checks.

---

## KISS summary

1. **The headline "conjecture" of Paper III is in fact provable, and we prove it here.**
   - The paper's sharp Hardy-space Lieb–Thirring inequality (H-LT1, Conjecture 3.3) holds with the semiclassical
     constant.
   - The proof is short. The kinetic energy of fermions on the Hardy space is *exactly* a sum of squares of
     density-shift operators (a bosonization identity). Cauchy–Schwarz then gives Tr(Dγ) ≥ π∫ρ².
   - Consequence: the √P law has an **exact** leading coefficient, 2√S, for every mass. The gap factor √3 disappears.
2. **One proof in the paper has a genuine gap, but it is repairable.**
   - The attainability half of Theorem 4.2 (A2) picks μ = √(S/P) without knowing ⟨P_u⟩ for the chosen state.
   - Two repairs are given: a convex-duality argument (no new input), and the derivative asymptotics that follow once
     H-LT1 is proven.
3. **Everything else checked out**:
   - the Rumin-type bound H1 (constant 3);
   - the Berezin–Lieb lower bound H2;
   - the antiparticle doubling;
   - the pair-kernel estimates;
   - the energy-normalised particle bound (Lemma N);
   - the infrared correction to the energy-moment criterion (Theorem C′);
   - the pair spectral density;
   - the short-time laws;
   - all numerical constants, to 6–7 digits.
4. **The draft manuscript lags its own working files.**
   - v0.3 still says the energy-moment sufficiency depends on Paper II's trace estimate. Revision R1 (Lemma N) removed
     that dependency.
   - It still calls the √P coefficient conjectural.

---

## 1. Results verified as stated (PROVEN-INTERNAL, internal check)

| item | where | how it was checked |
|---|---|---|
| Lemma 2.1 / §1 reduction; spin decoupling; massless kernel M ⊗ G; mass compression | draft §2, 2D §1 | Matches this lineage's Lemma 1 (FNE-V, Lean-checked algebra) and the v03d/v12 numerics |
| Antiparticle sector carries an identical copy (multiplicity 2) | 2D §1.8 | Independent argument: T_μν is charge-conjugation invariant and C maps the particle one-body operator onto the antiparticle one. A non-symmetric f_v gives M̄ = Mᵀ, which has the same spectrum. |
| Lemma H1 (constant 3) | draft L3.1, 2D §2 | Line by line. ⟨e_u, P_{<t} e_u⟩ = t/2π in the convention ψ(u) = (2π)^{−1/2}∫ψ̂e^{ibu}. ∫₀^{2πρ}(√ρ − √(t/2π))² dt = πρ²/3. The pointwise minimum of μπρ²/3 − Wρ is −3W²/(4πμ). |
| Lemma H2 (Berezin–Lieb, liminf ≥ ∫W²/4π) | draft L3.2, 2D §2 | Resolution constant C_ψ = 2π∫\|ψ̂\|²/t. ∫dσ σ⁻²(W − 1/σ)₊ = W²/2. The liminf step is Fatou, since the integrand is ≥ 0. |
| Theorem 4.1 / A1 (rigorous upper bound with constant √3) | draft, 2D §3 | Sum over k with 4 copies gives 3S/μ. Pair step: each b†(e)d†(f) has X² = 0 and ‖X‖ ≤ 1, so its numerical radius is ½, and \|⟨pair⟩\| ≤ ‖B̃‖₁ per spin copy. |
| B1 (particle number) and B2 (per-mode cutoff) | draft Th 4.3 (i), (ii) | Lower bound: h ≥ λ₁‖G‖. Attainment: the Toeplitz top is essential spectrum. Tr(Π_Λ G Π_Λ) = ΛG(0). |
| R1.2 energy-weighted pair bound and J_u | 2D R1.2 | αα† ≤ γ_e and α†α ≤ γ_p follow from 0 ≤ Γ ≤ 1. J_u = ‖a-part‖²_HS · ∫₀^∞\|G(β)\|² dβ, so finiteness ⟺ f_u ∈ L². The b-factor is exactly √π/2 at unit Gaussians. |
| Pair spectral density (π/30)a_P⁴ | ENERGY §1 | Rest-frame computation re-done by hand (∫n²(1−n²)dΩ = 8π/15, total πω⁴/480). Also identical to VR-19's massive formula (`verification/code/v08`) at β = 1. |
| Product-sampling constant 1/(3840π²) | ENERGY §1 | (2π)⁻⁶ (π/30)(1/16)(2π)³ = 1/(3840π²) |
| C1 / C′ (pair-sector bound) | ENERGY §2, R1.2 | Cauchy–Schwarz with weight; dΓ(E^s) ≤ H^s for s ≥ 1 (superadditivity on fermionic occupations) |
| C2 (necessity, trial pair state) | ENERGY §2 | ε = MN²/J ≤ 1 since N² ≤ E₀^{−s}J. The cross term is −2√(MJ). ⟨χ, (Φ + Φ†)χ⟩ = 0. |
| **Lemma N** (energy-normalised particle bound, ±Q ≤ C_f E, every m ≥ 0) | ENERGY R1.1 | All three blocks checked. HH: E/E′ ≤ 1 + \|K\|. LL: ∫_B\|p\|·∫_B 1/\|p′\| = π·2π. LH: r² ≤ E′/E ≤ (1 + \|K\|)/E. For product sampling, Φ = \|ŵ\| uniformly in τ. |
| **IR correction** (Theorem C′: finite ⟺ J_s^{UV} < ∞) | ENERGY R1.2 | The IR divergence of J_s for s ≥ 8 is confirmed: ∫r³ · r⁴ · r^{−s} dr. The weight W(E) = E (E < 1), E^s (E ≥ 1) gives ΣW\|α\|² ≤ ⟨H⟩ + 2^{s−1}⟨H^s⟩. |
| Short-time laws (inverse square at s = 1; √log at s = 5) | ENERGY R1.3 | ∫ω³e^{−τ²ω²} = 1/(2τ⁴), giving the coefficient ‖w‖₂/(π√1920). At s = 5, ∫₁^∞ω⁻¹e^{−τ²ω²} ~ ln(1/τ), and the bounds differ by a factor √16 = 4. |
| Lemma U (time-averaging monotonicity) | ENERGY §6 | Concavity of X ↦ −Tr X⁻ plus Jensen. Correct, though now superseded by Lemma N. |

**Numerical constants (Table 1)** were recomputed independently with two quadratures (`code/a03` →
`results/a03.json`):

| quantity | value | agreement |
|---|---|---|
| λ₁ | −1.2907163e-4 | 7 digits |
| S_tot | 5.90564e-8 | agrees |
| 2√S | 4.86030e-4 | agrees |
| 2√(3S) | 8.41829e-4 | agrees |
| one-particle infimum | −3.235346e-4 | agrees |
| ‖a-part‖₁ | 0.2654676 | agrees |
| ‖b-part‖₁ | 0.7961418 | agrees |
| C_B | 1.070711e-2 | agrees |
| J_u | 3.79e-5 | agrees |
| 4Σ\|λ_k\| | 5.16616e-4 | agrees |

Observation: λ₁² carries 99.99996% of Σλ_k², and only four negative eigenvalues exceed 10⁻¹⁴ in magnitude.

---

## 2. Finding F3-1: H-LT1 (Conjecture 3.3) is a theorem. PROVEN-INTERNAL (new in this audit)

**Theorem (sharp Hardy-space kinetic inequality).** Let 𝔉 be the fermionic Fock space over H²(ℝ), the
positive-frequency Hardy space in the variable u, with D = −i d/du ≥ 0. For every state ω on 𝔉 with ⟨dΓ(D)⟩_ω < ∞
and one-body density ρ_ω(u):

  ⟨dΓ(D)⟩_ω ≥ π ∫ ρ_ω(u)² du.

In particular, Tr(Dγ) ≥ π∫ρ_γ² for every 0 ≤ γ ≤ 1 on H². Dually, for every real W and μ > 0,

  Tr(μD − ΠWΠ)⁻ ≤ ∫ W₊² / (4πμ).

The constant is sharp. Equality holds for the one-particle state ψ̂(b) ∝ e^{−λb}, and asymptotically in the
semiclassical limit.

**Proof.**
1. **Shift operators.** Put j_k := ∫₀^∞ c†(b) c(b + k) db for k > 0, in the momentum (b) representation.
2. **Normal ordering.** CAR gives
   j_k† j_k = ∫db n(b + k) − ∫∫ c†(b+k) c†(b′) c(b) c(b′+k) db db′.
3. **One-body term.** Integrating over k > 0, the first term gives ∫₀^∞ dc · c · n(c) = dΓ(D).
4. **Two-body term vanishes.**
   - Write x = b + k, y = b′, z = b, w = b′ + k. Then x + y = z + w, and the kernel is 1{x > z}.
   - The two-body density is antisymmetric in (x, y) and in (z, w), so only the antisymmetrisation
     ¼[1{x>z} − 1{x>w} − 1{y>z} + 1{y>w}] survives.
   - Under x + y = z + w this vanishes identically off the ties x = z and x = w, which have measure zero. (Case check:
     order x ≥ y, z ≥ w. If x > z then y < w, so all four indicators give 1 − 1 − 0 + 0 = 0. If x < z then y > w and
     x ≥ w, giving 0 − 1 − 0 + 1 = 0.)
5. **Identity.** Hence, on finite-particle vectors with smooth compactly supported b-wavefunctions,

   dΓ(D) = ∫₀^∞ j_k† j_k dk.

6. **Cauchy–Schwarz.** ⟨j_k† j_k⟩_ω ≥ |⟨j_k⟩_ω|², valid for any state, pure or mixed.
7. **Plancherel.** With ψ(u) = (2π)^{−1/2}∫ψ̂(b)e^{ibu}db and γ̂(x, y) = ⟨c†(y)c(x)⟩, the Fourier transform of ρ is
   ρ̃(k) = ∫γ̂(b + k, b) db = ⟨j_k⟩. Since ρ is real, ∫ρ² = (1/2π)∫_ℝ|ρ̃|² = (1/π)∫₀^∞|⟨j_k⟩|² dk.
8. **Conclusion.** ⟨dΓ(D)⟩ = ∫₀^∞‖j_kΨ‖² dk ≥ π∫ρ². Extend to general γ (via quasi-free states) and to general states
   by monotone approximation.
9. **Dual form.** Tr((μD − ΠWΠ)γ) ≥ ∫(μπρ² − Wρ) ≥ −∫W₊²/(4πμ). ∎

**Checks** (`code/a02` → `results/a02.json`):
- The lattice identity H = Σ_{n≥1} j_n† j_n + N(N−1)/2 holds *exactly* (residual 0) on the full truncated Fock spaces
  with L = 6, 8 and 10 modes. The zero-mode term carries weight 2π/L and vanishes in infinite volume.
- The continuum antisymmetrised kernel is zero on 2 × 10⁵ random quadruples.
- The rank-one exponential equality case has ratio 0.99998.
- Random γ (ranks 1–7) give ratios 0.02–0.11, never above 1.

**Remarks.**
- This is the bosonization (Kronig/Sugawara) structure of a chiral fermion. The particle-only Hardy sector is the
  no-hole sector of the chiral field. **Originality is not claimed.** A literature check is required before the paper
  calls this new (candidates: bosonization texts, Kac–Raina, Langmann; chiral-CFT energy inequalities).
- **Consequence for Paper III.**
  - Theorem 4.1 sharpens to ⟨T(f)⟩ ≥ −2√(S⟨P_u⟩) − C_B, for every state and every m ≥ 0.
  - Theorem 4.2's limit exists and equals 2√S = 4.8603e-4 σ_v⁻³σ_u^{−1/2}.
  - The draft's §6 row "upper constant: within √3" becomes "sharp".
  - The P3-02/P3-04 numerics, with ratios ≤ 0.9997, are consistent with this. They are no longer needed as evidence.

## 3. Finding F3-2: gap in the attainability proof (A2 lower half and Theorem 4.2). Repaired

**The gap.** The written proof takes the spectral projection γ_μ of h_μ. It obtains ⟨T⟩ + μ⟨P_u⟩ ≤ −(S/μ)(1 − o(1)),
then "chooses μ = √(S/P)". This needs ⟨P_u⟩_{γ_μ} = S/μ²(1 + o(1)). That is neither proven nor implied by H1 and H2,
whose constants differ by 3. Without it:
- the state may violate ⟨P_u⟩ ≤ P;
- or, if ⟨P_u⟩ is small, the bound only yields the coefficient √S, not 2√S.

**Repair 1, convex duality (needs only H2).**
1. Over number-conserving quasi-free states, g(P) := −inf{Tr(hγ) : Tr(bγ) ≤ P} is concave and nondecreasing on
   (0, ∞), because the constraint set of γ is convex.
2. Its convex conjugate is φ(μ) = sup_P(g(P) − μP) = Tr(h + μb)⁻.
3. By biconjugation, g(P) = inf_μ(φ(μ) + μP).
4. H2 gives φ(μ) ≥ (1 − ε)S/μ for μ < μ₀(ε).
5. Hence g(P) ≥ min{2√((1 − ε)SP), μ₀P}, so liminf g(P)/√P ≥ 2√S. ∎

**Repair 2, with F3-1.**
1. Now φ(μ) = S/μ(1 + o(1)) from both sides.
2. For convex φ, the difference quotients sandwich the subgradient p(μ) = Tr(bγ_μ). So p(μ) = S/μ²(1 + o(1)).
3. The original spectral-projection construction therefore works as written, with μ = √(S/P)(1 + o(1)).

## 4. Finding F3-3: concentration argument for B3–B5 (2D §8). PROOF-DRAFT; closable

**What holds:**
- Var(P_u) ≤ ‖[b, γ]‖²_HS;
- [h_μ, γ] = 0 ⇒ μ[b, γ] = −Σλ_k[G, γ];
- ‖Gγ‖²_HS ≤ ‖G‖Tr(Gγ).

These all check.

**Previously missing premise.** ⟨P_u⟩ ≍ μ⁻² for γ_μ is now supplied by F3-1 with Repair 2.

**Remaining items to write out** (routine, but not yet written):
1. **The norm estimate ‖T(f)Ψ‖ = O(μ⁻¹), or the density-matrix version via Var(T).** On the span of the occupied
   channels, h = ⊕λ_kG is bounded. So for the quasi-free state Var(dΓ(h)) ≤ Tr(γh²) ≤ ‖λ₁G‖ · Tr(γ|h|) = O(μ⁻¹), and
   the pair part is bounded by ‖B̃‖₁. This gives what §8 needs.
2. **B5 infinitely many channels.** ⟨P_v⟩ = Σ_k(occupation in channel k)·⟨φ_k, aφ_k⟩ needs Σ_k|λ_k|⟨a⟩_k < ∞, or a
   truncation to finitely many channels. The truncation costs o(1) in the coefficient because Σλ_k² converges. Use the
   truncation; it avoids proving the trace bound.

With 1 and 2 written, B3–B5 become PROVEN-INTERNAL.

## 5. Finding F3-4: the manuscript lags the working files (editorial; required before review)

| PAPER3_DRAFT v0.3 says | should say (after R1 and this audit) |
|---|---|
| Abstract and §3: coefficient sharp "if" Conjecture 3.3 holds | Theorem (F3-1). Remove "conjecture". Cite the bosonization literature once checked. |
| §5: "Sufficiency depends on the energy-assisted particle bound proved in the companion paper (Paper II)" | Lemma N (R1.1) gives the particle bound directly for every m ≥ 0. **Paper III no longer depends on Paper II here.** Remove the dependency. |
| §5: "Particle-sector uniformity: … instantaneous trace bound is a proof draft" | Closed by Lemma N (uniform in τ). The §6 "Remaining input" is obsolete. |
| §6 table: "upper constant within √3" | Sharp |
| Theorem 4.3(iii) proof: "Var(P_u) = O(μ⁻³) against ⟨P_u⟩ ≍ μ⁻²" | Cite F3-1 with Repair 2 for ⟨P_u⟩ ≍ μ⁻², then complete items 1–2 of F3-3 |
| Theorem 4.1 as the √3 bound | Keep it as an elementary proof, but state the sharp version |
| Theorem C (draft §5): "finiteness iff J_s < ∞" | Theorem C′: iff J_s^{UV} < ∞. The unqualified form is false for s ≥ 8 (R1.2). |

## 6. Status after audit (Paper III)

| result | before | after audit |
|---|---|---|
| H1 (constant 3), H2 | PROVEN-INTERNAL | confirmed |
| H-LT1 (sharp constant) | HYPOTHESIS | **PROVEN-INTERNAL** (F3-1), originality unchecked |
| A1 / Th 4.1 | PROVEN-INTERNAL (√3) | confirmed; sharp form follows from F3-1 |
| A2 / Th 4.2 lower half | PROVEN-INTERNAL as claimed | **the proof had a gap**; repaired (F3-2); now PROVEN-INTERNAL |
| A2 exact limit 2√S | conjectural | PROVEN-INTERNAL |
| B1, B2 | PROVEN-INTERNAL | confirmed (number-conserving class; full Fock within C_B or 2√(J_u⟨P_u⟩)) |
| B3–B5 | PROOF-DRAFT | PROOF-DRAFT; the main premise is now proven, two routine items remain (F3-3) |
| Lemma N, Theorem C′, C2, short-time laws, s = 5 log law | PROVEN-INTERNAL | confirmed |
| pair-kernel regularity (trace class only verified for Gaussian; J_u route for L²) | PROVEN-INTERNAL | confirmed |
| optimal asymptotic coefficient at s > 1 | within 2^{(s−1)/2} | unchanged (open) |

## 7. Not audited here

- The literature positioning (Fewster–Osterbrink H-bounds; Casini–Martinek). These were read by the Paper III
  session; this audit did not re-read them.
- The originality of F3-1.
- s < 1, which is open in the source.
