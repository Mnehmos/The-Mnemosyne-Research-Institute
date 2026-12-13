# Paper III working file: resource-constrained bounds for double-null sampling at a fixed transverse point

Private verification material. Written 13 Dec 2026. Notation follows the shared FNE conventions
(v = t + z, u = t − z, a = (E − p_z)/2, b = (E + p_z)/2, T_vv = Re ψ†A i∂_vψ, A = (1 − α_z)/2).
Status labels follow the archive taxonomy: PROVEN-INTERNAL, PROOF-DRAFT, NUMERICAL, HYPOTHESIS.

**New versus verification.** Section 1 re-derives the archive's cycle-1 reduction (verification). Sections 2–6 are new:
the archive had only the semiclassical heuristic (cycle-1 §1.6, E05) for the √P law, counted particles only, and had
no rigorous bound sharper than CP085 (factor ≈ 67 above the heuristic coefficient).

## 0. Setting

Sampling f(x) = 2 f_v(v) f_u(u) δ²(x⊥), with f_v and f_u probability densities in v and u, so that ∫ f d⁴x = 1.
F, G are their Fourier transforms, F(0) = G(0) = 1. T(f) = ∫ f :T_vv: d⁴x. This is the geometry of the
Fragoso–Guo double-smeared null energy condition (DSNEC), where the unconstrained infimum is −∞ (CP084).

Resource operators, all second-quantized one-body operators dΓ(·) summed over spins and charges:
- P_u = dΓ(b), the u-momentum;
- P_v = dΓ(a);
- H = P_u + P_v, the free Hamiltonian;
- N, the number of particles plus antiparticles.

Standing hypothesis (G): f_v is a Gaussian of SD σ_v (the theorems hold verbatim whenever M⁻ below is Hilbert–Schmidt),
and f_u ∈ L¹ ∩ L^∞ with f_u ≥ 0.

## 1. Reduction (verification of cycle-1 §1.3 and FNE-V Lemma 1). PROVEN-INTERNAL

1. Spin decoupling (archive Lemma 1, independently re-derived there and Lean-checked) gives two identical copies.
2. In one copy, the particle kernel is Q₊(k,k′) = (2π)⁻³ ((a+a′)/2) √(aa′/(EE′)) f̂(E−E′, k−k′).
3. With f as above, f̂(E−E′, k−k′) = F(a−a′) G(b−b′), because ωt − K_z z = (ω−K_z)v/2 + (ω+K_z)u/2 and d⁴x = ½ du dv d²x⊥.
4. Change variables k ↦ (a, b, θ). The Jacobian is d³k = 2E da db dθ, with region 4ab ≥ m².
   Re-checked: ∂(k_z, |k⊥|²/2)/∂(a,b) has determinant −2(a+b).
5. Put χ = √(2E) Ψ. The kernel does not depend on θ, so only the θ-average survives, with a factor 2π.
6. Massless result: one copy and one charge act on L²(ℝ₊, da) ⊗ L²(ℝ₊, db) as **T₁ = M ⊗ G**, where
   - M(a,a′) = (a+a′) √(aa′) F(a−a′) / (4π²);
   - G(b,b′) = G(b−b′).
7. In the conjugate variable u, G = 2π Π f_u Π, where Π is the Hardy projection onto positive b-frequencies.
   One-particle P_u acts as multiplication by b, i.e. D = −i d/du on the Hardy space H².
8. **Antiparticles.** Normal ordering of the d d† term gives +((a+a′)/2) √(aa′/(EE′)) d†_{k′} d_k e^{i(k′−k)x}. This is the
   same kernel. So the antiparticle sector carries an identical copy of M ⊗ G (re-derived here).
   **The archive's E05 counted particles only.**
9. Pair term, per copy: B̃ = (2π)⁻² (a₁−a₂) √(a₁a₂) F(a₁+a₂) G(b₁+b₂), entering as Σ B̃ b†d† + h.c.
10. **Mass.** For m > 0 the one-particle space is L²({4ab ≥ m²}). Every operator above is the compression of the
    massless one to that region, and the resource operators are unchanged.

Numerical cross-checks (`results/p3_01.json`, unit SDs):
- λ₁(M) = −1.290716e-4, converged to 7 digits in the quadrature.
- One-particle infimum λ₁ · 2π‖f_u‖_∞ = −3.235346e-4. This equals the archive's independent N-λ₂ value −3.23533e-4.

M ≥ −Q with Q trace class (archive Lemma 7, an exact identity). So M has discrete negative spectrum
λ₁ ≤ λ₂ ≤ … < 0, with Σ|λ_k| ≤ Tr Q.

## 2. Hardy-space Lieb–Thirring lemmas (new)

**Lemma H1 (Rumin bound). PROVEN-INTERNAL.**
- Statement: let 0 ≤ γ ≤ 1 be trace class on H², with density ρ(u) = γ(u,u). Then Tr(Dγ) ≥ (π/3) ∫ ρ².
  Consequently, for W ≥ 0 in L²:  Tr(μD − ΠWΠ)⁻ ≤ 3 ∫W² / (4πμ).
- Proof.
  1. Let P_{<t} be the spectral projection of D on (0,t). Write e_u for the evaluation kernel of H², and put
     ρ^{≷t}(u) = ⟨e_u, P_{≷t} γ P_{≷t} e_u⟩.
  2. Because γ ≤ 1, ρ^{<t}(u) ≤ ⟨e_u, P_{<t} e_u⟩ = t/(2π).
  3. The triangle inequality for γ^{1/2}e_u = γ^{1/2}P_{<t}e_u + γ^{1/2}P_{>t}e_u gives √ρ ≤ √ρ^{<t} + √ρ^{>t}.
  4. Hence ρ^{>t} ≥ (√ρ − √(t/2π))₊².
  5. Tr(Dγ) = ∫₀^∞ Tr(P_{>t}γ) dt ≥ ∫ du ∫₀^{2πρ} (√ρ − √(t/2π))² dt = ∫ (π/3) ρ² du.
  6. Then Tr((μD − ΠWΠ)γ) ≥ ∫ (μπρ²/3 − Wρ) ≥ −∫ 3W²/(4πμ). Take the sup over γ. ∎

**Lemma H2 (semiclassical lower bound). PROVEN-INTERNAL (standard Berezin–Lieb argument).**
- Statement: for W ≥ 0 bounded and uniformly continuous, liminf_{μ→0} μ Tr(μD − ΠWΠ)⁻ ≥ ∫W²/(4π).
- Proof.
  1. Take affine coherent states ψ_{u,s}, with ψ̂_{u,s}(b) = s^{1/2} ψ̂(sb) e^{−ibu}, ψ̂ supported in [1−δ, 1+δ] and ‖ψ̂‖ = 1.
  2. These resolve the identity on H²: ∫ |ψ_{u,s}⟩⟨ψ_{u,s}| du ds/s² = C_ψ, with C_ψ = 2π ∫|ψ̂(t)|² dt/t.
  3. Jensen (the Berezin–Lieb lower inequality) applies to the convex function x ↦ x⁻:
     Tr(H)⁻ ≥ C_ψ⁻¹ ∫ (⟨ψ_{u,s}, Hψ_{u,s}⟩)⁻ du ds/s².
  4. Here ⟨μD⟩ = μβ/s with β = ∫ t|ψ̂|², and ⟨ΠWΠ⟩ = W_s(u) → W(u) as s → 0.
  5. Substitute s = μβσ. Then ∫ dσ/σ² (W − 1/σ)₊ = W²/2, so liminf μTr⁻ ≥ ∫W² / (2 C_ψ β).
  6. Finally C_ψ β = 2π(1 + O(δ)). Let δ → 0. ∎

**Hypothesis H-LT1 (sharp constant). NUMERICAL.**
- Statement: Tr(μD − ΠWΠ)⁻ ≤ ∫W²/(4πμ) for every W ≥ 0 and every μ, i.e. the constant 3 in H1 can be replaced by 1.
- Evidence (`results/p3_02.json`):
  - The ratio stays in [0.05, 0.9991] for Gaussian, box and two-scale profiles over couplings 1–30.
  - It rises monotonically to 1 at strong coupling.
  - No violation was found.
- Equivalent kinetic form: Tr(Dγ) ≥ π ∫ρ² on H².

## 3. Theorem A: the momentum budget (main result)

Define
- S_part = 2π ‖f_u‖₂² Σ_k λ_k² (two spins, particles only);
- S_tot = 2 S_part (particles and antiparticles).

At unit SDs ‖f_u‖₂² = 1/(2√π). Scaling gives S ∝ σ_v⁻⁶ σ_u⁻¹. Let 𝒩(P) = inf{⟨T(f)⟩ : ⟨P_u⟩ ≤ P}, over all
normalized states in the form domain. (Normalization re-checked against E05: S_part = √π Σλ² at unit SDs.)

**A1 (rigorous upper bound on the magnitude). PROVEN-INTERNAL.**
For every state and every P > 0:

  ⟨T(f)⟩ ≥ −2 √(3 S_tot ⟨P_u⟩) − C_B,  with C_B = 2‖B̃‖₁.

- Proof.
  1. Split T(f) = dΓ(h) + (pair part).
  2. In each of the 4 copies, h ≥ M⁻ ⊗ G, because M⁺ ⊗ G ≥ 0.
  3. M⁻ ⊗ G + μ1⊗D = ⊕_k (λ_k G + μD) ⊕ (μD ≥ 0).
  4. Lemma H1 with W = 2π|λ_k| f_u gives Tr(h + μb)⁻ ≤ 3 S_tot/μ.
  5. ⟨dΓ(h)⟩ ≥ −Tr(h + μb)⁻ − μ⟨P_u⟩ holds for every state, not only quasi-free ones. Optimize over μ.
  6. Pair part: take the SVD B̃ = Σ s_n |e_n⟩⟨f̄_n|. Each b†(e_n)d†(f_n) is nilpotent of norm ≤ 1, so its numerical range
     lies in the disc of radius ½. Hence |⟨pair part⟩| ≤ Σ s_n = ‖B̃‖₁ per copy. ∎
- Values at unit SDs, m = 0 (`p3_01.json`):
  - 2√(3S_tot) = 8.418e-4;
  - ‖B̃‖₁ = (2π)⁻² · 0.265468 · 0.796142 = 5.354e-3, so C_B = 1.071e-2.
- For m > 0 the same bound holds with the same constants, by compression (§1.10).

**A2 (exact leading coefficient). PROVEN-INTERNAL for the lower half; upper half via A1 up to √3, and exact under H-LT1.**

  lim_{P→∞} 𝒩(P)/√P = −2√S_tot = −4.8603e-4 σ_v⁻³ σ_u^{−1/2},

for every m ≥ 0.
- Achievability (𝒩(P) ≤ −2√(S_tot P)(1 − o(1))):
  1. Take number-conserving quasi-free states. Their pair part vanishes.
  2. Lemma H2 applies in each k-channel, with dominated convergence over k since Σλ_k² < ∞.
  3. For m > 0, restrict to b ≥ B₀. Translating b ↦ b − B₀ is unitary on L²(ℝ₊) and maps G to itself. It costs
     μB₀ per particle, i.e. O(1) in total, because the particle number is O(1/μ). Meanwhile M compressed to
     a ≥ m²/(4B₀) has eigenvalues → λ_k as B₀ → ∞.
- Upper half:
  - A1 gives limsup |𝒩|/√P ≤ 2√(3S_tot).
  - The exact constant 2√S_tot follows from H-LT1, or from a semiclassical upper bound (anti-Wick comparison), which
    is PROOF-DRAFT.
- Numerical support (archive E05, particle sector): exact b-numerics give NNE/√P = −3.4366e-4 at P_u = 3300, against
  2√S_part = 3.43675e-4. This is consistent with A2 restricted to particles.

**Corrections to archive statements.**
1. Cycle-1 C7/C8 ("NNE_max = 2√(S P_u)", coefficient 3.4370e-4) is the **charge-restricted** coefficient (particles only).
   With antiparticles allowed, the coefficient is larger by √2: 4.8603e-4.
2. CP085's C* = 0.02298 is valid but exceeds the true coefficient by a factor of 47.3. The earlier figure of 66.9 was
   measured against the particle-only coefficient.

## 4. Theorem B: other resource constraints (same geometry)

**B1 (particle number). PROVEN-INTERNAL.**
- Statement: inf{⟨T(f)⟩ : N-particle states without pairs} = −N |λ₁| 2π ‖f_u‖_∞, and it is not attained.
  At unit SDs the coefficient is 3.2353e-4 per particle. With pairs and ⟨N⟩ ≤ N, add −C_B.
- Proof: the one-body bottom is λ₁ · 2π sup spec(Πf_uΠ). The Toeplitz operator with real symbol f_u has spectrum
  [ess inf f_u, ess sup f_u] (Hartman–Wintner). The bottom is essential spectrum, so N fermions can approach N times
  it with orthogonal orbitals.
- Remarks:
  - The growth is linear in N and unbounded, which is CP084.
  - Per particle the coefficient is 0.963 × the Fragoso–Guo bound 1/(96π³).

**B2 (hard one-particle momentum cutoff b ≤ Λ, any N). PROVEN-INTERNAL.**
- Statement: inf = −4 Λ Σ_k |λ_k| = −5.166e-4 Λ at unit SDs.
- Proof: Tr(Π_Λ G Π_Λ) = Λ G(0) = Λ in each k-channel and in each of the 4 copies, plus the pair part (≥ −C_B).
- Remark: the growth is linear, against √P for an expectation budget.

**B3 (spectral cutoff P_u ≤ Λ on the state). PROOF-DRAFT.**
- Statement: inf = −2√(S_tot Λ)(1 − o(1)).
- Upper half: A1, since ⟨P_u⟩ ≤ Λ.
- Lower half: the near-optimal quasi-free states of A2 have Var(P_u) = O(Λ^{1/2}), i.e. O(1/μ) orbitals each with
  O(1) momentum spread. Chebyshev then lets one project onto P_u ≤ Λ(1+ε) at o(1) relative cost.
  The variance estimate still has to be written.

**B4 (higher moments ⟨P_u^s⟩ ≤ M, s ≥ 1). PROOF-DRAFT.**
- Statement: |𝒩| = 2√S_tot M^{1/(2s)} (1 + o(1)).
- Upper half: by Jensen, ⟨P_u⟩ ≤ M^{1/s}, then A1.
- Lower half: the concentration of P_u from B3 gives ⟨P_u^s⟩ = ⟨P_u⟩^s (1 + o(1)).

**B5 (total energy ⟨H⟩ ≤ E). PROOF-DRAFT.**
- Statement: same coefficient, −2√(S_tot E).
- Upper half: H ≥ P_u.
- Lower half: the A2 states have ⟨P_v⟩ = O(E^{1/2}), i.e. O(1/μ) orbitals each with O(σ_v⁻¹) a-momentum.
  This agrees with the archive's E05(iii) numerics.

## 5. Status summary for this geometry

| result | status |
|---|---|
| reduction, antiparticle copy, mass compression | PROVEN-INTERNAL |
| H1 (constant 3) | PROVEN-INTERNAL |
| H2 | PROVEN-INTERNAL |
| H-LT1 (constant 1) | HYPOTHESIS, numerically supported |
| A1 | PROVEN-INTERNAL |
| A2 lower half | PROVEN-INTERNAL |
| A2 upper half | sharp up to √3; exact under H-LT1 |
| B1, B2 | PROVEN-INTERNAL |
| B3–B5 | PROOF-DRAFT |

Open in this geometry:
1. H-LT1.
2. A sharper pair constant (C_B is crude).
3. Certified enclosure of λ₁ and of Σλ².
4. The second-order term in 𝒩(P).

## 6. Literature to compare (not yet read here; to check before any manuscript claim)

- Lieb–Thirring inequalities and the Rumin method: Rumin 2010/2011; Frank's survey "The Lieb–Thirring inequalities:
  recent results and open problems" (2020).
- The Berezin–Lieb inequalities: Berezin 1972; Lieb 1973; Simon, *Functional Integration and Quantum Physics* (or his
  "The classical limit of quantum partition functions", 1980).
- Toeplitz spectra: Hartman–Wintner; Böttcher–Silbermann.
- Energy-constrained QEIs: Fewster's lecture notes and related work; and whether "QEIs with energy budget" already
  appear for Dirac fields (Fewster–Mistry, Dawson–Fewster, Smith).

## 7. Cross-references from Paper II (received 13 Dec; their proofs, not re-derived here yet)

- Convolution monotonicity: inf T(f * ν) ≥ inf T(f) for every probability measure ν. This survives any
  translation-invariant constraint (⟨H^s⟩ ≤ M, particle number). Bounds therefore propagate up the Gaussian Loewner
  order, and counterexamples propagate down. Source: /mnt/project-files/paper2/NOTEBOOK_P2.md §1.
- Energy-assisted particle bound for genuinely 4-D sampling f = g²: Tr(Q + εH)⁻ < ∞ for every ε > 0, so
  ⟨T⟩_particles ≥ −ε⟨H⟩ − C(ε). This is the 3+1 counterpart of Theorem A. Source: NOTEBOOK_P2.md §3.
  To do: compare C(ε) asymptotics with the √E law, i.e. whether 4-D sampling at fixed energy is bounded uniformly in E.


## 8. Concentration argument closing B3–B5 (added 13 Dec). PROOF-DRAFT (complete outline; routine estimates summarized)

**Concentration lemma.** Let γ_μ be the spectral projection onto the negative part of h_μ = ⊕_k (λ_k G + μD) (4 copies),
and Ψ_μ the corresponding Slater/quasi-free state. These are exactly the near-optimal states of Theorem A2. As μ → 0:
1. Mean: ⟨P_u⟩ = Tr(γ_μ b) ≍ μ⁻².
2. Variance: Var(P_u) = ‖(1−γ)bγ‖²_HS ≤ ‖[b,γ]‖²_HS. Since [h_μ, γ] = 0, μ[b,γ] = −Σ_k λ_k[G,γ], so
   ‖[b,γ]‖_HS ≤ (2Σ|λ_k|/μ)‖Gγ‖_HS. Also ‖Gγ‖²_HS ≤ ‖G‖ Tr(γG) = O(μ⁻¹), because the orbital count is O(μ⁻¹) and
   ‖G‖ = 2π‖f_u‖_∞. Hence Var(P_u) = O(μ⁻³), i.e. sd/mean = O(μ^{1/2}).
3. Cutoff: let Π_δ be the spectral projection of P_u onto [0, (1+δ)⟨P_u⟩], and Ψ′ = Π_δΨ/‖Π_δΨ‖. Then
   - Chebyshev gives ‖(1−Π_δ)Ψ‖² ≤ O(μ)/δ²;
   - |⟨Ψ′,TΨ′⟩ − ⟨Ψ,TΨ⟩| ≤ 4‖(1−Π_δ)Ψ‖ ‖TΨ‖ / ‖Π_δΨ‖², where ‖TΨ‖ = O(μ⁻¹): the one-body part acts on O(μ⁻¹)
     orbitals in finitely many bounded channels, and the pair part has norm ≤ ‖B̃‖₁ on Ψ.
   - The error is therefore O(μ^{−1/2}/δ) = o(⟨T⟩) once δ → 0 slowly, e.g. δ = μ^{1/4}.

**Consequences.**
- **B3 (hard spectral cutoff):** Ψ′ lies in the spectral subspace P_u ≤ Λ := (1+δ)⟨P_u⟩ and has ⟨T⟩ = −2√(S_tot Λ)(1−o(1)).
  The upper half is A1.
- **B4 (moments):** ⟨P_u^s⟩_{Ψ′} ≤ Λ^s, which gives the lower half. The upper half is Jensen plus A1.
- **B5 (total energy):** ⟨P_v⟩_{Ψ′} ≤ ⟨P_v⟩_Ψ/‖Π_δΨ‖² = O(μ⁻¹) = O(√P), because each orbital has a-profile equal to an
  eigenvector of M, with finite ⟨a⟩. So ⟨H⟩ = P(1 + o(1)). The upper half follows from H ≥ P_u.

---

# REVISION R1 (13 Dec, after the principal's synthesis)

## R1.1 Claim strength (corrects §3 A2 wording)

What is proven:
- the √P exponent;
- the attainable coefficient 2√S_tot as a **lower bound** on the attainable negativity, i.e. lim inf |𝒩|/√P ≥ 2√S_tot;
- the upper bound lim sup |𝒩|/√P ≤ 2√(3S_tot).

The exact coefficient 2√S_tot is **conjectural** (it rests on H-LT1). §3 A2's heading "exact leading coefficient" is
withdrawn.

Evidence for H-LT1 is now stronger: P3-04 ran an adversarial Nelder–Mead search over 1–3 Gaussian bumps (12 restarts).
The maximum ratio was 0.9997, with no violation (`results/p3_04.json`).

## R1.2 Pair-kernel hypothesis (corrects A1)

The constant C_B = 2‖B̃‖₁ needs B̃ to be trace class. This was **verified only for Gaussian f_v and f_u**, where it is
numerically 1.07e-2. For bounded integrable f_u alone it is not guaranteed.

**Energy-weighted alternative. PROVEN-INTERNAL.** For any f_u ∈ L² (and Gaussian f_v, or any f_v with
(a₁−a₂)√(a₁a₂)F(a₁+a₂) Hilbert–Schmidt):
- |⟨pair⟩| ≤ 2√(J_u ⟨P_u⟩), with J_u = Σ_copies ‖B̃ (b₁+b₂)^{−1/2}‖²_HS.
- Proof: Cauchy–Schwarz with weight b₁ + b₂, and Σ(b_p+b_q)|α_pq|² ≤ ⟨P_u⟩ via αα† ≤ γ_e and α†α ≤ γ_p.
- J_u is finite iff ∫|G(β)|² dβ < ∞, i.e. iff f_u ∈ L².
- At unit Gaussians J_u = 3.79e-5, so 2√J_u = 1.23e-2.

So for general f_u the rigorous bound reads ⟨T⟩ ≥ −2(√(3S_tot) + √J_u)√P. The √P exponent survives, but the rigorous
coefficient is dominated by the pair estimate. For Gaussian sampling the trace-class constant is better: it is O(1)
rather than O(√P).

## R1.3 Number-conserving versus full Fock

| result | exact in | full Fock |
|---|---|---|
| B1 (particle number) | the number-conserving class (no pair coherence) | only within C_B (Gaussian) or within 2√(J_u⟨P_u⟩) |
| B2 (per-mode cutoff) | same | same |
| A1 | full Fock | full Fock |
| A2 attainability | number-conserving quasi-free states | the construction is valid in full Fock |
