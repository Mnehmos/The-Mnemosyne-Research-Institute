# Paper III working file: energy-moment bounds for genuinely 3+1 sampling (independent re-derivation of FNE-005 R1/R2)

Private verification material. Written 13 Dec 2026. Shared FNE notation. Status labels follow the archive taxonomy.

**Scope.** These are my own derivations. FNE-005's source text was not available. Its summary in archive VR-19 states
R1/R2 as: "under ⟨H^s⟩ ≤ M the infimum is finite iff J_s < ∞; the temporal test is μ ∈ H^{(4−s)/2}". That claim is
re-derived below for s ≥ 1. Any agreement is internal reproduction, not peer review.

## 0. Setting

- Sampling: f ≥ 0, ∫f = 1, on ℝ⁴, with f̂(P) = ∫ f e^{iP·x}.
- One-body part of T(f) per copy: Q(k,k′) = (2π)⁻³ ((a+a′)/2) √(aa′/(EE′)) f̂(E−E′, k−k′), for particles. Antiparticles
  carry an identical copy.
- Pair part: Σ B b†d† + h.c., with B(p,q) = (2π)⁻³ ((a_p−a_q)/2) √(a_p a_q/(E_p E_q)) f̂(E_p+E_q, p+q).
- H = free Hamiltonian, Ω = Fock vacuum.

**Definition (energy-weighted vacuum response).**

  J_s(f) := ⟨Ω, T(f) H^{−s} T(f) Ω⟩ = Σ_{copies} ∫ d³p d³q |B(p,q)|² (E_p+E_q)^{−s}.

J₀ = ‖T(f)Ω‖² is the vacuum variance (the Paper IV object).

## 1. Pair spectral density (independent check of the VR-19 reduction). PROVEN-INTERNAL

**Statement.** For m = 0 and timelike P with P₀ > 0:

  Σ_{spins} ∫ d³p d³q δ⁴(P−p−q) ((a_p−a_q)/2)² · 2a_p a_q/(E_p E_q) = (π/30) a_P⁴,  a_P = (P₀ − P_z)/2.

**Proof.**
1. The measure d³p d³q δ⁴/(E_p E_q) is invariant, and the remaining integrand is a polynomial in k·p and k·q, where k is
   the fixed null vector with k·p = a_p.
2. So the integral is a covariant degree-4 tensor contracted with k⁴. Because k² = 0 it is c(P²)(k·P)⁴, and massless
   scaling makes c constant.
3. Compute c in the rest frame P = (ω, 0):
   - a_p − a_q = −ωn_z/2, a_p a_q = ω²(1−n_z²)/16, E_pE_q = ω²/4;
   - ∫ d³p δ(ω − 2|p|) = (ω²/8) ∫dΩ;
   - ∫ n_z²(1−n_z²) dΩ = 8π/15.
4. The total is πω⁴/480 = (π/30)(ω/2)⁴. ∎

This agrees with VR-19's (π/4)(k·P)⁴ b³(1/3 − b²/5) at b = 1. A numerical check (`code/p3_03_pair_density.py`, four timelike P including boosted ones) gives ratio 1 to 1e-13. Hence

  J_s(f) = (2π)⁻⁶ (π/30) ∫_{V₊} d⁴P a_P⁴ P₀^{−s} |f̂(P)|².

**Product sampling.** Take f = μ(t) w(x) with ŵ ∈ L², and ω → ∞ at fixed K, so that a_P → ω/2. Then

  J_s = (‖w‖₂² / (3840 π²)) ∫₀^∞ ω^{4−s} |μ̂(ω)|² dω · (1 + o(1) at high frequency).

So J_s < ∞ iff μ ∈ Ḣ^{(4−s)/2} at high frequency (given w ∈ L² and the low-frequency part finite). The constant
1/(3840π²) matches the CII-04 vacuum constant (VR-20).

## 2. Theorem C (energy-moment threshold), s ≥ 1

Standing hypotheses:
- (F1) ∫ (1+|K|) sup_ω |f̂(ω,K)| d³K < ∞, e.g. f smooth with Schwartz spatial dependence.
- (F2) Paper II's energy-assisted particle bound: for f = g², g real Schwartz, genuinely 4-D, and every ε > 0,
  Tr(Q + εE)⁻ < ∞. This is the Paper II thread's result, not re-derived here.

**C1 (sufficiency; pair-sector bound). PROVEN-INTERNAL (pair part); total bound conditional on F2.**
For every state with ⟨H^s⟩ ≤ M and s ≥ 1:

  ⟨pair part⟩ ≥ −2 √(2^{s−1} M J_s).

At s = 1 this reads: **⟨pair part⟩ ≥ −2 √(⟨H⟩ ⟨Ω, T H⁻¹ T Ω⟩).**

- Proof.
  1. Let α_pq = ⟨b_p d_q⟩. Cauchy–Schwarz gives
     |Σ B α| ≤ (Σ |B|² (E_p+E_q)^{−s})^{1/2} (Σ (E_p+E_q)^s |α|²)^{1/2}.
  2. Use (E_p+E_q)^s ≤ 2^{s−1}(E_p^s + E_q^s), together with αα† ≤ γ_e and α†α ≤ γ_p. These give
     Σ (E_p+E_q)^s |α|² ≤ 2^{s−1} ⟨dΓ(E^s)⟩.
  3. Finally dΓ(E^s) ≤ dΓ(E)^s = H^s for s ≥ 1 (superadditivity of x^s on commuting number operators). ∎
- Total: with F2, ⟨T(f)⟩ ≥ −2√(2^{s−1} M J_s) − ε M^{1/s} − C(ε). So J_s < ∞ ⇒ the infimum is finite.

**C2 (necessity, with a lower bound). PROVEN-INTERNAL under F1.**
For s ≥ 1 and every Λ:

  inf{⟨T⟩ : ⟨H^s⟩ ≤ M} ≤ −2 √(M J_s^{[E₀,Λ]}) + C₁M + C₂,

where J_s^{[E₀,Λ]} restricts J_s to pair energies in [E₀, Λ], and E₀^s ≥ M. Hence J_s = ∞ ⇒ the infimum is −∞.

- Proof.
  1. Trial state: √(1−ε) Ω + √ε Φ_c, where Φ_c = Σ c_pq b†d† Ω is normalized and c ∝ B̄ (E_p+E_q)^{−s} on the window.
  2. ⟨H^s⟩ = ε J/N² with N² = Σ|B|²E^{−2s}. Set ε = MN²/J; this is ≤ 1 because E ≥ E₀ on the window.
  3. Cross term: 2√(ε(1−ε)) Re⟨Ω, TΦ_c⟩ = −2√(MJ)(1 − O(ε)).
  4. Diagonal term ε⟨Φ_c, dΓ(Q)Φ_c⟩: by the Schur test,
     - |⟨φ,Qφ⟩| ≤ C₁⟨φ,Eφ⟩ + C₂‖φ‖², using |E − E′| ≤ |k − k′|;
     - C₁ = 2(2π)⁻³ ∫ sup|f̂| and C₂ = (2π)⁻³ ∫ |K| sup|f̂|.
     So the diagonal term is ≤ ε(C₁⟨H⟩_c + 2C₂) ≤ C₁M + 2C₂, since ⟨H⟩_c ≤ ⟨H^s⟩_c for E ≥ 1.
  5. A pure-pair state has no particle–pair cross term from the one-body part. ∎

**C3 (the sharp coefficient at s = 1). PROVEN-INTERNAL given F2.**

  2√(M J₁) − C₁M − C₂ ≤ |inf_{⟨H⟩≤M} ⟨T(f)⟩| ≤ 2√(M J₁) + (particle-sector term).

At s = 1 the pair-sector coefficient 2√(MJ₁) is therefore exact. For s > 1 the upper and lower bounds differ by at most a
factor 2^{(s−1)/2}.

## 3. Corollary D: inverse-square short-time law

**Statement (PROOF-DRAFT; only the particle-sector uniformity is a sketch).**
Take f_τ = μ_τ(t) w(x), with μ_τ Gaussian of SD τ and w fixed and Schwartz. As τ → 0 at fixed mean energy M:

  inf_{⟨H⟩ ≤ M} ⟨T(f_τ)⟩ = −2√(M J₁(τ)) (1 + o(1)) = −(‖w‖₂ / (π √1920)) √M τ⁻² (1 + o(1)).

- Here J₁(τ) = ‖w‖₂² / (7680 π² τ⁴) (1 + o(1)).
- Why the particle sector does not matter:
  1. Its kernel involves μ̂(E − E′), and |E − E′| ≤ |k − k′| is bounded by the spatial window.
  2. So as τ → 0 the particle-sector form converges to the instantaneous spatially smeared one, which is τ-independent.
  3. The bound −C₁M − C₃ is then uniform in τ. This is what remains to be written rigorously (the low-energy massless
     region of the Schur bound).
- **Status.** Pair asymptotics: PROVEN-INTERNAL. Particle uniformity: PROOF-DRAFT.
- **Constant check against the archive.** VR-19 summarises FNE-005 as D₁ ~ √(2MC_w) τ⁻² with C_w = 1/(240π²).
  That equals mine iff ‖w‖₂² = 16. This is probably a different normalization of w, but it **cannot be reconciled
  without the source text**.
- General s: D_s ≍ √M τ^{−(5−s)/2}, with exact coefficient bounds within 2^{(s−1)/2}. Instantaneous sampling (τ = 0)
  has J_s < ∞ iff s > 5, which agrees with VR-19.

## 4. Relation to the other results

- At s = 1, C2's necessity condition is ∫ω³|μ̂|² = ∞. This is the same Ḣ^{3/2} label as the archive's Theorem 5
  (no budget), now with a budget.
- In the 2D fixed-transverse-point geometry (THEOREMS_2D.md), J_s fails F1: there is no transverse window, so the
  particle sector is unbounded under any fixed N. There the budget gives a √P law instead of the C3 form.

## 5. Open

1. s < 1. Superadditivity fails, so C1 does not apply. FNE-005 may claim all s > 0 (unknown).
2. The particle-sector uniformity in Corollary D.
3. The sharp constant for s > 1.
4. Whether the particle sector ever dominates the pair sector at fixed M for wide τ.
