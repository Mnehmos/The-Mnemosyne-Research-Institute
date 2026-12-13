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


## 6. Particle-sector uniformity in τ (added 13 Dec)

**Lemma U (time-averaging monotonicity). PROVEN-INTERNAL.**
- Statement: for f_τ = μ_τ(t) w(x), Q_τ = ∫ μ_τ(t) U_t Q₀ U_t* dt with U_t = e^{iEt}. So for every ε > 0,
  Tr(Q_τ + εE)⁻ ≤ Tr(Q₀ + εE)⁻.
- Proof.
  1. μ̂_τ(E − E′) = ∫ μ_τ(t) e^{i(E−E′)t} dt, and E commutes with U_t.
  2. X ↦ −Tr X⁻ = inf_{0≤γ≤1} Tr(Xγ) is concave and unitarily invariant.
  3. Jensen over the probability measure μ_τ. ∎
- This is the time-direction case of the Paper II convolution monotonicity, proved here directly at the one-body level.

**Remaining input. PROOF-DRAFT.** Tr(Q₀ + εE)⁻ < ∞ for instantaneous (fixed-time) spatial sampling w ∈ 𝒮(ℝ³).
- Sketch: Q₀ = Re(a^{1/2}·W·a^{1/2}) up to the factor √(1/(EE′)). Write ½{a, W} = a^{1/2}Wa^{1/2} − ½[a^{1/2},[a^{1/2},W]].
- The double commutator is O(|K|²/E) at momentum scale E. So the negative part of Q₀ at scale E is O(1/E), while the
  penalty is εE. Only E ≲ ε^{−1/2} contributes, and that phase-space region has finite volume.
- Gap: making the localisation in E rigorous, e.g. with an IMS-type partition.

Given this input, Corollary D holds with particle-sector term −εM − Tr(Q₀+εE)⁻, which is uniform in τ. The
inverse-square law then follows as stated.

## 7. Literature and originality notes (searches of 13 Dec; abstracts only unless marked)

- Fragoso–Guo, "The fermionic double smeared null energy condition", arXiv:2405.10228. The latest arXiv version is v2
  (2 Jul 2025). **It is published as SciPost Phys. Core 8, 045 (2025).** The archive's forensic notes refer to v2; the
  published text has not been compared.
- Vollick, gr-qc/9806064: fermionic one-particle negativity unbounded below. Fewster–Mistry, gr-qc/0307098:
  closed-form Dirac QWEI. Smith (Dawson–Fewster lineage), 0705.2203: absolute Dirac QEI. All are worldline bounds with
  no energy budget.
- Casini–Martinek, arXiv:2310.06961: an "operator-bounded" energy inequality for the 2D chiral fermion, where the
  smeared energy density is bounded below by an operator (a twist generator). This is the closest structural analogue
  to bounds of the form T ≥ −c√(H)·… found so far. It must be read and cited before the √P theorem is claimed as new.
- Fewster's lectures (arXiv:1208.5399) note that one-particle negative-energy states carry total energy growing faster
  than the negativity scale. This is a qualitative precursor of Theorem A; their exact statement still has to be checked.
- Lieb–Thirring and Rumin: Rumin's direct method (2010/11) and Frank–Hundertmark–Jex–Nam, "The Lieb–Thirring
  inequality revisited" (arXiv:1808.09017), which builds on it. Lemma H1 is a Hardy-space (half-line, linear dispersion)
  instance of Rumin's argument. Whether a sharp semiclassical constant (H-LT1) is known for this operator is unresolved.
- **Originality status:** no prior statement of the √(expected momentum) law, of the energy-weighted response bound
  2√(⟨H⟩⟨Ω,TH⁻¹TΩ⟩), or of the antiparticle factor was found. This is NOT yet a full literature audit.

### 7a. Literature read in full text (13 Dec; pdftotext of the arXiv PDFs)

**Fewster, Lectures on QEIs (arXiv:1208.5399), §5.1, READ.** For the nonminimally coupled scalar:
- one-particle states with negative energy density exist;
- the overall energy "grows more rapidly than the scales characterising the negative energy density";
- the QEIs are *state-dependent*, i.e. bounded using the Hamiltonian. Ref. [29] there is Fewster–Osterbrink (J. Phys. A
  41 (2008) 025402); its full text has not been read yet.

**Consequence for originality.** Energy-dependent (state-dependent) QEIs are prior art as a concept. Theorems A–D must
be framed as follows:
- **New:** the Dirac null-projected case; the exact √P coefficient in the DSNEC geometry; the antiparticle doubling;
  the pair-sector identity 2√(⟨H⟩⟨Ω,TH⁻¹TΩ⟩).
- **Not new:** "energy budgets restore bounds".
- **Must cite:** Fewster–Osterbrink 2008 and Fewster–Kontou (state-dependent QEIs used in singularity theorems).
  Both still to be read.

**Casini–Martinek (arXiv:2310.06961), §5, READ (section 5).** This is a 2D chiral fermion, with smeared energy density
bounded below by a boundary-localised operator coming from twist-generator positivity. It is a different mechanism and
a different conclusion, so it is not prior art for Theorems A–D. Cite it as a related operator-bounded inequality.

### 7b. More prior art, READ (abstract and introduction)

**Fewster–Osterbrink, arXiv:0708.2450 (J. Phys. A 41 (2008) 025402).**
- For the nonminimally coupled scalar, local averages are unbounded below on Hadamard states.
- They give a state-dependent QEI, ⟨ρ(f)⟩ ≥ −⟨Q(f)⟩.
- They introduce **"H-bounds"**: Q(f) is bounded by any power of H greater than 2, while ρ(f) cannot be bounded by powers
  below 3.
- The language closest to ours is: "states that exhibit large negative energy densities ... necessarily have large
  positive overall energy".

**Fewster–Kontou, arXiv:1809.05047 (quantum strong energy inequalities).** State-dependent bounds, analysed with KMS
states; "lower energetic order".

**Positioning.**
- H-bounds are the established framework for "operator X controlled by powers of H". Our Theorem A is a sharp H-bound
  of order ½ in P_u, with an exact coefficient, for the Dirac null stress at a fixed transverse point.
- Theorem C is an exact characterisation of which moment s gives finiteness.
- Cite both papers. Compare our √P (order ½) with their exponents in the manuscript.

---

# REVISION R1 (13 Dec, after the principal's synthesis). These items supersede the corresponding statements above.

## R1.1 Energy-normalised particle estimate (Lemma N). PROVEN-INTERNAL (independent check of the synthesis' route)

**Hypothesis (F1′).** Φ(K) := sup_ω |f̂(ω,K)| satisfies ∫ √(1+|K|) Φ(K) d³K < ∞ and ∫ (1+|K|) Φ(K)² d³K < ∞.
Note Φ ≤ 1.

**Statement.** For every m ≥ 0, ±Q ≤ C_f E as forms on one-particle space, with C_f depending only on these two integrals.
Consequently |⟨dΓ(Q_particle) + dΓ(Q_antiparticle)⟩| ≤ C_f ⟨H⟩ for every state.

**Proof.**
1. Use |Q(p,p′)| ≤ (2π)⁻³ ((E+E′)/2) Φ(p−p′), since √(aa′/(EE′)) ≤ 1 and a ≤ E. Set K = E^{−1/2} Q E^{−1/2}, so that
   |K(p,p′)| ≤ (2π)⁻³ r(p,p′) Φ(p−p′) with r = (E+E′)/(2√(EE′)).
2. Split at E = 1 and use |E − E′| ≤ |p − p′|. The proof is written for m = 0, which is the worst case.
3. **HH block** (E, E′ ≥ 1). E/E′ ≤ 1 + |p−p′|, so r ≤ √(1+|p−p′|). The Schur test gives
   ‖K_HH‖ ≤ (2π)⁻³ ∫ √(1+|K|) Φ.
4. **LL block** (E, E′ ≤ 1). Hilbert–Schmidt:
   ‖K_LL‖²_HS ≤ (2π)⁻⁶ ∫_B∫_B (E/E′ + 2 + E′/E)/4 d³p d³p′ < ∞,
   because ∫_B d³p/|p| = 2π and ∫_B |p| d³p = π.
5. **LH block** (E ≤ 1 ≤ E′). Here r ≤ √(E′/E) and E′ ≤ 1 + |p−p′|. Hilbert–Schmidt:
   ‖K_LH‖²_HS ≤ (2π)⁻⁶ ∫_B d³p/|p| · ∫ (1+|K|) Φ(K)² d³K < ∞.
   The HL block is the adjoint.
6. Hence ‖K‖ ≤ C_f, i.e. ±Q ≤ C_f E.
7. For m > 0, E ≥ m. The same blocks apply, with the low region possibly empty.
8. dΓ is order-preserving, and dΓ(E) summed over both charges is H. ∎

**Consequences.**
- **Uniformity.** For f_τ = μ_τ(t) w(x) with μ_τ a probability density, Φ ≤ |ŵ| uniformly in τ. So C_f = C_w does not
  depend on τ.
- This **closes the particle-sector gap of Corollary D** without the instantaneous-trace input of §6 or Paper II's
  trace estimate. §6's "Remaining input" is no longer needed.
- Theorem C's sufficiency (C1) no longer depends on hypothesis F2: the particle part is ≥ −C_f⟨H⟩ ≥ −C_f M^{1/s} for s ≥ 1.

## R1.2 Infrared/ultraviolet split of Theorem C. Corrects C1–C3 (PROVEN-INTERNAL)

**The error in C1/C2 as stated.** For m = 0 the low-frequency part of J_s behaves like ∫₀¹ ω^{7−s} dω, because
d⁴P ~ ω³dω and a_P⁴ ~ ω⁴. So J_s = ∞ for s ≥ 8 even for smooth 4-D Gaussians whose infimum is finite. "Finite iff
J_s < ∞" is false as written. The necessity proof C2 was correct, since it only used windows E ≥ E₀. The flawed step was
the iff statement.

**Corrected definitions.**
- J_s^{UV} := J_s restricted to pair energy P₀ ≥ 1.
- J_1^{IR} := J_1 restricted to P₀ < 1, which is finite whenever Φ is bounded: ∫₀¹ ω⁶ dω.

**Theorem C′.** Assume F1′ and s ≥ 1. Then:

  inf{⟨T(f)⟩ : ⟨H^s⟩ ≤ M} > −∞  ⟺  J_s^{UV}(f) < ∞.

Quantitatively, with W(E) = E for E < 1 and E^s for E ≥ 1:

  ⟨T⟩ ≥ −2 √((J_1^{IR} + J_s^{UV}) (M^{1/s} + 2^{s−1} M)) − C_f M^{1/s}.

- Proof. Use Cauchy–Schwarz with weight W(E_p+E_q). Then
  Σ W |α|² ≤ Σ [(E_p+E_q) + (E_p+E_q)^s] |α|² ≤ ⟨H⟩ + 2^{s−1}⟨H^s⟩,
  and ⟨H⟩ ≤ ⟨H^s⟩^{1/s} (Jensen). Necessity is C2 unchanged. ∎
- For product sampling the condition is μ ∈ Ḣ^{(4−s)/2} at high frequency only.

## R1.3 Short-time laws (Corollary D, completed). PROVEN-INTERNAL

Take f_τ = μ_τ w, with μ_τ Gaussian of SD τ and w Schwartz. As τ → 0:
- J_s^{UV}(τ) = (‖w‖₂² / (3840π²)) ∫₁^∞ ω^{4−s} e^{−τ²ω²} dω (1 + o(1)).

| moment | short-time law |
|---|---|
| s < 5 | J_s^{UV} = (‖w‖²/(3840π²)) Γ((5−s)/2) / (2τ^{5−s}) (1 + o(1)); \|inf\| ≍ √M τ^{−(5−s)/2}, constants within 2^{(s−1)/2} |
| s = 1 | exact: inf = −2√(M J₁(τ)) + O(M), uniformly in τ by Lemma N; hence inf = −(‖w‖₂/(π√1920)) √M τ⁻² (1 + o(1)) |
| **s = 5 (critical)** | J_5^{UV} = (‖w‖²/(3840π²)) ln(1/τ) (1 + o(1)), so 2√(M J_5^{UV}) − O(M) ≤ \|inf\| ≤ 8√(M J_5^{UV}) + O(M + M^{1/5}). **Square-root-logarithmic law** \|inf\| ≍ √(M ln(1/τ)), coefficient known within a factor 4 |
| s > 5 | bounded uniformly as τ → 0; instantaneous sampling is admissible |

## R1.4 Measure check requested by the Paper IV thread

Paper IV gives ρ = (ℓ·P)⁴/(120π) with measure d⁴P/(2π)⁴ and ℓ = ½(1,0,0,1). My J_s uses
(2π)⁻⁶ (π/30) a_P⁴ d⁴P with a_P = ℓ·P. Since (2π)⁻⁶ π/30 = (2π)⁻⁴ /(120π), **the two are identical**, and no slip
remains in J_s or in the constants of R1.3. Paper IV's Gram-matrix bound |⟨pair⟩| ≤ 2√(J₁⟨H⟩) coincides with C1 at
s = 1. Recorded as internal agreement only.
