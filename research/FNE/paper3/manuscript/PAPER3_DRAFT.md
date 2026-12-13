# The resource cost of fermionic negative null stress: energy-constrained bounds for the free Dirac field

*Draft v0.3, 13 December 2026. Not for submission. Status markers in square brackets are removed before release.*

**Author:** Levario Ramirez (independent researcher)

## Abstract

For the free Dirac field in four-dimensional Minkowski space, the null stress T_vv sampled at a fixed transverse point
with double-null smearing is unbounded below. Two-fermion states already violate the published fermionic double-smeared
null energy bound. We determine how physical resources restore a finite bound.

For an expected light-front momentum budget ⟨P_u⟩ ≤ P and Gaussian sampling, the most negative attainable sampled stress
grows exactly like √P, for every mass. Its magnitude lies between 2√S·√P(1 − o(1)) and 2√(3S)·√P + O(1), where S is an
explicit spectral constant that counts particles and antiparticles equally. The two constants coincide if a
Lieb–Thirring inequality on the Hardy space holds with semiclassical constant. We conjecture that it does, and support
the conjecture numerically. For general square-integrable longitudinal profiles the same exponent holds, with an
energy-weighted pair estimate.

Within the number-conserving class, particle number and per-mode cutoffs give exact linear laws. Spectral cutoffs,
moment budgets and total-energy budgets reproduce the √ law.

For genuinely four-dimensional sampling and s ≥ 1, an energy-moment budget ⟨H^s⟩ ≤ M yields a finite bound if and only if
the ultraviolet part of a vacuum response integral J_s = ⟨Ω, T H^{−s} T Ω⟩ is finite. At s = 1 the pair-creation
contribution obeys the sharp bound 2√(⟨H⟩ J₁), and the particle contribution is O(⟨H⟩). Together these give an exact
inverse-square short-time law. At the critical moment s = 5 the law is square-root logarithmic.

## 1. Introduction

Quantum fields violate the pointwise energy conditions of classical general relativity. Quantum energy inequalities
(QEIs) restore a weaker form of positivity by bounding smeared stress-energy from below. They were introduced by Ford
and Roman, and given in general form by Fewster and Eveson. For the Dirac field, worldline QEIs are known in closed
form (Fewster–Mistry) and in absolute form (Smith; Dawson–Fewster).

For null components the situation is more delicate. Single-null smearing gives no bound. This motivated the smeared
null energy condition (Freivogel, Krommydas and coauthors) and its double-smeared version (DSNEC). Fragoso and Guo
proposed a fermionic DSNEC. A companion paper shows that at a fixed transverse point the smeared Dirac null stress is in
fact unbounded below, and that two fermions already violate the proposed bound.

When a smeared stress is unbounded below, the physical question becomes quantitative: *how much of which resource must
a state carry to reach a given negativity?* For the nonminimally coupled scalar field, Fewster and Osterbrink showed that
the relevant state-dependent bound is controlled by powers of the Hamiltonian ("H-bounds"). Fewster and Kontou found the
same "lower energetic order" phenomenon for the effective energy density. Energy budgets restoring bounds are therefore
not new in principle.

What we add for the free Dirac null stress is a set of sharp rates and constants:
1. At a fixed transverse point, an expected momentum budget P allows negativity of exactly order √P, with an explicit
   leading coefficient that is the same for every mass. The coefficient counts particles and antiparticles equally.
   Particle-number and per-mode cutoffs give linear laws (Section 4).
2. For genuinely four-dimensional sampling, a budget on the s-th energy moment (s ≥ 1) gives a finite bound exactly when
   a vacuum response integral is finite. At s = 1 the pair-creation contribution satisfies a sharp inequality, from which
   an inverse-square short-time law follows (Section 5).

Section 6 sorts the results into sharp, sufficient and conjectural.

## 2. Setting and notation

Units ħ = c = 1, signature (+,−,−,−).
- Null coordinates v = t + z, u = t − z.
- Light-front momenta a = (E − p_z)/2 and b = (E + p_z)/2, so that 4ab = |p⊥|² + m² and p·x = av + bu − p⊥·x⊥.
- Null stress T_vv = Re ψ† A i∂_v ψ, with A = (1 − α_z)/2, normal ordered with respect to the Fock vacuum Ω.
- For a probability density f on ℝ⁴, T(f) = ∫ f :T_vv: d⁴x, defined as a quadratic form on finite-particle vectors with
  Schwartz wavefunctions.
- **Fixed-transverse-point sampling** is f = 2 f_v(v) f_u(u) δ²(x⊥), with f_v, f_u probability densities and Fourier
  transforms F, G normalised by F(0) = G(0) = 1.
- Resource operators are second-quantised one-body operators, summed over spins and charges: P_u = dΓ(b), P_v = dΓ(a),
  H = P_u + P_v and N.

**Lemma 2.1 (spin decoupling).** For every m ≥ 0, A Λ₊(p) A = (a/E) A, where Λ₊ is the positive-energy projector.
Consequently T(f) is unitarily equivalent to the sum of two identical commuting copies, each of the form
Re φ† i∂_v φ for a single-component field φ = ∫ (a/E)^{1/2} (b e^{−ipx} + d† e^{ipx}) d³p/(2π)^{3/2}.

*Proof.* α_z anticommutes with α_x, α_y and β, so A H(p) A = −p_z A, and AΛ₊A = (1 − p_z/E)A/2 = (a/E)A. Then
E/a · U†AU is a 2×2 isometry on the positive-energy spinors, and a momentum-dependent rotation of spin labels completes
the proof. ∎

**Lemma 2.2 (light-front product structure).** Use coordinates (a, b, θ) on the mass shell, with d³p = 2E da db dθ on
{4ab ≥ m²}. In one spin copy and one charge sector:
- For m = 0, the one-body operator of T(f) acts on L²(ℝ₊, da) ⊗ L²(ℝ₊, db) as M ⊗ G, with
  M(a,a′) = (a+a′) √(aa′) F(a−a′)/(4π²) and G(b,b′) = G(b−b′).
- The antiparticle sector carries an identical copy.
- The pair term is Σ B̃ b†d† + h.c., with B̃ = (2π)⁻² (a₁−a₂) √(a₁a₂) F(a₁+a₂) G(b₁+b₂).
- For m > 0, every operator is the compression of the massless one to {4ab ≥ m²}, and the resource operators are
  unchanged.

*Proof.*
1. The particle kernel is (2π)⁻³ ((a+a′)/2) √(aa′/(EE′)) f̂(E−E′, p−p′).
2. For fixed-transverse-point sampling, f̂ = F(a−a′) G(b−b′).
3. Substituting χ = √(2E) Ψ, only the θ-average survives.
4. The antiparticle term, after normal ordering, carries the same kernel with the arguments exchanged. ∎

In the variable u conjugate to b, G = 2π Π f_u Π, where Π projects onto the Hardy space H² of positive b-frequencies,
and b acts as D = −i d/du. Archive Lemma 7 gives M ≥ −Q with Q trace class. So M has discrete negative eigenvalues
λ₁ ≤ λ₂ ≤ … < 0, with Σ|λ_k| < ∞.

## 3. Lieb–Thirring and Berezin–Lieb estimates on the Hardy space

**Lemma 3.1.** Let 0 ≤ γ ≤ 1 be trace class on H², with density ρ(u) = γ(u,u). Then Tr(Dγ) ≥ (π/3) ∫ ρ².
Consequently, for 0 ≤ W ∈ L² and μ > 0:  Tr(μD − ΠWΠ)⁻ ≤ 3 ∫ W² / (4πμ).

*Proof.*
1. Let P_{<t} be the spectral projection of D onto (0,t), and e_u the reproducing kernel at u. Since γ ≤ 1,
   ⟨e_u, P_{<t}γP_{<t} e_u⟩ ≤ ⟨e_u, P_{<t} e_u⟩ = t/(2π).
2. The triangle inequality applied to γ^{1/2}e_u gives ρ_{>t}(u) := ⟨e_u, P_{>t}γP_{>t}e_u⟩ ≥ (√ρ(u) − √(t/2π))₊².
3. Integrate Tr(Dγ) = ∫₀^∞ Tr(P_{>t}γ) dt over t ≤ 2πρ(u). This gives (π/3)ρ(u)² pointwise in u.
4. The dual statement follows by minimising μ(π/3)ρ² − Wρ pointwise. ∎

**Lemma 3.2.** For 0 ≤ W bounded and uniformly continuous, liminf_{μ→0} μ Tr(μD − ΠWΠ)⁻ ≥ ∫W²/(4π).

*Proof.*
1. Affine coherent states ψ_{u,s}, with ψ̂_{u,s}(b) = s^{1/2} ψ̂(sb) e^{−ibu}, resolve the identity on H² with constant
   C_ψ = 2π∫|ψ̂|² t⁻¹ dt.
2. The Berezin–Lieb (Jensen) inequality for the convex function x ↦ x⁻ gives
   Tr(μD − ΠWΠ)⁻ ≥ C_ψ⁻¹ ∫ (W_s(u) − μβ/s)₊ du ds/s², with β = ∫ t |ψ̂|².
3. Substitute s = μβσ and let μ → 0 using W_s → W. This gives ∫W²/(2C_ψβ).
4. Concentrate ψ̂ near t = 1, so that C_ψβ → 2π. ∎

**Conjecture 3.3.** The constant 3 in Lemma 3.1 can be replaced by 1. Equivalently, Tr(Dγ) ≥ π∫ρ² on H².

Numerical evidence: discretising μD − ΠWΠ in b for Gaussian, box and two-scale nonnegative W, the ratio of the left side
to ∫W²/(4πμ) lay in [0.05, 0.9991] for couplings 1–30. It increased to 1 at strong coupling and was stable under grid
refinement. [P3-02.]

## 4. Momentum and energy budgets at a fixed transverse point

Define S := 4π ‖f_u‖₂² Σ_k λ_k², where the factor 4 counts spins and charges, and C_B := 2‖B̃‖₁ (trace norm).
For Gaussian f_v and f_u with standard deviations σ_v and σ_u:
- S = 5.9056×10⁻⁸ σ_v⁻⁶ σ_u⁻¹;
- C_B = 1.071×10⁻² σ_v⁻³ σ_u⁻¹.

**Theorem 4.1.** For every m ≥ 0 and every state in the form domain,

  ⟨T(f)⟩ ≥ −2 √(3 S ⟨P_u⟩) − C_B.

*Proof.*
1. In each copy the one-body operator satisfies h ≥ M⁻ ⊗ G, because M⁺ ⊗ G ≥ 0.
2. h + μ b ≥ ⊕_k (λ_k G + μD). Lemma 3.1 with W = 2π|λ_k| f_u bounds Tr(h + μb)⁻ ≤ 3S/μ.
3. For every state, ⟨dΓ(h)⟩ ≥ −Tr(h+μb)⁻ − μ⟨P_u⟩. Optimise over μ.
4. Pair term: by the singular value decomposition, it is a sum of s_n(X_n + X_n*), where X_n = b†(e_n) d†(f_n) is nilpotent
   of norm one. Each therefore has numerical range of radius ½.
5. Compression to m > 0 preserves every step. ∎

*Remark 4.1a (non-Gaussian f_u).* The trace-class property of B̃ is verified here only for Gaussian sampling. For general
f_u ∈ L², replace the last step by Cauchy–Schwarz with weight b₁ + b₂. This gives |⟨pair⟩| ≤ 2√(J_u⟨P_u⟩) with
J_u = Σ‖B̃(b₁+b₂)^{−1/2}‖²_HS < ∞, so ⟨T(f)⟩ ≥ −2(√(3S) + √J_u)√⟨P_u⟩.

**Theorem 4.2.** For every m ≥ 0,
  2√S ≤ liminf_{P→∞} P^{−1/2} |inf{⟨T(f)⟩ : ⟨P_u⟩ ≤ P}| ≤ limsup_{P→∞} (same) ≤ 2√(3S).
If Conjecture 3.3 holds, the limit exists and equals 2√S.

*Proof of attainability.*
1. Take the quasi-free states built from the negative spectral subspaces of λ_k G + μD. They have no pair coherence.
2. Lemma 3.2 in each channel, with dominated convergence in k (Σλ_k² < ∞), gives
   ⟨T⟩ + μ⟨P_u⟩ ≤ −(S/μ)(1 − o(1)). Choose μ = √(S/P).
3. For m > 0, restrict to b ≥ B₀. Translation in b is unitary on L²(ℝ₊) and leaves G invariant. It costs μB₀ per orbital,
   which is O(1) in total. The compression of M to a ≥ m²/(4B₀) has eigenvalues converging to λ_k. ∎

**Theorem 4.3 (other resources).**
- (i) *Particle number.* Over states of N particles without pair coherence, inf ⟨T(f)⟩ = −N |λ₁| 2π‖f_u‖_∞. The
  infimum is not attained. With pair coherence and ⟨N⟩ ≤ N, the infimum lies within C_B of this value.
- (ii) *Per-mode cutoff.* If every occupied mode has b ≤ Λ, then inf ⟨T(f)⟩ = −Λ · 4Σ_k|λ_k| up to C_B.
- (iii) *Spectral cutoff, moments, total energy.* Under P_u ≤ Λ (spectral), ⟨P_u^s⟩ ≤ M (s ≥ 1), or ⟨H⟩ ≤ E, the √ law of
  Theorem 4.2 holds with P replaced by Λ, M^{1/s} or E respectively.

*Proof.*
- (i) The spectrum of the Toeplitz operator Πf_uΠ is [0, ‖f_u‖_∞] (Hartman–Wintner), and its top is essential spectrum.
- (ii) Tr(1_{b≤Λ} G 1_{b≤Λ}) = Λ G(0) = Λ.
- (iii) The near-optimal states of Theorem 4.2 have Var(P_u) = O(μ⁻³) against ⟨P_u⟩ ≍ μ⁻². This follows from
  [h_μ, γ] = 0, which gives μ[b,γ] = −Σλ_k[G,γ], together with ‖Gγ‖²_HS ≤ ‖G‖ Tr(Gγ) = O(μ⁻¹). Chebyshev and a
  norm estimate on T(f)Ψ then allow projection onto P_u ≤ (1+δ)⟨P_u⟩ at relative cost o(1). Also ⟨P_v⟩ = O(μ⁻¹). ∎
  [Draft: the norm estimate is to be written in full.]

**Table 1** (unit widths, m = 0; quadrature converged to the digits shown, not interval-certified):

| quantity | value |
|---|---|
| λ₁ | −1.290716×10⁻⁴ |
| one-particle infimum per particle, \|λ₁\| √(2π) | 3.2353×10⁻⁴ |
| √P coefficient 2√S, unrestricted | 4.8603×10⁻⁴ |
| √P coefficient, particles only | 3.4368×10⁻⁴ |
| rigorous coefficient 2√(3S) | 8.418×10⁻⁴ |
| mode-cutoff slope 4Σ\|λ_k\| | 5.166×10⁻⁴ |
| Fragoso–Guo massless value 1/(96π³), for comparison | 3.3595×10⁻⁴ |

A single fermion reaches 0.963 of the Fragoso–Guo value. The value is exceeded only through accumulation, by N (linearly)
or by P (as √P).

## 5. Energy moments for four-dimensional sampling

- Proposition 5.1: covariant pair spectral density (π/30)(k·P)⁴.
- Theorem 5.2: finiteness iff J_s < ∞ (s ≥ 1); Sobolev form for product sampling.
  [Sufficiency depends on the energy-assisted particle bound proved in the companion paper on replacement inequalities;
  cite it.]
- Theorem 5.3: sharp pair-sector bound at s = 1.
- Corollary 5.4: inverse-square short-time law.
  [Particle-sector uniformity: Lemma U proven; the instantaneous trace bound is a proof draft.]

## 6. Sharp, sufficient and conjectural

| result | status |
|---|---|
| √P exponent; coefficient 2√S as a lower bound on the attainable negativity | proven |
| upper constant | within √3; sharp under Conjecture 3.3 |
| particle-number and mode-cutoff laws | exact |
| energy-moment threshold | proven for s ≥ 1; open for s < 1 |
| pair-sector coefficient | sharp at s = 1; within 2^{(s−1)/2} for s > 1 |

Open:
- Gaussian-support classification at fixed mean energy (requires FNE-006/-007 material);
- the square-root-logarithmic null-width divergence (unverified, source not available);
- non-Gaussian states in the covariance estimates.

## 7. Limitations

- Free field only.
- No interacting or curved-space statements.
- All numerical constants are floating-point quadrature, converged to the digits shown, not interval-certified.
- Literature review is incomplete.

## Acknowledgements and disclosure

This work was carried out by Levario Ramirez, an independent researcher without formal institutional training in
mathematical physics. General-purpose AI assistance was used extensively for derivations, numerical checks and drafting.
All claims are stated with their proof status. The results have not been peer reviewed. Errors are the author's
responsibility, and expert scrutiny is explicitly invited.

## References

[To compile; verified entries only.]
