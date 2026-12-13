# Sampling regularity, energy constraints and vacuum fluctuations of the smeared null stress of the free Dirac field

**Levario Ramirez** (independent researcher)

*Draft, 13 December 2026. Not submitted. Not peer reviewed.*

## Abstract

We study the null-projected stress tensor of the free Dirac field of mass m ≥ 0 in four-dimensional Minkowski space,
smeared against a nonnegative sampling density f. We ask two questions. When is ⟨T(f)⟩ bounded below over states of
fixed mean energy? When is the vacuum variance of T(f) finite? Both answers are governed by one object, the invariant
pair spectral density of the null stress. We compute it in closed form,
ρ_m(P) = (ℓ·P)⁴ h(β)/(16π) with h(β) = β³/3 − β⁵/5, where β is the pair velocity in the centre-of-momentum frame.
Its mass dependence has no O(m²) term, and its massless limit reproduces the known free-Dirac central charge C_T = 2/π⁴.

From ρ_m we obtain the following.

1. The vacuum variance is finite if and only if the weighted integral ∫|f̂|²ρ_m is finite.
2. For product sampling f = f_t ⊗ g with regular spatial profile g, the fixed-mean-energy infimum is finite if and only
   if f_t ∈ H^{3/2}(ℝ), and the vacuum variance is finite if and only if f_t ∈ H²(ℝ). The one-sided Gamma profiles
   t^{α−1}e^{−t} therefore have a window 2 < α ≤ 5/2 in which the mean is bounded at fixed energy but the vacuum
   variance is infinite.
3. For m > 0 and any sampling density whose Fourier transform satisfies a one-particle Schur condition, the
   fixed-mean-energy infimum obeys 𝔣(E) = −2√(I_f E) + O(E), where I_f = ∫dμ_f(λ)/λ is the inverse-energy moment of
   the pair spectral measure. The constant 2 is optimal.
4. On the spatial side, a dyadic Fourier-envelope condition on g is sufficient. The Sobolev index 1/2 is sharp from
   below: for every s < 1/2 there are nonnegative integrable g ∈ H^s(ℝ³) for which the fixed-energy infimum is −∞.
5. We show that finite vacuum variance does not extend to excited states of finite energy. We also give an
   f-independent bound √(2E/m) on the signal-to-noise ratio of the vacuum-coherence mechanism.

The endpoint case, which includes sharp-edged detectors, is left open, and we say precisely what is missing.

---

## 1. Setting and notation

**Units and coordinates.** We use units ħ = c = 1 and signature (+,−,−,−). Null coordinates are v = t + z and u = t − z.
The null vector ℓ = ½(1, 0, 0, 1) satisfies ℓ·k = a_k := (E_k − k_z)/2, where E_k = (|k|² + m²)^{1/2}. The light-front
momentum a_k is conjugate to v.

**Field and stress.** The free Dirac field is ψ(x) = (2π)^{−3/2} ∫d³k Σ_s [b_{k,s} u_s(k) e^{−ik·x} + d†_{k,s} v_s(k) e^{ik·x}],
with u†u = v†v = 1. Let A = (1 − α_z)/2. The null stress is T_vv = Re ψ† A i∂_v ψ, normal ordered with respect to the Fock
vacuum Ω.

**Sampling.** The sampled observable is T(f) = ∫ f(x) :T_vv(x): d⁴x. Here f ≥ 0 is a probability density, or a
probability measure where stated, with Fourier transform f̂(ω, K) = ∫ f e^{i(ωt − K·x)}. Thus |f̂| ≤ 1 and f̂(0) = 1.

**Energy.** H = dΓ(h) is the Fock Hamiltonian, with h = E_k on both particles and antiparticles. 𝒟 is the dense set of
finite-particle vectors with Schwartz wavefunctions.

**Decomposition.** Spin decouples exactly: A Λ_±(k) A = (a_k/E_k) A [1]. On 𝒟 one therefore has

  T(f) = dΓ(t₊) ⊕ dΓ(t₋) + Φ_f + Φ_f†,

where the one-particle operators have kernel (for each of two independent spin copies)

  Q(k, k') = (2π)^{−3} ½(a + a') (a a'/(E E'))^{1/2} f̂(E − E', k − k'),

and Φ_f = Σ_r ∫ B_r(p, q) b†_{p,r} d†_{q,r} creates pairs, with spin-summed |B|² = (2π)^{−6} ¼(a_p − a_q)² · 2a_p a_q/(E_p E_q) · |f̂(p + q)|².
Here p + q denotes the four-vector (E_p + E_q, p + q). The antiparticle kernel t₋ has the same form.

**Spectral measure.** Let μ_f be the spectral measure of H in the vector T(f)Ω = Φ_f Ω, which is a pure pair state. Define

  J_s(f) := ⟨Ω, T(f) H^{−s} T(f) Ω⟩ = ∫ λ^{−s} dμ_f(λ),   Var₀(f) := J_0(f) = ‖T(f)Ω‖²,   I_f := J_1(f).

The same family J_s governs energy-moment budgets ⟨H^s⟩ ≤ M in the companion work on resource constraints.

**Fixed-energy infimum.** For E > 0,

  𝔣_f(E) := inf { ⟨T(f)⟩_ρ : ρ a density matrix supported in the form domain of H, Tr ρH ≤ E }.

The infimum over pure states in 𝒟 gives the same value for all bounds proved below.

## 2. The invariant pair spectral density

**Theorem 1.** For every m ≥ 0,

  Var₀(f) = ∫ d⁴P/(2π)⁴ |f̂(P)|² ρ_m(P),
  ρ_m(P) = θ(P⁰) θ(P² − 4m²) (ℓ·P)⁴ h(β)/(16π),  β = (1 − 4m²/P²)^{1/2},  h(β) = β³/3 − β⁵/5,

and dμ_f(λ) = [∫ d⁴P/(2π)⁴ |f̂(P)|² ρ_m(P) δ(P⁰ − λ)] dλ. Both sides may be +∞.

*Proof.*
1. From the pair amplitude above, ‖Φ_f Ω‖² = ∫d³p d³q |B|². Insert 1 = ∫d⁴P δ⁴(P − p − q).
2. Write d³p d³q/(E_p E_q) = 4 dΦ₂, where dΦ₂ = (d³p/2E_p)(d³q/2E_q) δ⁴(P − p − q) is Lorentz invariant.
3. This gives ρ_m(P) = (2π)^{−2} · 2 · ∫dΦ₂ (ℓ·(p − q))² (ℓ·p)(ℓ·q).
4. The integrand is a polynomial in ℓ·p and ℓ·q. Since ℓ² = 0, Lorentz covariance forces the integral to be
   (ℓ·P)⁴ c(P²).
5. Evaluate c in the rest frame of P. Put p, q = (√s/2)(1, ±β n̂) with s = P², and choose ℓ = (1, ê) so that
   ℓ·P = √s. With c = n̂·ê, the integrand is s²β²c²(1 − β²c²)/4.
6. ∫dΦ₂ = (π β/8) ∫dΩ/(4π), and ∫dΩ c²(1 − β²c²) = 4π(1/3 − β²/5).
7. Collecting factors gives ρ_m = (ℓ·P)⁴ (β³/3 − β⁵/5)/(16π). ∎

**Properties.**
- (i) h is increasing on [0, 1], with h(1) = 2/15. Hence the massless density is ρ₀(P) = (ℓ·P)⁴/(120π) on the forward
  light cone.
- (ii) With x = 4m²/P², h = 2/15 − x²/4 + x³/12 + O(x⁴). There is no O(m²) correction, and the leading mass correction
  is ρ_m/ρ₀ = 1 − 30 m⁴/(P²)² + O(m⁶).
- (iii) At threshold, h ≈ β³/3, so pairs are produced in a P-wave.
- (iv) *Central-charge check (m = 0).* The Fourier transform of ρ₀ gives
  ⟨Ω, T_vv(x) T_vv(0) Ω⟩ = 8(ℓ·x)⁴/(π⁴ (x²)⁶). For a conformal stress tensor, ⟨T_ℓℓ T_ℓℓ⟩ = 4 C_T (ℓ·x)⁴/(x²)⁶, so
  C_T = 2/π⁴. This is the standard free-Dirac value [2].

**Independent check.** We built the spinors explicitly from 4×4 Dirac matrices and integrated the pair amplitude
directly over lab-frame phase space, with no use of Lorentz invariance. This was done for seven four-momenta (boosted,
off-axis, m ∈ {0, 1, 1.3}). It agrees with the closed form to relative error ≤ 2.3 × 10⁻¹⁴. The spin-sum identity
Σ|u†Av|² = 2a_p a_q/(E_p E_q) holds to 6 × 10⁻¹⁵ at 400 random momenta.

## 3. Vacuum variance and the inverse-energy moment

**Theorem 2 (product sampling).** Let f = f_t ⊗ g with f_t, g ≥ 0 probability densities and g ∈ L²(ℝ³). Let m ≥ 0.
Then:
- (a) Var₀(f) < ∞ ⟺ ∫^∞ ω⁴ |f̂_t(ω)|² dω < ∞, that is, f_t ∈ H²(ℝ).
- (b) I_f < ∞ ⟺ ∫^∞ ω³ |f̂_t(ω)|² dω < ∞, that is, f_t ∈ H^{3/2}(ℝ).

*Proof.*
1. On the support of ρ_m we have |K| ≤ ω = P⁰, so 0 ≤ ℓ·P ≤ ω. Together with h ≤ 2/15 this gives
   ρ_m ≤ ω⁴/(120π). Hence

   Var₀ ≤ (2π)⁻¹ ‖g‖₂² (120π)⁻¹ ∫_{2m}^∞ ω⁴ |f̂_t|² dω.

   The same argument applies to I_f, with ω³ in place of ω⁴.
2. For the lower bound, choose R > 0 with c_g = ∫_{|K|≤R} |ĝ|² > 0. This is possible because ĝ is continuous and
   ĝ(0) = 1.
3. For ω ≥ ω₀ := max(2R, 4m) and |K| ≤ R we have P² ≥ ¾ω², β² ≥ 1 − 16m²/(3ω²) ≥ ⅔, and ℓ·P ≥ (ω − R)/2 ≥ ω/4.
   Hence ρ_m ≥ c ω⁴ with c = h(√(2/3))/(4⁴ · 16π) > 0.
4. Therefore Var₀ ≥ c c_g (2π)⁻⁴ ∫_{ω₀}^∞ ω⁴ |f̂_t|² dω, and likewise for I_f.
5. The region ω < ω₀ contributes a finite amount, because |f̂| ≤ 1. ∎

**Corollary 2.1 (unsampled directions).** Suppose g is replaced by g_s(x_s) δ(x_u), with d_u ∈ {1, 2, 3} spatial
directions unsampled and g_s ∈ L². The same proof, with ∫_{|K|<ω} |ĝ|² ≍ ω^{d_u}, gives

  Var₀ < ∞ ⟺ f_t ∈ H^{2 + d_u/2},   I_f < ∞ ⟺ f_t ∈ H^{3/2 + d_u/2}.

**Corollary 2.2 (moving detectors, nonseparable sampling).** For f(t, x) = f_t(t) g(x − vt) with |v| < 1,
f̂(ω, K) = f̂_t(ω − v·K) ĝ(K). On the forward cone, ω − v·K ∈ [(1 − |v|)ω, (1 + |v|)ω]. The thresholds of Theorem 2
are therefore unchanged; only the constants change, by factors (1 ± |v|)^{∓s}.

**Example (Gamma profiles).** Take f_t = θ(t) t^{α−1} e^{−t}/Γ(α), so |f̂_t|² = (1 + ω²)^{−α}. Then I_f < ∞ iff α > 2,
and Var₀ < ∞ iff α > 5/2.

## 4. The pair term: an inequality with optimal constant

**Lemma 3.** For every ψ in the form domain of H with ‖ψ‖ = 1,

  |⟨ψ, (Φ_f + Φ_f†) ψ⟩| ≤ 2 (I_f ⟨ψ, Hψ⟩)^{1/2}.

The constant 2 cannot be lowered.

*Proof.*
1. We have ⟨ψ, Φ_f ψ⟩ = Σ_r ∫ B_r(p, q) ⟨ψ, b†_{p,r} d†_{q,r} ψ⟩. By Cauchy–Schwarz with weight E_p + E_q,

   |⟨ψ, Φ_f ψ⟩|² ≤ I_f · Σ_r ∫ (E_p + E_q) |⟨d_{q,r} b_{p,r} ψ, ψ⟩|².

2. Fix p and r, and put χ = b_{p,r}ψ. For every F ∈ L², |∫F(q)⟨d_q χ, ψ⟩ dq| = |⟨χ, d†(F̄)ψ⟩| ≤ ‖χ‖ ‖F‖, because
   ‖d†(F)‖ = ‖F‖ for fermions. Hence ∫ |⟨d_q χ, ψ⟩|² dq ≤ ‖b_{p,r}ψ‖².
3. Multiplying by E_p and integrating gives ⟨ψ, H_b ψ⟩. The E_q term gives ⟨ψ, H_d ψ⟩ in the same way.
4. Thus |⟨ψ, Φ_f ψ⟩| ≤ (I_f ⟨H⟩)^{1/2}, which gives the stated bound.
5. *Optimality.* Put χ = H⁻¹ Φ_f Ω, so that ⟨χ, Φ_f Ω⟩ = ⟨χ, Hχ⟩ = I_f. Let ψ_t = (Ω − tχ)/‖Ω − tχ‖ with
   t = (E/I_f)^{1/2}. Then ⟨Φ + Φ†⟩ = −2(I_f E)^{1/2}(1 + O(E)) while ⟨H⟩ = E(1 + O(E)). ∎

*Finite-dimensional check.* We used Jordan–Wigner on 3 + 3 modes, 300 random coefficient matrices and 6000 states,
including near-vacuum states. The largest observed value of the left side divided by 2(I⟨H⟩)^{1/2} was 0.24. The
optimizer ψ_t reaches 0.991–0.99999 of the bound for E ∈ [10⁻⁴, 10⁻²].

## 5. Fixed mean energy

The one-particle Schur constant is

  S_f := (2π)⁻³ sup_k ∫ d³k' (1 + |E_k − E_{k'}|/m)^{1/2} |f̂(E_k − E_{k'}, k − k')|,  m > 0.

**Lemma 4 (one-particle relative bound).** −S_f h ≤ t_± ≤ S_f h. Hence −S_f H ≤ dΓ(t₊) ⊕ dΓ(t₋) ≤ S_f H.

*Proof.*
1. Since a ≤ E, the kernel of h^{−1/2} t h^{−1/2} is bounded by (2π)⁻³ · ½(√(E/E') + √(E'/E)) |f̂|.
2. For E, E' ≥ m we have √(E/E') ≤ (1 + |E − E'|/m)^{1/2}.
3. Apply the Schur test with constant test function.
4. Second quantization preserves operator inequalities between one-body operators. ∎

**Theorem 5 (fixed-energy classification).** Let m > 0 and S_f < ∞.
- (a) If I_f < ∞, then for every E > 0,

  −S_f E − 2(I_f E)^{1/2} ≤ 𝔣_f(E) ≤ min{0, (−2(I_f E)^{1/2} + S_f E)/(1 + E/(2m))}.

  In particular, 𝔣_f(E) = −2(I_f E)^{1/2} + O(E) as E → 0, and the leading coefficient is exact.
- (b) If I_f = ∞, then 𝔣_f(E) = −∞ for every E > 0.
- (c) Without assuming S_f < ∞: if inf_φ ⟨φ, t₊φ⟩/⟨φ, hφ⟩ = −∞ over one-particle φ, then 𝔣_f(E) = −∞ for every E > 0.

*Proof.*
1. *(a), lower bound.* Combine Lemma 4 and Lemma 3 for pure states. The bound −S_f E − 2(I_f E)^{1/2} is concave in E,
   so it extends to mixtures by Jensen's inequality.
2. *(a), upper bound.* Use ψ_t from Lemma 3. The two-particle vector χ satisfies ⟨χ, Φχ⟩ = 0. Its diagonal term obeys
   |⟨χ, T χ⟩| ≤ S_f ⟨χ, Hχ⟩ = S_f I_f, and ‖χ‖² = ∫ λ⁻² dμ_f ≤ I_f/(2m).
3. *(b).* Replace χ by χ_J = H⁻¹ 1_{[0,J]}(H) Φ_f Ω. Then I_J := ∫_0^J dμ/λ → ∞, and the same estimate gives
   𝔣 ≤ (−2(I_J E)^{1/2} + S_f E)/(1 + E/(2m)) → −∞.
4. *(c).* T(f) maps one-particle vectors to one- and three-particle vectors, so ⟨Ω, T(f) φ⟩ = 0. The pure state
   (1 − p)^{1/2} Ω + p^{1/2} φ, with p = E/⟨φ, hφ⟩, has mean energy E and ⟨T⟩ = p ⟨φ, t₊φ⟩ = E ⟨t₊⟩_φ/⟨h⟩_φ. ∎

**Remark.** 𝔣_f(E) > −∞ for one E > 0 if and only if T(f) ≥ −C(H + 1) as forms for some C, and then 𝔣_f is finite for
every E. One direction mixes a state of energy E' > E with the vacuum in the proportion E/E'. The question "bounded at
fixed mean energy" is therefore exactly the question of relative form-boundedness with respect to H.

### 5.1 Temporal regularity

**Corollary 6.** Let m > 0, f = f_t ⊗ g, and let g ≥ 0 be a probability density with
∫ (1 + |K|)^{1/2} |ĝ(K)| d³K < ∞. Then 𝔣_f(E) > −∞ ⟺ f_t ∈ H^{3/2}, and Var₀(f) < ∞ ⟺ f_t ∈ H².

*Proof.* Since |E − E'| ≤ |k − k'| and |f̂_t| ≤ 1, we get S_f ≤ (2π)⁻³ ∫ (1 + |K|/m)^{1/2} |ĝ| < ∞ for every f_t. The
result follows from Theorems 2 and 5. Corollary 2.2 extends this to moving detectors. ∎

For Gamma profiles this gives the window 2 < α ≤ 5/2: the null stress is bounded below at fixed mean energy, with
leading coefficient −2(I_f E)^{1/2}, but its vacuum variance is infinite. The two thresholds measure different
things. One is the inverse-energy moment of the pair spectrum, the other its total mass. They should not be conflated.

### 5.2 Spatial regularity

From here on f_t is a Schwartz probability density. Then I_f < ∞ for every probability density g, because ρ_m lives on
|K| ≤ ω and f̂_t decays faster than any power. The spatial question is therefore entirely one-particle (Lemma 4 and
Theorem 5(c)).

**Theorem 7 (dyadic Fourier envelope: sufficiency).** Let ĝ*(s) := sup_{|K|≥s} |ĝ(K)|. If ∫_0^∞ s ĝ*(s) ds < ∞,
equivalently Σ_j 4^j ĝ*(2^j) < ∞, then S_f < ∞ and 𝔣_f(E) ≥ −S_f E − 2(I_f E)^{1/2}.

*Proof.*
1. Fix k and integrate over shells |k'| = r. On each shell,
   ∫_{|k'|=r} ĝ*(|k − k'|) dσ = (2πr/|k|) ∫_{||k|−r|}^{|k|+r} s ĝ*(s) ds ≤ (2πr/|k|) ∫_0^∞ s ĝ*.
2. The remaining radial integral ∫ dr (r/|k|)(1 + |E_k − E_r|/m)^{1/2} |f̂_t(E_k − E_r)| is bounded uniformly in
   |k| ≥ 1, by the rapid decay of f̂_t.
3. For |k| < 1, use ĝ* ≤ 1 together with the decay of f̂_t. ∎

**Theorem 8 (sharpness below H^{1/2}).** Let 0 < γ < 2. Suppose ĝ is real, |ĝ(K)| ≤ C(1 + |K|)^{−γ}, and
Λ^γ ĝ(Λu) → c₀ |u|^{−γ} locally uniformly on u ≠ 0, with c₀ ≠ 0. Then for every m ≥ 0 and every Schwartz probability
density f_t, inf_φ ⟨φ, t₊φ⟩/⟨φ, hφ⟩ = −∞. Hence 𝔣_f(E) = −∞ for every E > 0.

*Proof.*
1. *Scaling limit.* Take φ_Λ(k) = Λ⁻¹ χ(|k| − Λ) Y(k̂) with χ ∈ C_c^∞(ℝ) real and Y ∈ L^∞(S²). By dominated
   convergence, with the majorant C' Λ^{−γ} |n − n'|^{−γ} |Y(n) Y(n')|, which is integrable on S² × S² for γ < 2:

   Λ^{γ−3} ⟨φ_Λ, t₊ φ_Λ⟩ → (2π)⁻³ c₀ κ_χ ⟨Y, J_γ Y⟩,   Λ⁻¹ ⟨φ_Λ, h φ_Λ⟩ → ‖χ‖² ‖Y‖².

   Here κ_χ = ∫∫ χ(ρ) χ(ρ') f̂_t(ρ − ρ') dρ dρ' = ∫ f_t(t) |χ̌(t)|² dt > 0. The operator J_γ on L²(S²) has kernel
   ½(A(n) + A(n')) (A(n)A(n'))^{1/2} |n − n'|^{−γ}, with A(n) = (1 − cos θ)/2.
2. *Negativity of J_γ.* Let Y_N be the indicator of the cap θ < δ, and Y_F the indicator of the band |cos θ| < ½.
   - On the cap A ≤ δ²/4, so ⟨Y_N, J_γ Y_N⟩ ≤ (δ⁴/16) ∫∫_{cap²} |n − n'|^{−γ} ≤ C₁ δ^{8−γ}.
   - On cap × band, A' ≥ 1/4, A^{1/2} = sin(θ/2) ≥ θ/π, and |n − n'| ≤ 2. Hence ⟨Y_N, J_γ Y_F⟩ ≥ c₂ δ³.
   - D_F := ⟨Y_F, J_γ Y_F⟩ is a fixed positive number.
   - So the Gram determinant satisfies C₁ D_F δ^{8−γ} − c₂² δ⁶ < 0 for small δ, because γ < 2. Some Y_N − τ Y_F
     therefore makes ⟨Y, J_γ Y⟩ < 0.
3. *Conclusion.* The ratio ⟨t₊⟩/⟨h⟩ is then ≤ −c Λ^{2−γ} → −∞. Theorem 5(c) gives 𝔣_f(E) = −∞. ∎

**Examples.**
- Bessel potentials g = G_γ, with ĝ = (1 + |K|²)^{−γ/2}.
- Cusped profiles g ∝ |x|^{γ−3} e^{−|x|}.

Both are positive and integrable, smooth away from one point, and lie in H^s(ℝ³) exactly for s < γ − 3/2. For every
s < 1/2 we can choose γ ∈ (s + 3/2, 2). This gives a nonnegative g ∈ H^s for which no fixed-energy bound exists. The
spatial Sobolev index 1/2 is therefore sharp from below. For power-law envelopes, Theorems 7 and 8 together give a
complete classification: bounded if γ > 2, unbounded if γ < 2.

**What remains open.**
- (i) *The endpoint γ = 2.* This includes the Yukawa profile e^{−r}/r, for which ĝ = (1 + K²)⁻¹, and logarithmic
  modifications of it. In the scaling limit the divergent part of the kernel is local and proportional to A ≥ 0, which
  suggests boundedness, but we have no proof.
- (ii) *Sharp-edged detectors.* Indicators of balls and boxes have |ĝ| ≍ |K|^{−2} with oscillating sign. The envelope
  criterion fails for them by a logarithm. Energy-shell numerics for the unit ball show the shell infimum ratio
  *decreasing* with Λ, roughly like Λ^{−1.6} over Λ ∈ [8, 128]. This suggests boundedness, but it is numerical evidence
  only.
- (iii) *Sobolev sufficiency.* We do not know whether g ∈ H^{1/2+ε} alone suffices without an envelope condition.
  Theorem 7 uses pointwise envelopes, which Sobolev norms do not control.
- (iv) *Size of the effect.* The constants in Theorem 8 are extremely small. Numerically, the limit operator has
  inf spec J_{1/2} ≈ −2.8 × 10⁻³. The unboundedness is a statement about arbitrarily high energy shells and should not
  be read as a large effect at accessible scales.

## 6. Fluctuations in excited states

**Proposition 9.**
- (a) *Upper bound.* For ψ in the domain of H with ‖ψ‖ = 1,

  Var_ψ(T(f)) ≤ 3(‖(t₊ ⊕ t₋) ψ‖² + 4 I_f ⟨H⟩_ψ + Var₀(f) + 4 I_f ⟨H⟩_ψ).

  It uses ‖Φ†ψ‖ ≤ 2(I_f ⟨H⟩)^{1/2}, obtained by splitting at E_p ≷ E_q, and
  ‖Φψ‖² ≤ ‖Φ†ψ‖² + ‖B‖²_HS, since [Φ†, Φ] ≤ ‖B‖²_HS for fermions.
- (b) *Finite vacuum variance does not extend to excited states* (proof sketch). For a Gaussian sampling density there
  are one-particle states with ⟨H⟩ < ∞ and |⟨T(f)⟩| < ∞ but Var = ∞. Take ψ = Σ_n c_n φ_n, where the φ_n are unit
  packets centred at −2ⁿ ẑ, where a ≈ E, and |c_n|² = 2^{−n} n^{−2}. Then ⟨H⟩ ≍ Σ n^{−2} < ∞, while
  ‖t₊ψ‖² ≳ Σ |c_n|² 4ⁿ = Σ 2ⁿ n^{−2} = ∞. The off-diagonal terms are summable by the rapid decay of f̂.
- (c) *Signal-to-noise of the vacuum-coherence mechanism.* For the optimizers ψ_t of Lemma 3, assume
  ‖T(f)χ‖ < ∞. Then SNR := |⟨T⟩|/Var^{1/2} = 2(I_f E/Var₀)^{1/2}(1 + o(1)) as E → 0. Since I_f ≤ Var₀/(2m) for every f,

  SNR ≤ (2E/m)^{1/2} (1 + o(1)),

  which is independent of the sampling.

*Interpretation.* Vacuum noise and excited-state noise are different objects. Statement (c) concerns one mechanism,
coherence with the vacuum through pair creation. It says nothing about one-particle (backflow) states, whose
signal-to-noise ratio is not controlled by μ_f. None of these results is a universal prohibition on stable negative
null stress.

## 7. Relation to the literature

- Explicit quantum weak energy inequalities for the Dirac field along timelike curves are given in [3, 4]. Our
  observable is null-projected and spacetime-sampled, and our bounds are relative to the energy of the state, not
  state independent.
- Fewster, Ford and Roman computed probability distributions of smeared vacuum stress tensors in two and four
  dimensions [5, 6]. Theorem 1 supplies the exact second moment for the free Dirac null stress for arbitrary sampling.
- The decomposition into a one-particle (backflow) sector and a pair (vacuum-coherence) sector, and the √E law with
  exact leading coefficient, are, to our knowledge, new for this observable. The originality search was limited and is
  described in the accompanying records.

## 8. Limitations

- Free field, flat space.
- The fixed-energy results use m > 0, which is needed for the Schur bound and for ‖χ‖ < ∞. For m = 0, Theorems 1 and 2
  and Lemma 3 hold as stated, but Lemma 4 needs IR weights that we have not written out.
- Theorem 5(a) uses the two-sided Schur constant. A one-sided version is not established.
- Proposition 9(b) is a sketch.
- The endpoint problems in §5.2 are open.
- Nothing here has been independently refereed.

## Acknowledgements and disclosure

This work was carried out by an independent researcher without institutional affiliation or formal training in
mathematical physics. Extensive use was made of AI assistance for derivations, proof checking and numerical
verification. All numerical results are reproducible from the accompanying scripts. Numerical agreement is reported
as evidence and is never used as proof. Responsibility for errors rests with the author.

## References

1. Exact spin decoupling A Λ_±(k) A = (a/E) A: elementary. A proof and a machine-checked version of the core identities
   are in the accompanying material.
2. H. Osborn and A. Petkou, "Implications of conformal invariance in field theories for general dimensions",
   Ann. Phys. 231 (1994) 311 (value of C_T for free fermions; recalled, to be checked against the text).
3. C. J. Fewster and B. Mistry, "Quantum weak energy inequalities for the Dirac field in flat spacetime",
   Phys. Rev. D 68 (2003) 105010, arXiv:gr-qc/0307098.
4. S. P. Dawson and C. J. Fewster, "An explicit quantum weak energy inequality for Dirac fields in curved spacetimes",
   Class. Quantum Grav. 23 (2006) 6659, arXiv:gr-qc/0604106.
5. C. J. Fewster, L. H. Ford and T. A. Roman, "Probability distributions of smeared quantum stress tensors",
   Phys. Rev. D 81 (2010) 121901, arXiv:1004.0179.
6. C. J. Fewster and S. Hollands, "Probability distributions for the stress tensor in conformal field theories",
   Lett. Math. Phys. 109 (2019) 747, arXiv:1805.04281.
7. L. Fragoso and B. Guo (2024), arXiv:2405.10228v2 (fermionic double-smeared null energy condition; context for the
   sampling geometry).
