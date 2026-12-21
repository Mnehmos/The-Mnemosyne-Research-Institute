# FNE-V independent proofs (Claude lineage)

Written 2026-12-13 for the FNE-V verification campaign. These are my own derivations; none is copied from the
Ernest archive or from the Campaign II checkpoint. Where a statement agrees with one of their claims, that agreement
is noted after the proof and was not used as evidence.

Status labels:
- **PROVEN**: complete proof given here.
- **PROVEN (sketch)**: every step is given, but routine ε-estimates are summarized rather than written out.
- **CAS**: checked by computer algebra (sympy), not by a formal proof assistant.
- **LEAN**: machine-checked; see `lean/`.
- **NUM**: numerical evidence only.

## 0. Conventions

- Units: ħ = c = 1. Null coordinates: v = t + z, u = t − z, and ∂_v = (∂_t + ∂_z)/2.
- Operator: A = (1 − α_z)/2 (Dirac representation), and T_vv = Re ψ†A i∂_vψ = ½(ψ†A i∂_vψ − i∂_vψ† Aψ).
- Field: ψ(x) = ∫ d³k (2π)^{-3/2} Σ_s [b_{k,s} u_s(k) e^{-ikx} + d†_{k,s} v_s(k) e^{ikx}], with u†u = v†v = 1 and
  e^{±ikx} = e^{±i(E_k t − k·x)}.
- Mode variables: a_k = (E_k − k_z)/2, E_k = (k² + m²)^{1/2}, and 4 a_k b_k = k⊥² + m² with b_k = (E_k + k_z)/2.
- Projectors: Λ₊(k) = Σ_s u_s u_s† = (1 + H(k)/E_k)/2, and Λ_v(k) = Σ_s v_s v_s† = (1 − H(−k)/E_k)/2, where
  H(k) = α·k + βm.
- Sampling: T(f) = ∫ d⁴x f(x) :T_vv(x):, with f ≥ 0 and ∫f = 1, so that |f̂| ≤ 1 and f̂(0) = 1.
  Here f̂(ω, K) = ∫ f e^{i(ωt − K·x)}.

## Lemma 1 (exact spin decoupling). PROVEN; the identities are CAS-checked (`v02_symbolic_identities.json`, S1–S4).

**Statement.** For every m ≥ 0 and every k with a_k > 0:
- A Λ₊(k) A = (a_k/E_k) A;
- A Λ_v(k) A = (a_k/E_k) A.

Consequently there are unitaries R(k), R'(k) ∈ U(2), measurable in k, such that the following hold.
- The rotated operators b̃_{k,r} = Σ_s R(k)_{rs} b_{k,s} and d̃_{k,r} = Σ_s conj(R'(k)_{rs}) d_{k,s} satisfy the CAR.
- As quadratic forms on finite-particle vectors with Schwartz wavefunctions,

```
T_vv = Σ_{r=1,2} Re φ_r† i∂_v φ_r,
φ_r(x) = (2π)^{-3/2} ∫ d³k (a_k/E_k)^{1/2} [ b̃_{k,r} e^{-ikx} + d̃†_{k,r} e^{ikx} ].
```

So T(f) is the sum of two identical, mutually commuting scalar-kernel copies, one for each r.

**Proof.**
1. α_z anticommutes with α_x, α_y and β, so A X A = 0 for X ∈ {α_x, α_y, β}. Also α_z A = −A.
2. Hence A(1 + H(k)/E)A = (1 − k_z/E)A = (2a/E)A. The same computation applies to Λ_v, since H(−k) contributes −α_z(−k_z).
3. Let U = [u₁ u₂] (a 4×2 isometry) and G = U†AU. Then G² = U†AΛ₊AU = (a/E)G.
4. AΛ₊A = (AU)(AU)† equals (a/E)A, which has rank 2. So AU has rank 2, G is invertible, and therefore G = (a/E)·1₂.
5. Consequently w_s(k) := (E/a)^{1/2} A u_s(k), for s = 1, 2, is an orthonormal basis of ran A. In the same way,
   w'_s(k) := (E/a)^{1/2} A v_s(k) is an orthonormal basis of ran A.
6. Fix an orthonormal basis (e₁, e₂) of ran A. Set R_{rs} = ⟨e_r, w_s⟩ and R'_{rs} = ⟨e_r, w'_s⟩. Both are unitary,
   being change-of-basis matrices between orthonormal bases.
7. Then Aψ = Σ_r e_r φ_r. Because A = A² = A†, we have ψ†A i∂ψ = (Aψ)† i∂(Aψ) = Σ_r φ_r† i∂ φ_r, using ⟨e_r, e_r'⟩ = δ.
8. Rotating spin labels independently at each k is a unitary on L²(ℝ³; ℂ²). It is therefore implemented on Fock space
   with the vacuum fixed, so the CAR are preserved. ∎

The set a_k = 0 is k = |k|ẑ at m = 0. It has measure zero and does not affect L² statements.

*Agreement:* Checkpoint 01 §1.1 states the same decoupling; it is CONFIRMED independently. This lemma is also my own
cycle-1 claim C2 (light-front form) written in Cartesian variables.

**Corollary 1a (one-copy kernels).** In a single copy the three kernels are:
- particle–particle: Q₊(k,k') = (2π)^{-3} ((a+a')/2) (aa'/(EE'))^{1/2} f̂(E − E', k − k'), and the same for
  antiparticles;
- pair term b̃†_p d̃†_q: B(p,q) = (2π)^{-3} ((a_p − a_q)/2) (a_p a_q/(E_p E_q))^{1/2} f̂(E_p + E_q, p + q).

The factor (a_p − a_q)/2 has two sources. The term −a_q comes from i∂_v acting on e^{iqx} in φ. The term +a_p comes
from −i∂_v acting on e^{ipx} in φ†. The symmetrization contributes the ½.

With spins summed, the two copies give ‖B‖² weighted by 2a_p a_q/(E_p E_q). This equals Tr[Λ₊AΛ_vA] (CAS S4).

## Lemma 2 (quasi-free energy, finite dimension). PROVEN (standard)

**Statement.** Let the one-particle space be finite-dimensional, h = h₊ ⊕ h₋, with reference P₋ (the Dirac sea).
For a self-adjoint one-body operator M = [[A, B], [B*, −C]], the normal-ordered dΓ(M) has

```
inf over all Fock vectors = min over quasi-free states = Tr[ M (χ_{(-∞,0)}(M) − P₋) ].
```

It is attained by the Bogoliubov vacuum that fills the negative spectral subspace of M.

**Continuum caveats.** These are the points where the Checkpoint 01 "exact infimum over the full Fock space" needs
extra hypotheses.
- (i) The minimizer lies in the vacuum's Fock representation iff P₊ χ_{(-∞,0)}(M) P₋ is Hilbert–Schmidt
  (Shale–Stinespring).
- (ii) When the pair kernel is not Hilbert–Schmidt, T(f)Ω ∉ 𝓕. Campaign II ledger §1b shows this happens for α ≤ 5/2.
  The quadratic form is still defined on finite-particle vectors, but the trace formula must then be read as a limit of
  nested truncations.
- (iii) Infima over nested subspaces V₁ ⊂ V₂ ⊂ … decrease monotonically to the infimum over ∪_n Fock(V_n). Numerical
  grids that are not nested, such as Nyström grids changed between runs, do not inherit this monotonicity.

**Upper-bound tool used below (Lemma 2').** Let (χ_j) and (χ'_j) be finite orthonormal families of particle and
antiparticle modes, and let s_j² + c_j² = 1. The BCS-type product Π_j (c_j + s_j b̃†(χ_j) d̃†(χ'_j)) Ω is a normalized
finite-particle vector. For any quadratic T it has

```
⟨T⟩ = Σ_j [ s_j^2 D_j + 2 s_j c_j Re B_j ],   D_j = ⟨χ_j, Q₊ χ_j⟩ + ⟨χ'_j, Q₋ χ'_j⟩,   B_j = ⟨χ_j ⊗ χ'_j, B⟩.
```

There are no cross terms, because ⟨T⟩ is linear in the one-body density matrix and in the pairing matrix, and both
are block-diagonal in j.

Minimizing over θ_j gives (D_j − (D_j² + 4|B_j|²)^{1/2})/2. This is the lower eigenvalue of [[0, −|B|], [−|B|, D]]
(LEAN `pair_eig_root`), and it is ≤ −|B_j|²/(|D_j| + |B_j|) (LEAN `pair_gain_bound`).

## Lemma 3 (transverse averaging). PROVEN, given the 2-D one-particle bound

**Statement.** Let f(t, x, y, z) = h(x) δ(y) g(t, z), with h ≥ 0, ∫h = 1, and g ≥ 0 normalized. In words: the
transverse coordinate y is *not* sampled. Let λ₂(g) be the infimum of the one-particle T_vv form sampled by g at a
fixed transverse point. Then for every one-particle state ψ,

```
⟨ψ, T(f) ψ⟩ ≥ λ₂(g) ‖ψ‖².
```

**Proof.**
- ⟨ψ, T(f)ψ⟩ = ∫ dx h(x) ⟨ψ, T_g(x, 0) ψ⟩. Exchanging the order of integration is fine for Schwartz ψ.
- By translation invariance, T_g(x, 0) is unitarily equivalent to T_g(0, 0), so each integrand is ≥ λ₂(g)‖ψ‖². ∎

**Value.** For normalized Gaussians in u and v, λ₂ = −3.23533e-4 σ_v^{-3} σ_u^{-1} (my cycle-1 value, NUM). The
checkpoint's own §1.2 gives √(2π) λ_min(K_u) ≈ −3.235e-4. The reduced one-particle matrix is independent of mass
(CP084, and my C2), so the bound holds for every m ≥ 0.

A Gaussian in (t, z) with σ_t = σ_z = σ is a product of normalized Gaussians in u and v, each of width √2 σ, because
dt dz = du dv/2. So for sampling in (t, x, z) with y missing,

```
inf over one-particle states ≥ −3.23533e-4/(4σ^4) = −8.088e-5 σ^{-4}.
```

**Consequence. Checkpoint 01 §4, "3D anisotropy subtlety", is REFUTED.** In its coordinates (longitudinal x¹), the
checkpoint claims that sampling in (t, x¹, x²), leaving the transverse x³ unsampled, gives a one-particle divergence
∝ −E. By Lemma 3, that one-particle infimum is finite. The sum of negative modes still diverges (my C9), so the claim
fails only at the one-particle level.

## Proposition 4 (reflected sheets with the longitudinal coordinate unsampled). PROVEN (sketch); NUM-confirmed

**Statement.** Let f = f_t(t) h(x, y) δ(z), so that the longitudinal coordinate is *not* sampled. Then the
one-particle infimum of T(f) is −∞, and it grows at least linearly in E.

**Proof sketch.**
1. Fix c ∈ (0, 1), p⊥, and a smooth bump χ of fixed shape and width s in (E, p⊥) space.
2. Let ψ± be the packets on the sheets p_z = ±cE. Since f̂ does not depend on K_z, Q₊(ψ_i, ψ_j) involves
   f̂_t(E − E') ĥ(p⊥ − p⊥'), which is independent of the sheet labels.
3. Hence the 2×2 compression is E·k·M(c)/(4c) + O(1), with M(c) = [[(1−c)², √(1−c²)], [√(1−c²), (1+c)²]] and a
   packet overlap k > 0.
4. M(c) has eigenvalues 1 + c² ± (1+3c²)^{1/2} (CAS S5, LEAN `two_sheet_charpoly`).
5. The lower eigenvalue is negative for 0 < c < 1 (LEAN `two_sheet_neg`).
6. By the variational principle, λ_min ≤ −(2π)^{-3} k E g(c) + O(1), where g(c) = ((1+3c²)^{1/2} − 1 − c²)/(4c). ∎

**Numerical support.** The position-space 4-spinor check is in Campaign II ledger §2a: the ratio to the prediction is
0.935–0.964 for c ∈ [0.3, 0.8], and λ/E is −1.0016e-3, −1.0086e-3 and −1.0102e-3 at E = 48, 96 and 192.

**Consequence. Checkpoint 01 §4 is REFUTED here as well.** It claims that sampling in (t, x², x³), with the
longitudinal x¹ unsampled, keeps the one-particle infimum finite, "because Δω ≈ Δk₁ is still constrained by temporal
smearing". For reflected sheets, Δω = 0 while Δk₁ = 2cE. The checkpoint has the two omissions exchanged.

## Theorem 5 (temporal UV unboundedness). PROVEN (sketch)

**Setting.**
- f(t, x) = f_t(t) g(x), with f_t ≥ 0, ∫f_t = 1, g ≥ 0 Schwartz, and ∫g = 1. Mass m ≥ 0.
- Write F = f̂_t.

**Hypothesis (H).** There are w₀ > 0, c₀ ∈ [0, 1) and a measurable set S ⊂ [1, ∞) with the following properties:
- |F(ω') − F(ω)| ≤ c₀|F(ω)| whenever ω ∈ S and |ω' − ω| ≤ w₀;
- ∫_S ω³ |F(ω)|² dω = ∞.

**Conclusion.** inf ⟨Φ, T(f) Φ⟩ = −∞ over normalized finite-particle vectors Φ with Schwartz wavefunctions.

**Proof sketch.**
1. **Reduction.** Use one copy (Lemma 1) and the BCS product of Lemma 2'.
2. **Cone.** Fix an open cone C of directions with |k̂_z| ∈ [¼, ¾].
   - For p ∈ C and q = −p: a_q = b_p, a_p − a_q = −p_z, and a_p a_q = (p⊥² + m²)/4 ≥ p⊥²/4.
   - Hence |(a_p − a_q)/2| (a_p a_q)^{1/2}/E_p ≥ c₁ E_p, with c₁ > 0 depending only on C.
3. **Packet width.** Choose w ≤ w₀/8 so small that on |K| ≤ 2√3 w we have Re ĝ(K) ≥ ½. This is possible because
   ĝ(0) = 1 and ĝ is continuous. Also require that the coefficient of step 2 varies by at most a factor 2 over any
   cube of side w inside C at |p| ≥ 1.
4. **Packets.** Let χ ≥ 0 be a fixed bump in a cube of side w with ‖χ‖ = 1, so that ∫χ = κ w^{3/2} with κ > 0.
   For lattice centres k_j ∈ C with spacing w, set χ_j = χ(· − k_j) and χ'_j = e^{iφ_j} χ(−· − k_j). Each family is
   orthonormal (disjoint supports).
5. **Lower bound on |B_j|.** On supp χ_j × supp χ'_j we have |p + q| ≤ √3 w and |E_p + E_q − 2E_j| ≤ 2√3 w ≤ w₀.
   So whenever 2E_j ∈ S, hypothesis (H) together with step 3 gives

   ```
   |B_j| ≥ (1 − c₀) (2π)^{-3} (c₁/4) E_j |F(2E_j)| κ² w³.
   ```

   The phase φ_j is chosen so that Re B_j = −|B_j|.
6. **Upper bound on D_j.** Since |f̂| ≤ 1, |D_j| ≤ 2 (2π)^{-3} (E_j + w) (∫χ)² ≤ C E_j w³. Likewise |B_j| ≤ C E_j w³.
7. **Gain per packet.** By Lemma 2', packet j contributes at most −|B_j|²/(|D_j| + |B_j|) ≤ −c₂ E_j |F(2E_j)|² w³.
8. **Summation.** The number of lattice centres with E_j ∈ [E, E + dE] is ≥ c₃ E² dE/w³. Summing over the j with
   2E_j ∈ S and E_j ≤ Λ, by a Riemann-sum comparison that uses (H) again to move between nearby ω, gives

   ```
   ⟨T(f)⟩ ≤ −c₄ ∫_{S ∩ [2, 2Λ]} ω³ |F(ω)|² dω → −∞. ∎
   ```

**Corollaries.** All are PROVEN given the theorem.

| f_t | \|F\|² | (H) | result |
|---|---|---|---|
| Gamma θ(t)t^{α−1}e^{−t}/Γ(α) | (1+ω²)^{−α}; the phase −α arctan ω varies slowly | S = [1, ∞) | unbounded for α ≤ 2 |
| two-pole causal θ(t)te^{−t} (α = 2) | (1+ω²)^{−2} | as above | unbounded, logarithmically in the cutoff |
| cusp e^{−\|t\|}/2 | (1+ω²)^{−2} | as above | unbounded, logarithmically in the cutoff |
| box 1_{[−T,T]}/(2T) | sin²(ωT)/(ωT)² | S = ∪_n {\|ωT − (n + ½)π\| ≤ π/6} | unbounded; the integral grows like the cutoff squared |

**Non-separable generalization (same proof).** Replace F(ω) by f̂(ω, K) on |K| ≤ 2√3 w, assuming (H) holds uniformly
in K there.
- This covers the sharp 4-D box.
- It also covers the Euclidean 3-sphere measure δ(|x|_E − R). Its transform is radial,
  ∝ J₁(R|q|)/(R|q|) ~ |q|^{−3/2} cos(R|q| − 3π/4), and its K-variation is controlled once w ≪ 1/R.
  There ∫ω³|f̂|² diverges linearly.

**What the theorem settles in Checkpoint 01 §2.**
- Its "unbounded" rows are CONFIRMED rigorously, at the sketch level: S³, the 4-D box, the exponential cusp and the
  two-pole filter.
- Its reported divergence rates are box ∝ K², cusp ∝ ln K, with a per-doubling increment of ln2/16. These match the
  growth of ∫^K ω³|F|² dω: K² for |F|² ~ ω^{−2}, and ln K for |F|² ~ ω^{−4}.
- An H²-type integral ∫ω⁴|F|² would instead predict K³ and K. So the checkpoint's own data fit the
  **H^{3/2}** law, not H².
- **The claim "full-Fock boundedness requires f_t ∈ H²(ℝ)" is therefore not established.**
  - What is proven: Ḣ^{3/2} (∫ω³|F|² < ∞) is necessary, under (H).
  - What is open: whether anything between H^{3/2} and H² is unbounded. The decisive case is α ∈ (2, 5/2], which
    includes the α = 9/4 control, where the vacuum norm diverges and the energy-weighted pair integral converges
    (Campaign II ledger §1).
  - Status of the H² claim: **insufficiently supported, and inconsistent with the checkpoint's own scaling data.**
- I have not derived the coefficient ln2/16 independently.

## Proposition 6 (moment restoration). PROVEN for the stated family only

**Statement.** Suppose the one-particle infimum below energy E behaves like −cE^α. Take the family
√(1 − ε)|0⟩ + √ε|ψ_{E'}⟩ with ⟨H^p⟩ = εE'^p = M fixed. Then ⟨T⟩ ≈ −c ε^{1 − α/p} M^{α/p}, which tends to −∞ as
ε → 0 iff p < α.

There is no cross term, since ⟨0|T|ψ₁⟩ = 0 for a bilinear T and a one-particle ψ₁.

At the threshold p = α the family is bounded, which is only consistent with sufficiency, not a proof of it. So the
checkpoint's "only ⟨H^p⟩ with p ≥ 3 restores a finite bound" (for the worldline case, α = 3) is PROVEN in its
necessity direction (p < 3 fails), and UNSUPPORTED in its sufficiency direction.

## Lemma 7 (CP085 occupation inequality K ≥ −Q). PROVEN (an exact identity)

**Statement.** Let h(x) = (2L²/π)^{1/4} e^{−L²x²}. On L²(0, ∞; da), take

```
K(a,a') = (a+a') sqrt(aa') e^{−L²(a−a')²/2},
Q(a,a') = 2 sqrt(aa') ∫_0^∞ s h(a+s) h(a'+s) ds.
```

Then K + Q ≥ 0, and Tr Q = √(2/π)/(24 L³).

**Proof.**
1. Gaussian convolution gives ∫_ℝ h(a+s) h(a'+s) ds = e^{−L²(a−a')²/2}.
2. The product h(a+s)h(a'+s) is a Gaussian in s centred at −(a+a')/2. Hence
   ∫_ℝ s h(a+s) h(a'+s) ds = −((a+a')/2) e^{−L²(a−a')²/2}.
3. Therefore K = 2 √(aa') ∫_ℝ (−s) h(a+s) h(a'+s) ds.
4. Split the integral at s = 0:
   - The part s < 0 is ∫_{s<0} 2|s| |ψ_s⟩⟨ψ_s| ds with ψ_s(a) = √a h(a+s). This is a positive superposition of
     rank-one positive operators, so it is ≥ 0.
   - The part s > 0 equals −Q exactly.
5. Hence K + Q = ∫_{s<0} 2|s| |ψ_s⟩⟨ψ_s| ds ≥ 0. Restricting to any subdomain, such as the mass shell ab ≥ m²/4, is
   a compression and preserves the inequality.
6. Since G_u ≥ 0 (Bochner), (K + Q) ⊗ G_u ≥ 0.
7. Tr Q = ∫_0^∞ h(y)² (∫_0^y 2a(y − a) da) dy = (1/3) ∫ y³ h² dy = √(2/π)/(24 L³). ∎

**Numerical confirmation** (`code/v05_cp085_operator_inequality.py`).
- λ_min(K + Q) is between −1.8e-14 and −1.9e-13, i.e. at rounding level, while λ_max(K) ≈ 852 and
  λ_min(K) = −5.0955e-3.
- Tr Q agrees with the closed form to 1e-15.

**Consequence.** CP085 states this step only as "keeping the positive-frequency part … gives the operator lower bound
−R". The identity above makes it a complete proof.

The remaining CP085 steps also re-derive:
- the B-cut and Hilbert–Schmidt triangle step, with constant C_n = C 2^{3/4}/(3π^{1/4});
- the pair Cauchy–Schwarz step with weight √(b + b'), using αα† ≤ γ_e and α†α ≤ γ_p;
- the scalar integral (1/30)·Γ-integrals = √π/(60 L_v⁶ L_u).

Together these give C* = 0.022980002250710, which reproduces CP085 to every printed digit.
