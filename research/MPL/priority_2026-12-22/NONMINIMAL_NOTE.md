# Nonminimal matter–curvature coupling as an origin for MPL25's rival

23 December 2026. Working note, Claude lineage. **Status: PROOF-DRAFT.** Not independently reviewed.
This answers the proposal to start from S = ∫√−g [(R − 2Λ)/2κ + L_m + f(R) L_m] and then generalise.

## KISS summary

1. **f(R)·L_m fails three separate tests.** It makes matter feel an extra force, whereas in the rival ordinary matter stays
   conserved. Its gravitational correction is not trace-free. And it sees only R, while the rival's correction is built from the
   Weyl tensor.
2. **The decisive obstruction is differential order** (Theorem 12). Any coupling whose stress tensor depends on at most six
   derivatives of the metric fails, whatever curvature it uses, Weyl included. The reason: the rival's correction responds to the
   *seventh* derivatives of free gravitational waves passing through matter. A lower-order coupling cannot see them. This covers
   f(R)L_m, f(R, T), f(R, L_m), ξRφ², R_ab T^ab, C_abcd T^ac T^bd, and every other coupling in the standard literature.
3. **The natural order-7 family also fails** (Proposition 13). Couplings to the same 4-form that builds the rival produce the right
   kind of gravitational term. But either they push matter off its ordinary equations, or they contain no matter, in which case
   they are a pure metric action, and MPL25 v3 already rules those out.
4. **What is left of the nonminimal route:** couplings of metric order at least 7 outside that family, and multipliers acting on the
   gravitational equation itself. The second is exactly the "disguised Einstein equation" you asked to exclude, since S_λ = M_g Q.

## 1. f(R)·L_m directly

For S_m = ∫√−g (1 + f(R)) L_m the metric equation is Q = (1 + f)T − 2[f′L_m R_ab + (g_ab□ − ∇_a∇_b)(f′L_m)] (up to normalisation),
and matter obeys ∇^a T_ab = (1 + f)^{−1} f′ (g_ab L_m − T_ab) ∇^a R (Bertolami, Böhmer, Harko, Lobo, PRD 75 (2007) 104016).
In the rival, ∇·Q ≡ 0 and ∇·D_g ≡ 0, so ∇·T = 0 on shell. Equivalence would need the extra force to vanish on every solution with
∇R ≠ 0, so f′ ≡ 0. The correction's trace, f t − 2[f′L_m R + 3□(f′L_m)], is also nonzero in general, whereas tr D_g ≡ 0. Theorem 12
below excludes this family, and much more, in one step.

## 2. The order obstruction

Consider couplings S_m = S_ψ + λX + O(λ²), where S_ψ is minimally coupled matter with trace t_ψ ≢ 0 (massive matter), and X is any local
functional. Write T_X = E_g(X). Ask that the coupled Einstein–matter system have the same formal solutions as the rival with standard matter,
for all small λ.

**Lemma 1 (first-order matching).** Then T_X = −D_g(t_ψ) on every formal Einstein–matter history at a point.
*Proof.* The rival's source T − λD_g(tr T) is identically conserved, so every formal Einstein–matter history (g₀, ψ₀) extends to a formal rival
family (g_λ, ψ_λ), solving order by order in λ. On that family the coupled metric equation equals −λ(D_g(t_ψ) + T_X) + O(λ²), by the rival
equation. It must vanish, so the O(λ) coefficient vanishes at (g₀, ψ₀). ∎

**Lemma 2 (free gravitational 7-jets move D).** Fix a generic Einstein–matter history with t_ψ ≠ 0 at x₀, in normal coordinates. Change
∂⁷g at x₀ by a pure power ξ⁷ ⊗ a with ξ null and a transverse-traceless. Compensate in ∂⁸ψ so that the matter equation's prolongation still
holds. Then all matter jets of order ≤ 7, all Ricci jets of order ≤ 5, and the whole metric 6-jet are unchanged. D_g(t_ψ)(x₀) changes by
σ₇(L_D)(ξ)[a] = i W^K t_ψ ℓ(ξ) [ J(p₄[a] π_v + p_v[a] π₄) − 2 J₄ p₄[a] π₄ ], where π_v = σ₃(P_v)\*(ξ) and π₄ = σ₃(P_{u₄})\*(ξ).
This is nonzero.
*Proof.* The perturbation lies in the kernel of the prolonged Einstein symbol, which is null ξ with TT a, so the order-5 Einstein jets still
hold. The order-7 part of the linearisation of D_g(t) = Θ\*(W^K J t) comes from δJ (via du₄) and δJ₄ (via dv), each order 4, under the
order-3 adjoint. That gives the displayed symbol, with p₄ ∝ ⟨du₁, ξ⟩ s₁[a] and p_v ∝ ⟨du₂, ξ⟩ s₂[a]. `code/m05_null_tt.py` computes, in
exact rational arithmetic at a rational Weyl tensor with ξ = (1, 1, 0, 0), that s₁ and s₂ are nonzero on both the plus and the cross
polarisation, and zero on a gauge mode, as they must be. π_v and π₄ are independent (m03 certificate), and ℓ(ξ), ⟨du_i, ξ⟩ and J are
nonzero for generic jets and null ξ. ∎

**Theorem 12.** If T_X depends on at most the 6-jet of the metric and the 7-jet of the matter fields, the coupled system is not
equivalent to the rival with standard matter.
*Proof.* By Lemma 2 there are two formal Einstein–matter histories that agree in every jet T_X can see but differ in D_g(t_ψ)(x₀).
This contradicts Lemma 1. ∎

Weyl couplings are allowed in Theorem 12. Only the order matters. Any successful coupling must reach the rival's own differential order, 7.

## 3. The natural order-7 family

For a function Ψ(u₁, …, u₄, v, ψ) with ψ an undifferentiated matter scalar, and ω = du₁∧…∧du₄, integration by parts gives

  E_g(∫Ψ ω) = Θ\*(∂_vΨ) − Σ_i P_{u_i}\*(∂_ψΨ K_i),   E_ψ(∫Ψ ω) = ∂_ψΨ J,

where K_i dV is ω with du_i replaced by dψ. With ψ absent this is exactly NN's conserved tensor with weight ∂_vΨ, which is variational by
construction.

**Proposition 13.** A coupling X = ∫Ψ(u, v, ψ) ω cannot reproduce the rival with standard matter.
*Proof.* The matter equation acquires λ∂_ψΨ J. Equivalence needs this to vanish on solutions, and J ≠ 0 at generic jets, so ∂_ψΨ = 0.
Then X is a pure metric action, and Q − λT_X is variational. It must share Einstein's trace-free formal histories, because the rival does.
MPL25 v3 Theorem 10 then gives T_X = 0. The law is Einstein's, which differs from the rival for massive matter. ∎

Allowing Ψ to depend on dψ adds K-type terms to both equations. I have not treated that case.

## 4. Status

| coupling | status |
|---|---|
| f(R)L_m, f(R, T), f(R, L_m), ξRφ², R_ab T^ab, Weyl–matter couplings of order ≤ 6 | excluded (Thm 12) |
| 4-form couplings ∫Ψ(u, v, ψ) ω | excluded (Prop 13) |
| other couplings of metric order ≥ 7, including ones with dψ in Ψ | open |
| multipliers on the gravitational equation (S_λ = M_g Q) | open, and this is the "disguise" route |

So the nonminimal route is not closed, but it is now confined to couplings as complicated as the rival itself.
