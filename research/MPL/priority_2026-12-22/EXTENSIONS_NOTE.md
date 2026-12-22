# Closing two gaps: gauge hidden sectors and matter couplings for MPL25's rival

22 December 2026. Working note, Claude lineage. **Status: PROOF-DRAFT.** Not independently reviewed. Builds on
`PRIORITY_NOTE.md` §2, items 1 and 2, and on `Projection.pdf` (the conditional rigidity proposition).
Notation as in MPL25 v3: Q = (G + Λg)/κ, t = tr Q, D_g(w) defined by
∫ D_g(w)^{ab} h_ab dV = ∫ W^K J w Θ_g(h) dV, with Θ_g(h) = P_v(h) J − Σ P_{u_i}(h) J_i. The rival is S_λ = Q + λ D_g(t).

## KISS summary

1. **The hidden-field obstruction is really a statement about singularities of the hidden propagator.** It holds whenever
   the hidden causal propagator E = G_R − G_A is smooth, along the diagonal, in some open cone of directions at each
   point. No invertible symbol is needed. (Theorem 1.)
2. **So it extends to gauge and constrained hidden fields.** Maxwell, Yang–Mills, p-forms and linearised gravity coupled
   gauge-invariantly, and Proca fields, all satisfy the condition. None of them can produce MPL25's rival exactly.
   (Corollary 2.)
3. **What escapes is now sharp.** Only couplings on a worldline or endpoint (0+1 dimensional), tachyonic spectral weight, or
   nonlocal and approximate laws. An earlier draft listed continua and extra dimensions here. BRANE_NOTE.md shows they do not
   escape in 1+1 or more dimensions.
4. **The "modified matter coupling" route fails for ordinary matter.** If matter's trace contains no curvature (true of all
   minimally coupled scalars, k-essence and perfect fluids), no local term added to the matter action can produce the
   rival's correction −λ D_g(tr T) as an identity. The obstruction already shows at differential order 7. (Theorem 3.)
5. **An exact all-orders check agrees, and finds one superluminal loophole that Theorem 3 then closes.** The conformal
   test alone (Proposition 4) would allow only trace-free matter, superluminal fluids p = ((4K+1)/3)ρ, or k-essence
   P = X^{2K+2}. Theorem 3 excludes these too.
6. **What remains open for a hidden or matter origin of S_λ:** on-shell-only equivalences (differential multipliers),
   matter whose trace contains curvature (nonminimal coupling), continuum hidden sectors, and approximate or nonlocal laws.

## 1. A microlocal form of the obstruction

Setting as in Projection.pdf p.1: the reduced linearisation is L = A − B G_R B\*, with A = A\*, B a differential operator,
and G_R\* = G_A. So L − L\* = −B E B\* with E = G_R − G_A. Write K_E for the Schwartz kernel of E, and WF for the wavefront set.

**Hypothesis (M) on an open set U.** For each x ∈ U there is a nonempty open cone Γ_x ⊂ T\*_x M \ 0 such that
(x, ξ; x, −ξ) ∉ WF(K_E) for every ξ ∈ Γ_x.

**Theorem 1.** Assume (M). If L − L\* is a differential operator on U, then L = L\* on U. If, in addition, the reduced Euler
density is local of finite order, it is locally variational (homotopy formula, as on Projection.pdf p.2).

*Proof.* P := L − L\* = −B E B\* has kernel K_P = −(B ⊗ B̄)K_E, obtained by applying differential operators in x and in y.
Differential operators do not enlarge wavefront sets, so WF(K_P) ⊂ WF(K_E). Suppose P ≠ 0 at x₀, so P = Σ a_α ∂^α with full
symbol p(x₀, ζ) = Σ a_α(x₀)(iζ)^α a nonzero polynomial. Take χ ∈ C_c^∞ with χ(x₀) ≠ 0 and pair K_P with
χ(x)χ(y)e^{−i(x·ξ + y·η)}. This gives ∫ e^{−ix·ξ} χ(x) P(χ e^{−i(·)·η})(x) dx. Along (ξ, η) = (λζ + μ, −λζ) with μ bounded,
the integrand is e^{−ix·μ} χ(x)² p(x, −λζ) plus terms with fewer powers of λ. For ζ outside the zero set of the top
nonvanishing homogeneous part of p(x₀, ·), which is a proper algebraic set and so misses an open subset of Γ_{x₀}, this grows
like a power of λ instead of decaying rapidly. So (x₀, ζ; x₀, −ζ) ∈ WF(K_P) ⊂ WF(K_E), which contradicts (M). ∎

**Relation to Projection.pdf.** There, CE = 0, and C has invertible principal symbol on a cone Γ_x. Elliptic regularity in the
x variable gives WF(K_E) ⊂ {(x, ξ; y, η) : ξ = 0 or det σ(C)(x, ξ) = 0}. So (M) holds with that Γ_x, and the PDF's
proposition is the special case. Its oscillation proof is a hand version of the argument above.

## 2. Gauge and constrained hidden sectors

**Corollary 2.** (M), and hence the obstruction, hold in each of these cases.

(a) *Normally hyperbolic or symmetric-hyperbolic C.* WF(K_E) contains only null covectors (Duistermaat–Hörmander; Radzikowski
1996). Take Γ_x to be the non-null covectors.

(b) *Differentially generated Green operators.* Suppose E = Q E′ R, with Q and R differential operators and E′ satisfying (M).
Then WF(K_E) ⊂ WF(K_E′). Example: Proca, where G_± = (1 + m⁻² dδ) G̃_± and G̃_± are the Green operators of a normally
hyperbolic operator (Bär, CMP 333 (2015) 1585, Proca example).

(c) *Gauge-invariantly coupled gauge fields.* Let the hidden gauge symmetry be y → y + Rε, with CR = 0. Gauge-invariant
coupling means BR = 0, so that R\*B\* = 0, and the hidden source s = −B\*δx is conserved. Pick a gauge-fixing operator F for which
C′ = C + F\*F and FR are normally hyperbolic: Lorenz gauge for Maxwell, Yang–Mills and p-forms, or harmonic gauge for
linearised gravity about a vacuum background. Then G′_R s solves Cδy = s, because the gauge condition propagates. Any other
retarded solution with the same incoming data differs by Rε, and B kills Rε. So L = A − B G′_R B\* uniquely, and (a)
applies to C′.

**Consequence for MPL25.** By v3 Theorem 5 and the comparison note §3, S_λ has a nonzero skew symbol on an open set of jets.
So S_λ is not the exactly reduced metric equation of any completion whose hidden sector is finitely many fields of the types
in (a)–(c), with differential couplings on the same spacetime. This closes PRIORITY_NOTE §2 item 2 for these cases.
Massive spin-2 (Fierz–Pauli) on Einstein backgrounds is expected to fall under (b), but I have not checked it.
Bimetric theories in which a single diffeomorphism group acts on both metrics need one more step: with g held fixed the
hidden metric has no gauge, so the question becomes whether its linearised operator is of type (b).

**What escapes (M), sharply.**
- *Continua, in 0+1 dimensions only.* In 0+1 dimensions, ∫₀^∞ ω² · sin(ωt)/ω dω ∝ δ′(t), which is local friction (Caldeira–Leggett).
  **Corrected in BRANE_NOTE.md:** in 1+1 or more dimensions, a non-tachyonic continuum or a bulk extra dimension does *not* escape.
- *Non-differential B.* Coupling on a worldline or endpoint, as in Lamb's string and Abraham–Lorentz–Dirac. (Braneworlds of dimension ≥ 2 are excluded after all; see BRANE_NOTE.md.)
- *Nonlocal or approximate reduced laws.* These are excluded by hypothesis, not by the argument.

## 3. Can a matter action produce T − λ D_g(tr T)?

MPL25 v3 Theorem 5(ii) says S_λ[g] = T ⇔ Q[g] = T − λ D_g(tr T). Ask whether Einstein's law plus a modified matter action
S_ψ + λX reproduces this, where X[g, ψ] is any local functional. Explicit coordinate dependence is allowed, and naturality is
not assumed. The off-shell form of the requirement is

  E_g(X)[g, ψ] = −D_g(t_ψ[g, ψ])   for all g and ψ,   with t_ψ := tr_g T_ψ.     (★)

Fix ψ. Then (★) says that the operator G_ψ : g ↦ D_g(t_ψ[g, ψ]) is variational in g.

**Theorem 3.** Suppose t_ψ is an algebraic function of g_ab and of the ψ-jet, with no metric derivatives. Then (★) fails on every
open set of (g, ψ)-jets where t_ψ ≠ 0 and the metric jet is generic.

*Proof.* Write α(k) = ∫ D_g(t_ψ)·k dV = ∫ Φ Θ_g(k) dV, with Φ = W^K J t_ψ. Put ω = du₁∧…∧du₄. As in NN's conservation
argument, Θ_g(k) dV = δ_k(vω) − dσ(k), where σ(k) = Σ_i v P_{u_i}(k) ω̂_i is the 3-form with the i-th slot removed. Variations along
constant directions commute, so

  dα(h, k) = ∫ [δ_hΦ · Θ(k) − δ_kΦ · Θ(h)] dV + ∫ dΦ ∧ [δ_hσ(k) − δ_kσ(h)].

Insert h = e^{iλφ}a and k = e^{−iλφ}b, and set ξ = dφ. Count orders in λ. Θ has order 3. In δ_hΦ the top order is 4, and it comes
only from du₄ inside J, because t_ψ is algebraic and W has order 2. Every term in the second integral has order at most 6.
So the λ⁷ coefficient of dα is

  S₇(ξ)[a, b] = i W^K t_ψ ℓ(ξ) { J (p₄[a] p_v[b] + p_v[a] p₄[b]) − 2 J₄ p₄[a] p₄[b] },

where ℓ(ξ) = (du₁∧du₂∧du₃∧ξ)/dV, p₄ = σ₃(P_{u₄})(ξ), and p_v = σ₃(P_v)(ξ). With u₄ = |du₁|⁴/W and v = |du₂|⁴/W, the symbols are
p₄[a] = (8|du₁|²/W)⟨du₁, ξ⟩ s₁[a] and p_v[a] = (8|du₂|²/W)⟨du₂, ξ⟩ s₂[a], with s_i = σ₂(P_{u_i})(ξ). If s₁ and s₂ are linearly
independent functionals of a, the coefficient of s₁s₂ is nonzero whenever J ℓ(ξ) ⟨du₁, ξ⟩ ⟨du₂, ξ⟩ t_ψ ≠ 0, so S₇ ≢ 0.
Variationality needs dα ≡ 0. ∎

*Genericity check (exact).* `code/m03_symbol_exact.py` builds s₁ and s₂ in exact rational arithmetic at a rational Weyl tensor
(W = −208/3) and a rational covector, using the Minkowski metric at the point. All 45 of the 2×2 minors of the pair are nonzero, so s₁ and s₂
are independent, and both vanish exactly on the conformal direction a = g. The other factors (J, ℓ(ξ), ⟨du_i, ξ⟩, |du_i|²) depend on
higher jets. Each is a nonzero polynomial on the irreducible space of jets (J by the v3 appendix witness), so all of them hold together on an
open dense set. `code/m02_symbol.py` is the earlier floating-point version.

Theorem 3 covers every minimally coupled scalar P(X, ψ), perfect fluids in comoving-coordinate form, and dust. Maxwell fields and
radiation are trivial because t_ψ = 0 there, and then H = 0.

**Proposition 4 (exact conformal test, all orders).** Fix ψ. Using W → e^{−4φ}W, J → e^{−4φ}J and
Θ_{e^{2φ}g}(h) = e^{−4φ}Θ_g(e^{−2φ}h), one finds D_{e^{2φ}g}(w)^{ab} = e^{−6φ} D_g(e^{−4(K+1)φ} w)^{ab}. If G_ψ is variational and
trace-free, v3 Lemma 1(b) (which needs no naturality) gives G_ψ[e^{2φ}g] = e^{−6φ}G_ψ[g]. So D_g(m φ) = 0 for every φ, where
m = δ_{2g} t_ψ − 4(K+1) t_ψ. Since D_g ≠ 0 at generic jets, m ≡ 0, which says t_ψ has conformal weight −4(K+1).
Solving this (`code/m01_weights.py`, sympy):
- canonical scalar: m = 2[(2K+3)X + 8(K+1)V] ≠ 0, so excluded;
- P(X): t ∝ X^{2K+2} forces P = aX² + bX^{2K+2}. The X² part is trace-free, and for K ≥ 1 the second part gives c_s² = 1/(4K+3);
- comoving fluid: ρ = a n^{4/3} + b n^{4(K+1)/3}, which is radiation plus p = ((4K+1)/3)ρ, superluminal for K ≥ 1.

So the exact conformal test leaves only trace-free matter, a superluminal fluid, and one k-essence family. Theorem 3 excludes the
last two at order 7. A caveat: off-shell statements depend on which matter fields are held fixed. A P(X) scalar and the same
fluid in comoving form give different weight classes. Theorem 3 holds in both.

## 4. Where this leaves the origin of S_λ

| route | status |
|---|---|
| finitely many hidden fields (scalar, Proca, gauge, linearised gravity), differential same-base coupling | **excluded** (Thm 1, Cor 2) |
| minimally coupled matter with a modified action, off-shell (★) | **excluded** (Thm 3) |
| X equal to the target only modulo matter equations (on-shell, multiplier) | open; v3 Thm 5(i) shows a multiplier exists |
| nonminimal coupling, where t_ψ contains curvature | open; the order count changes |
| continuum hidden sector or extra dimension | excluded for exact laws in ≥ 1+1 dimensions (BRANE_NOTE.md) |
| leading local term of a nonlocal effective law | not addressed by any exact result |

The extra-dimensional model is now treated in BRANE_NOTE.md. The original next problem was an extra-dimensional model, a bulk field with brane-localised coupling. Its brane-reduced linear
response should be computed and checked for whether it can contain D_g(t) at leading order in a derivative expansion.

## References added beyond PRIORITY_NOTE
Bär, Green-hyperbolic operators on globally hyperbolic spacetimes, Commun. Math. Phys. 333 (2015) 1585. Radzikowski, Commun. Math.
Phys. 179 (1996) 529. Duistermaat–Hörmander, Acta Math. 128 (1972) 183. Hörmander, ALPDO I, Thm 8.3.1 (elliptic regularity for WF).
