# Can MPL25's rival be an approximate local term of a nonlocal law?

22 December 2026. Working note, Claude lineage. **Status: PROOF-DRAFT**, with one numerical illustration. Not independently reviewed.
Continues `EXTENSIONS_NOTE.md` and `BRANE_NOTE.md`. Notation as there: the reduced linearised law is L = A − B G_R B\*, its
non-reciprocal part is L − L\* = −B E B\* with E = G_R − G_A, and S₇ is the order-7 skew symbol of EXTENSIONS Theorem 3.

## KISS summary

1. **Heavy hidden fields cannot do it at any order, on any curved background.** If the hidden sector has a mass gap M, then
   retarded and advanced responses to slowly varying fields agree to all orders in 1/M. Every term of the effective local law
   is therefore self-adjoint, and so variational order by order. The rival's correction, which would sit at order M^{−k}, needs
   a skew term at that order. (Theorem 7.) A toy simulation shows the skew part falling like e^{−M²/4} while the response itself
   falls only like 1/M².
2. **No non-tachyonic hidden sector can do it at low frequency in flat space**, gapped or gapless. Its skew response is supported
   on timelike and null wave vectors. A local approximation is a polynomial, and a polynomial that vanishes on the spacelike cone
   vanishes everywhere. (Proposition 8.)
3. **At high frequency the mismatch is direct.** Any hidden sector covered by the earlier theorems has zero skew response, to all
   orders, for perturbations with spacelike phase. The rival's skew symbol S₇ is nonzero on spacelike covectors. (Proposition 9.)
   As a by-product, S₇ gives a second proof that v3's H is nowhere locally variational where t ≠ 0, independent of the conformal
   argument in v3.
4. **What is left.** Gapless hidden fields on curved backgrounds at low frequency, where curvature-induced tails make the response
   genuinely nonlocal. Every other approximate route is closed. That case is not tractable by the methods here, and it is now the
   single open door for a hidden-field origin of S_λ, along with the on-shell multiplier and nonminimal-coupling routes.

## 1. Heavy hidden sectors on arbitrary backgrounds

Let the hidden operator be C_M = P − M², where P is a normally hyperbolic (or symmetric hyperbolic) operator independent of M on a
globally hyperbolic region. Take A and B independent of M, or polynomially bounded in M.

**Theorem 7.** For every smooth compactly supported visible perturbation f and every compact set K, B E_M B\* f = O(M^{−N}) on K, for
every N. Hence the reduced law has an asymptotic expansion L ~ A + Σ_{n≥0} M^{−2(n+1)} B Pⁿ B\*, whose terms are formally self-adjoint
local operators. Its skew part vanishes to all orders in 1/M.

*Proof.* Put g = B\*f and S_N g = −Σ_{n<N} M^{−2(n+1)} Pⁿ g, which is compactly supported. Then C_M S_N g = g − M^{−2N} P^N g, which
telescopes. So G_R g = S_N g + M^{−2N} G_R(P^N g), and likewise for G_A. Subtracting, E_M g = M^{−2N}(G_R − G_A)(P^N g). The energy
estimate for P − M² on a compact time slab has a constant independent of M, because the M² term enters the energy with a positive sign.
Commuting derivatives through gives the same uniformity in every Sobolev norm. So (G_R − G_A)(P^N g) is bounded uniformly in M on K, and
E_M g = O(M^{−2N}). Apply B, which is polynomially bounded in M. ∎

*Numerical illustration* (`code/m04_heavy_toy.py`, about 1 s). The model is 1+1 dimensional, with variable wave speed
c(x) = 1 + 0.3 tanh x, a potential, and a time-asymmetric smooth source. The ratio |E f| / |G_R f| on the source region is:

| M | 1 | 2 | 4 | 6 | 8 | 12 |
|---|---|---|---|---|---|---|
| ratio | 3.5e−1 | 2.7e−1 | 5.4e−2 | 9.4e−4 | 1.5e−6 | 2.6e−13 |

This is faster than any power of M, as the theorem predicts.

**Consequence for MPL25.** By EXTENSIONS Theorem 3 with t the metric trace, the linearisation of λH has skew symbol λS₇ ≠ 0 at generic
jets. If λ = c M^{−k}, the reduced law of a heavy sector would need a skew term at order M^{−k}, and it has none. So the rival is not a term
in the heavy-field (large-mass) expansion of any completion covered by EXTENSIONS Corollary 2, on any background, at any order.

## 2. Low frequency, flat space, any non-tachyonic sector

**Proposition 8.** Let E have the Källén–Lehmann form of BRANE Proposition 6, with spectral weight on s ≥ 0, gapped or gapless,
continuum or brane-induced. Let k̂(p) be the Fourier symbol of −B E B\*. Suppose a polynomial Π satisfies k̂(p) − Π(p) = o(|p|^N) as
p → 0 along every direction, in the sense of distributions homogeneous of degree > N after scaling. Then every homogeneous part of
Π of degree ≤ N is zero.

*Proof.* k̂ vanishes on the open spacelike cone. There, each homogeneous part of Π of degree ≤ N must vanish, by induction on degree
under the scaling p → εp. A homogeneous polynomial that vanishes on an open cone is identically zero. ∎

So in flat space, no local skew term appears at any order of the low-frequency expansion, whatever the hidden spectrum. This is
consistent with NN's result that the correction starts at eighth order around Minkowski.

## 3. High frequency, curved backgrounds

**Proposition 9.** Let the hidden sector satisfy hypothesis (M) with Γ_x the spacelike cone. That includes finitely many scalar, Proca,
gauge or linearised-gravity fields (EXTENSIONS Cor 2), bulk fields seen on a brane of dimension ≥ 2 (BRANE Thm 5), and flat
non-tachyonic continua (BRANE Prop 6). Then for h = e^{iλφ}a and k = e^{−iλφ}b with dφ spacelike on the support,
⟨h, (L − L\*)k⟩ = O(λ^{−∞}). For the rival, ⟨h, (L_λ − L_λ\*)k⟩ = λ⁷ ∫ λ_c S₇(dφ)[a, b] dV + O(λ⁶), which is nonzero for suitable a, b, φ
wherever t ≠ 0 at a generic jet. Here λ_c is MPL25's coupling.

*Proof.* The first claim holds because the kernel of B E B\* has no wavefront set over spacelike diagonal covectors. The second follows
from the S₇ computation in EXTENSIONS Theorem 3, with t = (4Λ − R)/κ in place of t_ψ. The variation of t has order 2 and contributes only
at order ≤ 5, so the order-7 term is unchanged. S₇ is a nonzero polynomial in ξ (exact certificate in `code/m03_symbol_exact.py`), so it is
nonzero on an open set of spacelike ξ. ∎

*By-product.* S₇ ≠ 0 wherever t ≠ 0 at generic jets gives an independent, purely symbolic proof of v3's local nonvariationality, and
shows that H's linearisation has exact skew order 7.

## 4. Status of the origin question

| route to S_λ | status |
|---|---|
| exact: finitely many fields, gauge, brane (dimension ≥ 2), non-tachyonic continuum | excluded (EXTENSIONS, BRANE) |
| approximate: heavy hidden sector, any curved background, any order in 1/M | **excluded** (Thm 7) |
| approximate: any non-tachyonic sector, flat space, low frequency | **excluded** (Prop 8) |
| approximate: high-frequency regime, any sector satisfying (M) | **excluded** (Prop 9) |
| approximate: gapless sector on curved background, low frequency (tails) | **open**, the only hidden-field route left |
| on-shell multiplier equivalence; nonminimal matter coupling; tachyonic sector | open, or unstable |

The remaining case would need a curved-background low-frequency expansion of a massless field's causal propagator, including its tail.
That expansion is known to be nonlocal in general (for example, the tail terms of self-force theory), which suggests it closes too.
I have not proved that.
