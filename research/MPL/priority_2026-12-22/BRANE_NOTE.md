# Can an extra dimension produce MPL25's rival? No, for exact laws

22 December 2026. Working note, Claude lineage. **Status: PROOF-DRAFT.** Not independently reviewed.
Continues `EXTENSIONS_NOTE.md` (Theorem 1 and hypothesis (M)) and corrects its list of escapes.

## KISS summary

1. **A bulk field seen from a brane cannot give an exact local loss of reciprocity**, as long as the brane has at least one
   space dimension. The reason is geometric. A light ray in the bulk, seen on the brane, always looks timelike or null, never
   spacelike. So the brane-reduced propagator is smooth in spacelike directions. A nonzero local skew term would need
   singularities there. (Theorem 5.)
2. **The same holds for any non-tachyonic continuum of masses in flat space** (Proposition 6). An extra dimension is one such continuum.
3. **The only exact escape left is a 0+1-dimensional coupling.** Lamb's string endpoint and radiation reaction on a worldline
   escape because a worldline has no spacelike directions. A spacetime-filling gravitational law does not get that loophole.
4. **Consequence for MPL25.** Every exact hidden-field route considered so far is closed: finitely many fields, gauge fields,
   extra dimensions, and non-tachyonic continua. A hidden origin for S_λ has to be approximate, nonlocal, tachyonic, or an
   on-shell (multiplier) equivalence.
5. **The order-7 step in EXTENSIONS_NOTE Theorem 3 is now certified exactly** (`code/m03_symbol_exact.py`, rational arithmetic,
   all 45 minors nonzero).

## 1. Brane-localised coupling to a bulk field

Let N be a bulk spacetime of dimension n+1 with metric G, and let Σ ⊂ N be a timelike embedded submanifold of dimension d ≥ 2,
of any codimension, carrying the visible field x. Let the hidden field y live on N and obey a normally hyperbolic linear operator C,
with Green operators G_R and G_A. The coupling is B = ι\*∘D, where D is a differential operator on N and ι\* is restriction to Σ. So
the hidden source is B\*δx = Dᵗ(δx · δ_Σ), the visible field acting as a layer on the brane. As before,
L − L\* = −B E B\* with E = G_R − G_A. The kernel of B E B\* is the restriction to Σ×Σ of (D ⊗ D)K_E.

**Theorem 5.** In this setting, if L − L\* is a differential operator on an open subset of Σ, then L = L\* there.

*Proof.* (i) *The restriction exists.* WF(K_E) contains only pairs (x, ξ; y, η) with ξ and η null and nonzero (Radzikowski 1996;
Duistermaat–Hörmander). The conormal bundle of Σ×Σ consists of pairs of covectors that annihilate TΣ. Since Σ is timelike, its
conormal covectors are spacelike, so none of them is null. So WF(K_E) does not meet N\*(Σ×Σ). Hörmander's restriction theorem
(ALPDO I, Thm 8.2.4) then shows the restriction exists and that
WF(K_E|_{Σ×Σ}) ⊂ {(x, ξ|_{TΣ}; y, η|_{TΣ}) : (x, ξ; y, η) ∈ WF(K_E)}. Differential operators do not enlarge this set.

(ii) *The tangential part of a null covector is causal.* At x ∈ Σ, split T\*_xN = T\*_xΣ ⊕ N\*_xΣ orthogonally. The normal space is
spacelike because Σ is timelike. For null ξ, write ξ = ξ_∥ + ξ_⊥. Then 0 = G(ξ, ξ) = g(ξ_∥, ξ_∥) + |ξ_⊥|², so
g(ξ_∥, ξ_∥) = −|ξ_⊥|² ≤ 0. If ξ_∥ = 0, then ξ = ξ_⊥ is spacelike and nonzero, which is impossible. So ξ_∥ is a nonzero causal covector of Σ.

(iii) So at diagonal points, WF(K_{BEB\*}) contains only causal brane covectors. Because d ≥ 2, the spacelike covectors of Σ form a
nonempty open cone Γ_x, and hypothesis (M) holds with it. EXTENSIONS_NOTE Theorem 1 finishes the proof. ∎

**Remarks.**
- *Gauge bulk fields*, such as bulk gravitons in Randall–Sundrum or DGP set-ups, reduce to the normally hyperbolic case as in
  EXTENSIONS_NOTE Corollary 2(c), provided the brane coupling is gauge-invariant. Step (ii) is unchanged.
- *A brane that is a boundary of the bulk* (end-of-world brane, Israel junction) instead of a layer. The reduced response is a
  Dirichlet-to-Neumann-type operator. For spacelike tangential ξ the bulk modes are evanescent, and the retarded and advanced
  problems pick the same decaying solution. So G_R − G_A is microlocally smoothing there, and the same conclusion should hold.
  This is argued, not proved: glancing rays need care.
- *Why d = 1 escapes.* A worldline has no spacelike covectors, so Γ_x is empty. This is exactly Lamb's string, Abraham–Lorentz–Dirac
  and Burke–Thorne radiation reaction, all local and non-reciprocal on a worldline.
- *Flat check.* For a massless scalar in 4+1 Minkowski space and a flat brane at y = 0,
  Ê_brane(p) = ∫ (dk/2π) · 2π sign(p⁰) δ(p² + k²) = sign(p⁰) θ(−p²)/√(−p²) (signature −+++).
  This vanishes identically for spacelike p and is singular only at the light cone, as Theorem 5 requires.

## 2. Non-tachyonic continua in flat space

**Proposition 6.** On Minkowski space of dimension d ≥ 2, let the hidden causal propagator have a Källén–Lehmann form
E = ∫ ρ(s) E_s ds, where E_s is the Klein–Gordon causal propagator of mass² s, ρ is a positive tempered measure (or one of
polynomial growth) supported in s ≥ 0, and B is a translation-invariant differential operator. Then L − L\* is either zero or not a
differential operator.

*Proof.* Ê_s(p) = 2π i sign(p⁰) δ(p² + s). With s ≥ 0, every Ê_s is supported in the closed causal cone, and so is Ê. The kernel of
B E B\* is a convolution kernel k(x − y), with k̂(p) = −b(p) Ê(p) b(−p)‾, which vanishes on the open cone of spacelike p. A distribution
whose Fourier transform vanishes on an open cone Γ has no wavefront set over Γ, so (M) holds with Γ_x the spacelike cone. ∎

So a continuum escapes only through tachyonic weight (s < 0), which carries instability, or in d = 1. This corrects
EXTENSIONS_NOTE §2, which had listed continua as escaping in general.

## 3. Leading order in a derivative expansion (remark, flat background)

An exact law is too strong a demand. Physically, S_λ would be the leading local term of a nonlocal law. In flat space with a gapped
spectrum (s ≥ m₀² > 0), the retarded self-energy is analytic and real near p = 0, so every term of its Taylor expansion is
self-adjoint. A gapless spectrum makes the dissipative part non-analytic at p = 0. An example is the √(−p²) of DGP, which has no
polynomial expansion. So around flat space no order of the derivative expansion produces a local skew term. This is consistent with
NN's result that the correction starts only at eighth order around Minkowski.

The open case is a derivative expansion around a generic curved background. There, background gradients supply a preferred
direction, as ℓ(ξ) does in MPL25's skew symbol. That is the one place an approximate hidden origin could still sit.

## 4. Updated map of routes to S_λ

| route | status |
|---|---|
| finitely many hidden fields, including gauge and Proca | excluded (EXTENSIONS Thm 1, Cor 2) |
| bulk field in an extra dimension, brane dimension ≥ 2 | **excluded** (Thm 5) |
| non-tachyonic continuum, flat space | **excluded** (Prop 6) |
| minimally coupled matter with a modified action, off-shell | excluded (EXTENSIONS Thm 3, now exact) |
| worldline or endpoint coupling | escapes, but irrelevant for a spacetime-filling law |
| tachyonic continuum | escapes, at the cost of instability |
| on-shell multiplier equivalence; nonminimal coupling | open |
| leading term of a nonlocal law around curved backgrounds | open, and now the main candidate |

## References
Radzikowski, Commun. Math. Phys. 179 (1996) 529. Duistermaat–Hörmander, Acta Math. 128 (1972) 183. Hörmander, ALPDO I,
§8.1 (WF and Fourier support) and Thm 8.2.4 (restriction). Dvali–Gabadadze–Porrati, Phys. Lett. B 485 (2000) 208. Randall–Sundrum,
Phys. Rev. Lett. 83 (1999) 3370, 4690. Caldeira–Leggett, Ann. Phys. 149 (1983) 374.
