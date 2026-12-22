# Massless hidden fields at low frequency on a curved background

22 December 2026. Working note, Claude lineage. **Status: PROOF-DRAFT** (Theorem 10), with a sketch (Proposition 11).
This closes most of the case left open in `APPROX_NOTE.md` §4. The paper draft `../manuscript/MPL25_hidden_origins.tex`
states all of this formally.

## KISS summary

1. **An approximation needs a small parameter.** A massless hidden field on a background of curvature scale ℓ has no scale of its
   own. So "approximately local" has to mean an expansion in one of: perturbation amplitude ε, the wavelength ratio L/ℓ, or a mass.
   With no small parameter, the only meaningful statement is exact equality, which is already excluded.
2. **Amplitude expansion around any background, massless or not: closed** (Theorem 10). At every order in ε, the skew part of
   the reduced law contains at least one causal propagator E. That factor forces every singularity onto null covectors, so each
   order obeys hypothesis (M) and must vanish if it is local.
3. **L ≫ ℓ, for periodic backgrounds: closed** (Proposition 11, sketch). Bloch-wave homogenisation puts the low-frequency skew
   spectrum on the acoustic dispersion surface, which leaves an open cone of wave vectors where it vanishes. Gapped optical bands
   contribute nothing at p → 0.
4. **L ≪ ℓ: closed** already (APPROX Proposition 9).
5. **What remains:** long-wavelength limits of non-periodic, non-ergodic backgrounds, where no homogenised limit exists. There is
   no approximation to speak of there.

## Theorem 10 (amplitude expansion)

Let g_ε = g₀ + εh, with C_ε, B_ε and A_ε depending smoothly on ε, and C_ε normally hyperbolic. Write K_ε = −B_ε E_ε B_ε\* and
K^{(k)} = ∂_ε^k K_ε at ε = 0. If K^{(k)} is a differential operator, then K^{(k)} = 0.

*Proof.* δG_R = −G_R δC G_R, and likewise for G_A. So ∂^k E is a sum of terms X₁V₁X₂V₂…X_m with V_j differential. In the difference
of the all-retarded and all-advanced products, telescoping writes each term as (advanced factors)·E·(retarded factors). The canonical
relation of G_R or G_A is the diagonal together with forward or backward null bicharacteristic pairs. The relation of E consists of
null bicharacteristic pairs only. Composing a null pair with the diagonal or with a null bicharacteristic pair gives a null pair. So
WF(K^{(k)}) at diagonal points contains only null covectors, and hypothesis (M) holds with Γ_x the non-null covectors. EXTENSIONS
Theorem 1 applies. ∎

**Consequence.** If S_λ agreed with a reduced hidden law up to O(ε^{n+1}) around a background g₀, then the skew part of S_λ's
linearisation would vanish to order n around g₀. Around a generic background that fails at n = 0, because S₇ ≠ 0. Around a background
with r-dimensional symmetry orbits, both sides are reciprocal up to order 2r − 1 (NN), so agreement up to that order is allowed and
carries no information.

## Proposition 11 (periodic backgrounds, L ≫ ℓ; sketch)

Let the background be periodic with cell size ℓ, and test with perturbations of wavelength L ≫ ℓ. Bloch decomposition writes E as a
sum over bands. Optical bands have |ω| ≥ ω₀ > 0, so their spectral support stays away from p = 0, and they contribute nothing to the
Taylor expansion of the skew symbol at p = 0. The acoustic band has ω² = q_hom(k) + O(|k|⁴) (Conca–Vanninathan 1997), so its spectral
support near p = 0 lies on a hypersurface. That leaves an open cone where the support is empty, and APPROX Proposition 8's polynomial
argument kills every local term. Missing for a proof: uniform control of the band sum for a Lorentzian, rather than Riemannian,
periodic structure.
