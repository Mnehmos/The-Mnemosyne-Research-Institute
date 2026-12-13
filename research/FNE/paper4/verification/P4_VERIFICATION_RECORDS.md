# Paper IV verification records (internal; not for the manuscript)

**Date:** 13 Dec 2026. **Scope:** Paper IV, which covers sampling regularity and quantum fluctuations.

**Status labels:** these follow the archive taxonomy in verification/CLAIM_LEDGER.md. PROVEN-INTERNAL means a complete
argument written here; it is not externally refereed. Agreement between AI lineages never promotes a claim.

## 0. Access register and audit limits

| Source | Status |
|---|---|
| FNE-012, FNE-013, FNE-014, FNE-T03, FNE-U05 | **NOT AVAILABLE.** Not in the repository, project files or Gmail. Requested from the principal on 13 Dec. |
| FNE-T01, FNE-T02 | Only the summaries in archive VR-21 survive (read earlier as PDFs, not re-derived). |
| Principal's "Papers II–IV synthesis" (13 Dec, relayed) | READ, partly truncated. It quotes an energy-moment report with ρ(P) = (π/30)(k·P)⁴, and the J_s(f) notation. |
| Literature | Fewster–Mistry, Dawson–Fewster, Fewster–Ford–Roman and Fewster–Hollands are ABSTRACT level (search results only). The Osborn–Petkou value of C_T is RECALLED. |

**Consequence.** Everything below is an independent derivation from first principles. The audit of FNE-012–014, T03 and
U05 *as documents* is not done. When the PDFs arrive, each of their claims gets a row in §3 comparing it against these
results.

## Update 13 Dec (v1 audit)

See P4_AUDIT_v1.md. The principal's Paper IV v1 W-criterion resolves P4-O1 (γ = 2 / Yukawa: bounded), P4-O2 (sharp-edged windows: bounded) and P4-O3 (H^{1/2} suffices), and removes the m > 0 restriction of P4-L4. My P4-T7 envelope criterion is superseded. The v1 conventions (4T_vv, k = 2ℓ, d⁴P) give a ρ identical to mine.

## 1. Results and status

| id | Statement (manuscript numbering) | Status | Evidence |
|---|---|---|---|
| P4-T1 | Pair spectral density ρ_m = (ℓ·P)⁴ (β³/3 − β⁵/5)/(16π); measure d⁴P/(2π)⁴; ℓ = ½(1,0,0,1) | PROVEN-INTERNAL + NUMERICAL | p01: lab-frame integral with explicit spinors, 7 momenta, relative error ≤ 2.3e-14; spin sum 6e-15 |
| P4-T1(ii) | No O(m²) term; ρ_m/ρ₀ = 1 − 30m⁴/s² + … | PROVEN-INTERNAL | sympy series (p01) |
| P4-T1(iv) | Massless C_T = 2/π⁴ | PROVEN-INTERNAL; literature value RECALLED | hand computation in §2 below |
| P4-T2 | Product sampling, g ∈ L²: Var₀ < ∞ ⟺ f_t ∈ H²; J₁ < ∞ ⟺ f_t ∈ H^{3/2} | PROVEN-INTERNAL | two-sided bounds written out |
| P4-C2.1 | d_u unsampled directions shift both thresholds by d_u/2 | PROVEN-INTERNAL (same proof) | — |
| P4-C2.2 | Moving detector f_t(t) g(x − vt): thresholds unchanged | PROVEN-INTERNAL | — |
| P4-L3 | \|⟨Φ+Φ†⟩\| ≤ 2√(J₁⟨H⟩); the constant 2 is optimal | PROVEN-INTERNAL + NUMERICAL | p02: worst observed ratio 0.24 of the bound; optimizer reaches 0.991–0.99999 |
| P4-L4 | \|t_±\| ≤ S_f h (Schur), m > 0 | PROVEN-INTERNAL | — |
| P4-T5 | Fixed-energy two-sided bounds; 𝔣(E) = −2√(J₁E) + O(E); J₁ = ∞ ⇒ −∞; one-particle failure ⇒ −∞ | PROVEN-INTERNAL (m > 0, S_f < ∞) | — |
| P4-C6 | Temporal: fixed-energy bounded ⟺ H^{3/2}; Var₀ < ∞ ⟺ H² (regular g, m > 0); Gamma window 2 < α ≤ 5/2 | PROVEN-INTERNAL | — |
| P4-T7 | Dyadic-envelope sufficiency ∫ s ĝ*(s) ds < ∞ | PROVEN-INTERNAL (small-\|k\| region written briefly) | — |
| P4-T8 | Power law, 0 < γ < 2 ⇒ fixed-energy unbounded; H^{1/2} sharp from below | PROVEN-INTERNAL (scaling limit by dominated convergence, plus a 2×2 Gram argument) | p04 (limit operator, γ = 0.5: λ_min = −2.806e-3, L-converged); p05 (Monte Carlo trial, γ ≤ 1 negative at δ ≤ 0.2) |
| P4-O1 | Endpoint γ = 2 (Yukawa), log-modified profiles | OPEN | p03 numerics inconclusive (below) |
| P4-O2 | Sharp-edged ball/box detectors | OPEN; NUMERICAL hint of boundedness | p03 ball: shell ratio −2.0e-4 → −1.0e-7 over Λ = 4 → 128 |
| P4-O3 | Whether g ∈ H^{1/2+ε} suffices without an envelope | OPEN | — |
| P4-P9a | Excited-state variance upper bound | PROVEN-INTERNAL | — |
| P4-P9b | Finite-energy one-particle states with Var = ∞ under Gaussian sampling | PROOF-DRAFT (sketch) | — |
| P4-P9c | Vacuum-coherence signal-to-noise ≤ √(2E/m)(1 + o(1)) | PROVEN-INTERNAL, assuming ‖Tχ‖ < ∞ | uses J₁ ≤ J₀/(2m) |

## 2. Notes and checks

### Normalization error caught in my own derivation (kept on record)

- My first hand evaluation gave ρ = (ℓ·P)⁴ h/(64π³).
- The independent lab-frame code returned exactly 4π² times that, at every momentum and mass.
- Cause: I used the two-body phase space with (2π) factors (β/8π) inside an integral that had none. The correct value is
  ∫ d³p/(2E) d³q/(2E) δ⁴ = πβ/2.
- Fixed. The corrected formula then passes the C_T check.

### C_T check

1. W₀(x) = ∫ d⁴P/(2π)⁴ θθ e^{−iPx} = 1/(2π³(x²)²). This used ∫₀^∞ y² K₁(y) dy = 2.
2. (ℓ·∂)⁴ (x²)^{−2} = 1920 (ℓ·x)⁴/(x²)⁶.
3. Therefore ⟨T T⟩ = (1/(120π)) · 1920/(2π³) = 8/π⁴.
4. I_{ℓℓ,ℓℓ} = 4(ℓ·x)⁴/x⁴ gives 4C_T = 8/π⁴, so C_T = 2/π⁴. This matches d·2^{d/2}/(2S_d²) at d = 4.

### Consistency with the campaign-2 f1 asymptote

The archive's corrected asymptote is dN2/dω → (2π)⁻⁶ π^{5/2} ω⁴ (1 + ω²)^{−α}/480. My ρ₀ with a Gaussian spatial
factor e^{−K²} gives the same value: (2π)⁻⁴ π^{1/2}/1920 = (2π)⁻⁶ π^{5/2}/480. ✓

### Reconciliation item: "ρ(P) = (π/30)(k·P)⁴" (energy-moment report, quoted in the principal's synthesis)

**RESOLVED 13 Dec (Paper III thread confirmed its measure):** J_s there uses (2π)⁻⁶ (π/30) a_P⁴ d⁴P with a_P = ℓ·P, and (2π)⁻⁶·π/30 = (2π)⁻⁴/(120π). It is identical to ρ₀ here; there is no slip. Paper III's C1 at s = 1 coincides with Lemma 3 (P4-L3). Paper III items to import: an energy-normalised particle lemma ±Q ≤ C_f E, uniform in the temporal width (route for m = 0 in P4-L4); the IR/UV split (J_s diverges in the infrared for s ≥ 8 when m = 0); the critical s = 5 law. See THEOREMS_ENERGY.md R1 on branch claude/fne-paper3. Original note:


- Note that π/30 = 4π² · 1/(120π).
- It agrees with my ρ₀ if that report writes Var₀ = ∫ d⁴P (2π)⁻⁶ |f̂|² ρ with k ≡ ℓ, or uses an equivalent (2π)
  convention.
- If instead it uses d⁴P/(2π)⁴ with k = ℓ, it carries exactly the 4π² phase-space slip described above.
- If k = (1,0,0,1) = 2ℓ, the coefficient would be a further factor 16 off.
- **Action:** check the report's measure and null-vector convention before the two papers share a formula. The
  dimensionless content, (k·P)⁴ times h(β), is not affected.

### The principal's particle-sector route (synthesis §3)

- It is the same structure as P4-L4.
- Its low/high splitting plus the integrability of ∫_{|p|≤1} d³p/|p| is the natural way to remove the m > 0
  restriction of P4-L4.
- Not yet written or verified here. It is the next item for the massless extension of Theorems 5–8.

### Shell numerics (p03): why they are not used as evidence

- The azimuth-0 shell infimum ratio drifts like ~Λ^{0.17} for every power law, including γ = 2.5 and 3. For those,
  Theorem 7 proves boundedness, so the drift is a truncation or edge artefact.
- The true γ < 2 effect has a tiny coefficient: λ_min(J_γ) ranges from −10⁻³ down to much smaller values, and the trial
  needs small δ. At Λ ≤ 128 the effect is below the artefact.
- Conclusion: the p03 numerics neither confirm nor refute P4-T8. P4-T8 rests on the proof.
- The ball result is different in kind. It *decreases* by three orders of magnitude, so it is recorded as a hint only.

### p04 caveat

- Legendre truncation of R_γ is not positivity preserving.
- For γ ≥ 1, λ_min drifts with L (for γ = 1 it is roughly ∝ 1/L), so only the γ = 0.5 value is converged.
- The Monte Carlo trial (p05) gives deterministic-sign evidence at γ ≤ 1. At γ = 1.5 and 1.9 the trial is still
  positive for δ ≥ 0.05, as the proof allows: the sign change needs δ^{2−γ} < c₂²/(C₁D_F).

## 3. Mapping to the archive claims named in the brief

| Archive claim | Finding |
|---|---|
| Spatial H^{1/2} endpoint (FNE-T02) | **Sharp from below: independently re-derived** (P4-T8, with a different construction). The claim that it is a "universal endpoint" (sufficiency) is **not established**. Sufficiency is proven only under the envelope condition (P4-T7); γ = 2 and sharp edges are open. Recommend narrowing the wording. |
| Dyadic Fourier-envelope criterion (FNE-013?) | Independently obtained as a **sufficient** condition (P4-T7). Necessity is false in general; spikes are harmless. Source text not seen. |
| Temporal H^{3/2} fixed-energy and H² vacuum-variance thresholds | **Independently derived** (P4-C6), under m > 0 and a regular spatial profile. Consistent with CII-04's window 2 < α ≤ 5/2 and with archive Theorem 5 (unrestricted Ḣ^{3/2} necessity, a different mechanism). |
| Invariant pair spectral density | **Derived and normalized**: mass function h(β), m⁴ leading correction, C_T check. See the reconciliation item. |
| Nonseparable sampling | General criterion (S_f, J₁); moving detectors done. Arbitrary compact support: only via S_f and J₁. |
| Nonsmooth boundaries | Open (P4-O2). |
| State-dependent fluctuations | P4-P9. Vacuum variance is distinct from excited-state variance (P9b). |
| "Do not extrapolate restricted noise results" | Respected. P9c is stated for the vacuum-coherence mechanism only. |

## 4. Reproduction

Run from `verification/code`:

```
python3 -I p01_pair_spectral_density.py ../results/p01.json            # ~30 s
python3 -I p02_pair_term_bound.py ../results/p02.json                  # ~10 s
python3 -I p03_spatial_shell.py ../results/p03_shell.json 4,8,16,32,64,128   # ~15 min, 4 cores
python3 -I p04_limit_operator.py ../results/p04.json                   # ~5 min
python3 -I p05_trial_mc.py > ../results/p05_trial_mc.txt               # ~1 min
```

Versions: Python 3, numpy 2.5.3, scipy 1.18.1, sympy 1.14.0, mpmath 1.3.0.
