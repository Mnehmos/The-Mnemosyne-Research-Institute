# C17 — Audit of DNUM Principal Research Checkpoint 02 (2026-12-06)

Input: `PRINCIPAL/DNUM-Principal-Research-Checkpoint-02.md`. Experiment: E82 (`DATA/E82_principal_PR02_verification.json`).
Configurations: 5 E74 radial-tension, 4 collisionless (p_r = 0), 4 positive-pressure, 3 stiff (p_r = ρ, x = ½), 1 layered with a vacuum gap, 300 random DEC profiles with tension, 12 adversarial optimisations, nested DEC thin shells (n = 1–8). R_c = 1, geometrized units.

## C17-1 Verdicts on PR02

| PR02 statement | Verdict | Evidence |
|---|---|---|
| PR02.1 d ln[N/√(1−x)]/dr = 4πr(ρ+p_r)/(1−x) | **Confirmed (exact)** | sympy Einstein tensor: residual 0. It is the identity E74 already used (ln D = ∫(u+P)/(2(1−x)) ds); numerical agreement ≤ 5×10⁻¹² on all 317 configurations including vacuum intervals |
| ln D = ∫ 4πr(ρ+p_r)/(1−x) dr (flat cavity, asymptotically flat, horizonless) | **Confirmed** | Boundary terms: x = 0 in the cavity and at infinity; vacuum intervals contribute 0 (N/√(1−x) is constant in vacuum) |
| Thin shells | **Confirmed with distributional term** | N continuous, √(1−x) jumps: Δln D = ½ln[(1−x_in)/(1−x_out)]; thin-layer limit converges (1.1521 vs 1.1513 at ε = 10⁻³). DEC caps one shell at 2M/R = 24/25 (D = 5; prior art, Andréasson 2006). Widely separated DEC shells multiply: D = 5ⁿ, so DEC matter with p_r = 0 has unbounded D, paid by geometrically growing ADM mass (consistent with CL-115) |
| PR02.2 ln D = ∫(1+w)/(r√(1−x)) dM_p | **Confirmed (exact)** | algebra from PR02.1 |
| M_p ≥ (c²R_c/2G)√(1−C_max) ln D | **Confirmed; not sharp** | 0 violations; minimum margin ×3.35. Equality needs p_r = ρ, all matter at R_c and x = C_max at once. These are incompatible: p_r = ρ in steady state needs x ≤ ½, and x → 0 at the cavity edge. The bound → 0 as C_max → 1; E74 has C_max → 1 and margin ×900–1700 |
| Widget 4.903×10²⁶ kg (0.258 M_J) | **Confirmed** | arithmetic |
| PR02.3 W = ∫dm/(1−x) ≥ (c²R_c/2G) ln D | **Confirmed; weak** | 0 violations; minimum margin ×2.85. A sharper dimensionless form holds: ln D ≤ 2W̃, with W̃ = ∫dm/(r(1−x)) and W ≥ R_c W̃. It is asymptotically sharp (2W̃/ln D → 1.007 on the stiff x = ½ plateau) |
| "W must grow at least logarithmically" | **Confirmed as stated; understates** | In E74, W/R_c ≈ 2.1 (ln D)² (W = 929, 8.4×10⁴, 3.4×10⁵ at ln D = 21, 194, 401): quadratic. M_p grows linearly and the ADM mass is bounded |
| W ordering | **Confirmed** | W ≥ M_p ≥ M always (ρ ≥ 0). A lower bound on W is therefore *weaker* than the same bound on M_p would be: W can grow through the 1/√(1−x) weight alone |
| PR02.4 t_center→wall = D R_c/c; round trip ≥ 2DR_c/c | **Confirmed** | null-ray quadrature; PR02 table reproduced to ≤ 0.2 % (rounding) |
| §7 fuel: 0.304 escaping vs 0.321 binding | **Accepted; relabelled** | 2.31×10¹⁷ (η = 0.304, escaping radiation) and 2.19×10¹⁷ (η = 0.321, ISCO binding) both kept. Thorne 1974 capture-limited ≈ 0.30–0.31 (snippet). CL-125 wording "PR01 implies 0.304" replaced by an explicit label |
| §7 signal time: CP16 PDF vs message differ ×10 | **Resolved: CP16 message wrong** | independent quadrature: 1.536×10⁻⁷ s (PDF correct). The CP16 chat message wrote 1.54×10⁻⁸ s (erratum CP16-MSG-ERR) |

## C17-2 New results

1. **Candidate C_max-free proper-mass bound (CL-127, conjecture).** ln D ≤ 2√2 ∫dM_p/r, which implies M_p ≥ R_c ln D/(2√2).
   - *Motivation:* the steady-state DEC estimate d ln D/ds ≤ min(2/√(1−x), 2/√x)·dK_p/ds, with K_p = ∫dM_p/r. The maximum, 2√2, sits at x = ½.
   - *Evidence:* no violations in 317 configurations, 12 adversarial optimisations (best ratio 0.961) or nested DEC shells (0.71–0.74).
   - *Approach to the limit:* the stiff x = ½ plateau approaches it (0.868, 0.930, 0.964 for plateau length 1, 4, 10).
   - *Not proved:* the ½P′ term in the tangential equation prevents a pointwise proof. If true, it settles OQ-83 in its strong form: at fixed R_c, proper mass must diverge at least linearly in ln D, whatever the ADM mass.
   - *Not tight elsewhere:* the observed minimum of M_p/(R_c ln D) is 1.13, against the implied floor of 0.354.
2. **Envelope transit (OQ-88).** The light time across the matter, minus flat-space time, is 3–6 D R_c/c for E74 and 15–70 D R_c/c for the stiff and positive-pressure families. So nodes placed at the cavity wall do not escape the D-proportional penalty in any tested family. There is no general lower bound yet.
3. **Access regimes.**
   - *Latency:* a centred node needs ≥ 2DR_c/c per round trip. A node at depth δ inside the cavity pays 2Dδ/c plus the envelope.
   - *Throughput:* interior hardware at local rate B_loc delivers B_loc/D per external second in either direction; emitted power arrives reduced by D². Pipelining removes the latency from throughput, but not the 1/D factor.
   - *Local proper time:* reduced by D, which is the preservation benefit.
   - *Autonomous operation:* unaffected locally.
   - *Interactive limit:* a centred node answering within τ requires D ≤ cτ/(2R_c).

## C17-3 Classification
- Confirmed: PR02.1, PR02.2 (exact form and conditional bound), PR02.3 bound, PR02.4, both §7 corrections.
- Overstated or understated: "a general conditional lower bound" is correct but not sharp, and degenerates as C_max → 1. W grows quadratically, not just logarithmically, in the tested family. W has no established name that I could find. It equals ∫ρ√g_rr dV_proper (proper energy weighted by the radial metric factor); the literature check is snippet-level only.
- Prior art: the shell DEC bound 24/25 (Andréasson 2006, gr-qc/0605097; earlier references therein); Ivanov 2002 (gr-qc/0201090), DEC surface-redshift bounds for anisotropic stars; Thorne 1974, efficiency ≈ 0.30.
- Open: OQ-83 (proof of CL-124 or CL-127); OQ-86 (W interpretation and formation cost); OQ-87 (proof of CL-127, equality cases); OQ-88 (general envelope-transit lower bound).
- Parallel programme (industrial network, concealment, stability, cosmology) not advanced in CP17 beyond the access-regime rules above; carried forward. Addendum D still not received.
