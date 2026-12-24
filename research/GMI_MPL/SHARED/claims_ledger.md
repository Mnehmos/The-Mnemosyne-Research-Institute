# CLAUDE-GMI claims ledger

The ledger is append-only. Each row records a claim *about* a principal report, together with our verification status.

Status values:
- **VERIFIED** means the computation was reproduced independently.
- **EXTENDED** means a new result produced by CLAUDE-GMI.
- **UNVERIFIABLE** means the inputs are missing.

| ID | Date | Source | Claim | Status | Evidence |
|---|---|---|---|---|---|
| CG-001 | 2026-12-24 | Memory p.3 | P18 < 0 on [0,1]. The largest of 36 Bernstein coefficients is −3089443879540787/423649116483973380. | VERIFIED | G01a (exact) |
| CG-002 | 2026-12-24 | Memory p.3 | The moment recursion and the induction directions are correct. | VERIFIED | G01b |
| CG-003 | 2026-12-24 | CLAUDE-GMI | Index 18 is the smallest index at which the plain criterion certifies, for k = 1. | EXTENDED | G01c |
| CG-004 | 2026-12-24 | CLAUDE-GMI | Strengthened certificate (P_{2i+1} > P_{2i} ⇒ contradiction): exclusion holds for all k ≥ 0.9677 with a = 9/10, b = 11/10, d = 13/10. This is conditional on the low-load theorem on Memory p.2. | EXTENDED | G01d, G01e (post hoc), exact |
| CG-005 | 2026-12-24 | CLAUDE-GMI | The certificate boundary agrees with the numerical crossover k_c = 0.9675532 to within 1.5 × 10⁻⁴. | EXTENDED | G01f, G02c |
| CG-006 | 2026-12-24 | Memory p.5 | Table rows (Λ, I, D) are correct. | VERIFIED | G02a (≤ 5 × 10⁻⁷), G02b (Monte Carlo) |
| CG-007 | 2026-12-24 | Memory p.5 | Optimum µ ≈ .06761, Λ ≈ 1.29545. Crossover ≈ .96755. | VERIFIED | G02c |
| CG-008 | 2026-12-24 | Memory pp.4–5 | D(r*) = 0.024899. Horizon ≈ 2.19. r ≈ ac/(b+2k) as c → 0. | VERIFIED | G02d, G02f |
| CG-009 | 2026-12-24 | Maintenance p.2 | Recovery theorem; the ab > d² criterion; the robustness bound (1−ε)ρ. | VERIFIED (numerical) | G03a–c |
| CG-010 | 2026-12-24 | Maintenance p.3 | Ring bound ρ ≥ α + β with equality iff a_i·b_i is constant; L = 0 symmetrisability; the d = 5/2 examples. | VERIFIED (numerical) | G03d |
| CG-011 | 2026-12-24 | Maintenance p.4 | Finite-N almost-sure extinction and both bounds. The bounds are loose: the exact growth rate is 0.41 per site against 1.39 for the bound. | VERIFIED + EXTENDED | G03e, G03f (post hoc) |
| CG-012 | 2026-12-24 | Turning pp.3–5 | q_B − q_A = −A²V·t⁵/15; v·Δx = ω⁴ΔR·t⁵/180; curvatures 4 and −8; the 7th-derivative swap gives −48A²V. | VERIFIED (exact series) | G04a–c |
| CG-013 | 2026-12-24 | Turning p.4 | Static kernel dimension n²(n²−1)/12, and the map is onto (n = 1…6). | VERIFIED | G04d |
| CG-014 | 2026-12-24 | Turning pp.2, 6 | Radial launches conceal the difference; the resource bound holds and is sharp. | VERIFIED | G04e, G04f |
| CG-015 | 2026-12-24 | Projection p.4 | Fourth-order reduction, its Lagrangian, the (∂²+b)f response and string impedance −√(Tρ)·ẋ. | VERIFIED | G05a, G05b |
| CG-016 | 2026-12-24 | Projection p.3 | MPL25 v3 Theorem 5, JΘ = −12, and the O(ε^{2r}) symmetry bound. | UNVERIFIABLE (inputs missing) | — |
| CG-017 | 2026-12-24 | Rigidity pp.3–5 | Conformal R formula, ΔQ = −2∇∇u/κ, slope 6g⁻¹(η,η)/κ, and the constant-multiplier step. | VERIFIED (symbolic) | G06a–d |
| CG-018 | 2026-12-24 | Rigidity Thm A/B | The full analytic theorem. | NOT CERTIFIED (logic read, no gap found; not specialist review) | §2 of CP01 |
| CG-019 | 2026-12-24 | MASTER_LEDGER | Internal consistency; "334 of 377 inherited"; 3 candidate-original rows. | VERIFIED | G07 |
| CG-020 | 2026-12-24 | MASTER_LEDGER | No row covers RESEARCH 01–04 or the MPL25 review drafts. | FINDING | G07 |
