# C31 — Intake and verification memo for Principal Research Synthesis 18 / Verification Order 14

*CLAUDE-DNUM · Checkpoint 31 · 2026-12-07 · private (P01 and P02 private; no novelty claimed; nothing submitted)*

**Inputs and recovery**
- PRS18 / VO14 is archived verbatim in `PRINCIPAL/DNUM-Principal-Research-Checkpoint-18.md`. Blank inline expressions are marked.
- CP30 is recovered at 7ed1090, and all CP25–CP30 files are unchanged.
- Experiment IDs E181–E192 were verified as unused.
- **NEON:** the CP04/URD04 artifacts are still unavailable (only `origin/neon/dnum-urd03-cp03` exists). NEON's obligations are retained, not reconstructed.
- E122–E126 are unchanged. No multicycle simulation was run.

**Literature.** Every source VO14 names is **unread**. arxiv.org and doi.org fail DNS, both with curl and with the web-fetch tool. Where the text below names a paper, it is *recalled* or a *principal summary*.

Labels: **identity**, **theorem** (proved here under stated hypotheses), **numerical**, **recalled**, **principal summary**, **post hoc**.

---

## C31-0 KISS summary

1. **H+ is right, and it is the known phantom-divide mechanism (E181).**
   - In a single isentropic fluid, ε′(n) = ε′(n₀)·exp∫c_s² d ln n, so the enthalpy n ε′ can change sign only where c_s² → −∞.
   - Causality is not even needed: it suffices that c_s² stays bounded below.
   - This is the number-density form of the known result that a single barotropic dark-energy fluid cannot cross w = −1 smoothly (recalled; unread).
   - It is not added to the publication inventory.
2. **Microscopic spin matter (E182/E183).**
   - Eliminating torsion gives an algebraic four-fermion term.
   - The spinor equations are symmetric-hyperbolic with light-cone characteristics, so the Hadamard catastrophe of the averaged fluid does not occur.
   - In a 1+1 self-interacting-spinor toy whose homogeneous energy is exactly ε = mn − (g/2)n², the averaged fluid turns out to be the k → 0 limit of the field.
   - The bounce-producing sign still has a **finite-rate instability**, up to 0.35 m at Compton wavelengths. Well-posed is not the same as stable.
3. **E176's permanent isolation is withdrawn (E184).**
   - If inflation ends, the child's own points reconnect in every decelerating history (closed radiation: π of conformal time; matter: about 2π).
   - Late Λ leaves a finite event horizon, but even then χ_b = 0.8 stays reachable unless Λ starts very early.
   - Interior re-contact is not parent re-contact: parent signals at χ_b still need a junction that X30 obstructs.
4. **Faster parent (E185).** When H_o² > H_i² + κ² the shell does not co-move with the parent. It outruns the parent's comoving observers with β_o > 0 everywhere: a bubble of the interior vacuum inside the parent (vacuum-decay type), not a disconnected child. Otherwise every barrier-free expanding trajectory ends with β_o < 0, which is the wormhole/white-hole route.
5. **Mass atlas (E186/E187).**
   - L_req ∝ M^{4/3} ρ_c^{2/3}/B is reproduced, as is the principal's 3.137×10¹⁶ L_P.
   - If the conjectural bound L ≤ L_P were the only limit, a mass window M_ext < M < M_* would exist at every ρ_c, with M_*/M_ext = 2.5–38.
   - A heuristic quantum-inequality criterion closes it everywhere. That criterion is applied outside its derived domain, so the "no controlled window" result is conditional.
   - The obstructions that do not depend on mass (matter stability, no admissible ignition, X30 junctions) apply at every M.
6. **Vacuum transitions (E188).**
   - The CP30 energy-bookkeeping obligation (E172d) is met.
   - Thin-wall bubbles follow R² − t² = R_c² to 0.2%.
   - Re-entry into a broken Z₂ phase from uncorrelated seeds makes domain walls.
   - E188 post hoc: walls fall monotonically with τ_Q (exponent ≈ 0.28); a subluminal transition locus (V ≤ 0.5) leaves none (C31-8).
7. **Semiclassical state (E191).**
   - C30 called the state "regular on the past horizon"; it is in fact regular on the **future** horizon (erratum E-CP31-1).
   - The E154 budget is the Unruh/in-vacuum value. The Hartle–Hawking value differs negligibly, and Hawking evaporation never limits the window wherever an inner horizon exists.
8. **Civilization and succession (E189/E190).** Established gravitational thermodynamics reproduced as controls:
   - Hawking-powered Type II needs a 968 kg hole that lives 76 ns. Types III/IV would need sub-Planck holes, outside validity.
   - Accretion (5.7–42% efficiency) and Penrose extraction (29%) are the realistic channels.
   - Time dilation trades external time for nothing extra in total energy.
   - Cosmogenesis is not migration: no causal channel into a child has been found.
9. **Publication (E192).**
   - P02's proof re-verifies with fresh code, and a standalone statement for review is in `MATH/P02_standalone_statement.md`.
   - The matrix has 44 rows: 3/8/13/6/3/1/10. Potentially original entries are still 6 + 3 = 9.

**Central question.**
- *Can physically admissible gravitational systems generate new expanding cosmological environments?*
  - **Not shown, for any mass.** No admissible matter model has yet passed the stability gate together with a bounce.
  - The geometric obstructions (X30) are mass-independent.
  - The power/quantum budget closes every controlled mass window under a heuristic criterion.
- *What fundamental limits would govern natural or artificial control?*
  - **The same ones.** Engineering chooses initial data, not dynamics.
  - The only expanding regions found that stay causally connected to the parent are vacuum-decay-type bubbles (E185).

---

## C31-1 Errata

| ID | Old (file) | Correction | Evidence |
|---|---|---|---|
| E-CP31-1 | C30-9: "Unruh-type, regular on the past horizon of the formed hole" | The Unruh state is regular on the **future** horizon and singular on the past horizon of the eternal extension. E154/E179 numbers are unaffected | E191 |
| E-CP31-2 | C30-6 / Lemma W_c text: "then the shell co-moves with a parent that expands faster" | Withdrawn. In that branch the shell expands *faster* than the parent's comoving observers (H_sh ≥ H_o) and is a vacuum-decay-type bubble | E185 |
| CL-208-QUAL | CL-208 / C30-6: child "isolated" after 3.5 / 1.6 e-folds or from the bounce | Holds only for eternal inflation (the 1/(aH) tail). Withdrawn as a general statement | E184 |

---

## C31-2 E181 — Proposition H+ (priority 0)

**Identities (sympy, E181a T).** From the first law at fixed entropy per particle, d(ε/n) = −p d(1/n):
- p = nε′ − ε, ε + p = nε′, c_s² = nε″/ε′, and d ln|ε′|/d ln n = c_s².

**Theorem (H+, as verified).**
- *Hypotheses:* a single-component, isentropic, barotropic fluid with ε ∈ C² on an interval I ⊂ (0, ∞), and c_s² locally integrable in ln n on I (in particular, bounded below).
- *Statement:* sgn(ε + p) is constant on I.
- *Proof:* ε′(n) = ε′(n₀) exp∫c_s² d ln n, and the exponential is positive.
- *Converse:* at an isolated zero n* of ε′, |c_s²| → ∞. Approaching from the positive-enthalpy side, c_s² → −∞, because ln|ε′| → −∞ requires ∫c_s² → −∞.

**Checks.**
- E181b T: 2000 random bounded c_s²(n) in [−5, 5], none of them causal, with no sign change.
- E181c T: six crossing families, including the E167/CI18 tied-spin dust, all show c_s² → −∞ on the ordinary side and +∞ on the exotic side (|c_s²| ≈ 10⁷ at relative distance 10⁻⁷).

**H vs H+ (E181d T).**
- Of 3000 random tied families ε = Kn^γ − αn² with 1 ≤ γ ≤ 2, 446 are causal on the whole sampled interval, and all 446 have one-signed enthalpy.
- Proposition H allowed ε_eff′ < 0 where the bare matter is stiff. H+ shows that such a fluid is negative-enthalpy on the **whole** interval, i.e. it never was ordinary matter.
- H+ is therefore strictly stronger for single-component fluids. Note also that **causality is not needed, only a lower bound**.

**Outside the hypotheses (E181e).**

| Alternative | Result |
|---|---|
| (i) two components | Total enthalpy can change sign if one component has h < 0 throughout. That component is ghost-like even when causal (c_s² = 1) |
| (ii) entropy production | The barrier holds on each isentrope. Paths with entropy production move between isentropes; no physical crossing was constructed or is claimed |
| (iii) canonical scalar | h = φ̇² ≥ 0 |
| (iv) k-essence P(X) = X − X²/2c | h = 2XP_X crosses zero at X = c with c_s² = (X − c)/(3X − c) → 0, turning negative beyond (gradient instability). There the conserved density n = √(2X)P_X → 0, so the crossing is at n = 0, outside H+ |
| Closed-FRW curvature bounces, independent spin fields, non-Einstein gravity | Not covered (VO14) |

**Prior art (recalled; unread).**
- Vikman 2005: no smooth phantom crossing for a single k-essence field.
- Caldwell–Doran 2005; Kunz–Sapone 2006; Fang–Hu–Lewis 2008: for a barotropic fluid, c_a² = w − ẇ/(3H(1 + w)) diverges at w = −1.
- Dubovsky–Gregoire–Nicolis–Rattazzi 2006; Buniy–Hsu–Murray 2006: NEC violation vs stability.

H+ is the same mechanism in the variable n. E180 category: **2 (independent reproduction)**. It is not in the publication inventory.

---

## C31-3 E182/E183 — microscopic Einstein–Cartan matter (priority 1)

**Torsion elimination (E182a T, structural).**
- With L(S) = c₁S²/(2κ) + c₂S·J_A, the field equation is algebraic: S = −(κc₂/c₁)J_A.
- That gives L_eff = −(κc₂²/2c₁) J_A·J_A, the Hehl–Datta axial contact interaction. Its coefficient is 3κ/16 up to a convention- and coupling-dependent sign (recalled).
- Non-minimal couplings and Holst/Immirzi-type terms change the coefficient and sign. Kerlick 1975 (recalled) reports cases where spin–spin coupling *aids* collapse.

**Fierz (E182b T).** For commuting spinors, J_V² = σ² + ω² = −J_A² and J_V·J_A = 0, with relative error 10⁻¹³ over 1000 random spinors. So J_A is spacelike or null for a single classical spinor.
- A homogeneous classical spinor with J_A ≠ 0 picks a direction, which **conflicts with exact isotropy**.
- The isotropic −αn² requires an ensemble average ⟨J_A²⟩ over many fermions. That is a correlation assumption, quantum in nature (exchange terms), and was not checked here.

**Characteristics (E182c T).** det(γ^μk_μ) = (k·k)², and the αⁱ are Hermitian. The Hehl–Datta equation is symmetric-hyperbolic with light-cone characteristics, because the interaction is algebraic. Local well-posedness of the coupled ECD system is attributed to Luz & Mena 2025 (principal summary, unread).

**Hamiltonian, constraints and quantum status.**
- The Dirac Lagrangian is first order: π_ψ = iψ† gives second-class constraints.
- The classical commuting-spinor energy is unbounded below even without torsion, so a physical treatment needs anticommuting/quantum fields.
- Constraint propagation for coupled ECD was not checked here.

**1+1 toy (E182d, e T; flat space; scalar channel, not the axial ECD channel).** Model: i∂_tψ = −iσ₁∂_xψ + σ₃(m − gψ̄ψ)ψ, whose homogeneous state has ε = mn − (g/2)n², i.e. exactly the tied-dust form.

| g n/m | fluid c_s² | field rate at k = 10⁻³m | fluid rate there | field max rate (at k) | field rate for k > 50m |
|---|---|---|---|---|---|
| +0.2 | −0.25 | 5.000×10⁻⁴ | 5.000×10⁻⁴ | 0.179 m (0.55 m) | 0 |
| +0.5 | −1.00 | 1.000×10⁻³ | 1.000×10⁻³ | 0.353 m (0.60 m) | 0 |
| −0.2 | +0.17 | 0 | 0 | 0 | 0 |
| −0.5 | +0.33 | 0 | 0 | 0 | 0 |

What the toy shows:
- The averaged fluid is the **long-wavelength limit** of the field. The field cuts off the Hadamard catastrophe at k ~ m, but the instability persists at a finite rate.
- **The sign that produces a bounce is the unstable sign.**
- In Planck units at Cartan density, H ~ O(m). The instability rate is therefore comparable to the expansion rate (order of magnitude only), so whether it matters during a bounce is **undecided**.

**Effective-theory validity (estimate).** The four-fermion term matters at n_C ~ m m_P² (natural units), i.e. inter-particle spacing ~ (l_P² λ_C)^{1/3}.
- For nucleons that is ~4×10⁻²⁹ m, an energy scale ~5×10¹² GeV.
- That is far beyond both nucleon compositeness (~1 GeV) and the tested Standard Model (~10⁴ GeV). The fermions involved would be quarks and leptons, in an untested regime.

**E183 (published bounces).**
- All six sources are unread. Nothing from them is reproduced.
- Control reproduced (principal summary of the mechanism): flat FRW with ρ = ρ₀a⁻³ − ξa⁻⁶ has the exact bounce a³ = ξ/ρ₀ + 6πρ₀t² (sympy; ODE to 4×10⁻¹²).
- At the bounce, ε + p = −ρ₀²/ξ < 0. As a single fluid its enthalpy changes sign at n = ρ₀/2ξ, where c_s² = 2nξ/(2nξ − ρ₀) → ∓∞, as H+ requires.
- So the mechanism is admissible only as a field-theoretic effect, not as a fluid.

---

## C31-4 E184 — full-history causal inheritance (priority 0)

**Audit of E176.** The E176 tail 1/(a_end H_end) = 3.8×10⁻¹³ is exact only for de Sitter forever (E184b T reproduces it).

**Histories after the E167 data.** The E167 data end at 30 e-folds after the bounce, with aH = 2.63×10¹², η = 0.7247. The closed child is continued with:
- extra inflation;
- instantaneous exit;
- reheating (w = 0, 5 e-folds);
- radiation;
- matter;
- Λ, with its onset given relative to the *computed* curvature-domination point.

**Disclosed bug fix.** Before any verdict was read, the Λ onset was first referred to the pure-radiation point. With matter present that switched Λ on far too early; the fix is disclosed in the script.

Closed models are integrated through recollapse, back to the end of inflation.

| History | Total η after bounce | χ_b reachable from bounce (0.05 / 0.3 / 0.8 / 1.3) |
|---|---|---|
| A de Sitter forever (E176 assumption) | 0.7247 | yes / yes / **no / no** |
| B flat radiation forever (control) | ∞ | all |
| C closed radiation | 3.866 = 0.7247 + π | all |
| D reheating → radiation → matter, closed | 7.008 ≈ 0.7247 + 2π | all |
| E + Λ, onset 10⁻³ × curvature domination (Ω_k,Λ = 5×10⁻⁴) | 0.813 | yes / yes / yes / no |
| F + Λ, onset 1/30 (Ω_k,Λ = 0.017) | 1.239 | yes / yes / yes / no |
| G + Λ, onset 0.3 | 2.321 | all |
| G2 + Λ, onset 3 (recollapses first) | 7.26 | all |
| H 60 e-folds, radiation | 3.866 | all |
| I 60 e-folds, Λ at 1/30 | 1.239 | yes / yes / yes / no |

Verdicts:
- E184a T: power-law control p/((p − 1)aH) exact.
- E184c T.
- **E184d F as registered**: χ_b = 0.8 is reachable in F.
- E184e T: independent ray integration to 4×10⁻¹³.

**The four kinds of separation, kept distinct.**
1. *Finite-duration separation:* during inflation, until the comoving scale χ_b re-enters (C, D, H).
2. *Permanent cosmological event horizon:* only with eternal or early acceleration (A, E, F, I). Its comoving radius is η_∞ − η.
3. *Black-hole horizon:* the parent's own; not modelled here.
4. *Global parent–child disconnection:* decided by the junction, not by the interior FRW.

Interior re-contact shows that points of the child reconnect. Whether *parent* disturbances can reach χ_b depends on matching to the parent. That matching is obstructed in the tested class (Lemma W, W_c, Corollary T; E185), so it is **not established**.

**Status of DNUM's continuous inheritance:** not falsified by E176; severely constrained by X30.

---

## C31-5 E185 — cosmological-parent shells (priority 2)

**Shell equation (E185a T, sympy).** Interior de Sitter, exterior SdS(δM, H_o), tension κ:
- (dR/dτ)² = β_i² − f_i;
- β_o reproduces Lemma W_c;
- for δM = 0, H_sh² − H_o² = (H_o² − H_i² − κ²)²/(4κ²) ≥ 0.

**Trajectories.** M_cr is the barrier-disappearance mass, given for κ = 0.1/0.5/1 and H_o/H_i = 0–1.5 (21 cases; table in `DATA/E185_parent_shell_dynamics.json`). Examples:
- κ = 0.5: M_cr = 0.463, 0.361, 0.177, 0.134, 0.115, 0.070, 0.026 for H_o = 0, 0.5, 0.9, 1.0, 1.05, 1.2, 1.5.
- M_cr decreases as the parent expands faster.

Paths run from R = 0.01 to 10³ at δM = 1.2 M_cr:
- **Faster-parent branch (6 cases), E185b T:** β_o > 0 at every R, and H_sh > H_o. The shell is not co-moving; it sweeps through the parent's comoving observers. This is a vacuum-decay-type bubble of the interior vacuum, causally inside the parent.
- **Obstructed branch (15 cases), E185c, d T:** β_o changes sign and is < 0 at large R. The expanding region lies beyond the exterior throat, which is the Farhi–Guth white-hole requirement (recalled).

**Integration accuracy.** **E185e F** as registered (energy error up to 4×10⁻²). Post-hoc 1 with an analytic V′ also **F** (10⁻³). Post-hoc 2 is T: because β_o and Ṙ/R depend only on R, conclusions b–d follow from V(R) < 0 on the path, checked directly.

**Not done.** Shells in FLRW-dust and LTB exteriors (OQ-128 continues); McVittie numerics.

---

## C31-6 E186/E187 — synthetic black-hole mass atlas; minimum viable mass (priority 2)

**Model.** E154/E174, conditional. Scaling checks:
- E186a T: d ln L/d ln M = 4/3 exactly; d ln L/d ln ρ_c = 2/3 at fixed B, or 0.692 with B = B_max(ρ_c).
- **E186b F as registered:** agreement with E174 was 1.7×10⁻⁴ because I passed a rounded ρ_P = 5.155×10⁹⁶. Post hoc with the exact 5.15582×10⁹⁶: agreement better than 10⁻⁹ (T).
- The principal's explorer value is reproduced: 3.136×10¹⁶ L_P = 1.138×10⁶⁹ W.

**Windows.** All three characteristic masses scale as ρ_c^{−1/2}, up to slowly varying factors of B:

| ρ_c/ρ_P | M_ext (inner horizon exists) | M_* (L_req = L_P) | M_*/M_ext | M_QI/M_ext |
|---|---|---|---|---|
| 1 | 3.8×10⁻⁹ kg (0.17 m_P) | 9.2×10⁻⁹ kg | 2.46 | 257 |
| 10⁻⁵ | 1.2×10⁻⁶ kg | 1.1×10⁻⁵ kg | 9.0 | 6×10⁻⁷ |
| 10⁻²⁰ | 37.6 kg | 858 kg | 22.8 | 3×10⁻³⁰ |
| 10⁻⁴⁰ | 3.8×10¹¹ kg | 1.4×10¹³ kg | 37.6 | 10⁻⁶⁰ |

Reading the table:
- **With only the conjectural Planck-luminosity bound**, a window M_ext < M < M_* exists for every ρ_c. At ρ_P it lies below m_P, which is uncontrolled. At lower ρ_c it lies at semiclassical masses (for example 38–860 kg at 10⁻²⁰ ρ_P).
- **With the heuristic quantum-inequality criterion** Q = ΔE·Δv_*/ħ ≤ 1 (Ford–Roman-type; flat-space; applied outside its derived domain), M_QI < M_ext for every ρ_c < ρ_P. The window closes.
- **E187a T:** 23,700 grid points, 0 hits. The result is conditional on the QI criterion.

**Mass-independent failures (E187).**
- No admissible matter model (E173; E182 toy instability).
- No admissible ignition mechanism.
- The X30 junction obstructions are scale-free.
- Reheating is not modelled.
- Engineered and natural data with the same mass and composition obey the same dynamics. Engineered necks or anti-trapped data need DEC violation (Corollary T).

**Atlas per mass** (in `DATA`): T_H, t_ev, horizon Kretschmann (0.75 (l_P/M)⁴), S_BH, Δv_*/t_P, L_req/L_P and Q. For example, at ρ_P: M = 10³ m_P gives L = 3.1×10⁴ L_P and Q = 8. **Do not extrapolate below ~10 m_P.**

---

## C31-7 E191 — semiclassical state audit (priority 0)

**2-D Polyakov (E191a T).** T_vv = (2ff″ − f′²)/(192π) for the (u, v) vacuum, which equals −κ²/(48π) at a horizon.

**Regularity (E191b T, Schwarzschild).**
- Boulware is singular on both horizons.
- Hartle–Hawking: T_uu + κ²/48π = O(f²), so it is Kruskal-regular on both.
- **Unruh** is regular on H⁺ and singular on H⁻ (eternal extension only). In collapse there is no H⁻.

**State at the inner horizon.**
- Unruh: T_vv(r₋) = −κ₋²/(48π). This is what E154 used.
- Hartle–Hawking: (κ₊² − κ₋²)/(48π).
- Only a fine-tuned ingoing temperature κ₋/2π makes it vanish.
- Budget shift ΔB = ½ ln|1 − κ₊²/κ₋²| < 10⁻⁶ for M ≥ 1 M☉ (E191c T).

**Observer.** Measured ρ = T_vv (dv/dτ)², with dv/dτ ≈ C_obs e^{κ₋v}. So B shifts additively by ln C_obs: a logarithmic dependence, not a qualitative one.

**Mass and lifetime (E191d T).**
- B_max is mass-independent, and Δv_* ∝ M^{−1/3}.
- Δv_* = t_ev only at 0.03 m_P (ρ_P) or 1.8×10⁴ m_P (10⁷⁰ kg/m³). Both are below the extremal mass (3.8×10⁻⁹ kg and 8.5×10⁴ kg).
- So **evaporation never shortens the inner horizon's lifetime below the instability window wherever an inner horizon exists** in this model. Post hoc T; the extremality check was added after a no-horizon row appeared.

**Still open.** A 4-D RSET (Hollands–Wald–Zahn 2020 and Zilberman et al. 2022 are recalled and unread). Finite-duration conclusions (E166) and eternal-horizon conclusions are kept separate.

---

## C31-8 E188 — distributed vacuum transitions and "cosmological biomes" (priority 3)

**Distinctions (VO14).**
- *Fundamental equations:* the action.
- *Effective constants:* low-energy parameters set by the vacuum, e.g. m_eff² = μ²(n/n_t − 1).
- *Vacuum configurations:* minima of V; Z₂ copies ±v are physically equivalent.
- *Expanding cosmological regions:* a geometry.

A region in a different vacuum is a field configuration inside one spacetime. It is not a separate universe unless the global causal structure makes it one (E185). No underlying medium is assumed.

**E188a (= E172d) T.** Energy bookkeeping with external n(t, x): |H(T) − H(0) − ∫∫∂_t n·A| / ∫∫|…| < 10⁻³.

**E188e T, thin-wall bubble.** R(t) = √(R_c² + t²) with R_c = σ_w/ΔE = 16.67, to 0.2% for t = 5–30. This is the established 1+1 control.

**E188b T.** Uncorrelated seeds produce kinks at every τ_Q. A correlated seed gives 0.

**E188c, d F as registered.** The registered runs were invalid: they went NaN for τ_Q = 2 and V ≤ 2 because the uncapped n made m_eff·dt ≫ 2. Post hoc (n capped at e⁴ n_t, L = 2000, 3 seeds):

| τ_Q | 2 | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|
| kinks (mean of 3) | 115.3 | 101.3 | 95.3 | 76.0 | 49.7 |

- Monotone decrease (T). Fitted exponent N ∝ τ_Q^−0.28, between the mean-field 1/4 and 1/3. The range spans only 1.2 decades, with the slow-quench end steepening, so this is not a Kibble–Zurek measurement. The registered "fit_exponent" 1.78 comes from the invalid runs and is void.
- Distributed quench (τ_Q = 8, locus moving at speed V):

| V | 0.2 | 0.5 | 1 | 2 | 10 | homogeneous |
|---|---|---|---|---|---|---|
| kinks | 0 | 0 | 0.7 | 41.3 | 86.0 | 95.3 |

- Post-hoc E188d T: subluminal sweeps leave no walls, and fast sweeps approach the homogeneous count. The crossover sits near V ≈ 1 in these units. This reproduces the known inhomogeneous-quench result (Kibble–Volovik, Dziarmaga, Zurek; recalled, unread). It is 1+1, without gravity, and with an imposed n(t, x).

**Comparison (recalled, unread).**
- Coleman–De Luccia: quantum nucleation, with an action.
- Eternal inflation: nucleation in an inflating false vacuum.
- Black-hole cosmogenesis: X30-obstructed.
- Distributed density-triggered transitions: local, needing no front (E172). On re-entry into a broken phase they leave domain walls unless correlated or subluminally swept.

---

## C31-9 E189/E190 — civilization longevity; succession and heat death (priority 4)

Controls are all T:
- T_H(M☉) = 6.17×10⁻⁸ K; t_ev(M☉) = 2.10×10⁶⁷ yr (photon-like; real emission is faster by an O(1–20) species factor).
- ISCO efficiency 0.0572 (a = 0), 0.321 (a = 0.998), 0.4226 limit.
- Rotational extraction 29.3%.
- dt/dτ at ISCO: √2 (a = 0), 10.8 (a = 0.998), 145 (a = 1 − 10⁻⁶).
- T_dS = 2.2×10⁻³⁰ K.

**Energy.**

| Kardashev (definitional) | Hawking mass for that power | Lifetime | Accretion rate at η = 0.1 |
|---|---|---|---|
| I 10¹⁶ W | 1.9×10⁸ kg | 18 yr | 1.1 kg/s |
| II 3.8×10²⁶ W | 968 kg | 76 ns | 4×10¹⁰ kg/s |
| III 4×10³⁷ W | 3×10⁻³ kg | sub-Planck, invalid | 4×10²¹ kg/s |
| IV 10⁴⁶ W | 2×10⁻⁷ kg | invalid | 10³⁰ kg/s |

So Hawking power is a storage or slow-release channel, not a high-power one. A black hole stays colder than the CMB above 4.5×10²² kg. A hole lives longer than the current universe above 1.7×10¹¹ kg.

**Entropy disposal.** Landauer cost per bit ∝ T. Dumping heat into a hole colder than the CMB raises the bits-per-joule by T_CMB/T_H (≈ 4×10⁷ for 1 M☉). The aestivation debate (Sandberg et al. 2017 vs Bennett–Brin–Ćirković 2019) is recalled and unread.

**Time dilation.** Hovering at γ = 10 requires 152 g even at 10¹¹ M☉ (1.5×10⁴ g at 10⁹ M☉). Orbiting near-extremal Kerr ISCOs gives large γ without thrust. Dilation changes the rate of subjective time per external time, not the energy available.

**E190 succession (structured).**

| Aspect | Finding |
|---|---|
| Parent survival | Unaffected |
| Transfer of systems / information | Needs a parent → child causal curve. None found (E184 shows only interior re-contact; the junction is X30-obstructed). S_BH/ln 2 bounds the hole's capacity, not a channel |
| "Entropy reset" | Not implied by expansion: comoving entropy is constant adiabatically and grows at reheating |
| Free energy in the child | Set by the child's own vacuum |
| Clock ratios | Undefined without causal connection |
| GSL | Holds in the parent regardless |

**Conclusion.** Conditional cosmological succession currently offers no demonstrated continuation pathway. Ordinary strategies (black-hole energy storage, cold-sink computation, slow release) are quantitatively defined.

---

## C31-10 E192 — publication qualification

**P02.**
- Fresh-code re-verification: Step 2 slope = 1; Step 3 quadratics and both discriminants (sympy); min h = √2/8; σ₁ < σ₂; the Lemma 3 identity.
- 2×10⁶ random admissible points give Ġ ≥ 0 (minimum scaled value +1.2×10⁻⁶). All T.
- No open proof correction found in the ledgers.
- Standalone statement and proof: `MATH/P02_standalone_statement.md` (sections 2–9 verbatim plus the review header).
- **Next:** read Buchdahl, Ivanov, Andréasson, Karageorgis–Stalker, Visser and Bondi 1964; then an independent human check of Proposition 2 and Lemma 3.

**P03 and P01.** P03: proof plus endpoint correction complete, literature unread. P01: unchanged.

**H+:** category 2; not added.

**Matrix (44 rows, one per claim, no percentages).**

| Category | Rows |
|---|---|
| prior art | 3 |
| reproduction | 8 |
| new application | 13 |
| extension | 6 |
| theorem | 3 |
| speculative | 1 |
| withdrawn | 10 |

Potentially original entries are still 9. **No submission without explicit authorisation.**

---

## C31-11 Hypotheses (revised)

| Hypothesis | CP31 status |
|---|---|
| A single causal barotropic fluid can carry a bounce from ordinary matter | **refuted** (H+, E181); field-theoretic or multi-component routes remain |
| Microscopic EC fermions give a well-posed bounce model | **hyperbolic yes** (E182c); stable **no** in the 1+1 toy for the bounce sign (finite rate); 3+1 ECD not tested |
| Inflation permanently isolates the child | **refuted in general** (E184); true only with eternal or early acceleration |
| Interior re-contact implies parent inheritance | **not established**: the junction is obstructed (X30, E185) |
| A faster-expanding parent hosts a co-moving child | **refuted**: it hosts a vacuum-decay-type bubble (E185) |
| A controlled mass window exists for engineered cosmogenesis | **not established**: the window exists only if L ≤ L_P is the sole limit, and QI closes it (conditional) |
| Evaporation removes the inner-horizon instability for small holes | **refuted** wherever an inner horizon exists (E191) |
| Cosmogenesis gives a migration / heat-death escape | **not supported**: no causal channel (E190) |
| Distributed density-triggered transitions avoid domain walls | **supported** only for subluminal loci (post hoc, 1+1, no gravity) |

---

## C31-12 Completed versus unfinished

**Completed:** E181, E182 (structure + 1+1 toy), E183 (control only; sources unread), E184, E185 (de Sitter/SdS), E186, E187 (conditional), E188, E189, E190, E191, E192.

**Failed or invalid pre-registered checks (kept):**
- E184d;
- E185e, and its post-hoc 1;
- E186b;
- E188c, E188d (invalid NaN runs).

**Unfinished:**

| Item | Tracked as |
|---|---|
| 3+1 ECD perturbations around a bounce; fermionic correlation averaging; ECD constraint propagation | OQ-130 |
| Shells in FLRW / LTB / McVittie exteriors | OQ-128 |
| 4-D RSET | — |
| QI applicability in trapped regions | OQ-131 |
| Gravity-coupled distributed transitions and walls | OQ-127 |
| All literature, including the six E183 sources and the H+ prior art | MS 71 |
| NEON CP04 | MS 70 |
| E122–E126 | unchanged |
