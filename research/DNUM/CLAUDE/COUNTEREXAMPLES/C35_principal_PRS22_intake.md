# C35 — Intake of Principal Research Synthesis 22 / Verification Order 18

*CLAUDE-DNUM verification layer · 2026-12-07 · private; nothing submitted; no novelty claimed.*

*Input:*
- *`PRINCIPAL/DNUM-Principal-Research-Checkpoint-22.md`, archived verbatim.*
- *Handoff `DNUM_CP34_QGC_CP10_Claude_Handoff.zip`: sha256 3d1233d7…e92da8; outer checksums 9/9 OK; every inner package OK. Stored unchanged in `QGC/handoff_CP34_CP10/`.*
- *The handoff contains the Principal P34-A package, QGC CP09 (report and source), QGC CP10 (report and claims ledger), Principal QGC CP09-A and CP10-A, and `thermal_pressure_control.py`.*

*Not supplied:*
- *The QGC CP10 original source package, as COORDINATION.md states.*
- *The QGC CP07 source package (still missing).*
- *QGC107–QGC109: the CP10 ledger ends at QGC100.*

*Literature:*
- *arXiv and doi.org were unreachable when checked this session (HTTP 000).*
- *Romańczukiewicz 2017 and Hamma et al. 2010 are **not read**. The principal reports having read the former; neither was read here.*
- *Everything else is recalled.*

---

## 1. KISS synthesis

**Central question (VO18).** Can matter, radiation, geometry and vacuum configurations jointly produce distinct environments with different stability, growth and reproduction?

**Answer: separately, yes, in toy models; jointly, not shown; and none of it produces a separate cosmological spacetime.**

1. **Radiation pressure is real but is not the whole story (E229, E232).**
   - The equilibrium thermal force is exact and independent of the wall's structure: ΔP/T = (m_H − m_L)/2 (E229).
   - But when only the bulk radiation is removed and the walls are left free, the lighter vacuum still wins: 0.471 → 0.771, with coarsening continuing (E232).
   - The CP34 freeze under damping came from stopping the walls, as the principal suspected.
   - So H34-1 / H35-1 ("radiation pressure drives selection") is **falsified as registered**. Radiation speeds selection up (with it: 0.865) but is not necessary.
   - The remaining mechanism is open. One candidate is emission from excitations on the walls themselves (OQ-145).
2. **In 2D, curvature does not stop selection above a critical size (E233, E234).**
   - In a thermal bath, walls drift toward the heavier vacuum at u ≈ ΔP/(γσ) (post hoc ratios 0.81–1.10).
   - Light-vacuum domains larger than R_c = σ/ΔP grow; smaller ones collapse; heavy domains always shrink.
   - **H35-2 is falsified in this model** for domains above R_c. It holds below R_c.
3. **Thermal free-energy differences predict the direction (E229, E230, E234), so H35-3 is supported.**
   - In 3D the lighter phase has higher pressure, with ΔP ≈ Δm²T²/24 − Δm³T/(12π) + a log term. This is textbook finite-temperature field theory.
   - It is Boltzmann-suppressed for T ≪ m.
   - The one-loop vacuum-energy difference is scheme dependent and dominates below T ≈ 0.6 at μ = 1. **Equal classical vacuum energy does not mean equal free energy.**
4. **Gravity and expansion (E235, E236; analytic only, no simulation).**
   - Gravity is negligible at R_c unless m approaches √λ·M_P.
   - In a radiation-era universe, R_c grows as a² while a comoving domain grows only as a, so every domain eventually becomes too small to keep growing.
   - R_c/d_H is time-independent.
   - Differential expansion contributes ≤ 0.01 e-folds.
   - H35-4 ("expansion changes which environment dominates") is **not supported** for degenerate vacua in a common bath.
5. **Matter–geometry coupling (E238–E240, QGC lineage).**
   - The principal's switch-graph reduction is exact: formula equals enumeration for N ≤ 20, and N = 40 reproduces.
   - The quantum fragmentation enhancement is a weak-coupling effect. At finite J it drops toward the classical value with O(J²) corrections, while weight leaves the cycle manifold.
   - In the projected boson model the geometry that wins is the one minimising the matter's hopping energy. It depends on **particle number and particle statistics** (fermions reverse the outcome at N = 6, m = 3).
   - H35-5 holds up to N = 8 but is not shown at scale. H35-6 is shown only for this toy model.
6. **H35-7 stands: nothing tested establishes complete physical cosmogenesis.**
   - Every environment formed here is an ordinary domain inside one spacetime, or a graph component in a model with no spacetime (E241).

---

## 2. Results

| Exp | Result | Registered verdicts |
|---|---|---|
| E229 | Identity F_L/k_L + F_R/k_R = k_L − k_R; R cancels (sympy; E224 rows to 1e-6). Below m_H: F_L/k_L = k_L. ΔP/T = [G(m_L) − G(m_H)]/π → (m_H − m_L)/2 = free-energy difference. m_L, m_H, 0.0939154002531 and 0.0704276261086 reproduced (< 1e-10). E224 trapezoid 0.06972 is −1.0 % of the exact cutoff value (quadrature error). Split: P_L 0.0470, P_R 0.0227 (depends on wall structure); the total does not. | a–d T |
| E230 | Principal's 3D values reproduced (< 1e-6). Leading Δm²T²/24 overshoots by 14 % at T = 10 and 1.3 % at T = 100. Low-T slope −1.345 vs −m_L = −1.317. d = 1 high-T → classical result, with ln T/T corrections. CW one-loop vacuum difference −0.00102 (μ = 1): it is lower in the heavy vacuum at this μ. Thermal ΔP equals it at T = 0.596. Hard-thermal mass slopes V''''/24: light 0.0022, heavy 0.0228. | **a F**, **b F** (tolerances too tight for slowly converging expansions), c T; post hoc P1 (three-term form < 1e-3 for T ≥ 5) T after a disclosed code fix; P2 (1D residual ∝ ln T/T) T |
| E231 | F(r_N) = −δ, F′ = 0, F″ = −6H² (sympy). Null range √δ·T∞ → π/√3 (1.81381 at δ = 1e-8). Proper-time slope 0.577348. T_remaining√δ → π/(2√3) (error 3.2e-3 at 1e-6; 4.2e-4 at 1e-8; matches P34-A3's 909.789). Galton–Watson extinction q: log₁₀ q = −624, positive. | a, b, d T; **c F** (finite-δ convergence slower than my tolerance); post hoc P3 T |
| E232 | Bulk sink calibrated: wall speed preserved to 5e-4; bulk packet removed (by construction). SINK 0.471 → 0.771 ± 0.020, kinks 67.8 → 15.9. RICH = E223 DEG exactly (0.8654). DAMP 0.469 (frozen, 54.5 kinks). Narrow sink → 0.852, but it perturbs walls by 6 % (calibration F). | a, b, c T; **d F**, d_falsified_H35_1 T; **e F** (predicted heavy-favoured; observed light) |
| E233 | Planar drift toward the heavier vacuum in every case. Registered ratios 1.09 / 0.81 / 0.95 / 0.46. Post hoc refit on unsaturated records: 1.10 / 0.81 / 0.95 / 0.89. 2D quench (no bath): lighter fraction 0.72 ± 0.08 (pair SE); SYM 0.37 ± 0.23; 5 of 12 runs ≥ 99 % one phase (box 256). | **a F** (box too small for fast drift: design defect); post hoc P1 T; b T (low power) |
| E234 | R_c = σ/ΔP = 44.6 (η = 0.6, T = 2.5). Light 2R_c: area 25030 → 57924–59777 (grows). Light R_c/2: collapses. Heavy 2R_c: collapses (t ≈ 240). Light at R_c: grows slowly (R_c,eff a little below the estimate). | a T (H35-2 falsified here) |
| E235 | R_c/R_g = 96πGσ²/(Δm²T²). For λ = 0.05, T = m: 5e-28 (m = 1e-16 M_P), 0.05 (1e-3 M_P), 506 (0.1 M_P). | a T |
| E236 | R/R_c ∝ 1/a. R_c/d_H = 48·1.66√g σ/(Δm² M_P), time-independent: 2e-13 at m = 1e-16 M_P. N_δ = 30Δm²/(96π²g m²) = 0.0084 (volume factor 1.025). | a, b T |
| E237 | Coarsening exponents on [100, 400]: RICH 0.60, SINK 0.70, DAMP 0.04. Correlation length at 400: 86 / 123 / 37. No 1D run reaches one domain; 5 of 12 2D quench runs are ≥ 99 % one phase in their box. Degenerate vacua leave a wall network: the domain-wall problem (ZKO, recalled). | a T (as coded: no exact single domain) |
| E238 | Switch counts: formula = enumeration for all types, N = 3..20 (0 mismatches). Integer detailed balance for N ≤ 40. Labeled counts match an independent recursion. N = 40 (1775 types): 0.6986507829 / 0.7005660003. N = 7, 8 match QGC92. Finite J (N = 6, 2^15 states): 0.2383 (J = 0.02), 0.2352 (0.05), 0.2246 (0.1), 0.190, 0.162, 0.147 (J = 0.5); 2-regular weight 0.998 → 0.106. | a–c T; **d F** (Δ = 3.7e-3 > 1e-3 at J = 0.05); post hoc P1 (Δ/J² constant: 1.480 / 1.470) T |
| E239 | N = 6 reproduced exactly (0.2388835161; 0.9825386816; 0.2388954945). Bosons N = 6: m = 2, 4 fragment; m = 1, 3, 5 stay at graph-only. Fermions N = 6: m = 2 fragments (0.998); m = 3, 4, 5 connect (≤ 0.0014). The direction follows the fixed-graph hopping minimum in every case. At t/K = 100 the magnitude falls short for 10 cases (0.72–0.90); at t/K = 1e4 all exceed 0.99998. A G-independent hopping control equals the graph-only value. | a, c, d T; **b F**; post hoc P2 T |
| E240 | E239 Hamiltonian conserves particle number and commutes with vertex permutations (max error 0); it has no geometry-specific term. Hamma et al. model not reproduced (unread). | a T |
| E241 | Seven mechanisms; none reaches L3/L4 under established physics. Environmental selection = L2 ordinary domains. Graph fragmentation = n/a (no spacetime). | a–c T |
| E242 | Matrix 89 rows: 10 / 24 / 27 / 6 / 3 / 3 / 16. Potentially original still 9. Two withdrawals. | a–c T |

![CP35 overview](../../FIGURES/CLAUDE-DNUM-CP35_overview.png)

---

## 3. Derivations

**E229 (principal's identity; Claude verified).**
- Unit-amplitude incidence, with R = |r|² = |r′|² (reciprocity) and flux conservation k_L(1 − R) = k_R|t|², k_R(1 − R) = k_L|t′|².
- Then F_L/k_L = [k_L(1 + R) − k_R(1 − R)]/2 and F_R/k_R = [k_L(1 − R) − k_R(1 + R)]/2.
- Their sum is k_L − k_R, for any R.
- Below m_H only the light channel exists: R = 1 and F_L/k_L = k_L.
- Equipartition gives P/T = Σ ∫ dk/(2π)(2/ω²)F = ∫ dω/(πω)·[…], which yields [G(m_L) − G(m_H)]/π with G(m) = √(Ω² − m²) − m·arccos(m/Ω).
- As Ω → ∞, G(m) = Ω − mπ/2 + O(1/Ω), so ΔP/T → (m_H − m_L)/2.
- This equals the classical free-energy difference per unit length, (T/4π)∫dk ln[(k² + m_H²)/(k² + m_L²)].
- So the **equilibrium** force on the wall is fixed by thermodynamics and does not depend on the wall's structure. The split between the two sides (P_L = 0.0470, P_R = 0.0227) does depend on R(ω).
- **Non-equilibrium** radiation (packets, post-quench spectra) is not described by this formula. E225 and E232 are non-equilibrium.

**E231 (errata, accepting the principal's corrections).**
- At r_N = (M/H²)^{1/3}, F = −δ, F′ = 0 and F″ = −6H², so F(r_N + x) = −δ − 3H²x² + O(x³). r_N is a **maximum** of F, and F < 0 throughout.
- The radial null coordinate range is ∫dr/(−F) = ∫dx/(δ + 3H²x²) → π/(√3 H √δ).
- ∫dr/√(−F) is the comoving proper time, which diverges only logarithmically: slope 1/(√3 H) in ln(1/δ).
- "W = √δ·T∞" is the proper length, on the slice r = r_N, of the null coordinate range. P34-A3 calls it the sum of the two orientations' access-band lengths. It is **not** an invariant duration of communication with a shell.
- The C34 §3 text had the sign of the x² term wrong and used the wrong integrand for T∞. The numbers in E221 and its post hoc were computed with the correct integrands and are unaffected.

**E231d (almost-sure vs expected).**
- In a branching model, each vacuum-1 Hubble volume has e³ ≈ 20 daughters per Hubble time and each decays with probability p = 6.1e-32.
- The extinction probability q solves q = (p + (1 − p)q)^20, giving q ≈ p^20 (log₁₀ q = −624): positive, though tiny.
- The rate-equation eigenvalue γ = 3H₁ > 0 describes expected volume. It does not mean almost-sure non-extinction.

**E234 (critical radius).**
- A disc of the light phase has free energy F(R) = 2πRσ − πR²ΔP (2D), which is maximal at R_c = σ/ΔP.
- In the overdamped Langevin regime, Ṙ = (ΔP − σ/R)/(γσ).
- Heavy discs always shrink: Ṙ = −(ΔP + σ/R)/(γσ).
- The 2D classical ΔP depends on the lattice cutoff logarithmically (0.084T at dx = 0.5, 0.116T at dx = 0.25). The quantum ΔP (E230) is finite.

**E236 (radiation era).**
- T ∝ 1/a and ΔP ∝ T² give R_c ∝ a². A comoving domain grows only ∝ a, so R/R_c ∝ 1/a.
- d_H = 1/H ∝ a², so R_c/d_H is constant.
- The thermal energy densities differ: Δρ = −ΔP + T·dΔP/dT = Δm²T²/24, and the light phase is denser.
- So δH/H = Δρ/(2ρ). Integrated over the radiation era down to T = m, this gives N_δ = 30Δm²/(96π²g m²).

---

## 4. Errata

| Code | Target | Change | Source |
|---|---|---|---|
| E-CP35-1 | C34 §3 near-Nariai derivation (memo and report text) | F = −δ − 3H²x² (not +). Null range ∫dr/(−F) (not ∫dr/√(−F)). W is the proper length of the null range on r = r_N, not an invariant duration. Numbers unchanged. | Principal §5; E231 |
| E-CP35-2 | CL-239 / H34-1 "selection is radiation-driven" | **Withdrawn as a sufficient explanation.** Removing bulk radiation with walls undamped leaves selection (0.771). The CP34 DAMP freeze was arrested coarsening. Radiation accelerates selection (0.865 with it), but the mechanism without it is open. | E232 |
| E-CP35-3 | CL-235-ERR / E-CP34-3 and E222 | "Eternal global production" means a positive eigenvalue for **expected** volume, not almost-sure non-extinction (q > 0). | Principal §5; E231d |
| E-CP35-4 | C34 §8 H34-3 design | The proposed "per-domain FRW from the domain's own vacuum energy" is withdrawn as a design: VO18 forbids independent scale factors without a matching prescription. It is replaced by E235/E236 (common bath, Israel matching deferred). | VO18 E235 |

CP25–CP34 files are not edited.

---

## 5. Registered failures and invalid runs (kept)

- **E230a, E230b, E231c F.** Tolerances too tight for the asymptotic expansions (log and finite-δ corrections). The post hoc checks pass with the next-order terms.
  - The first post hoc run itself had a code defect: unsorted quadrature split points gave a negative ΔP and P1 F. It is recorded as `posthoc_first_run_P1`.
- **E232d F, E232e F.**
  - **d:** the decisive test. Selection did not freeze without radiation, so H35-1 is falsified as registered.
  - **e:** my tail-force prediction (heavy favoured) was wrong.
- **E232 narrow-sink calibration F (6 %).** That run is supporting evidence only.
- **E232a.** The packet-removal half of the calibration passes by construction (the packet starts in the bulk). Only the wall-speed half is informative.
- **E233a F.** Design defect: the 64-wide heavy strip vanished before the fit window ended. Post hoc refit passes.
- **E233b T, low power.** The 2D quench box (256) is too small: 5 of 12 runs end ≥ 99 % one phase, and the SYM SE is 0.23.
- **E237a T only literally.** It is coded as "no exact single domain". Near-homogeneous 2D runs are reported alongside it.
- **E238d F.** Finite-J tolerance too tight; the corrections are O(J²) (post hoc).
- **E239b F.** t/K = 100 too small for N = 7, 8. The direction is right in every case, and at t/K = 1e4 all exceed 0.99998.

---

## 6. QGC integration (lineage separate)

- **Principal CP10-A.**
  - Reproduced independently: switch-count formula, detailed balance, N = 40 values, projected boson model.
  - Not reproduced: the principal's analytic large-ratio bound. It is proved within the projected model and not re-proved here.
- **Extended.**
  - Finite-J full model (N = 6): the quantum fragmentation enhancement is perturbative.
  - Particle statistics and N = 7, 8.
- **Agreements with the principal's CP10 qualifications.**
  - QGC94: "C3 + C3 is not all disconnected graphs".
  - QGC96: changes hopping and feedback together; needs factorial controls. Our G-independent hopping control (E239d) is one such control.
  - QGC91: errors scale as dt², not dt. Not re-run (source not supplied).
- **Not done.**
  - QGC CP10 source audit: source not supplied.
  - QGC107–109: not supplied.
  - QGC originality audits (switch-graph, symmetry reduction, many-body reconstruction): they belong to QGC.

![CP35 QGC](../../FIGURES/CLAUDE-DNUM-CP35_qgc.png)

---

## 7. Consistency / admissibility / observational relevance

| Item | Mathematically consistent | Physically admissible | Observationally relevant |
|---|---|---|---|
| E229 equilibrium identity | proved | classical 1D bath | none directly |
| E230 3D thermal ΔP | textbook | free fields; interactions and renormalisation qualify it | early-universe phase competition (conditional) |
| E232 selection without radiation | numerical | 1+1, classical | none |
| E234 R_c | thermodynamic | classical lattice; cutoff-dependent ΔP in 2D | sets the domain size needed for growth |
| E235/E236 | analytic | order-of-magnitude, established physics | degenerate vacua → domain-wall problem (observationally excluded unless removed) |
| E238/E239 | exact (finite N) | graph toy models, no spacetime | none |

---

## 8. Hypotheses (VO18 H35-x)

| Hypothesis | Status after CP35 | Basis |
|---|---|---|
| H35-1 radiation pressure independently drives selection | **falsified as registered** (1D): not necessary; contributes speed | E232 |
| H35-2 wall curvature prevents macroscopic selection in higher dimensions | **falsified above R_c** (2D lattice); true below R_c | E234 |
| H35-3 thermal free-energy differences predict competition | **supported** (direction and R_c; drift within 0.81–1.10 post hoc) | E229, E230, E233, E234 |
| H35-4 gravitational expansion changes selection | **not supported** for degenerate vacua in a common bath (N_δ ≈ 0.008); expansion ends growth (R/R_c ∝ 1/a) | E235, E236 |
| H35-5 matter-dependent geometry persists beyond small networks | open; holds to N = 8; depends on statistics and particle number | E239 |
| H35-6 coupled matter and geometry generate differentiated environments | toy model only; no spacetime | E239, E240 |
| H35-7 no tested mechanism establishes complete physical cosmogenesis | **stands** | E241 |

**New hypothesis H35-1b.**
- Claim: emission from excitations localised on the walls (shape mode ω_s = 1.219 < m_L; continuum band m_L < ω < m_H open only on the light side) produces recoil into the heavier vacuum.
- Test (OQ-145): remove wall-localised excitations while keeping translation. If selection stops, H35-1b survives.

---

## 9. Originality

- E242: 89 rows. CP35 adds 10 rows:
  - 2 withdrawals;
  - 3 textbook / established;
  - 3 applications;
  - 2 QGC reproductions.
- "Potentially original" stays at **9**.
- Radiation-pressure environmental selection is **not** claimed (principal-reported prior art: Romańczukiewicz 2017, unread here).
- The QGC switch-graph and reconstruction results are left to QGC's own audit.

## 10. Open questions

- **OQ-142 resolved.** E232: selection persists without bulk radiation.
- **OQ-145 (new).** Mechanism of radiation-free selection (H35-1b).
- **OQ-146 (new).** Einstein–scalar (spherical or 3+1) simulation with constraint monitoring and Israel matching.
- **OQ-147 (new).** 3D lattice: quantum vs classical ΔP, interacting thermal masses, R_c with σ(T).
- **OQ-148 (new).** Hamma-type link–boson exchange model. Needs the source text and QGC107–109.
- **OQ-139 updated.** 2D done (E233/E234); 3D and gravitating still open.

## 11. Missing inputs

- **MS 77 (updated).** Romańczukiewicz 2017; Hamma et al. 2010 (arXiv:0911.5075); Konopka 2008; Dolan–Jackiw / Kapusta; Vilenkin and Ipser–Sikivie; ZKO 1974. All unread; hosts unreachable.
- **MS 78.** QGC CP10 source package; QGC107–QGC109.
- **MS 76 resolved.** The Principal P34-A package was supplied in this handoff.
