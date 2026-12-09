# CLAUDE-DNUM CP42 — Natural-cosmogenesis report (Track B, separate)

**Lineage and scope**

- This report covers the Claude verification layer under VO24 §8. It is kept separate from Track A, and no Track B result bears on any engineering conclusion.
- **Model.** E297's 1D biased double-well quench in a *prescribed* scale factor a(t) = exp[c(1 − cos 2π(t − t_f)/P)], with c = ln(a_max)/2. It is a toy model:
  - the geometry is imposed;
  - there is no back-reaction;
  - nothing here is a cosmogenesis claim.
- **Observable.** df is the change in the light-vacuum fraction between t − t_f = 30 and 800. Arms are compared with STATIC by pairing on (seed, ±η).
- **Records.**
  - Pre-registration: `CLAUDE/VALIDATION/CP42_preregistration.md` (Track B). Mechanism candidates M1–M5 are in `CP42_analytic_constraints.md` D6.
  - Driver: `CLAUDE/EXPERIMENTS/E329_c200_modes.py`. Its `cycle` mode reproduces E297 bit-for-bit (E329-0: seed 6000, +1, df 0.50282… in both).

## 1. Registered results

| Test | Content | Registered prediction | Result | Verdict |
|---|---|---|---|---|
| E329a | Independent replication, seeds 7000–7015 × ±η (32 pairs) | F (selection, M4) | Δf = **−0.0416 ± 0.0072**, z = −5.8 | **T**: prediction failed |
| E330a | dt/4 on E297 seeds; within 2 combined SE of dt/2 (−0.044 ± 0.008) | — | **−0.0474 ± 0.0090** (energy residual ≤ 1.0e-5) | **T** |
| E322a | ≥ 3/8 neighbourhood arms significant with the same sign | F | **8/8 significant and negative** | **T**: prediction failed |
| E331a | CONST_A (a ≡ a_eff = 1.311) gives ≥ 50 % of the effect | — | 21 % (−0.0087 ± 0.0078, not significant) | **F** |
| E331b | FRICTION_ONLY (a ≡ 1, friction H(t)φ̇) gives ≥ 50 % | — | **160 %** (−0.0668 ± 0.0097, z = −6.9) | **T** |
| E331c | INVERTED (contraction first) has the same sign, > 2 SE | — | −0.0423 ± 0.0103 (102 %) | **T** |

**H42-5** (the C200_19 effect is a genuine, robust dynamical effect) = E329a ∧ E330a = **T**.

E322 neighbourhood (Δf vs STATIC, 16 pairs each):

| a_max \ P | 150 | 200 | 250 |
|---|---|---|---|
| 1.7 | −0.035 ± 0.011 | −0.030 ± 0.008 | −0.037 ± 0.013 |
| 1.9 | −0.045 ± 0.009 | (E329) −0.042 ± 0.007 | −0.068 ± 0.011 |
| 2.1 | −0.037 ± 0.007 | −0.056 ± 0.010 | −0.087 ± 0.014 |

**Post hoc** (`DATA/E329_posthoc_P100_P400.json`, labelled; it changes no verdict): on the new seeds, C100_19 gives −0.011 ± 0.008 and C400_19 gives −0.014 ± 0.007. Neither is significant.

## 2. Separating dynamics from selection effects and artifacts (VO24 §8)

| Hypothesis | Test | Outcome |
|---|---|---|
| M4: statistical selection (1 of 4 arms) | E329: independent seeds | **Rejected.** The effect replicates at z = −5.8 with the same size. |
| M5: numerical artifact | E330: dt/4; energy accounting | **Rejected.** dt/2 and dt/4 agree, and the energy residual is ≤ 1e-5. |
| M1: mean stretch (⟨a⁻²⟩) | E331: CONST_A | **Rejected** as the main carrier (21 %, not significant). |
| M2: Hubble-friction phase | E331: FRICTION_ONLY | **Supported.** Friction alone reproduces more than the full effect. |
| Expansion-first ordering | E331: INVERTED | Irrelevant. Contraction-first gives the same sign and size. |
| M3: sharp period resonance | E322 plus post hoc | **Not sharp.** The response is broad over P = 150–250 and weaker at 100 and 400: a window, not a line. |

**Conclusion.** The effect is a dynamical consequence of the time-modulated friction term H(t)φ̇:

- H(t) has zero mean over each cycle;
- E331b shows the friction term alone exceeds the full effect.

The geometric stretch partly *counteracts* it: CONST_A is small, and the full cycle gives less than friction alone.

The registered predictions I made (M4 selection, and E322a F) were wrong and are recorded as wrong.

## 3. Why the other E297 arms looked null

- **C100_19 and C400_19.** These are weaker real responses in the tails of the period window: on new seeds, −0.011 and −0.014, neither significant at 32 pairs. E297's +0.011 at P = 100 is consistent with seed noise around a small value.
  - At P = 400 only 2 cycles fit in TRUN = 800.
  - At P = 100 the friction alternates faster than the wall relaxation, so its effect is expected to average out. This is a hypothesis, not tested here.
- **C200_13.** a_max = 1.3 gives a friction amplitude of ∝ ln a_max = 0.26 against 0.64 at 1.9. The amplitude trend in E322 (|Δf| grows with a_max at P = 200 and 250) is consistent with a null at small a_max.
- **Heat-matched arms (E297).** HM_C200_19 gave −0.004, so matching the heat does not reproduce the effect. This agrees with a mechanism that depends on the *phase correlation* of the friction with the field dynamics, not on net energy input. The friction-work bookkeeping that would confirm this is proposed as E332 (CP43 plan).

## 4. What this is not

- **Not structural protection.** df < 0 means the light (bias-preferred) vacuum fraction grows *less* than in STATIC: domain conversion is slowed.
  - Per VO24 and the preserved negative **E303** result (CP41: distance-suppression "protection" is slowing only), slower evolution is kinetics. It is not protection, persistence or selection of structure.
  - No lifetime under matched-energy controls was measured.
- **Not geometry.** The carrier is the friction term, which also appears in a non-expanding a ≡ 1 model when imposed by hand (FRICTION_ONLY). The result says nothing specific about spacetime curvature. The scale factor is prescribed.
- **Not cosmogenesis.** It is a 1D prescribed-background toy model. No complete-cosmogenesis claim is made or authorised.

## 5. Alternative persistence mechanisms (VO24 §8)

These are addressed only as a plan (`CLAUDE/VALIDATION/CP43_plan.md`, P1):

1. friction-work energy bookkeeping (E332);
2. a stochastic-friction control with matched work (E333);
3. measurement-phase control (E334);
4. a period scan 50–600 (E335);
5. 2D (E336).

H42-7 (no persistent geometry from the existing graph architecture) is carried forward without retesting.

## 6. Records kept

- All runs are in `DATA/E329_independent_replication.json`, `E330_dt_quarter.json`, `E322_neighbourhood.json`, `E331_mechanism_controls.json` and `E329_posthoc_P100_P400.json`, with logs in `DATA/logs/*trackB*`.
- Earlier negative results (E303) are preserved unchanged.
- Figure: `FIGURES/CP42_trackB.png`.
