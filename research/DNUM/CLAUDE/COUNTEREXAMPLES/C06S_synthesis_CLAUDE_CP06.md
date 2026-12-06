# C06S — Audit of "DNUM collective synthesis — CLAUDE CP06" and first screens for H31–H34 (E28)

Date 2026-12-05. Evidence: `DATA/E28_synthesis_cp06_checks.json`. Class key as in C06.

## 1. Numbers in the synthesis

| Synthesis statement | Recomputed | Verdict |
|---|---|---|
| 10⁹ M☉, 300 K, 1 %, Class I: 3.398×10²⁷ W, 8.877 L☉, 33.98 Type II | 3.400×10²⁷ W; 8.88 L☉ (L☉ = 3.828×10²⁶ W); 34.0 × 10²⁶ W | **VERIFIED** (constants-level difference) |
| Switch options: combined, restricted, Kerr 0.998 | ×112/108, ×109/108, ×95.83/108 → 3.53, 3.43, 3.02 ×10²⁷ W at 1 % | consistent |
| Sgr A* E_rot at a* = 0.998 | 2.082×10⁵³ J (f_rot = 0.2709) | **VERIFIED** (= E24) |
| 10 % at 10³⁶ W lasts 6.591×10⁸ yr; K = 3.0 | 6.598×10⁸ yr (Julian year); K = (36 − 6)/10 = 3.0 | **VERIFIED** (0.1 %, constants) |
| "Max extractable rotational stock 29.3 %" | 29.29 % at a* = 1; 27.09 % at the Thorne limit 0.998 | correct as a supremum; quote 27.1 % for astrophysical holes |
| Inspiral 5.6×10⁵ → 5.6×10⁹ yr | 5.64×10⁵ (100 r_g) → 5.64×10⁹ yr (10³ r_g) | **VERIFIED** |
| Satellite capacity "~ of the host" (value missing in the text) | (10/4.3×10⁶)² = 5.4×10⁻¹² | fill in 5×10⁻¹² |
| Lineage history: E22–E25 / C05 never lost | on PR #11 since 2da7a41 | **CORRECT** |
| P01 status | agrees with CLAUDE CP06 | **CORRECT**; also missing in the text: the near-extremal limit is 1/√3 |

**Qualifications to keep attached to the capacity widget.**
- The 108π Class I ceiling is approached only by emitters at large radius that fill every captured channel. That means
  radiator area growing like r², fully occluding the hole's sky.
- The "1 % utilisation" therefore hides an area and mass cost that the widget does not price.
- These numbers are **Killing power into captured channels**. They are not net disposal against a non-zero background (see §2c).

## 2. H31 coupled source–sink: first screen

(a) **The scales do not match (AN).** The sink ceiling is P_sink ≤ 112π σT⁴ r_g², which grows as M². The rotational stock is
f_rot Mc², which grows as M. If all waste heat must pass through the hole's own captured channels, the time to process the
stock is t = f_rot Mc² / P_sink ∝ 1/(M T⁴):

| Host | T = 300 K | T = 3,000 K | T for a 1 Gyr cycle |
|---|---|---|---|
| 10 M☉ | 4×10²⁶ yr | 4×10²² yr | 7.7×10⁶ K |
| Sgr A* | 1.0×10²¹ yr | 1.0×10¹⁷ yr | 3.0×10⁵ K |
| M87* (6.5×10⁹ M☉) | 6.7×10¹⁷ yr | 6.7×10¹³ yr | 4.8×10⁴ K |

At any material-compatible temperature the horizon sink is **rate-limited, not stock-limited**, by 8–20 orders of magnitude.
A coupled plant can process only a negligible fraction of its own rotational stock through its own horizon. The coupling
therefore holds only if most waste heat goes to the open sky. That decouples the two functions H31 means to combine.

(b) **Corollary.** H31 can survive only in a form where the hole supplies energy and the sink is used selectively:
- for the coldest, lowest-entropy stage of the waste stream;
- or where the open sky is unavailable (c).

(c) **The black-sky advantage is background suppression only (AN).** Per unit étendue, a radiator at T gains
1/(1 − (T_bg/T)⁴) by facing the shadow instead of an ambient sky at T_bg:
- 1.0000 at T_bg/T = 0.01, the interstellar case for 300 K radiators;
- 1.07 at 0.5;
- 2.9 at 0.9;
- 25 at 0.99.

In ordinary interstellar space the hole's shadow is not meaningfully darker than the sky. The sink advantage exists only in
**bright environments**, such as galactic nuclei lit by stars or accretion flows, where T_bg approaches the radiator
temperature. This is the same physics behind Opatrný et al. and Hsiao et al. The capacity widget, which measures gross
captured power, should not be read as a disposal advantage.

**H31 falsification criterion (proposed).** H31 is refuted for a given environment if
P_sink,BH × [gain(T_bg/T) − 1] × (value of avoided radiator area) < the access cost of placing radiators that face the shadow,
over the plant lifetime. It is supported only where T_bg/T ≳ 0.8 and the hole subtends a non-negligible solid angle.

## 3. H32–H34: classification and proposed falsification criteria

| Hypothesis | Prior screens that already bound it | Proposed falsification criterion | Status |
|---|---|---|---|
| H32 machinery, not habitation | E27-I1: no Landauer gain from depth; E24: break-even m_g,BH ≤ m_g,★(4Γ − 1)/3; E27-I2: dilation ≤ 10.8× | Refuted for any function whose output is computation or work delivered to infinity, unless it uses a non-Tolman cold sink or the rotational stock directly | **CS**: reduces to "put extraction hardware deep, everything else far". This is H17 restated, not new |
| H33 mass-specialised network | NEON CP06 spin-specialisation (mechanisms SP); E27-I4 ring lifetimes | Refuted if inter-host transport costs exceed the specialisation gain. Diffraction-limited power beaming needs apertures D ~ √(λd): 1.8×10⁵ m at 1 µm over 1 pc, 5.5×10⁶ m over 1 kpc. Entropy cannot be beamed to a distant sink without first being converted to low-entropy radiation | **SP**; a cost model is needed |
| H34 natural infrastructure substitution | WORK H24 break-even: delivery > overhead/(extraction × availability) | Refuted per site if natural throughput × availability × conversion efficiency < built-infrastructure output at equal lifecycle cost. Test first on accretion-flow heating (H26 atlas, GRMHD variability) | **SP**; testable with existing WORK data |

## 4. Recommendations

- Agree with the synthesis's priority 1 (finish P01, no scope growth) and with consolidating the lineages (OQ-34).
- Revise priority 2: per §2a, "coupled rotational energy + entropy disposal" should be run as **energy-from-hole,
  disposal-mostly-to-sky, with the shadow used only where T_bg is high**. The first deliverable is a site-dependent
  T_bg map (galactic nucleus vs field) feeding the §2 criterion.
- The central question can be sharpened. A black hole beats a star only if (rotational or accretion energy delivered per unit
  infrastructure mass) × (lifetime) exceeds the stellar equivalent. Its sink is an advantage only in bright environments.
