# C07 — Audit of the CP06 synthesis addendum; Directive 12 results (E29, E30, P01 v0.2)

Date 2026-12-05. Class key: PA prior art · AN analytic · CV computationally verified · CS conditionally supported ·
RF refuted · SP speculative · ER erratum.

## C07-1 · Addendum numbers

| Statement | Recomputed | Verdict |
|---|---|---|
| Sgr A* stock 2.083×10⁵³ J; ceiling 5.575×10²⁴ W (95.83π, 300 K); 1.184×10²¹ yr; 8.45×10⁻¹¹ % per Gyr | 2.082×10⁵³ J; 5.58×10²⁴ W; 1.18×10²¹ yr; 8.4×10⁻¹¹ % | **VERIFIED** |
| 2.91× at T_bg/T = 0.9 | 1/(1 − 0.9⁴) = 2.908 | **VERIFIED** |
| "A stock does not prescribe a rate; a slow civilisation can stay within the ceiling" | correct. C06S §2a stated stock-processing times, not a requirement to consume the stock | **ACCEPTED**. E29-C restates H31 as rates |
| "Larger holes comparatively better at combining the functions" | t ∝ 1/(MT⁴) | **VERIFIED** for the stock/sink ratio. In absolute throughput, M87* at 300 K supports ≈ 5×10⁴ L☉ of useful output (η = 0.6) |
| Multiobjective comparison instead of one metric | — | **AGREED**. Energy per unit infrastructure mass was proposed as one axis; E30 reports physical axes only and no costs |

## C07-2 · H35 environmental radiative contrast (E29-A, E29-B)

**(a) The hole's sink is worth exactly one ideal dark-sky radiator of area 4⟨A_shadow⟩ (AN).** P_sink = 4σT⁴⟨A_sh⟩
(108π r_g² = 339 r_g² Schwarzschild, 301 r_g² at a = 0.998). The open-sky radiator area that rejects the same heat is
therefore 0.24 × the area of a sphere at 10 r_g, at every mass and temperature (E29-C). The shadow adds value only when
the sky offers no comparably dark étendue.

**(b) GR makes the contrast real for deep static radiators (AN + CV).** A static observer at r sees the shadow (half-angle α,
sin α = √27√f/r, obtuse for r < 3) and the remaining sky blueshifted to T_∞/√f. Net cooling (units of σT⁴, plate facing
the hole vs facing away):

| r / r_g | T_∞/T | shadow sky fraction | facing hole | facing away |
|---|---|---|---|---|
| 3 | 0.8 | 0.50 | 1.00 | −2.69 (heats) |
| 4 | 0.8 | 0.30 | 0.74 | −0.64 |
| 6 | 0.9 | 0.15 | 0.26 | −0.48 |
| 10 | 0.8 | 0.057 | 0.50 | 0.36 |
| 30 | 0.9 | 0.007 | 0.27 | 0.25 |

In a bright isotropic environment, deep static plates can cool only by facing the hole. The shadow covers 1 %, 10 %, 25 % and
40 % of the local sky at r = 25.0, 7.40, 4.45 and 3.41. Static hovering costs (CP02) and orbital aberration (not computed)
apply.

**(c) Real environments are rarely bright in the radiator's own band in every direction (CV; order-of-magnitude inputs).**
Spectrally selective radiators (emissivity 1 only within the band holding 90 % of their own emission: 6.3–41.5 µm at 300 K,
1.9–12.5 µm at 1000 K) reject out-of-band light. This is the principle of terrestrial daytime radiative cooling.

| Environment (assumed parameters in E29) | 300 K black: absorbed/emitted | 300 K selective | in-band dark sky |
|---|---|---|---|
| Interstellar field | 2×10⁻⁸ | 6×10⁻¹¹ | 100 % |
| 1 AU from a Sun-like star | 0.74 | 0.0023 | ≈100 % |
| Nuclear star-cluster core (4×10⁷ L☉ in 4 pc) | 1.3×10⁻⁴ | 1×10⁻⁶ | 100 % |
| Sgr A* RIAF at 100 r_g (submm-dominated) | 10.7 | 0.0020 | ≈100 % |
| AGN (10⁸ M☉, 0.1 L_Edd) inside the dust cavity | 494 | 34 | 50 % (polar cone) |
| Just above a thin AGN disk at 30 r_g (T ≈ 4×10⁴ K) | 1.5×10⁸ | 1.6×10³ | 50 % |
| Hypothetical dusty enclosed nucleus (400 K, 99 % cover) | 3.1 | 2.8 | 1 % |

**Verdict on H35: CONDITIONAL, narrow.** For the shadow to be needed, the sky must be bright *in the radiator's band* in
nearly every direction, so that dark étendue is scarcer than the shadow's. That happens only in optically thick,
mid-IR-bright, almost enclosing environments within ~25 r_g, where the shadow exceeds 1 % of the sky. None of the modelled
natural environments meets this:
- Starlight, synchrotron and disk UV are out of band or directional.
- The AGN cavity keeps a dark polar cone.

The quiescent environments the synthesis expected to help (nuclear clusters, RIAFs) give **no** shadow advantage once
radiators are spectrally selective and shaded. The environmental parameters are assumptions, flagged per row in E29.

## C07-3 · H31 revised as rates (E29-C)

Shadow-cooled steady operation (waste heat entirely into the hole's captured channels, η = 0.6):

| Host | 300 K useful output | 1000 K | 3000 K | stock lifetime at that rate |
|---|---|---|---|---|
| 10 M☉ | 4.5×10¹³ W | 5.6×10¹⁵ W | 4.5×10¹⁷ W | 2×10²²–2×10²⁶ yr |
| Sgr A* | 0.022 L☉ | 2.7 L☉ | 219 L☉ | 5×10¹⁶–5×10²⁰ yr |
| M87* | 5.0×10⁴ L☉ | 6.2×10⁶ L☉ | 5.0×10⁸ L☉ | 3×10¹³–3×10¹⁷ yr |

The stock never binds; the sink rate always does. Any coupled plant larger than these numbers must reject most of its heat
to open sky. Its shadow share is ≤ 4⟨A_sh⟩ / (total radiator area). **H31 survives** as "the hole supplies energy; the shadow
is a bounded, environment-dependent bonus radiator worth 4⟨A_sh⟩". It does not survive as a source–sink synergy that
scales with the plant.

## C07-4 · H36 functional separation (E29-D, E28-C)

**Power and waste heat do not transport alike (AN).**
- Low-entropy power can be beamed with apertures of about √(λd): 5.5 km over 10⁻³ pc and 176 km over 1 pc at 1 µm.
- Waste heat cannot be beamed. By étendue conservation, a remote radiator's share into a hole is its cos-weighted shadow
  fraction ≈ 27 (r_g/D)²: 2.7×10⁻⁵ at 1000 r_g.
- Heat carried in matter moves only 10⁻¹¹ to 3×10⁻¹¹ of the carrier's rest energy, so dumping heat carriers into the hole
  costs ~10¹¹ times the heat disposed, unless carrier mass-energy is itself harvested.

**Consequence.** Separating functions means **remote factories reject heat locally to the sky**. The shadow is usable only by
radiators within tens of r_g. H36 is therefore **compatible with** the C07-3 picture: extraction near the hole, work and
rejection far away, and the shadow as a local bonus near the extraction machinery only. **CS.**

## C07-5 · Energy acquisition (E30)

| Route | Energy per unit mass | Class |
|---|---|---|
| H → He fusion | 0.00712 of fuel mc² (exact) | AN |
| H → ⁵⁶Fe (complete) | 0.00892 | AN |
| Sun, 10 Gyr main sequence | 6.8×10⁻⁴ of M☉c² | lit L☉ |
| Thin-disk accretion (Novikov–Thorne 1 − E_ISCO) | 0.057 (a = 0), 0.082, 0.156, 0.321 (0.998) of fuel | AN |
| — vs fusion of the same gas | 8.0×–45× | AN |
| Penrose single-particle maximum | 0.207 | PA |
| BH rotational stock | 3.4 %, 15.3 %, 27.1 %, 29.3 % of Mc² | AN |
| 1.4 M☉ neutron star at 716 Hz | 0.40 % of Mc² | lit I |
| Superradiant amplification, BZ efficiency | not recomputed (literature) | — |

Power per unit central mass: the Sun gives 1.9×10⁻⁴ W/kg. Eddington (Thomson) gives 6.32 W/kg for accreting holes and,
approximately, for the most massive stars. Feeding at Eddington needs 2.2×10⁻⁸ M☉ yr⁻¹ per M☉ (η = 0.1), a Salpeter time
of 50 Myr. A natural jet of ~10³⁷ W would take 5.6×10¹¹ yr to drain M87*'s spin (a = 0.9).

**Reading.** The black-hole advantage is **fuel efficiency (8–45× fusion) and a one-shot rotational stock (up to 400× a
Sun-like star's lifetime output per unit central mass)**. It is not power density: both are Eddington-capped. The binding
constraints are gas supply, collector access and conversion machinery. Break-even surface (no invented costs):
BH accretion infrastructure wins iff η_BH Ṁ_avail c² / m_infra,BH > L★ / m_infra,★.

## C07-6 · Not executed in this checkpoint

- Item 8: dynamical encounters and material delivery for nested networks.
- Item 9: an H34 test against WORK H24 data (WORK data are not in this repository).
- Item 11: the Fermi population model.
- Superradiance and BZ recomputation.
- Orbital (non-static) radiators in E29-A.
- A systematic novelty review. One scoped extended search found no precedent for the captured-ray threshold (§P01).
