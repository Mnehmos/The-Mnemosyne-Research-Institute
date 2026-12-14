# FNE campaign log

## S000 (2026-12-13) setup
- Archive search: found PR #108 (branch claude/fne-fermionic-negative-energy @ eb1d7e9: cycle 1 + Campaign II falsification
  ledger), ERNEST CP084 (PR #101) and CP085 (PR #102), and this project's CP084 check. Not found: FNE-001..014,
  FNE-T01/T02, Campaign II reports, FNE-X. A separate running session ("Mnemosyne Research Archive review") is doing FNE-V
  referee work on PR #108 in its own clone (research/FNE/verification, unpushed at 03:43 UTC); it also lists those items as missing.
- Imported all of the above into archive/ (read-only). Ledgers seeded with imported claims at status IMPORTED.

## S001 (2026-12-13) full-Fock 4D bound
- Hypotheses H1.1-H1.4 written before computing. Ran X001-X008. Proof draft D001 (sandwich theorem).
- E0 = -6.824e-4 at unit widths (3 grids, 0.05%), 1.64x particle+antiparticle; pair coherence bounded (trace class), so
  divergence can only be many-particle; fixed-x_perp divergence linear in b cutoff (K007). Transverse scan: ~1/L^2 narrow,
  levels off wide (-4.55e-4 at L=6, pairs 64%). Boost cross-check 5 digits. Report sessions/S001.md, reports/S001.pdf.

## S002 (2026-12-13) CP084 preprint draft
- H2.1, H2.2 written first. X009-X011. ERNEST certificate re-verified by interval arithmetic (K008). Explicit two-fermion
  violation 1.80x (K009). T_uu = 0 argument re-derived (K010). Draft in preprint/ (md, tex, pdf, supplement). Not submitted.

## S003 (2026-12-13) CP085 audit and the exact energy-priced bound
- H3.1-H3.3 written first. CP085 re-derived by hand (K011). X012-X015. Exact infimum at fixed x_perp via Legendre duality (K012):
  CP085 holds with ratio 0.36-0.53; small-momentum limit is exactly CP085's pair constant C_p (K013); large-momentum constant 3.437e-4,
  CP085 66.9x loose there, matching PR108 (K014). Particle-only negativity at small momentum exponentially small (K015, corrects X012/X014).
  Report sessions/S003.md, reports/S003.pdf.

## S004 (2026-12-13) fluctuations of the optimal states
- H4.1-H4.4 written first. X016-X020. Exact Pareto noise lock Var S = mu^2 Var E (K016). Fixed x_perp: sub-vacuum noise, SNR <= 0.05 (K017).
  4D: exact minimizer unphysical (K018); finite-energy optimal states reach SNR 1 at E 0.083, 26.7 at E 2.4 with 2.7 particles (K019).
  Report sessions/S004.md, reports/S004.pdf.

## S005 (2026-12-13) full stress tensor of the optimal states
- H5.1-H5.3 written first. X021-X023. T_uu overlap verified with explicit spinors (K020). Optimal states are bidirectional along the axis up to
  E 0.47 and have negative smeared energy density at E 2e-4, but never omnidirectional; positive part in transverse pressure (K021, K022).
  Average over null directions = 4/3 energy density (K023). Report sessions/S005.md, reports/S005.pdf.

## S006 (2026-12-13) negativity in every null direction at once
- H6.1-H6.3 written first. X024, X024b. Minimax reduction to two moments (K024). A state negative in every null direction exists at every
  energy; at E 0.076 worst direction in [-5.457e-4, -5.424e-4], about 1/3 of the one-direction depth (K025). Round sampling: best weighting
  uniform, so the problem equals minimizing energy density, value (4/3) min T_tt (K026). H6.1 quantitative part failed narrowly.
  Report sessions/S006.md, reports/S006.pdf.

## S007 (2026-12-13) noise of the omnidirectional states
- H7.1-H7.3 written first. X025. Single-direction SNR saturates at 0.117 (round) / 0.098 (L = 1) along the minimax family; the direction
  average is sharp (SNR 59 at E 0.81) (K027, K028). Ring-average vs single-direction variance caught before claiming (CORRECTIONS).
  Report sessions/S007.md, reports/S007.pdf.

## S008 (2026-12-13) electron mass (T_vv)
- H8.1-H8.3 written first. X026. Mass enters T_vv only through the mass shell (K029). Infimum falls as exp(-2.1 m^2), pair dominated;
  single-particle negativity gone beyond m ~ 2 (K030). Boost covariance: only the invariant sampling size matters, beam energy can't
  help (K031). Electrons need zeptosecond Gaussian sampling (K032). H8.1 and H8.3 failed, H8.2 passed. Report S008.

## S009 (2026-12-13) simplified proofs and Lean 4 check of Papers I-IV draft 2.1
- Vario's ask: simplify the proofs and provide the work in Lean 4. Inputs archived in archive/papers-2.1/. X028, X029 re-derive the
  printed numbers (K033); one erratum, Paper I sec. 5 A12 formula missing a factor 2, value and certificate fine (K034). Lean project lean/,
  lake build passes with 0 sorry and standard axioms only (K035); simplified proofs for Paper I sign, Paper III Prop 3, Paper II shell
  identity (K036). Fock-space steps stay hypotheses. Report sessions/S009.md, reports/S009.pdf. x027_2d.py (unlogged) untouched.

## S010 (2026-12-13) CAR algebra and Fock space from scratch in Lean 4
- Vario's ask: formalize them all, build the Fock space and CAR algebra from scratch, rely on Mathlib. 11 new Lean files, 130 lemmas;
  lake build 0 sorry, standard axioms only (K037). Slater rule and CAR bounds now theorems (K038). Paper II, III bridges, explicit pair
  states, Dirac spinor identity (K039). Continuum kernel reduction and analytic asymptotics remain hypotheses or unformalized.
  Report sessions/S010.md, reports/S010.pdf.

## S011 (2026-12-14) remaining Papers I, II, IV steps in Lean 4
- Vario's ask: make sure everything is in Lean. 4 new Lean files, 80 declarations; lake build 6391 jobs, 0 sorry, standard axioms only.
  Paper IV Thm 2 proved on finite modes with all six former inputs derived (K040). Paper I kernel reduction Eqs. 4-6, spinor Eq. 2,
  Jacobian -2E proved (K041). Paper II sec. 5 lower bound via particle-hole CAR system (K042). Not in Lean: Eq. 3 to 4 measure
  substitution, continuum field, sec. 5 attainment, continuum analytic theorems. Report sessions/S011.md, reports/S011.pdf.

## S012 (2026-12-14) Paper I end to end in Lean, continuum CAR field; drafts 2.5 received
- Vario's ask: start the long continuum build. 3 new Lean files (PaperIMeasure, PaperIOrbital, ContinuumCAR); lake build 6397 jobs, 0 sorry, standard axioms only.
  Eq. 3 to 4 change of variables for any mass and Eq. 4 proved (K043); every Paper I orbital has Sexp = Q(c) < -9.5e-8, the kernel-reduction
  input of DiracBridge is gone, slater_rule is the only Paper I input left (K044); continuum CAR field over any inner-product space with CAR bounds,
  Slater states and density operator (K045). Report sessions/S012.md, reports/S012.pdf.
- Vario sent Papers II, III, IV draft 2.5 (no message). Saved in archive/papers-2.5/ with CHANGES-from-2.1.md: all 2.1 statements kept except
  Paper III Prop 2 -> Thm 3 (wider claim, tau^-1/4 example dropped); proof corrections in Paper III Thm 1 and Paper IV Thm 1; many new results.
  No Lean file affected.

## S013 (2026-12-14) build carried on against drafts 2.5
- 3 new Lean files, lake build 6403 jobs, 0 sorry, standard axioms: Paper II Prop 2 finite pairing (K046), joint-range convexity and
  pure-state replacement for Paper III Prop 4 / Paper IV Thm 2 remark (K047), Paper II Thm 4 field estimates and compression remainders (K048).
  Report sessions/S013.md, reports/S013.pdf.

## S014 (2026-12-14) Paper I continuum stress form, slater_rule proved
- 2 new Lean files (SecondQuant, PaperIStressForm), lake build 6415 jobs, 0 sorry, standard axioms: second quantization of any unbounded
  one-body form with cutoff-free Slater rule (K049); Paper I stress form on a dense domain of L^2(R^2), orbitals orthonormal, values
  Q(B+j), DiracBridge fully proved for every continuum CAR field (K050). Open: infinite Fock space (existence of such a field).
  Report sessions/S014.md, reports/S014.pdf.

## S015 (2026-12-14) Fock space over any inner-product space; Paper I on an actual field
- 4 new Lean files (FockField, PaperIFock, FockInfinite, PaperIContinuum), lake build 6463 jobs, 0 sorry, 157 axiom checks, standard axioms:
  finite-dimensional field from a basis and Paper I on a concrete finite Fock space (K051); antisymmetric Fock space over any complex
  inner-product space with positive Hermitian Fock form, CAR field and vacuum (K052); Paper I continuum theorems for that field over
  Dom in L^2 (K053). Open: Hilbert completion, T_uu distribution, Papers II-IV continuum theorems. Report sessions/S015.md, reports/S015.pdf.

## S016 (2026-12-14) Paper II sec. 5 attainment and zero-charge sector
- 2 new Lean files (PaperIIAttain, PaperIICharge), lake build 6467 jobs, 0 sorry, 170 axiom checks, standard axioms: the sec. 5 lower bound
  tr A^d - tr S_- is attained, so it is the exact minimum (K054); with A^e = A^d, B^T = -B a zero-charge state attains it (K055).
  Report sessions/S016.md, reports/S016.pdf.

## S017 (2026-12-14) Paper II Prop 2 in every integer charge sector
- 3 new Lean files (PaperIISpectator, PaperIISpectatorFinite, PaperIIProp2), lake build 6481 jobs, 0 sorry, 178 axiom checks, standard
  axioms: Riemann-Lebesgue for translated spectator packets (K056); spectator formula, definite charge abs(sigma) - abs(tau), cross means
  vanish (K057); every charge sector reaches the neutral ground value as spectators move away (K058). Assumed: spectator entries come
  from Paper II kernel (1)-(2), not yet in Lean. Report sessions/S017.md, reports/S017.pdf.

## S018 (2026-12-14) Paper II kernels (1)-(2); Prop 2 with the actual kernels
- 2 new Lean files (PaperIIKernel, PaperIIProp2Kernel), lake build 6485 jobs, 0 sorry, 191 axiom checks, standard axioms: Fourier transform
  of the sampler, kernels (1)-(2), symmetries and continuity (K059); packet matrices Hermitian/antisymmetric and Prop 2 in every charge
  sector with these kernels, entries absolutely convergent (K060). Open: spin-sum substitution, m = 0, cofinality.
  Report sessions/S018.md, reports/S018.pdf.

## S019 (2026-12-14) Paper II Thm 2, timelike plane with oblique direction; kernel prefactor fixed
- Correction: S018 kernel prefactor off by sqrt(E_p E_q); fixed in PaperIIKernel, downstream unchanged (CORRECTIONS.md).
- 3 new Lean files (PaperIIThm2Tools, PaperIIThm2Box, PaperIIThm2Timelike), lake build 6493 jobs, 0 sorry, 205 axiom checks,
  standard axioms: plane Fourier factor, continuity modulus, box estimate, kernel perturbation, two-packet orbitals (K061);
  Thm 2 for measures carried by a timelike plane with n.nu != 0: form unbounded below on continuous compactly supported orbitals,
  and charge-one Fock states with stress mean <= -M (K062). Open: null, tangent, spacelike planes, rates table.
  Report sessions/S019.md, reports/S019.pdf.

## S020 (2026-12-14) Paper II Thm 2, null plane with non-tangent direction
- New Lean file PaperIIThm2Null: null-plane Fourier factor, light-cone coordinates for E and lambda, two-centre assembly,
  Thm 2 for measures carried by a null plane with n.e != 1 (K063) and the charge-one Fock state version. lake build 6495
  jobs, 0 sorry, 214 axiom checks, standard axioms. Open: tangent cases, spacelike plane, positive width and rates table.
  Report sessions/S020.md, reports/S020.pdf.

## S021 (2026-12-14) Paper II Thm 2, spacelike plane
- New Lean file PaperIIThm2Space: quadratic bound on the negative-part trace, pair-state bound from the attained ground
  state, pair-kernel perturbation, time-slice Fourier phase, Thm 2 for measures carried by x0 = c (K064). lake build 6497
  jobs, 0 sorry, 222 axiom checks, standard axioms. Finding: tangent cases need anisotropic packets in adapted
  coordinates (isotropic boxes give deficits that scale away). Report sessions/S021.md, reports/S021.pdf.
## S022 (2026-12-14) Paper II Thm 2, null plane, tangent null direction
- New Lean file PaperIIThm2Tangent: light-cone geometry, relative kernel bound, two-box orbitals with deficit
  (I^2/J) a0^3/(C(m^2+q^2)), log-divergent transverse lattice sum, Thm 2 for the tangent null direction with a filled
  Slater state (K065). lake build 6499 jobs, 0 sorry, 229 axiom checks, standard axioms. Corrects S021's claim that
  isotropic packets cannot do the tangent cases (null case done with them). Report sessions/S022.md, reports/S022.pdf.
## S023 (2026-12-14) Paper II Thm 2, timelike plane, tangent null direction
- New Lean file PaperIIThm2TangentTL: plane phase shift, equal-energy centres with lambda = a0, 2a0, box pair with
  deficit (I^2/J) a0^2/(12 C E), harmonic sum over energies L(j+1), Thm 2 for the timelike tangent case with a filled
  Slater state (K066). All zero-width cases of Thm 2 now machine-checked. lake build 6501 jobs, 0 sorry, 235 axiom
  checks, standard axioms. Report sessions/S023.md, reports/S023.pdf.
## S024 (2026-12-14) Paper II Thm 2 at positive width: timelike plane, oblique null direction, lower rate l^-4
- New Lean file PaperIIRates: Gaussian widening (transform factor, modulus bound uniform in l), reusable Slater packing
  lemma, two-centre rate estimate, lattice of T^3 pairs with T ~ |n.nu|/l; Thm 2 lower rate D >= K/l^4 (K067).
  Upper bound needs Thm 1. lake build 6669 jobs, 0 sorry, 242 axiom checks, standard axioms. Report sessions/S024.md,
  reports/S024.pdf.
## S025 (2026-12-14) Paper II Thm 2 at positive width: spacelike plane, lower rate l^-4
- New Lean file PaperIIRatesSpace: Ky Fan bound via orthonormal vectors, many-pair state with summed pair gains,
  time-Gaussian transform, lattice separation, box bounds at a centre; Thm 2 spacelike lower rate D >= K/l^4 (K068).
  Upper bound needs Thm 1. lake build 6671 jobs, 0 sorry, 248 axiom checks, standard axioms. Build-tool crash (lake
  stack overflow from duplicated module-system warnings) fixed with allowNonModules = true. Report sessions/S025.md,
  reports/S025.pdf.
## S026 (2026-12-14) Paper II Thm 2 at positive width: null plane, oblique null direction, lower rate l^-3
- New Lean file PaperIIRatesNull: general-deficit null estimate, light-cone centre geometry, one-pair estimate at
  positive width, separation of stacked light-cone sheets; Thm 2 null oblique lower rate D >= K/l^3 with T^4 ~ l^-2
  pairs (K069). Upper bound needs Thm 1. lake build 6673 jobs, 0 sorry, 254 axiom checks, standard axioms. Report
  sessions/S026.md, reports/S026.pdf.
## S027 (2026-12-14) Paper II Thm 2 at positive width: null plane, tangent null direction, lower rate l^-1
- New Lean file PaperIIRatesNullTan: tangent box pair at positive width, tangent centres equal the S026 light-cone
  centres, T^4 pairs on stacked sheets; Thm 2 null tangent lower rate D >= K/l (K070). Upper bound needs Thm 1. lake
  build 6675 jobs, 0 sorry, 258 axiom checks, standard axioms. Report sessions/S027.md, reports/S027.pdf.
## S028 (2026-12-14) Paper II Thm 2 at positive width: timelike plane, tangent direction, lower rate l^-2
- New Lean file PaperIIRatesTLTan: timelike-tangent centre with transverse momentum, one-pair estimate at positive
  width, three-way lattice separation; Thm 2 timelike tangent lower rate D >= K/l^2 with T^4 ~ l^-4 pairs (K071).
  All five lower-rate entries of the table now proved. Upper bounds need Thm 1. lake build 6677 jobs, 0 sorry, 262
  axiom checks, standard axioms. Report sessions/S028.md, reports/S028.pdf.
## S029 (2026-12-14) Paper II Thm 1, finite-mode skeleton
- New Lean file PaperIIThm1CAR: rank-one stress = normal-ordered window square, two-sided bounds -|y|^2 <= <:O*O:> <= |x|^2,
  integrated over window labels, Bessel in L^2; any windowed positive representation gives stress mean >= -C with C
  independent of orbitals and state (K072). Paper's Fourier identity and C < infinity not proved. lake build 6679 jobs,
  0 sorry, 270 axiom checks, standard axioms. Report sessions/S029.md, reports/S029.pdf.
## S030 (2026-12-14) Paper II Thm 1 window identity: numerical test passed, short proof
- code/s030_window_identity.py: 4D quadrature, correlated Gaussian and lopsided non-Gaussian windows, identity holds off
  shell to 1e-10 (N 32); controls (V halved or dropped) fail by 7% to 300%. Paper proof reduced to second moments of the
  even function Phi(eta) = g^(eta - d/2) g^(-eta - d/2) (K073). Not yet in Lean. Report sessions/S030.md, reports/S030.pdf.
## S031 (2026-12-14) Paper II Thm 1 window identity proved in Lean
- New Lean file PaperIIThm1Fourier: Parseval with modulation, Fourier rule for derivatives, even-weight moment formula,
  centred window pair; window_identity: the joint (X, xi) integral of w S against the character and the momentum weight
  equals M(r, d) (int g^2 e(<X,d>))^2 for any real Schwartz window, any finite set of directions, off shell (K074).
  lake build 6865 jobs, 0 sorry, 277 axiom checks, standard axioms. Report sessions/S031.md, reports/S031.pdf.

## S032 (2026-12-14) Paper II Thm 1 linked to the paper's kernels in Lean
- New Lean file PaperIIThm1Link: light-cone coordinates, mode factor, kernel_A/D/B reproduce Aker, -Aker, Bker exactly
  from the window identity; fubini_rank swaps integrals; thm1_kernels gives Theorem 1 with the Proposition 2 packet
  matrices, given convergence hypotheses and a measure F matching the overlap square (K075).
  lake build 6867 jobs, 0 sorry, 286 axiom checks, standard axioms. Report sessions/S032.md, reports/S032.pdf.
- Window measure file PaperIIThm1Window: Fw = law of Xs(X+Y), Fhat_Fw discharges the F hypothesis, Fw_prob, thm1_window
  (only convergence hypotheses remain). lake build 6869 jobs, 290 axiom checks, 0 sorry.

## S033 (2026-12-14) Paper II Thm 1: convergence reduced to C finite in Lean
- PaperIIThm1Conv: window measurability, generic overlap majorants, windows in L^2, thm1_conv (side conditions follow
  from per-orbital bounds plus C finite).
- PaperIIThm1Orbital: |s| <= (1+|xi|)^3 G(X) with G integrable, shell left inverse with 5x distance bound, uniform
  Schwartz bound, weighted Cauchy-Schwarz, hK_Ve/hK_Vd for orbitals with int |psi|^2 (1+|p|)^3 finite; thm1_moment:
  Theorem 1 with only C finite assumed (K076). lake build 6873 jobs, 312 axiom checks, 0 sorry.
  Report sessions/S033.md, reports/S033.pdf.

## S034 (2026-12-14) Paper II Thm 1 complete in Lean: C finite
- CCore: core shell bound 4a/E^3 s- H <= w Kc(m) ((1+kappa)(1+zeta))^10; bounded energy and large energy (s < 0 forces
  small a, u, v) cases.
- PaperIIThm1C: s in coordinates and odd, frame weight integrable, momentum shear measure preserving, pointwise
  majorant, iCV_of_moments (C finite), thm1_full (Theorem 1, no assumption on C) (K077).
  lake build 6877 jobs, 323 axiom checks, 0 sorry. Report sessions/S034.md, reports/S034.pdf.

## S035 (2026-12-14) Paper II isotropic upper rate in Lean
- CCoreU: mass-uniform core bound (constant 2557294092, factor 1 + 1/E^2) for 0 <= m <= 1.
- PaperIIThm1U: |p|^-2 (1+|p|)^-2 integrable in 3D, frame weight <= (1+|p|)^-2, C_le_uniform (C_m(g) <= Kbar(g) for 0 < m <= 1).
- PaperIIDilation: exact dilation identities, C_dilate: C_m(g_r) = r^-4 C_{rm}(g).
- PaperIIRatesUpper: rate_upper_dilate, Re<stress> >= -(r^-4) Kbar(g) for width r, r m <= 1 (K078).
  lake build 6893 jobs, 337 axiom checks, 0 sorry. Report sessions/S035.md, reports/S035.pdf.

## S036 (2026-12-14) Paper II upper rate for mixtures of translates
- PaperIIMixture: mix F0 nu, Fhat_mix, plane-wave twist of orbitals, Amat_mix/Bmat_mix (Fubini), stress as real part of a linear functional, mixture_lower.
- PaperIIRatesMix: kernel integrability for windows (intA_Fw, intB_Fw), rate_upper_mix: same -(r^-4) Kbar bound for any mixture of translates of the width-r window (K079).
  lake build 6897 jobs, 345 axiom checks, 0 sorry. Report sessions/S036.md, reports/S036.pdf.

## S037 (2026-12-14) Paper II boost covariance in Lean
- PaperIIBoost: line boost keeps dx/E, 3D boost Bc keeps d^3p/E (lintegral_Bc).
- PaperIIBoostCov: spacetime boost Lam preserves Minkowski pairing, P4_Bc, Fhat_map, boosted null direction (sK, nK), Aker_Bc/Bker_Bc.
- PaperIIBoostMat: invariant measure nu_E, Bc measure preserving, Amat_Bc/Bmat_Bc, inner_bψ.
- PaperIIRatesBoost: stress_Bc, Kbar_frame, orbital class of boosted orbitals, rate_upper_boost: -(sK^2 r^-4 Kbar) bound when the boosted window factorises (K080).
  lake build 6905 jobs, 363 axiom checks, 0 sorry. Report sessions/S037.md, reports/S037.pdf.

## S038 (2026-12-14) Gaussian windows and geometric upper rates (Lean)
- GaussSchwartz: Gaussian Schwartz map and its line derivatives.
- PaperIIGaussWindow: g0 in the Theorem 1 class (coefficient and moment bounds), Fourier side of its window.
- PaperIIGaussMeasure: Gaussian spacetime measures for any PSD covariance (exists_gauss).
- PaperIIRatesGauss: gauss_factor, rate_upper_gauss, null tangent l^-1, null any l^-3, timelike l^-2, isotropic mu^-2 (K081).
  lake build 6941 jobs, 382 axiom checks, 0 sorry. Report sessions/S038.md, reports/S038.pdf.

## S039 (2026-12-14) Paper II Thm 3 upper halves (Lean)
- PaperIIThm3Upper: exists_inplane, dom_time_c, thm3_null_upper (l^-1 (1+(1-n_z)/l)^2), thm3_time_upper (l^-2 (1+|n_y|/l)^2), uniform in n (K082).
  lake build 6943 jobs, 386 axiom checks, 0 sorry. Report sessions/S039.md, reports/S039.pdf.

## S040 (2026-12-14) Paper II Thm 4 finite layer (Lean)
- PaperIIThm4Finite: Nystrom L = R+ Pi R (0 <= L <= P, L = P on X, range in P X), dGamma monotone, Vrank_compress remainder, thm4_bracket (K083).
  lake build 6945 jobs, 396 axiom checks, 0 sorry. Report sessions/S040.md, reports/S040.pdf.

## S041 (2026-12-14) Paper III finite covariance realization (Lean)
- PaperIIICovariance: covariance_realized, covariance_iff, ph_covariance_realized (every 0 <= D <= I is a state's two-point matrix), K084.
  lake build 6947 jobs, 405 axiom checks, 0 sorry. Report sessions/S041.md, reports/S041.pdf.

## S042 (2026-12-14) Paper IV Thm 3 trace test, finite compression (Lean)
- PaperIVCrossing: greedy_bound, trace_test (c_L = 4K^2/L, trace <= 2K^2), norm_bound_of_trace, crossing_bound (K085).
  lake build 6949 jobs, 414 axiom checks, 0 sorry. Report sessions/S042.md, reports/S042.pdf.

## S043 (2026-12-14) Paper IV Thm 2 necessity, finite modes (Lean)
- PaperIVNecessity: State.mix, dilution, shift_re, slater_negative, trace_test_of_floor, pair_floor, pair_test,
  theorem2_necessary, theorem2_of_budget (K086). lake build 6951 jobs, 422 axiom checks, 0 sorry.
  Report sessions/S043.md, reports/S043.pdf.

## S044 (2026-12-14) Paper IV Prop 2, finite modes (Lean)
- PaperIVProp2: prop2_trace, Q_lower, Q_upper, cs_high, prop2_pair_of_J, prop2_J_of_pair, prop2_floor (K087).
  lake build 6953 jobs, 429 axiom checks, 0 sorry. Report sessions/S044.md, reports/S044.pdf.

## S045 (2026-12-14) Paper III Thm 1 necessity mechanism (Lean)
- PaperIIIDeficit: State.no_floor_of_scaling, symForm_eq, symForm_det, symForm_wit, eventually_form_le,
  no_floor_two_packet (K088). lake build 6955 jobs, 434 axiom checks, 0 sorry. Report sessions/S045.md, reports/S045.pdf.

## S046 (2026-12-14) Spectral cuts, Markov, energy-shift selection rule (Lean)
- SpectralCut: co, cut, parseval, energy, nsq_split, markov, selection, co_Y_cut, cut_Y_cut, Y_cut_eq_zero (K089).
  lake build 6957 jobs, 464 axiom checks, 0 sorry. Report sessions/S046.md, reports/S046.pdf.

## S047 (2026-12-14) Paper IV Thm 3 Slater one-row claim (Lean)
- PaperIVClaim: vecState, slVec, slaterFun_vec, Hop_shift, nsq_a_slater, a_slater_proj, energy_a_slater, markov_half,
  cut_a_low, nsq_cross, slater_claim, slater_claim_matrix (K090). Discharges the S042 claim hypothesis in content.
  lake build 6959 jobs, 503 axiom checks, 0 sorry. Report sessions/S047.md, reports/S047.pdf.

## S048 (2026-12-14) Paper IV Thm 3 necessity assembled (Lean)
- PaperIVThm3: ip_ext, cost_ext, norm_Clo, reindex, claim_holds, theorem3_bound, theorem3_trace (K091). The S042 claim
  hypothesis is discharged. lake build 6961 jobs, 515 axiom checks, 0 sorry. Report sessions/S048.md, reports/S048.pdf.

## S049 (2026-12-14) Paper II Thm 3 lower rates uniform away from tangency (Lean)
- PaperIIThm3Lower: thm3_null_lower_uniform (K/l^3 for all n with 1-<n,e> >= s), thm3_time_lower_uniform (K/l^4 for all
  n with |<n,nu>| >= kappa) (K092). lake build 6963 jobs, 517 axiom checks, 0 sorry. Report sessions/S049.md, reports/S049.pdf.

## S050 (2026-12-14) Paper IV Prop 6 on finite compressions, massive case (Lean)
- PaperIVProp6: factor, rootPos (+ form_le, hs_rootPos, rootPos_symm, rootPos_sq, hs_indep), prop6_decomp,
  prop6_converse, massive_trace (K093). lake build 6965 jobs, 532 axiom checks, 0 sorry. Report sessions/S050.md, reports/S050.pdf.

## S051 (2026-12-14) Paper IV Thm 4 (1), single-cap necessity on finite modes (Lean)
- PaperIVThm4: posTrace_le_hs, single_cap, single_cap_split; Fock side vac_cut, cut_create, one_particle (one-particle bound now proved),
  soft-band embedding lemmas, cross_soft, theorem4_single_cap: tr[C^+C - (24K0^2/L)E]_+ <= 4K0^2 from a cap-L bound K0 (K094).
  lake build 6967 jobs, 554 axiom checks, 0 sorry. Report sessions/S051.md, reports/S051.pdf.

## S052 (2026-12-14) Paper IV Prop 5 finite core (Lean)
- PaperIVProp5: pair_comm (PP^+ - P^+P = V - dGamma(R), CAR commutator), pair_upper/pair_lower, sd_triangle, prop5_core,
  prop5_finite: |sd(T) - sqrt V| <= 2||dGamma(A)Psi|| + 3||P Psi|| + sqrt(k<dGamma(H)> + ||P Psi||^2) when R <= kH (K095).
  lake build 6969 jobs, 574 axiom checks, 0 sorry. Report sessions/S052.md, reports/S052.pdf.

## S053 (2026-12-14) Paper IV Prop 4 necessity on finite modes (Lean)
- PaperIVProp4: high-particle number N_h and eigenvalue shifts, Z = N_h(N_h-1) kills the zero/one-high parts, orthogonality of the
  high-high pair vector, two_high_norm (norm^2 = V_high exactly), prop4_two_high: Var(T) >= V_high on every capped preparation (K096).
  lake build 6971 jobs, 598 axiom checks, 0 sorry. Report sessions/S053.md, reports/S053.pdf.

## S054 (2026-12-14) Paper IV Prop 7 and Prop 4 sufficiency, finite core (Lean)
- PaperIVProp7: zero/one/two-high decomposition of (T - m)Phi on a capped vector, one-high Pythagoras on the high leg,
  CAR bound on the low leg, mixed Hilbert-Schmidt identification, split_exact and prop7_finite:
  V_high <= ||(T-m)Phi||^2 <= V_high + (||(T_LL-m)Phi|| + sqrt(2M))^2 (K097).
  lake build 6973 jobs, 617 axiom checks, 0 sorry. Report sessions/S054.md, reports/S054.pdf.

## S055 (2026-12-14) Paper IV Thm 7 lower bound, abstract step (Lean)
- PaperIVThm7: Markov tail, weighted cut bound, centered-output orthogonality, bound_R (sqrt(p) sd >= D(1-p) - C(1+UR^(2-s))),
  thm7_finite / thm7_power: Var(T) >= D^((4-s)/(2-s)) / (4U (4CU)^(s/(2-s))) for D >= 8C and (D/(4CU))^(s/(2-s)) >= 8U (K098).
  lake build 6975 jobs, 628 axiom checks, 0 sorry. Report sessions/S055.md, reports/S055.pdf.

## S056 (2026-12-14) Paper IV Thm 6 finite steps (Lean)
- PaperIVThm6: capped kernel A^[L] acts as A on capped inputs (same deficit and centered output), sd as infimum over shifts,
  sd_lip (|sd(T1) - sd(T2)| <= ||(T1 - T2)Phi||), dispersion convexity and the r_j dilation bound (K099).
  lake build 6977 jobs, 638 axiom checks, 0 sorry. Report sessions/S056.md, reports/S056.pdf.

## S057 (2026-12-14) Paper IV Thm 5 kinematic steps (Lean)
- PaperIVThm5: transition bound, cap bound, copies spacelike by D, no capped input reaches a copy, pair points timelike,
  closed-form input packet (energy L* at s = D, at most L* + eps/2 above), copy_hit for 0 < eps < 2 sqrt2 R (K100).
  lake build 6979 jobs, 648 axiom checks, 0 sorry. Report sessions/S057.md, reports/S057.pdf.

## S058 (2026-12-14) Paper IV Props 3 and 1 elementary steps (Lean)
- PaperIVProp3: beta choice, window in H^sigma and L^2 on R^3 (sigma + beta < 3/2), Gamma heat-kernel mixture with
  normalised positive weight, radial identity, negative Gram determinant for small delta (beta > 1), Q^(beta-1)
  unbounded; Prop 1 nu bounds and gamma >= 1 (K101). lake build 6981 jobs, 661 axiom checks, 0 sorry.
  Report sessions/S058.md, reports/S058.pdf.

## S059 (2026-12-14) Paper IV Prop 8 and Thm 1 elementary steps (Lean)
- PaperIVProp8: crossing error in a normed ring, bin ratio, order of limits, summed errors. PaperIVThm1: E is
  1-Lipschitz, segment energies, lambda bounds, gradient identity and |grad sqrt(lambda)|^2 <= 1/(2E), far-region
  remainder <= 4|p-q|^2/(E_p+E_q) (K102). lake build 6985 jobs, 674 axiom checks, 0 sorry.
  Report sessions/S059.md, reports/S059.pdf.

## S060 (2026-12-14) Paper III exact coefficients (Lean)
- PaperIIIGauss: Gaussian moment and deficit power law, Gamma(5/2), null fourth moment, 2/15, cutoff log.
  PaperIIILines: Gamma slice integral, standard Gaussian coefficient, both line coefficients and deficit constants,
  zero-mass disk, Thm 3 exponent table (K103). lake build 6991 jobs, 690 axiom checks, 0 sorry.
  Report sessions/S060.md, reports/S060.pdf.

## S061 (2026-12-14) Paper III Thm 5 zero-blur coefficient, Thm 4 covariance step (Lean)
- PaperIIIThm5: circle moments, rank-two bottom and attainment, zero-blur coefficient formula and positivity
  (B^2 < 2A^2; z = 1/2), two-sheet bound, shell radius. PaperIIIThm4: D^2 <= D gives aa* <= gamma_e, a*a <= delta
  (K104). lake build 6995 jobs, 706 axiom checks, 0 sorry. Report sessions/S061.md, reports/S061.pdf.

## S062 (2026-12-14) Paper III Thm 1 sufficiency, elementary steps (Lean)
- PaperIIIThm1Suff: geometric ratio <= 1/4, Gram split, rationalised remainder, null remainder bound with C = 2,
  light-front energy, band trial vector (moment U, overlap -sqrt(UJ), norm bound) (K105). lake build 6997 jobs,
  712 axiom checks, 0 sorry. Report sessions/S062.md, reports/S062.pdf.

## S063 (2026-12-14) Paper II Thm 4 remaining finite steps (Lean)
- PaperIIThm4Steps: positive-part diagonal after K, regularised Nystrom identity and order 0 <= L_eta <= P,
  geometric bins, rounding cost N a + eps W, Gram realisation in C^r (K106). lake build 6999 jobs, 721 axiom
  checks, 0 sorry. Report sessions/S063.md, reports/S063.pdf.

## S064 (2026-12-14) Paper III Thm 2 critical logarithm and slice kinematics (Lean)
- PaperIIIThm2: log(1/tau) - 1/2 <= int_1^L exp(-tau^2 w^2)/w <= log(1/tau) + 1/(2e) for L >= 1/tau, ratio -> 1;
  spacelike and null slice powers, null cone and 0 < A < w, pair mass with y = 2 sqrt(A) u (K107). lake build 7001
  jobs, 731 axiom checks, 0 sorry. Report sessions/S064.md, reports/S064.pdf.

## S065 (2026-12-14) Paper III Thm 3 and Prop 2 subcritical scaling and block bounds (Lean)
- PaperIIIThm3: gamma slice Gamma(delta/2)/2 tau^(-delta), window scaling, parallel null log block <= 2 pi log Q + 4 pi,
  band split and log 4, comparable-band power bounds (K108). lake build 7003 jobs, 743 axiom checks, 0 sorry.
  Report sessions/S065.md, reports/S065.pdf.

## S066 (2026-12-14) Paper III Prop 4 charge-zero filling (Lean)
- PaperIIIProp4Fill: price matrix Hermitian, anticommutes with the antiunitary swap, charpoly S = charpoly(-S),
  equal negative and positive counts, even zero count, half filling = charge zero (K109). lake build 7005 jobs,
  758 axiom checks, 0 sorry. Report sessions/S066.md, reports/S066.pdf.

## S067 (2026-12-14) Paper III Thm 4 finite steps (Lean)
- PaperIIIThm4Steps: AM-GM gap, energy and null-weight Lipschitz bounds, derivative gap <= |p - q|, Nystrom projection
  identity and 0 <= G_i <= G, dyadic band ratio, vacuum mixing, nested minima (K110). lake build 7007 jobs,
  773 axiom checks, 0 sorry. Report sessions/S067.md, reports/S067.pdf.

## S068 (2026-12-14) Paper III Thm 5 finite steps (Lean)
- PaperIIIThm5Steps: t^2 shell identity, Gram remainder <= (lambda - lambda')^2/4, IMS defect identity and bound,
  lambda <= 2E, J vanishes at t = 0, cosine preimage (psi - phi)^2 <= (pi^2/2)(cos phi - cos psi) (K111).
  lake build 7009 jobs, 781 axiom checks, 0 sorry. Report sessions/S068.md, reports/S068.pdf.

## S069 (2026-12-14) Paper II Thm 3 explicit transition steps (Lean)
- PaperIIThm3Steps: null perp bound |n_perp|/sqrt l <= sqrt(2t), boosted time components for both planes with the
  (1 + t)^2 and (1 + h/l)^2 comparisons, intermediate-tilt R^2 and lambda_+- formulas, center separation, scales (K112).
  lake build 7011 jobs, 788 axiom checks, 0 sorry. Report sessions/S069.md, reports/S069.pdf.

## S070 (2026-12-14) Paper IV Thm 3 uniform boundedness step (Lean)
- PaperIVThm3UB: Banach-Steinhaus on the capped input space gives K_L, real-cutoff extension by monotone compatibility,
  converse bad vector, mass absorption for m > 0, low-space norm bound (K113). lake build 7013 jobs, 793 axiom checks,
  0 sorry. Report sessions/S070.md, reports/S070.pdf.

## S071 (2026-12-14) Paper IV Prop 1 sufficiency steps (Lean)
- PaperIVProp1Steps: int (1+|v|)^-2 = 2, H^(3/2) Cauchy-Schwarz criterion with constant sqrt2, boosted shell
  comparability and small shells (K114). lake build 7015 jobs, 800 axiom checks, 0 sorry. Report sessions/S071.md,
  reports/S071.pdf.

## S072 (2026-12-14) Paper IV Thm 5 and Prop 7 divergence and sharpness steps (Lean)
- PaperIVThm5Div: constant amplitude scale, divergence by summing balls, Sobolev sum finite for s < 1 and infinite at
  s = 1, Gaussian smoothing limit, massless band 1 - 2c, splitting, mass-check factor (K115). lake build 7017 jobs,
  810 axiom checks, 0 sorry. Report sessions/S072.md, reports/S072.pdf.

## S073 (2026-12-14) Paper IV Thm 6 ceiling, rounding, projection error, strip summability (Lean)
- PaperIVThm6Steps: N* exists, bin sums and both admissibility directions, optimizer cap (1+eps)L, rank-one projection
  error, strip sum over Z finite for N >= 6 (K116). lake build 7019 jobs, 820 axiom checks, 0 sorry. Report
  sessions/S073.md, reports/S073.pdf.

## S074 (2026-12-14) Paper IV Thm 7 sharpness construction steps (Lean)
- PaperIVThm7Sharp: angular profile nonnegative, positive iff z0 avoids (1-n_z)/2, nonconstant with transverse
  component; symmetric kernel form and a strictly negative direction; vacuum-mixing exponents (K117). lake build
  7021 jobs, 827 axiom checks, 0 sorry. Report sessions/S074.md, reports/S074.pdf.

## S075 (2026-12-14) Paper IV Thm 7 Schur test and graph-bound inequalities (Lean)
- PaperIVThm7Schur: Schur's test with row and column bounds, power-sum superadditivity for a >= 1, (sum E^2)^2 <=
  (sum E)^4, exponent split, Jacobian AM-GM (K118). lake build 7023 jobs, 832 axiom checks, 0 sorry. Report
  sessions/S075.md, reports/S075.pdf.

## S076 (2026-12-14) Paper III Prop 1 Gaussian-width constants (Lean)
- PaperIIIProp1Steps: Gaussian moment formula, D_s time scaling, log endpoint, Gamma(5/2), null fourth moment
  3 sqrt(pi)/(8 kappa^(5/2)), 2/15 coefficient, transverse Gaussian (K119). lake build 7025 jobs, 840 axiom checks,
  0 sorry. Report sessions/S076.md, reports/S076.pdf.

## S077 (2026-12-14) Paper III Prop 2 explicit line coefficients (Lean)
- PaperIIIProp2Line: A^5 and A Gaussian moments, the two printed C_F values consistent with c0 = 1/(1920 pi^5), deficit
  coefficients 2U/(15 pi^(7/2) sigma^6) and U/(20 pi^(7/2) sigma^2) exact under the 2 sqrt(U C_F int) reading (K120).
  lake build 7027 jobs, 848 axiom checks, 0 sorry. Report sessions/S077.md, reports/S077.pdf.

## S078 (2026-12-14) Fock form definite (Lean)
- FockDefinite: ordered wedge products of an orthonormal family are orthonormal; G(x,x) = 0 -> x = 0; InnerProductSpace.Core
  on the Fock space; CAR norm identity, a(f) and a+(f) bounded by ||f|| (K121).
  lake build 7051 jobs, 872 axiom checks, 0 sorry. Report sessions/S078.md, reports/S078.pdf.

## S079 (2026-12-14) Hilbert Fock space, CAR field in B(H) (Lean)
- FockHilbert: completion of the exterior algebra in the Fock norm; bounded a+(f), a(f) with a(f) the adjoint of a+(f);
  CAR on the Hilbert space; field valued in the C*-algebra B(H) with vacuum vector state; exists_fock_hilbert (K122).
  lake build 7055 jobs, 895 axiom checks, 0 sorry. Report sessions/S079.md, reports/S079.pdf.

## S080 (2026-12-14) CAR norm theorem (Lean)
- CARNorm: in any nontrivial C*-algebra a CAR field has ||a+(f)|| = ||a(f)|| = ||f||; also on the Hilbert Fock space (K123).
  lake build 7057 jobs, 903 axiom checks, 0 sorry. Report sessions/S080.md, reports/S080.pdf.

## S081 (2026-12-14) Paper I on the Hilbert Fock space (Lean)
- PaperIHilbert: Paper I Slater stress sum Q(B+j) <= -9.5e-8 N and unboundedness for the Hilbert Fock field in B(H) (K124).
  lake build 7059 jobs, 905 axiom checks, 0 sorry. Report sessions/S081.md, reports/S081.pdf.

## S082 (2026-12-14) second quantization on the Hilbert Fock space (Lean)
- DGammaHilbert: [dGamma(D), a+(f)] = a+(D* f); number operator counts particles on Slater vectors in the Hilbert Fock space;
  dGamma(D) Omega = 0; one-particle action; operator positivity of dGamma(T*T). Convention: dGop b D = standard dGamma(D*) (K125).
  lake build 7061 jobs, 918 axiom checks, 0 sorry. Report sessions/S082.md, reports/S082.pdf.

## S083 (2026-12-14) vacuum uniqueness and irreducibility (Lean)
- FockIrreducible: a vector killed by all annihilators is a multiple of Omega; the commutant of the Fock CAR operators is
  the scalars (irreducible), any E (K126). lake build 7063 jobs, 927 axiom checks, 0 sorry. Report sessions/S083.md, reports/S083.pdf.

## S084 (2026-12-14) Paper II Prop 2 massless case (Lean)
- PaperIIProp2Massless: prefactor bounded by (1+|n|)/(2(2pi)^3) at every mass; Prop 2 kernel entries integrable at m = 0 (K127).
  lake build 7065 jobs, 942 axiom checks, 0 sorry. Report sessions/S084.md, reports/S084.pdf.

## S085 (2026-12-14) Paper IV Prop 3 endpoint (Lean)
- PaperIVProp3Endpoint: (1+|z|^2)^(-r/2) not integrable on R^3 for 0 <= r <= 3; window H^sigma iff sigma + beta < 3/2;
  Yukawa window not in H^(1/2), in every H^sigma, sigma < 1/2 (K128). lake build 7067 jobs, 947 axiom checks, 0 sorry.
  Report sessions/S085.md, reports/S085.pdf.

## S086 (2026-12-14) Paper IV Prop 3 Fourier inversion (Lean)
- PaperIVProp3Fourier: heat-kernel mixture w_c >= 0 with integral 1 and transform (1+|xi|^2)^(-c), Fubini justified;
  Prop 3 window and Yukawa window are transforms of probability densities (K129). lake build 7069 jobs, 971 axiom checks,
  0 sorry. Report sessions/S086.md, reports/S086.pdf.
