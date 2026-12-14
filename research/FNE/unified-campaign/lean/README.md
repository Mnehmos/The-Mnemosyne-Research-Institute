# FNE Papers I-IV (draft 2.1) in Lean 4

Lean 4 v4.37.0-rc2, Mathlib master (see lake-manifest.json for the exact commit). Built 2026-12-13 (S009).
`lake build` passes with **0 sorry**. `lake env lean Axioms.lean` shows every main theorem depends only on
propext, Classical.choice and Quot.sound (key_estimate: propext only). No custom `axiom` declarations.

| file | what is proved |
|---|---|
| FNE/PaperI.lean | two-point determinant (sec. 2); box certificate Q(c) < -9.5e-8 for every unit b-interval (Eq. 10, real Bochner integrals); Slater sum <= -9.5e-8 N, unboundedness, N = 8192 below -7.78e-4 (given `DiracBridge`); benchmark -1/(96 pi^3) and its decimal bounds; moment identity behind the simplified proof |
| FNE/PaperII.lean | determinant test and 8/9 threshold; full-interference determinant; kinematic shell identity; finite-mixture floor; B = 0 trace check of the sec. 5 formula |
| FNE/PaperIII.lean | the two rpow inequalities behind Eq. 4; Cauchy-Schwarz pair-mean bound and optimiser; neutral-vector identity; rare-event unboundedness (guide); Gram determinant; angular moment 2/3 - 2b^2/5; ball integral 64 pi/21; Prop. 3 exact price (supporting-line form, shorter proof) |
| FNE/PaperIV.lean | (A+B)(A+B)^H <= 2AA^H + 2BB^H; key estimate 0 <= Z <= 2I from its order inputs; Thm 2 final collection; gamma-pulse thresholds alpha > 2, alpha > 5/2, alpha = 9/4 separates |

## Added in S010: CAR algebra, Fock space and bridges (from scratch, on Mathlib)
| file | what is proved |
|---|---|
| FNE/CAR.lean | abstract CAR system and states over any complex *-algebra; Slater states; Slater rule `slater_oneBody` as a theorem |
| FNE/CARBounds.lean | pair-density bounds `pair_le`, `pair_posSemidef` (the CAR bounds Paper IV cites as ref. [5]) |
| FNE/Fock.lean | concrete finite-mode Fock space by Jordan-Wigner; `fock_exists`: a CAR system with a vacuum state exists for every finite mode set |
| FNE/TraceStep.lean, FNE/Scaling.lean | trace step and small-scale scaling lemmas |
| FNE/PaperIBridge.lean | Paper I `slater_le_CAR`, `slater_unbounded_CAR` on the CAR system (Slater rule now proved) |
| FNE/PaperIVBridge.lean | Paper IV key estimate, Z bounds, trace test and Thm 2 on the CAR system (CAR order inputs now proved) |
| FNE/MomentCAR.lean | row and column pair-density sums; Eq. 4 moment inequality for every state; pair-mean Cauchy-Schwarz bound (Paper III) |
| FNE/PairState.lean | vacuum contraction calculus; explicit pair states (vacuum plus one pair layer) with their alpha, gamma and dGamma moments; attainment of the Paper III pair-mean bound up to the superadditivity factor |
| FNE/PaperIICAR.lean | Paper II determinant test and 8/9 threshold, deficits add, negative Fock-space state from one negative direction, unboundedness from packing |
| FNE/DiracSpinor.lean | 4x4 Dirac matrices (standard representation), Clifford relations, M = 1 - alpha.n squares to 2M, spin-sum sandwich M P(+-p) M = ((E - n.p)/E) M behind kernels (1)-(2) |

Full `lake build` (6285 jobs): 0 sorry; `Axioms.lean` (63 lines) shows only propext, Classical.choice, Quot.sound.

## Added in S011: the remaining finite-mode and kernel steps
| file | what is proved |
|---|---|
| FNE/PaperIVThm2.lean | Paper IV Thm 2 on finitely many modes with all six former inputs proved: the stress T = dGamma(Ae) + dGamma(Ad) + pair term + h.c. as a CAR-algebra element; hT, hZ exact trace identities; hpair from the high pair test; hn1 from Eq. 4 at s = 1; hPgP from P A P <= C_L E; hlow from the pair-mean bound; `theorem2_finite`: <T> >= -4D - (2c + C_L + D/(2L)) <H> - 2 sqrt(<H> J_low) for every state, given the trace test tr(M)_- <= D and the high pair test (the definitions of D and C_L) |
| FNE/PaperIKernel.lean | Paper I Eqs. 4-6: `kernel_reduction`, the smeared stress of the projected wavefunction phi(v,u) = (pi sqrt2)^-1 int sqrt(a) h e^{-i(av+bu)} equals int int h h' K with K = (a+a') sqrt(a) sqrt(a') e^{-(a-a')^2/2} e^{-(b-b')^2/2}/(4 pi^2), for measurable h with sqrt(a) h and a sqrt(a) h integrable (Fubini plus the Gaussian Fourier transform); `phv_deriv`: i d/dv phi is the a-weighted integral (differentiation under the integral sign) |
| FNE/PaperISpinor.lean | Paper I Eq. 2: the light-cone spinor U is an energy eigenvector, has unit norm, and A U = sqrt(a/E) w does not depend on the azimuth; A = (1 - alpha_z)/2 is a Hermitian projector; standard Dirac matrices satisfy the hypotheses; the Jacobian of (a, b, theta) -> (r cos theta, r sin theta, b - a), r = 2 sqrt(ab), has determinant -2(a + b) = -2E |
| FNE/PaperIIGround.lean | Paper II sec. 5 on finitely many modes: particle-hole operators (b, d^dagger) are again a CAR system (`ph`); T = C^dagger S C + tr Ad with S = [[Ae, B], [B^H, -Ad^T]] (`stress_ph`); every state has <T> >= tr Ad - tr S_- (`ground_lower`) |

Full `lake build` (6391 jobs): 0 sorry; `Axioms.lean` (84 lines) shows only propext, Classical.choice, Quot.sound (key_estimate: propext only).

## Added in S012: Paper I end to end, and the continuum CAR field
| file | what is proved |
|---|---|
| FNE/PaperIMeasure.lean | Paper I Eq. 3 to Eq. 4 for any mass m: `lightcone_integral`, d^3p = 2E da db dtheta as an integral identity on R^3 for every integrable function (polar coordinates plus the map (a, b) -> (sqrt(4ab - m^2), b - a), determinant 2(a+b)/r); `lightcone_integrable_iff`; `energy_on_shell`; `eq4`: the 3D momentum integral of the normalised amplitude is (pi sqrt2)^-1 int sqrt(a) h e^{-i(av+bu)} over the mass-shell domain; `psiA_eq_ph`: it is the kernel file's ph |
| FNE/PaperIOrbital.lean | Paper I orbitals: `kernel_form_box` int int h h K = Q(c) for the box envelope (3 h1 - h2)/sqrt10 on [c, c+1]; `orbital_expectation` Sexp = Q(c); `orbital_negative` Sexp < -9.5e-8 for every c; `psiA_box` the wavefunction from the 3D integral is that ph for c > 0, m^2 < 4 a1 c; `bridge` builds DiracBridge with kernel_reduction proved |
| FNE/ContinuumCAR.lean | CAR field over any complex inner-product space E (L^2 of momentum space included): restriction of an orthonormal family to a finite CARSystem with matching fields, inner product and vacuum; 0 <= <a*(f) a(f)> <= norm(f)^2, pair bound, norm(gamma(f,g)) <= norm f norm g; continuum Slater states with <a*(g) a(h)> = sum_k <v_k,g><h,v_k> for all g, h, no pair terms; density operator Gamma of any state (self-adjoint, 0 <= Gamma <= 1, norm <= 1), Gamma = sum_k |v_k><v_k| for Slater states |

Full `lake build` (6397 jobs): 0 sorry; `Axioms.lean` (108 lines) shows only propext, Classical.choice, Quot.sound.

## Added in S013: drafts 2.5 targets
| file | what is proved |
|---|---|
| FNE/PaperIIPairing.lean | Paper II Prop 2 finite core: J(x,y) = (conj y, conj x) anticommutes with S = [[A,B],[B^H,-A^T]] (A Hermitian, B^T = -B); eigenvalues pair as +-lambda with multiplicity; #negative = #positive; filling negatives and half the zeros gives exactly n levels |
| FNE/JointRange.lean | Toeplitz-Hausdorff for two symmetric operators, any complex inner-product space; any finite mixture of unit vectors equals one unit vector in both expectations (Paper III Prop 4, Paper IV Thm 2 remark) |
| FNE/PaperIIVBound.lean | Paper II Thm 4 field estimates in state form: abs <V> <= sum norm(u)^2 + 2 sum norm x norm y; compression remainders of pair and number terms |

Full `lake build` (6403 jobs): 0 sorry; `Axioms.lean` (123 lines) shows only standard axioms.

## Added in S014: Paper I continuum stress form, slater_rule proved
| file | what is proved |
|---|---|
| FNE/SecondQuant.lean | Second quantization of any (possibly unbounded) sesquilinear one-body form: Slater mean = sum of orbital values, for every cutoff whose span holds the orbitals (`slater_dGs`, `slater_dGs_indep`). |
| FNE/PaperIStressForm.lean | Dense domain Dom in L^2(R^2); Paper I stress form S with the Eq. 6 kernel, sesquilinear on Dom; box orbitals orthonormal (`ψ_on`); S(psi_j, psi_j) = Q(B+j) = Sexp (`S_ψ`, `S_ψ_eq_Sexp`); DiracBridge with both fields proved for every continuum CAR field over Dom (`stressBridge`, `slater_stress_le`, `slater_stress_unbounded`). |

## Added in S015: Fock space over any inner-product space; Paper I on an actual field
| file | what is proved |
|---|---|
| FNE/FockField.lean | Any orthonormal basis of a finite-dimensional space plus a finite CAR system gives a continuum CAR field over that space, with vacuum (`field`, `field_vacuum`, `exists_field`). |
| FNE/PaperIFock.lean | Paper I on a concrete Fock space over the span of the first N orbitals, for every N (`paperI_fock`). |
| FNE/FockInfinite.lean | Antisymmetric Fock space over ANY complex inner-product space, built on Mathlib's exterior algebra: creation = left multiplication, annihilation = contraction, CAR as operator identities; Fock form G(x, y) with creation and annihilation adjoint (`G_cre`); G positive (`G_self_nonneg`) and Hermitian (`G_conj`), proved by comparing each finitely generated piece with the Jordan-Wigner Fock space (`θ_ann`, `θ_Γ`, `G_eq`, `exists_MW`); the *-algebra of operators with a Fock adjoint; the Fock CAR field and vacuum state (`fockField`, `vacState`, `fock_vacuum`); every complex inner-product space carries a CAR field with a vacuum (`exists_fock`). |
| FNE/PaperIContinuum.lean | Paper I for the Fock field over the stress-form domain Dom in L^2(R^2): Slater stress = sum Q(B+j) <= -9.5e-8 N, unbounded below (`paperI_continuum`, `paperI_continuum_unbounded`). The continuum Paper I theorems are no longer about a hypothetical field. |

## Added in S016: Paper II sec. 5 attainment and the zero-charge sector
| file | what is proved |
|---|---|
| FNE/PaperIIAttain.lean | Particle-hole flip of chosen modes (`flip`) and unitary rotation (`rotate`) of a CAR system are CAR systems; in a Fock vacuum the flipped-and-rotated system has gamma = U diag(fill) U^H (`gamma_flip_vac`, `gamma_rotate`); tr(M P_-) = -tr M_- (`trace_negProj`). Paper II sec. 5: some state attains <T> = tr A^d - tr S_- (`ground_attained`), so this is the exact minimum over all states of all CAR systems (`ground_value`). |
| FNE/PaperIICharge.lean | Paper II (2.5) Prop 2, finite form: with A^e = A^d = A and B^T = -B, filling the negative levels and half the zero levels gives a state of definite charge zero (zero variance of Q = sum b*b - sum d*d) that attains tr A - tr S_- (`ground_charge_zero`, `ground_value_charge_zero`). |

## Added in S017: Paper II (2.5) Prop 2 in every integer charge sector
| file | what is proved |
|---|---|
| FNE/PaperIISpectator.lean | Riemann-Lebesgue on two-momentum space: the translated packet mean of e^{i(p-q).x} K(p,q) conj(g p) g(q), K bounded measurable and g integrable, is an absolutely convergent integral that tends to 0 as abs x -> infinity (`packet_mean_tendsto`, `packet_kernel_mean_tendsto`). |
| FNE/PaperIISpectatorFinite.lean | With electron and positron spectators added to a neutral block (A^e_11 = A^d_11 = A, B_11^T = -B_11), a state of definite charge abs(sigma) - abs(tau) has mean tr A - tr S_- + sum of the spectators' own diagonal means; all cross terms drop out (`spectator_sector`). |
| FNE/PaperIIProp2.lean | Spectator means tending to 0 bring every charge sector within any epsilon of the neutral ground value (`sector_limit`); with the means given as translated-packet integrals, as the packets move to infinity (`prop2_sector`). |

## Added in S018: Paper II kernels (1)-(2) and Prop 2 with them
| file | what is proved |
|---|---|
| FNE/PaperIIKernel.lean | Fourier transform of a spacetime probability measure (bounded by 1, conjugate symmetric, continuous); E_p, lambda_p, on-shell momenta; kernels (1) A(p,q) and (2) B(p,q) of draft 2.5; A(q,p) = conj A(p,q), B(q,p) = -B(p,q); continuity for m > 0. |
| FNE/PaperIIProp2Kernel.lean | Packet matrices of (1)-(2): A Hermitian, B^T = -B on a common list; translated spectator entries are the e^{i(p-q).x} integrals; Prop 2 in every charge sector with these matrices (`prop2_kernel`); entries absolutely convergent for m > 0 and continuous compactly supported packets (`prop2_kernel_integrable`). |

## Added in S019-S086: Paper II Thms 1-4 (with Thm 3 explicit transition steps), Paper III covariance and Thm 1 necessity mechanism, Paper III exact Gaussian and line coefficients the Thm 3 exponent table, Thm 4 covariance step, Thm 5 zero-blur coefficient and Thm 1 sufficiency (elementary steps), Thm 2 critical logarithm and slice kinematics, Thm 3 and Prop 2 scaling and block bounds, Prop 4 charge-zero filling, Thm 4 finite steps, Thm 5 finite steps, Paper IV Thms 2-3 (with the Slater claim and the uniform boundedness step), Thm 1 (elementary steps), Thm 4 (1) necessity, Props 1, 3 and 8 (elementary steps), 2, 4 (finite core), 5 (finite core), 6 and 7 (finite core), Thm 5 (kinematics), Thm 6 (finite steps), Thm 7 lower bound (abstract step) (draft 2.5)
| session | files | what is proved |
|---|---|---|
| S019-S023 | PaperIIThm2Tools, PaperIIThm2Box, PaperIIThm2Timelike, PaperIIThm2Null, PaperIIThm2Space, PaperIIThm2Tangent, PaperIIThm2TangentTL | Paper II Thm 2 at zero width, every plane: timelike, null and spacelike planes, oblique and tangent null directions. The stress form is unbounded below on continuous compactly supported orbitals, and charge-one Fock or filled Slater states reach stress mean <= -M. (S019 also fixed a sqrt(E_p E_q) prefactor in PaperIIKernel; see ledgers/CORRECTIONS.md.) |
| S024-S028 | PaperIIRates, PaperIIRatesSpace, PaperIIRatesNull, PaperIIRatesNullTan, PaperIIRatesTLTan | Paper II Thm 2 at positive width: all five lower-rate entries of the table (l^-4 timelike oblique and spacelike, l^-3 null oblique, l^-1 null tangent, l^-2 timelike tangent), by Gaussian widening and many-pair Slater packing. |
| S029-S034 | PaperIIThm1CAR, PaperIIThm1Fourier, PaperIIThm1Link, PaperIIThm1Window, PaperIIThm1Conv, PaperIIThm1Orbital, CCore, PaperIIThm1C | Paper II Thm 1 complete: windowed positive representation, the window identity for any real Schwartz window off shell (numerically checked first in code/s030_window_identity.py), the link to kernels (1)-(2), and C finite (`thm1_full`). |
| S035-S039 | CCoreU, PaperIIThm1U, PaperIIDilation, PaperIIRatesUpper, PaperIIMixture, PaperIIRatesMix, PaperIIBoost, PaperIIBoostCov, PaperIIBoostMat, PaperIIRatesBoost, GaussSchwartz, PaperIIGaussWindow, PaperIIGaussMeasure, PaperIIRatesGauss, PaperIIThm3Upper | Paper II upper rates: isotropic r^-4 with a mass-uniform constant, mixtures of translates, boost covariance, Gaussian measures of any PSD covariance with the geometric rates (null tangent l^-1, null l^-3, timelike l^-2), and the upper halves of Thm 3 uniform in the direction. |
| S040 | PaperIIThm4Finite | Paper II Thm 4 finite layer: Nystrom compression 0 <= L <= P, dGamma monotone, compression remainder, the two-sided bracket. |
| S041 | PaperIIICovariance | Paper III: every 0 <= D <= I is the two-point matrix of some state of some CAR system (`covariance_iff`), built from the Fock space by flips, a mixing unitary and restriction. |
| S042 | PaperIVCrossing | Paper IV Thm 3 necessity on a finite compression: greedy grouping, then tr[C+C - (4K^2/L) H]_+ <= 2K^2, and the converse norm bound. The Slater one-row claim is a hypothesis. |
| S043 | PaperIVNecessity | Paper IV Thm 2 necessity on finite modes, for any CAR system with a vacuum: vacuum dilution, Slater filling of the negative modes (trace test) and the vacuum-plus-pair 2x2 determinant (pair test) give both tests with c = D/U; chained with `theorem2_finite`, a budget floor gives the global floor (`theorem2_of_budget`). |
| S044 | PaperIVProp2 | Paper IV Prop 2 on finite modes: A >= -c0 E makes the trace test automatic for c >= c0 (`prop2_trace`); J_high <= D(c - c0) gives the high pair test (`prop2_pair_of_J`); under A <= CE the pair test forces J_high <= D(C + c + D/L) (`prop2_J_of_pair`); `prop2_floor` chains with `theorem2_finite`. |
| S045 | PaperIIIDeficit | Paper III Thm 1 necessity mechanism: vacuum mixing turns states with <H> <= b Q^s, <T> <= -a Q^beta, s < beta into no floor at any positive budget (`State.no_floor_of_scaling`); the two-packet form (u v^T + v u^T)/2 has determinant -(u1v2-u2v1)^2/4 and an explicit negative direction; `no_floor_two_packet` assembles this on any CAR field, with the Paper III kernel limit and the one-orbital H^s bound as hypotheses. |
| S046 | SpectralCut | Spectral cuts of a Hermitian matrix: Parseval, Markov t||1_{H>t}psi||^2 <= <psi,H psi> for H >= 0, and the selection rule (H Y = Y H - sY makes Y lower energy by s; cut_{<=a} Y cut_{>b} = 0 when a + s <= b). |
| S047 | PaperIVClaim | Paper IV Thm 3 Slater one-row claim, sum_k ||C f_k||^2 <= 2K^2, proved on the Slater vector in any matrix CAR representation with a vacuum: H c_l = c_l H - e_l c_l, the removed-orbital energy bound, Markov at 2L, the 3L cut, and the no-high decomposition. No Wick theorem needed. |
| S048 | PaperIVThm3 | Paper IV Thm 3 necessity assembled on finite modes: the S042 claim hypothesis is discharged (`claim_holds`), giving ||C f||^2 <= 2K^2||f||^2 + (4K^2/L)<f,Ef> and tr[C^+C - (4K^2/L)E]_+ <= 2K^2 from a many-body crossing bound K at cap 3L. |
| S049 | PaperIIThm3Lower | Paper II Thm 3 lower halves uniform on direction sets away from tangency: one (K, l0) gives deficit >= K l^-3 for all null-plane directions with 1-<n,e> >= s, and >= K l^-4 for all timelike-plane directions with abs<n,nu> >= kappa. S039's upper halves give the same orders for Gaussian measures. |
| S050 | PaperIVProp6 | Paper IV Prop 6 on finite compressions, both directions with explicit constants: the trace test gives C = V H^(1/2) + K with norm(V) <= sqrt c and HS(K)^2 <= the positive trace, and conversely; plus the massive case (H >= m, bounded C gives positive trace 0). Built from a contraction factorization and an eigenbasis square root. |
| S051 | PaperIVThm4 | Paper IV Thm 4 (1) necessity with a single cap on finite modes: a crossing bound K0 on inputs with energy <= L gives the one-particle bound norm(C_L) <= K0 and tr[C_L^+C_L - (24K0^2/L)E]_+ <= 4K0^2 (soft legs below L/3 via Thm 3, middle band via the one-particle bound, combined with a factor two). |
| S052 | PaperIVProp5 | Paper IV Prop 5 finite core: the CAR commutator [P, P^+] = V - dGamma(R) for the pair annihilator, two-sided bounds on norm(P^+ Psi)^2 around V, and the centering step, giving abs(sd(T) - sqrt V) <= 2 norm(dGamma(A)Psi) + 3 norm(P Psi) + sqrt(k<dGamma(H)> + norm(P Psi)^2) for every unit vector. |
| S053 | PaperIVProp4 | Paper IV Prop 4 necessity on finite modes: on a vector with the high modes empty, the two-high output of T - m is the high-high pair creation vector, orthogonal to the rest (N_h counting, Z = N_h(N_h - 1)), with squared norm exactly sum_high abs(B_ij)^2, so Var(T) >= V_high. |
| S054 | PaperIVProp7 | Paper IV Prop 7 and Prop 4 sufficiency on finite modes: on a vector with the high modes empty, (T - m)Phi splits into zero-, one- and two-high parts; the one-high part is orthogonal across the high leg with squared norm at most 2M (M = mixed Hilbert-Schmidt norms), so V_high <= Var <= V_high + (norm of low-low part + sqrt(2M))^2. |
| S055 | PaperIVThm7 | Paper IV Thm 7 lower bound, abstract step: given the two continuum estimates as hypotheses, the spectral cut argument gives sqrt(p) sd >= D(1-p) - C(1+UR^(2-s)) for every R, and with R = (D/(4CU))^(1/(2-s)), Var(T) >= D^((4-s)/(2-s)) / (4U (4CU)^(s/(2-s))) once D >= 8C and (D/(4CU))^(s/(2-s)) >= 8U. |
| S056 | PaperIVThm6 | Paper IV Thm 6 finite steps: the capped number kernel AP + PA - PAP acts as A on capped inputs (same deficit and centered output); sd is the infimum over shifts and |sd(T1) - sd(T2)| <= ||(T1 - T2)Phi||; E(rp) <= rE(p) + (1-r)m; the r_j dilation brings sector energy (1+eps)L to at most L/(1+eps). |
| S057 | PaperIVThm5 | Paper IV Thm 5 kinematics: |p - q| - |E_p - E_q| <= E_q + |q|; capped inputs cannot reach the spacelike copies (delta = D + sqrt2 R); pair points are timelike; closed-form input packet with energy L* at s = D; the output ball is hit for 0 < eps < 2 sqrt2 R and all large Omega. |
| S058 | PaperIVProp3 | Paper IV Prop 3 elementary steps: beta choice for sigma < 1/2; (1+|z|^2)^(-(3-beta)/2) in H^sigma and L^2 on R^3 for sigma + beta < 3/2; Gamma heat-kernel mixture with normalised positive weight; |Pd-P'd'|^2 >= PP'|d-d'|^2; negative Gram determinant for small delta when beta > 1. Prop 1 substitution range and gamma >= 1. |
| S059 | PaperIVProp8, PaperIVThm1 | Paper IV Prop 8 abstract steps: crossing error (1+x)|V| + |K - YKX|, bin ratio, order of limits. Thm 1 elementary steps: E 1-Lipschitz, segment energies, lambda bounds, |grad sqrt lambda|^2 <= 1/(2E), far remainder <= 4|p-q|^2/(E_p+E_q). |
| S060 | PaperIIIGauss, PaperIIILines | Paper III exact coefficients: Gaussian moment and deficit power law, Gamma(5/2), null fourth moment 3 sqrt(pi)/(8 kappa^(5/2)), both explicit line coefficients and deficit constants, Prop 2 standard Gaussian coefficient, Thm 3 exponents alpha < beta on every table row. |
| S061 | PaperIIIThm5, PaperIIIThm4 | Paper III Thm 5: circle moments, rank-two bottom with attainment, zero-blur coefficient A sqrt(A^2+3B^2/2) - A^2 - B^2/2 and its positivity, two-sheet bound, shell radius. Thm 4: D^2 <= D gives aa* <= gamma_e and a*a <= delta. |
| S062 | PaperIIIThm1Suff | Paper III Thm 1 sufficiency: geometric ratio <= 1/4, Gram split, rationalised remainder, null remainder bound with C = 2, light-front energy, band trial vector (6). |
| S063 | PaperIIThm4Steps | Paper II Thm 4: positive part after K, regularised Nystrom identity and order, geometric bins and rounding cost, Gram realisation of packets in C^r. |
| S064 | PaperIIIThm2 | Paper III Thm 2: two-sided critical logarithm log(1/tau) - 1/2 <= int <= log(1/tau) + 1/(2e) and ratio -> 1; slice powers, null cone, 0 < A < w, pair mass. |
| S065 | PaperIIIThm3 | Paper III Thm 3 and Prop 2: gamma slice, window scaling, parallel null log block <= 2 pi log Q + 4 pi, light-front band split, comparable-band power bounds. |
| S066 | PaperIIIProp4Fill | Paper III Prop 4: price matrix Hermitian and anticommuting with the antiunitary swap, charpoly S = charpoly(-S), equal negative and positive counts, half filling gives charge zero. |
| S067 | PaperIIIThm4Steps | Paper III Thm 4: derivative gap <= \|p - q\| via energy and null-weight Lipschitz bounds, Nystrom projection identity and 0 <= G_i <= G, dyadic band ratio, vacuum mixing, nested minima. |
| S068 | PaperIIIThm5Steps | Paper III Thm 5: t^2 shell identity, Gram remainder bound, IMS localization defect, lambda <= 2E, J vanishing at t = 0, cosine preimage bound with constant pi/sqrt 2. |
| S069 | PaperIIThm3Steps | Paper II Thm 3: null perp bound, boosted time components and rate comparisons for both planes, intermediate-tilt R^2 and sheet-weight formulas, center separation, tilt scales. |
| S070 | PaperIVThm3UB | Paper IV Thm 3: Banach-Steinhaus on the capped input space gives K_L, real-cutoff extension, converse bad vector, mass absorption for m > 0, low-space norm bound. |
| S071 | PaperIVProp1Steps | Paper IV Prop 1: int (1+|v|)^-2 = 2, the H^(3/2) Cauchy-Schwarz criterion with constant sqrt2, boosted shell comparability and small shells. |
| S072 | PaperIVThm5Div | Paper IV Thm 5 and Prop 7: divergence by summing output balls, Sobolev sum finite for s < 1 and infinite at s = 1, Gaussian smoothing limit, massless band 1 - 2c. |
| S073 | PaperIVThm6Steps | Paper IV Thm 6: number ceiling N*, bin rounding in both directions, optimizer cap (1+eps)L, rank-one projection error, strip summability for N >= 6. |
| S074 | PaperIVThm7Sharp | Paper IV Thm 7 sharpness: angular profile positive and nonconstant, symmetric kernel with a negative direction, vacuum-mixing exponents. |
| S075 | PaperIVThm7Schur | Paper IV Thm 7 estimates: Schur's test, power-sum superadditivity, the graph-bound square, Jacobian AM-GM. |
| S076 | PaperIIIProp1Steps | Paper III Prop 1 constants: Gaussian moment formula and D_s time scaling, log endpoint, Gamma(5/2), the null fourth moment 3 sqrt(pi)/(8 kappa^(5/2)). |
| S077 | PaperIIIProp2Line | Paper III Prop 2 explicit line coefficients: Gaussian moments, consistency of the two printed C_F, the two D_1 coefficients. |
| S078 | FockDefinite | Fock space from scratch: the Fock form is definite (`G_definite`, `fockCore`: a genuine pre-Hilbert space); orthonormal wedge products; CAR norm identity, a(f) and a+(f) bounded by norm of f. |
| S079 | FockHilbert | Hilbert Fock space: completion in the Fock norm, bounded a+(f) and a(f) = its adjoint, CAR on the Hilbert space, CAR field in the C*-algebra B(H) with vacuum vector state (`exists_fock_hilbert`). |
| S080 | CARNorm | CAR norm theorem: in any nontrivial C*-algebra, norm of a+(f) = norm of a(f) = norm of f; also on the Hilbert Fock space. |
| S081 | PaperIHilbert | Paper I continuum theorems for the Hilbert Fock field in B(H): Slater stress sum Q(B+j) <= -9.5e-8 N, unbounded below. |
| S082 | DGammaHilbert | Second quantization on the Hilbert Fock space: [dGamma(D), a+(f)] = a+(D* f), number operator counts Slater particles, dGamma(D) Omega = 0, operator positivity of dGamma(T*T); dGop b D = dGamma(D*). |
| S083 | FockIrreducible | The vacuum is the only vector killed by all annihilators; the Fock CAR representation is irreducible (commutant = scalars), any E. |
| S084 | PaperIIProp2Massless | Paper II Prop 2 at every mass: bounded prefactor, kernel entries integrable at m = 0 (massless case). |
| S085 | PaperIVProp3Endpoint | Paper IV Prop 3: window H^sigma iff sigma + beta < 3/2 (sharp); Yukawa window endpoint integral diverges. |
| S086 | PaperIVProp3Fourier | Paper IV Prop 3: the window (1+|xi|^2)^(-(3-beta)/2) is the Fourier transform of a nonnegative probability density (heat-kernel mixture, Fubini justified). |

After S086: `lake build` 7069 jobs, 0 sorry; `Axioms.lean` 971 checks, only propext, Classical.choice, Quot.sound.

## What is still not in Lean, and why
- The Fock space of S015 is the algebraic (pre-Hilbert) one: the form is proved positive, Hermitian and definite (S078, `fockCore`), and S079 completes it to the Hilbert Fock space with bounded CAR operators in the C*-algebra B(H) (`exists_fock_hilbert`). Paper I also holds for that Hilbert field (S081), finite-dimensional second quantization and the number operator act on it (S082), and the other field theorems are stated for every CAR field with a vacuum; the norm equality ||a(f)|| = ||f|| is proved in S080; the Fock representation is irreducible with a unique vacuum (S083); uniqueness of the abstract CAR C*-algebra is not built. None of the Paper I statements needs them. The free Dirac T_uu as an operator-valued distribution is not built: the second-quantized stress is dGamma(S), whose one-particle matrix element is proved equal to the kernel form.
- Paper II (2.5) Prop 2: proved with the kernels (1)-(2) on any finite list of continuous compactly supported packets, every charge sector (S016-S018). The massless case m = 0 is in S084. Not formalized: the spin-sum substitution giving (1)-(2) from the field, and cofinality of packet lists in the test domain.
- Paper II: the sharp near-tangency form of the Thm 3 lower halves (the (1+s/l)^2 law down to s ~ l; S049 has them on direction sets away from tangency; the explicit transition algebra is S069) and Thm 4 beyond the finite bracket and its finite steps (S063). Paper III Thm 1 sufficiency beyond its elementary steps (S062; the block Schur and Hilbert-Schmidt case table is open) and the kernel asymptotics behind its necessity (the mixing and determinant steps are in S045), Thm 2 beyond its critical logarithm and slice kinematics (S064), Props 1-2 and Thms 3-5 (Thm 3 and Prop 2 scaling and block bounds in S065, Prop 1 Gaussian constants in S076, Prop 2 line coefficients in S077) beyond the covariance step the exact coefficients and exponent table of S060, the Thm 4 covariance step and Thm 5 zero-blur coefficient of S061 and Thm 4 finite steps of S067 and Thm 5 finite steps of S068, and Prop 4 beyond its filling count (S066) and joint-range step (JointRange). Paper IV Thm 1 beyond its elementary energy and remainder steps (S059), Prop 8 beyond its abstract steps (S059), Props 1 and 3 beyond their elementary steps (S058: Sobolev membership, Gamma mixture, radial and determinant steps, substitution range; the H^(3/2) criterion and shell comparability in S071; endpoint divergence and sharpness in S085, Fourier inversion to a positive density in S086; angular limit open), the continuum parts of Props 4, 5 and 7 (Prop 2 is in S044, Prop 4's finite core in S053-S054, Prop 5's finite core in S052, Prop 6 in S050 and Prop 7's finite core in S054, on finite modes), Thm 3's construction of the capped crossing maps as bounded operators (the uniform boundedness step giving K_L from them is S070), Thm 4 beyond the finite necessity of assertion 1 (S051), Thm 5's Fourier sampler and amplitude lower bound (its kinematics are S057, its summation and smoothing steps S072), Thm 6's continuum and optimization steps (its exact steps are S056, its ceiling, rounding, projection-error and strip-sum steps S073), Thm 7's continuum estimates and sharpness limits (its abstract lower-bound step is S055, the exact sharpness steps S074, the Schur and graph-bound inequalities S075), Prop 7's sharpness beyond its Sobolev sum (S072), and the continuum packet-space steps of Thm 2 (approximation on compact sets, null-set truncation). These need trace-class and unbounded-operator infrastructure that Mathlib lacks, or statements that the papers only sketch.
The Slater rule and the CAR order bounds (hypotheses in S009, theorems in S010) and the six Paper IV inputs and the Paper I kernel reduction (hypotheses in S010) are now theorems.

## Build
lake update && lake build. Mathlib's prebuilt cache (cache.mathlib.org) and the Lean release host were blocked
in the session that made this, so the toolchain came from the GitHub release and Mathlib was compiled from source
(about 6,000 modules, ~1 hour on 4 cores). On a normal machine `lake exe cache get` first is much faster.
