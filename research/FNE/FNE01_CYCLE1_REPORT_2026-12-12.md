# FNE cycle 1 report: audit of CP084 and where the fermionic null-energy limit actually lies

*Program: Fundamental Limits of Fermionic Negative Energy (FNE). Cycle 1, 2026-12-12. Stages touched: FNE-01 (audit, averaging dimension), FNE-02 (energy constraint), FNE-04/05 (inequality and literature check), FNE-06 (feasibility, order of magnitude only).*

Status vocabulary follows the claim ledger (`CLAIMS.md`): PROVEN, NUM (numerically supported), PRELIM, INTERP, SPEC. Experiment IDs refer to `REGISTRY.md`. Units: hbar = c = 1, Gaussian smearing SDs sigma_v, sigma_u (and transverse L); sigma = 1 unless stated.

---

## 1. Technical report

### 1.1 Setup and conventions

- Coordinates: v = t + z, u = t − z.
- Momenta: a = (E − p_z)/2 and b = (E + p_z)/2, so that 4ab = p⊥² + m² and p·x = av + bu − p⊥·x⊥.
- Stress component: T_vv = Re ψ† A i∂_v ψ, with A = (1 − α_z)/2 a rank-2 projector. This equals the paper's T_{++} = (i/2)(ψ†A∂_+ψ − ∂_+ψ†Aψ) with A = γ_0γ_+, checked against its Eq. 4 and App. A. Note that the paper's A = (1 − 𝕃)/2 has eigenvalues {0, 0, 1, 1}, not the {0, 0, 2, 2} stated after its Eq. 12.
- Smearing: f_v(v) f_u(u) h(x⊥), with normalized densities. F, G, H denote their Fourier transforms, each equal to 1 at zero argument.
- The paper's massless Gaussian bound, Eq. 50, translated to unit-SD normalized densities, is −1/(96π³ σ_v³ σ_u) = −3.35953e-4. For this |ĝ(k)|² = 2√(2π) e^{−2k²}, and E03 confirms the value by direct integration of Eq. 46.

### 1.2 Independent audit of CP084 (E01): confirmed

I reproduced CP084's one-particle number with a method that shares no code or formulas with CP084's `audit.py`:
1. The 4-spinor wavefunction is built on the line x⊥ = 0 by projecting a fixed vector w ∈ range(A) with Λ₊(p) = (1 + H(p)/E)/2.
2. The Cartesian normalization uses a finite-difference Jacobian.
3. T_vv is the bilinear of the one-particle wavefunction, evaluated on a (u, v) grid and smeared there.

Result: **−2.2223538040e-7** for (m, b0) = (0, 2), (0, 7), (1, 4) and (4, 50). CP084 reports −2.222353804e-7. The value's independence of mass and of the b-window is confirmed. [C1, NUM]

### 1.3 Exact light-front reduction (new tool) [C2, PROVEN + NUM]

Write the one-particle state as an amplitude Φ(a, p⊥) of the *good component* Aψ, normalized in L²(da d²p⊥) ⊗ ℂ² (spin). Using
- d³p = (E/a) da d²p⊥,
- AU(p) = √(a/E) w for w ∈ range(A),
- i∂_v → a,

the smeared one-particle form becomes

  ⟨T_vv(f)⟩ = (2π)^{−3} Re⟨aΦ, KΦ⟩,  K(a,p⊥; a′,p⊥′) = F(a−a′) G(b−b′) H(p⊥−p⊥′),  b = (p⊥² + m²)/(4a).

All spinor and Jacobian factors cancel identically, and the mass enters only through b. Equivalently, in position space ⟨T_vv⟩ = ∫ f Re F† i∂_v F with F(x) = (2π)^{−3/2} ∫ Φ e^{−ip·x}. This is the light-front good-component field, whose null-plane integral ∫dv d²x⊥ T_vv = P_v ≥ 0 recovers ANEC-type positivity.

The structure behind every result below is that K is positive-type, while the factor (a + a′)/2 makes the form Re⟨aΦ, KΦ⟩ an anticommutator of two positive operators. Such an anticommutator is indefinite whenever K couples states with substantially different a. The scalar analogue is √(aa′) K √(aa′) ≥ 0, which explains why single-particle negativity is fermion-specific (cf. Vollick, gr-qc/9806064, abstract).

The reduction agrees with independent position-space 4-spinor evaluations to 1e-9 or better in E01, E03 and E04.

### 1.4 The minimal counterexample: two fermions, not 1453 (E03) [C3–C5]

For 2D smearing (fixed x⊥), m = 0, the form is exactly q_a ⊗ G, where
- q_a(a, a′) = (a+a′)√(aa′) e^{−(a−a′)²/2}/(4π²) on L²(0, ∞);
- G is the Gaussian convolution in b, with spectrum [0, √(2π)].

The lowest eigenvalue of q_a is **λ_min = −1.290714e-4**, converged to 6 digits. CP084's narrow bins give −2.3e-7, about 560 times weaker; bin envelopes waste almost all the norm. The one-particle infimum is therefore

  **inf_1p = λ_min √(2π) /(σ_v³σ_u) = −3.23533e-4/(σ_v³σ_u)**, which is 0.96303 of the paper's bound. [PROVEN + NUM]

A single particle thus sits just inside the published massless bound. Two particles do not, because the good component has two spin states. The same orbital in both spins gives two orthogonal one-particle states with identical contributions. With an explicit finite smooth packet (b-Gaussian of SD 3 centred at b = 40), the position-space 4-spinor computation gives:

| state | ⟨T_vv⟩ (σ = 1) | paper bound |
|---|---|---|
| one particle (either spin), m = 0 and m = 0.5 | −3.19122e-4 | −3.35953e-4 |
| **two particles (spin pair)** | **−6.38244e-4** | −3.35953e-4 |

The two-particle state violates Eq. 50 by a factor of 1.90, and the factor tends to 1.926 for longer packets. [C4, NUM]

**Massive bound.** The one-particle infimum is approached at large b0 for every m, while the paper's massive bound decreases with m. A single particle therefore violates
- the printed Eq. 46 for **m > 0.0643/σ**;
- the threshold-corrected version (domain ab ≥ m²/4) for **m > 0.1285/σ**. [C5, NUM]

CP084 needed m ≥ 1.16 and m ≥ 2.32 for single-particle violation.

### 1.5 Averaging-dimension classification (E02, E04b, E06, E06b) [C6, C9–C14]

Fermionic Slater states and mixtures fill negative modes, so the particle-sector infimum of ⟨T_vv(f)⟩ is −Tr(Q⁻), with Q the one-particle form. Because G is short-range in b, Q is locally G ⊗ q_{b0}, and the trace density per unit b is t(b0) = G(0) Tr(q_{b0}⁻) = Tr(q_{b0}⁻). I call this the "frozen-b" method. For m = 0, 2D smearing, it is exact.

| averaging | particle-sector result | scaling of the reachable negativity | status |
|---|---|---|---|
| v only (null segment) | unbounded (the paper's Sec. 2; also immediate from C2) | n/a | known |
| **t only (timelike worldline, x fixed)** | **unbounded, single particle**: λ_min = −1.67, −7.98, −48.9, −347 at E0 = 8, 16, 32, 64 (σ_t = 1) | ∝ E0³/σ_t (analytic coefficient −1.28e-3) | C12, PROVEN + NUM |
| u, v (fixed x⊥): Fragoso–Guo setting | unbounded (Slater); 1 particle ≥ −3.235e-4 | t2 = 1.29154e-4/σ_v³ per unit b per spin; NNE ∝ √P_u | C3, C6 |
| **t, x, y (fixed z)** | **unbounded, single particle** (standing wave in z) | λ_min ≈ −6.0e-4 E0 (tested family) | C13, PROVEN + NUM |
| **u, v, x (fixed y)** | **unbounded** (Slater) | t → t3 = 1.10158e-4/σ_v³ per unit b per spin, **independent of L** | C9, NUM + analytic |
| **u, v, x, y (all four)** | **bounded** in the particle sector | inf ≈ −1.717e-4/(σ_v² L²), independent of σ_u | C11, PRELIM–NUM |

Mechanisms, with each analytic argument checked numerically:

- **Timelike worldline.** At a fixed point, t-smearing constrains only E = a + b. On an energy shell the form reduces to the unsmeared rank-2 kernel (a+a′)√(aa′), whose negative eigenvalue is (1/3 − 1/(2√2))E0³ = −0.0202 E0³ before normalization factors. Physically, a single stationary particle has T_vv(0) = Re(c̄d), with c = ∫√(2a)ψ and d = ∫a√(2a)ψ, and these can have opposite signs. Time averaging cannot remove a time-independent negative value. This contrasts with Fewster–Roman (gr-qc/0209036, abstract read), who proved that the *scalar* null-contracted stress averaged over timelike worldlines does obey a quantum inequality.
- **(t, x, y).** Two branches with the same (E, p⊥) and p_z = ±|p_z| give a 2×2 matrix (1/(a2−a1))[[a1², (a1+a2)√(a1a2)/2], [·, a2²]] with determinant −a1a2/4 < 0. Its negative eigenvalue grows linearly in E0 at fixed angles. The full 3D position-space quadrature gives λ_min/E0 = −5.962e-4, −5.966e-4, −5.965e-4 at E0 = 12, 24, 48.
- **(u, v, x).** States can follow curves p_x = X = const while the unsmeared p_y absorbs the a-dependence of b. Individual orbital minima shrink, by about b0^{−1/2} (−8.15e-5, −3.63e-5, −2.21e-5 at b0 = 100, 1000, 3000), but the number of independent p_x bands grows as b0^{1/2}. The band formula

  t3 = 2(2π)^{−3} ∫dξ Tr[k_ξ⁻],  k_ξ = √(aa′)(a+a′)e^{−(a−a′)²/2}/((a−ξ²)(a′−ξ²))^{1/4}

  gives 1.101575e-4, which matches the direct Nyström values 1.104e-4 (b0 = 1000) and 1.095e-4 (b0 = 3000). The direct values are rigorous compression lower bounds on the negativity. **This confirms the mandate's hypothesis for 3D: weaker individual contributions, divergent sum.** An earlier band formula with a wrong Jacobian gave 7.41e-5; it is kept as E06(1) and corrected in E06b.
- **All four directions.** Coherence across a now needs both |Δb| ≲ 1/σ_u and |Δp⊥| ≲ 1/L, which confines the negativity to b ≲ σ_v/L². The 4D density is an exact function of the single variable x = L²b0/σ_v (E02: L = 0.05 at b0 = 100 and L = 0.5 at b0 = 1 both give 9.4574e-5), decaying super-exponentially for x ≳ 1. Integrating, ∫τ dx = 8.583e-5, so the particle-sector infimum (both spins) is ≈ **−1.717e-4/(σ_v² L²)**. This is consistent with boost weight −2 and does not depend on σ_u. A direct non-frozen check is reported in Sec. 1.8. **Caveats:** antiparticle and pair-creation sectors are not included, so this is not yet a full-Fock lower bound; Gaussian smearing and m = 0 only.

So the hypothesis "the sum still diverges under 3D averaging" holds for the 3D sets tested, and *fails* under full 4D averaging, at least in the particle sector. Because −Tr(Q⁻) is an infimum over all particle-sector quasi-free states, the 4D boundedness is not an artefact of one construction; it is the particle-sector limit itself, modulo the frozen-b approximation and the missing pair sector.

### 1.6 Energy-constrained optimum (E05) [C7, C8]

For 2D smearing, maximize |⟨T_vv⟩| at fixed P_u (the b-momentum) over 0 ≤ ρ ≤ 1. With a multiplier μ, the infimum is −Tr(Q + μB)⁻, and Q + μB = Σ_k |k⟩⟨k| ⊗ (λ_k G + μb).
- Semiclassically, Tr(λG + μb)⁻ = λ²‖G‖₂²/(2μ).
- A Legendre transform then gives **NNE_max(P_u) = 2√(S P_u)**, with S = √π Σ_k λ_k² (both spins), so that **2√S = 3.4370e-4/(σ_v³σ_u^{1/2})**.
- Exact b-numerics converge to this: NNE/√P_u = −3.4366e-4 at P_u = 3300.
- The total-energy version (E = P_u + P_v) gives the same S (μ·Tr⁻ → 2.94e-8).

Therefore:
- The **√E exponent is attained**, so CP084's scaling is not a weak construction.
- CP085's claimed upper bound |S_v| ≤ 0.02298 √(N P_u/L_u)/L_v³ is consistent with every FNE state but is **not sharp: by a factor of 66.9** in the particle sector. Pair and antiparticle states may close part of the gap; that is open. CP085's proof was not audited this cycle.

### 1.7 The paper's proof (status after this cycle)

Confirmed:
- (i) The printed threshold ab ≥ m² should be ab ≥ m²/4. The corrected bound equals the printed one with m → m/2 (E03 uses this).
- (ii) The A-eigenvalue misstatement noted in Sec. 1.1.

Not re-derived this cycle: the CP084-report items on Eqs. 32–33 (the half-line identification ratio 1 + erf(√2 b)) and the tentative μ₊ < 0 linear divergence. The counterexample stands independently of where the proof breaks, since C4 is a direct evaluation.

### 1.8 Frozen-b validation (E06(3))

See `results/e06_constants_and_validation.json`. The values are reproduced in the addendum at the end of this report.

---

## 2. Plain-English summary (KISS)

Physics allows energy density to dip below zero briefly and locally, in quantum fields. "Energy conditions" are rules that cap how deep and how long such dips can be. A 2024/2025 paper claimed such a cap for electron-like particles (fermions). The cap applies when you average a particular kind of energy, the "null energy" seen by a light ray, over a small patch in two light-like directions, at one fixed transverse point.

What we found:
1. **The cap is wrong.** We checked an earlier counterexample (CP084) with completely separate code and it holds. Then we found a much smaller one. CP084 needed about 1,500 particles; **two** particles are enough. Both sit in the same carefully shaped wave, with opposite spins, and together they dip 1.9 times below the claimed limit. For massive particles even one particle beats the claimed (mass-dependent) limit.
2. **How the trick works.** For these particles the null energy is roughly "amplitude × (momentum-weighted amplitude)", and the two factors can have opposite signs. That makes the product negative. Ordinary particles like photons cannot do this, because their version is a perfect square.
3. **How much you can get for your energy.** Adding more particles makes the dip deeper, but only like the square root of the energy you spend. We computed the best possible square-root coefficient. Four times the energy buys only twice the dip.
4. **How much averaging stops it?** We tested averaging over more directions:
   - over time at one point: no limit at all, even for one particle;
   - over time plus two sideways directions: still no limit;
   - over both light directions plus one sideways direction: still no limit;
   - over **all four** directions of spacetime: a finite limit appears, about −0.00017/(σ_v² L²). Here σ_v is the averaging length along the light direction and L is the sideways averaging length.

   This last result so far ignores antiparticle effects, which we have not finished.
5. **Practical meaning.** The negative dip is always paid for with more positive energy elsewhere in the same state. Nothing here produces free energy. To see the effect with real electrons over a 1-micron patch, the electrons would need light-front momentum b ≳ m²σ_v/4 ≈ 3 × 10² GeV (a ≈ ħc/σ_v ≈ 0.2 eV), or equivalently, in a frame where the electron is slow, smearing structure on the scale of the electron's Compton wavelength (about 2.4 × 10⁻¹² m).

Calculus-level picture: the result is ⟨T⟩ = ∫∫ c(a)c(a′) (a + a′)/2 · K(a − a′) da da′ with K a positive bell curve. If c is positive where a is small and negative where a is large, the cross terms win. Averaging over more directions makes K narrower in more variables, which shrinks the region where the cross terms can win. Only when all four directions are averaged does that region become finite.

---

## 3. Verified discoveries and their significance

1. **CP084 confirmed independently** (C1). The DSNEC of arXiv:2405.10228v2, Eqs. 46 and 50, is false as stated, for fixed-transverse-point smearing.
2. **Minimal counterexample: N = 2** (C4). Two fermions in one smooth orbital violate Eq. 50 by a factor of 1.90 (limit 1.926), and the one-particle infimum is 96.3% of the bound (C3). The violation is near-threshold and structural, not a large-N effect. Significance: any repaired fermionic DSNEC at a fixed transverse point must fail at N = 2. A one-particle bound alone cannot be the right object.
3. **Exact light-front reduction** (C2). This reduces every smeared one-particle T_vv problem to Re⟨aΦ, KΦ⟩. It makes the mass-independence, the b-translation invariance, and all the scaling laws transparent and computable.
4. **Sharp √E constant in the particle sector** (C7, C8). The exponent 1/2 is attained, with coefficient 3.437e-4, which bounds from below the true optimal coefficient. CP085's constant is 67 times larger.
5. **Averaging-dimension classification** (C9–C14):
   - no bound along timelike worldlines, even for one particle. This differs from the scalar case (Fewster–Roman theorem);
   - no bound for (t, x, y) or (u, v, x);
   - 3D divergence at an L-independent rate;
   - a particle-sector bound only under full 4D smearing, scaling as 1/(σ_v² L²).

   If the 4D result survives the pair sector, then the natural fermionic null-energy inequality is a spacetime-volume (4D) inequality whose bound does not depend on the second null width. That is a qualitatively different object from the scalar DSNEC.

---

## 4. Falsified hypotheses (this cycle)

| Hypothesis | Verdict |
|---|---|
| H-a: CP084's bound violation needs many particles (N ~ 10³) | **Falsified**: N = 2 suffices (C4) |
| H-b: the massive suppression in the paper's Fig. 1 reflects the true mass dependence | **Falsified**: the one-particle infimum is m-independent (C3, C5) |
| H-c (mandate): 3D averaging makes the sum converge | **Falsified** for (u, v, x) and (t, x, y) (C9, C13) |
| H-d (mandate's alternative): "3D weakens individual contributions but the sum still diverges" | **Confirmed** for (u, v, x) (C10) |
| H-e: even 4D averaging diverges (log-type) | **Falsified in the particle sector** (C11). This was my own initial heuristic, recorded in the session notes before computing. |
| H-f (my intermediate band formula, E06(1)): t3 = 7.41e-5 | **Wrong** (Jacobian error), corrected to 1.1016e-4 (E06b) |
| H-g: by analogy with scalars, Dirac null energy averaged along timelike worldlines obeys a QI | **Falsified**, one-particle (C12) |

---

## 5. Comparison with established physics

- **Scalar fields.** One-particle null-energy forms are positive (√(aa′)K√(aa′)), the DSNEC at a fixed transverse point exists (Fliss–Freivogel–Kontou, 2111.05772, abstract), and null QIs along timelike worldlines exist (Fewster–Roman, abstract). Free Dirac fields differ on all three counts (C3, C12).
- **Dirac energy density.** QWEIs along timelike curves are established (Fewster–Verch, math-ph/0105027; Fewster–Mistry, gr-qc/0307098; abstracts). Nothing here contradicts them: they concern T_00, not T_vv. Pointwise single-particle negativity was already known (Vollick, gr-qc/9806064, abstract). The new content is about *smeared null* energy and its scaling.
- **ANEC.** The light-front reduction shows ∫dv T_vv ≥ 0 along every null line for one-particle states, consistent with ANEC. All negativity requires finite v-smearing.
- **Fewster–Roman's null-geodesic no-go** (scalar, 4D) has a fermionic strengthening here: even timelike averaging fails.
- **Spatial averaging.** Ford–Helfer–Roman (gr-qc/0208045, abstract) show scalar fixed-time spatial QIs do not exist. The fermionic analogue for T_vv is untested here (open).
- I found no published fermionic null-energy inequality with transverse smearing (arXiv searches in the literature record). That is weak evidence, not an originality claim.

---

## 6. Limitations

1. **Pair and antiparticle sectors are excluded** from all infimum computations. These suffice for unboundedness claims (C6, C9, C12, C13), but not for the 4D boundedness claim (C11). The full-Fock infimum is Tr[M(χ_{M<0} − P₋)], over the whole one-particle Dirac space including a < 0; it is the next computation.
2. **Frozen-b approximation** for 3D and 4D trace densities. 3D is cross-checked against a direct compression; for 4D, see the addendum.
3. **Gaussian smearing only.** 4D results are for m = 0 only. Mass effects in 3D and 4D are untested.
4. CP085's proof is not audited. The paper's Eqs. 32–33 and the μ₊ < 0 issue are not re-derived.
5. The literature audit is limited to arXiv abstracts and searches. No citation databases were reachable, so the dependency classification of citing works (FNE-05) is incomplete: only 2405.05963 was identified as potentially dependent.
6. The (t, x, y) coefficient is for one packet family, not optimized.
7. Physical-realization statements (Sec. 2, item 5; C15) are order-of-magnitude only.
8. Interacting fermions (FNE-03) are untouched this cycle. No free-field result here is claimed to extend to them.

---

## 7. Updated research direction (cycle 2 plan)

1. **Full-Fock 4D bound.** Add the a < 0 (antiparticle) block and pair terms in the light-front reduction. Compute the exact infimum Tr[M(χ_{M<0} − P₋)] per angular channel. This decides whether C11 is a genuine 4D fermionic DSNEC, and gives its sharp constant.
2. **4D scaling and mass:** dependence on m, on the smearing shape, and on σ_u → 0 (where frozen-b fails).
3. **The remaining 3-direction omissions:** (v, x, y), (u, x, y) and fixed-time spatial smearing.
4. **Analytic proof** of the 4D particle-sector bound. Candidate route: the double-commutator decomposition aK + Ka = 2√a K √a + [√a, [√a, K]], with a trace-norm estimate for the commutator term localized to b ≲ σ_v/L².
5. **CP085 audit,** and closing the 67× gap with pair states.
6. **FNE-03 scoping:** which interacting settings admit a light-front good-component reduction (perturbative QED with external fields); and effective analogues (Dirac materials) versus genuinely relativistic null energy.
7. **FNE-05:** retrieve and read the full texts of 2111.05772 (does the scalar proof smear transversally?) and 2405.05963 (does it use the fermionic DSNEC?).

---

## 8. Reproducibility package

- `code/`: e01–e06b (Python 3, numpy, scipy; see `VERSIONS.txt`). Each script writes the JSON in `results/` named in `REGISTRY.md`.
- `reproduce.sh` reruns all experiments into a temporary directory and compares the key numbers with the committed JSON to a relative tolerance of 1e-8.
- `SHA256SUMS` covers code and results.
- Runtime: about 10 minutes on 4 cores. E06(3) dominates.
- Every number in this report traces to a JSON field listed in `REGISTRY.md`.

---

## Addendum: E06(3) direct 4D validation (same day)

The direct (non-frozen) computation uses exact P = 2√(ab), resolves angular channels, and covers a, b on Gauss grids:

| L | b-range | direct Tr Q⁻ (one spin) | frozen-b prediction | ratio | L² × direct |
|---|---|---|---|---|---|
| 1.0 | (0, 10] | 1.04096e-4 | 7.92495e-5 | 1.31 | 1.041e-4 |
| 0.7 | (0, 18] | 1.85001e-4 | 1.63032e-4 | 1.13 | 0.907e-4 |
| → 0 | — | — | — | → 1 (expected) | 0.858e-4 (frozen asymptote) |

Findings:
- The direct values are finite.
- The frozen-b method underestimates the negativity at finite L, by 31% at L = 1 and 13% at L = 0.7. The gap shrinks as L decreases, as it should, because the b-scale ~σ_v/L² over which q varies grows relative to the u-coherence width 1/σ_u.
- The particle-sector 4D infimum (both spins) is therefore about −2.1e-4/L² at L = 1 and −1.8e-4/L² at L = 0.7, tending to −1.717e-4/(σ_v² L²) for L ≪ √(σ_vσ_u).

Discretization and truncation convergence at L = 1 (E06c): four grid/cutoff settings give 1.0371e-4 to 1.0424e-4 (spread 0.5%), so the direct value is converged to well below the 31% frozen-b gap. C11 remains limited to the particle sector.
