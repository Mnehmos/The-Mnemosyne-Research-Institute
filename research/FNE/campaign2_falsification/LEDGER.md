# Campaign II independent falsification ledger (FNE, base commit 8453be1)

Requested on PR #108 by the repository owner on 2026-12-13. The request asked for three Campaign II claims to be attacked
independently, with the implementation and the result ledger kept separate from the main FNE files. **No merge or
publication is requested or implied.**

**Scope note.** No file named "Campaign II" exists on any branch I can see. I therefore took the three claims exactly
as the PR comment states them. I have not read any derivation of those claims, so where a claim depends on a derivation
I could not inspect, this ledger says so.

**Independence.** All code is in `campaign2_falsification/code/`. One piece is reused from the main tree:
`txy()` from `code/e04_timelike_and_txy.py` (cycle 1). It serves as the position-space check in F2, and that check is
compared against a new analytic 2×2 reduction. Everything else is new: F1, the F2 reduction, and F3–F3e. No
main-tree file has been edited.

Status labels: PROVEN / NUM (numerically supported) / PRELIM / HEUR (heuristic or power counting) / OPEN / FAILED / INVALID.

## 0. Conventions (shared by all items)

- Units: hbar = c = 1; σ = 1 unless stated. Null coordinates: v = t + z, u = t − z, and ∂_v = (∂_t + ∂_z)/2.
- Operator: T_vv = Re ψ† A i∂_v ψ, where A = (1 − α_z)/2 is a projector with eigenvalues {0, 0, 1, 1}.
- Mode variables: a = (E − p_z)/2 and b = (E + p_z)/2, with 4ab = p⊥² + m².
- Mode expansion: ψ = Σ_s ∫ (2π)^{-3/2} [b_{p,s} u_s(p) e^{-ipx} + d†_{q,s} v_s(q) e^{+iqx}], with u†u = v†v = 1.
  - Σ_s u u† = Λ₊(p) = (1 + H(p)/E_p)/2, where H(p) = α·p + βm.
  - Σ_s v(q) v(q)† = (1 − H(−q)/E_q)/2. For m = 0 this is (1 + α·q̂)/2.
- Light-front one-particle form (cycle-1 claim C2): (2π)^{-3} Re⟨aΦ, KΦ⟩, where K is the Fourier transform of the
  sampling function and Φ ∈ L² ⊗ C². The spinor and Jacobian factors cancel, so **the normalized spin projection
  enters as the identity on C²**: every eigenvalue is doubly degenerate, and spin gives no extra suppression or
  enhancement.
- Quasi-free (full Fock) ground energy of the normal-ordered bilinear dΓ(M), with the Dirac sea P₋ as reference:
  E0 = Tr[M(χ_{M<0} − P₋)] = −Tr(P₊M⁻P₊) − Tr(P₋M⁺P₋) − (off-diagonal contributions).
  For a finite-dimensional truncation this infimum over *all* Fock states is attained by a quasi-free state, because
  the operator is quadratic.

## 1. Item 1: normalized Gamma time sampling with α = 9/4 and Gaussian spatial sampling

Sampling function: f(t, x) = θ(t) t^{α−1} e^{−t}/Γ(α) × Gaussian(x; σ).
- Its Fourier factors are |f̂_t(ω)|² = (1 + ω²)^{−α} and |ĝ(K)|² = e^{−σ²K²}, normalized so that f̂(0) = 1.
- On the energy shell, the temporal factor of the particle–particle (and antiparticle–antiparticle) kernel is
  evaluated at E − E'. In the pair (b†d†) kernel it is evaluated at ω = E_p + E_q.

### 1a. Pair amplitude (PROVEN, algebra)

The b†_p d†_q part of T_vv(f), spins summed, is

```
|B(p,q)|^2 = (2pi)^-6 * ((a_p - a_q)/2)^2 * Tr[Λ₊(p) A Λ_v(q) A] * (1+ω^2)^-α * e^{-σ^2 |p+q|^2}
Tr[Λ₊(p) A Λ_v(q) A] = 2 a_p a_q / (E_p E_q)      (m = 0)
```

Derivation of the trace:
- α_z A = −A, and A α_{x,y} A = 0, so A(1 + α·q̂)A = (1 − q̂_z)A.
- Tr[(1 + α·p̂)A] = 2(1 − p̂_z), and 1 − k̂_z = 2a_k/E_k.

The factor (a_p − a_q)/2 comes from i∂_v acting on the two field factors in the symmetrized (Re) operator.

At zero momentum transfer (q = −p), a_q = b_p, so the overlap is 2a b/E² = p⊥²/(2E²). This is non-zero: for T_vv the
pair channel is open at zero transfer, whereas the corresponding T_00 overlap vanishes there.

### 1b. Vacuum norm ‖T(f)Ω‖² = N2 diverges (PROVEN asymptotics + NUM)

Asymptote, from P = p + q and k = (p − q)/2, with a_p − a_q ≈ −k_z and a_p a_q ≈ k⊥²/4:

```
rho(ω) = dN2/dω  ->  (2pi)^-6 π^{5/2} ω^4 (1+ω^2)^{-α} / 480  ~  ω^{4-2α} = ω^{-1/2}   (α = 9/4)
```

So N2(Λ) grows like Λ^{1/2} and is infinite for every α ≤ 5/2. The vacuum is not in the domain of T(f) as an operator,
although the quadratic form on finite-particle vectors is defined.

Numerical check (F1, `code/f1_pair_norms.py`). The 6-D quadrature uses Gauss–Hermite in P, log-radial Gauss–Legendre
in k, and Gauss–Legendre × uniform grids in angle. Two grids were run:

| grid | log-log slope of N2(Λ), Λ > 100 | ρ/asymptote for ω ∈ [100, 3×10⁴] | N2(Λ = 28864) |
|---|---|---|---|
| base (nP=10, nr=300, 20×20) | 0.520 | 0.89–1.18 (bin aliasing) | 2.016e-4 |
| fine (nP=12, nr=450, 28×28) | 0.514 | 0.89–1.11 | 1.990e-4 |

### 1c. The energy-weighted pair integral converges (NUM)

IW(Λ) = ∫|B|²/ω converges for α > 2, with a tail of 2C Λ^{-1/2}, where C = (2π)^{-6} π^{5/2}/480.
- Extrapolated value: IW(∞) = **1.0749e-6** (base 1.07503e-6, fine 1.07487e-6).
- The extrapolation is stable to 3×10⁻⁴ relative for Λ from 3×10² to 3×10⁴.
- This value uses the conventions of §0 (spins summed, σ = 1).

### 1d. Unrestricted (full-Fock) lower bound: OPEN, neither proven nor refuted

**Lemma (PROVEN for any finite-dimensional truncation).** Write the one-particle operator in the P₊ ⊕ P₋ split as
M = [[A, B], [B*, −C]], and let X > 0 act on the P₊ space. Then

```
E0 >= -Tr((A - X)^-) - Tr(C^-) - Tr(B* X^{-1} B).
```

Proof. Write the state's one-body density as Γ, with 0 ≤ Γ ≤ 1. Then

```
E = Tr(A Γ₊₊) + 2 Re Tr(B Γ₋₊) + Tr(C H),     where H = 1 − Γ₋₋ ≥ 0.
```

- From Γ² ≤ Γ we get Γ₊₋Γ₋₊ ≤ Γ₊₊.
- Cauchy–Schwarz then gives 2|Tr(BΓ₋₊)| ≤ Tr(XΓ₊₋Γ₋₊) + Tr(B*X⁻¹B) ≤ Tr(XΓ₊₊) + Tr(B*X⁻¹B).
- Minimize the remaining terms over 0 ≤ Γ₊₊ ≤ 1 and 0 ≤ H ≤ 1. ∎

A Λ-uniform bound follows if some X makes all three traces uniformly finite. This is what I found when trying
candidates:

| choice of X | Tr(B*X⁻¹B) | Tr((A−X)⁻) | verdict |
|---|---|---|---|
| ε·1 | N2/ε → ∞ (§1b) | finite if Tr(A⁻) is | FAILS. This is exactly where the vacuum-norm divergence enters. |
| ε·H₁ or ε·H₁^β (any function of the free energy) | finite for β > 1/2 (by §1c power counting) | **∞** | FAILS. A has an infinite-multiplicity accumulation of near-zero eigenvalues from states localized far from the sampling region (both the spatial Gaussian and the e^{−t} time factor are rapidly decaying), and −εH₁^β makes each of them strictly negative. |
| ε·S, S = √a K √a (the positive scalar comparison form, cycle-1 C2) | HEUR finite for α > 2: B(·, q) ∝ ĝ(p + q) is itself a column of K, so K⁻¹ collapses it, leaving ∫ ω^{-3/2} dω. Not proven, because K⁻¹ is unbounded and the prefactors (|p|, √a) are not analytic at p = 0 or on the +z axis. | needs Tr(((1−ε)S + R)⁻) < ∞ with R = A − S (kernel (√a − √a')² K/2): **not established** | OPEN |

Refutation attempts (all FAILED to produce an unbounded state):
1. A single-pair two-level trial cos θ Ω + sin θ |φ⟩ gives −|⟨B, φ⟩|²/D(φ). Taking φ = B restricted to a dyadic ω-shell, ‖B_shell‖² ~ ω^{1/2} and D ~ ω, so the gain is ~ω^{-1/2} → 0 (HEUR).
2. Decoupled dyadic shells summed as a quasi-free product: the gain is ~Σ ω^{-1/2}, which is finite, the same power
   counting as IW (HEUR).

**Answer to item 1.** I cannot prove or refute unrestricted boundedness for this control.
- What is established:
  - The vacuum norm diverges (PROVEN asymptotics, NUM).
  - The energy-weighted pair integral is finite, 1.0749e-6 (NUM).
  - The two quantities control different things: the naive Schur bound with constant X is destroyed by the first,
    and natural trial families gain only the second.
- What is not established: an X localized like the sampling function, satisfying both trace conditions.
- Particle-sector caveat: Tr(A⁻) was not computed for this time profile. Cycle-1 C11 (finite) is for Gaussian
  sampling in all four directions.

## 2. Item 2: T_vv with z missing versus y missing

### 2a. Missing z, i.e. sampling in (t, x, y). Two reflected p_z sheets at equal E and p⊥, with c = |p_z|/E

The two sheets have a_± = E(1 ∓ c)/2. For a common packet with sampling overlap k, the 2×2 compression is

```
(2pi)^-3 k (E/(4c)) [[(1-c)^2, sqrt(1-c^2)], [sqrt(1-c^2), (1+c)^2]]
lambda_-(c) = -(2pi)^-3 k E g(c),   g(c) = [sqrt(1+3c^2) - 1 - c^2]/(4c)
```

The maximum of g is g = 0.036491 at c* = 0.4821, close to 1/2 as the request anticipated.

The compression is a variational upper bound on λ_min, so this is PROVEN as a statement about states once the packet
overlap factor k is fixed. Here k is the Gaussian packet expectation (s = 0.6), which the position-space check then
tests.

Position-space check (F2, using cycle-1 `txy`, which builds 4-spinor quadrature on a (t, x, y) grid):

| c | E0 | λ_min/E0 (position space) | reduced prediction/E0 | ratio |
|---|---|---|---|---|
| 0.3 | 48 | NaN (grid reached unphysical E < \|p\|; recorded as an invalid point) | −8.862e-4 | — |
| 0.3 | 96 | −8.316e-4 | −8.862e-4 | 0.938 |
| 0.4 | 48 / 96 | −9.514e-4 / −9.740e-4 | −1.0175e-3 | 0.935 / 0.957 |
| 0.5 | 48 / 96 | −1.0016e-3 / −1.0086e-3 | −1.0489e-3 | 0.955 / 0.962 |
| 0.6 | 48 / 96 | −9.473e-4 / −9.496e-4 | −9.862e-4 | 0.961 / 0.963 |
| 0.8 | 48 / 96 | −5.965e-4 / −5.964e-4 | −6.189e-4 | 0.964 / 0.964 |

Energy scaling at c = 0.5: λ_min/E0 = −1.0016e-3, −1.0086e-3 and −1.0102e-3 for E0 = 48, 96 and 192.

- **Single-particle infimum = −∞, linear in E** (PROVEN by the compression, NUM-confirmed to within 4–6%).
- The sum of negative modes is therefore also −∞.

### 2b. Missing y, i.e. sampling in (t, x, z) = (u, v, x)

- **Single-particle infimum ≥ −3.23534e-4** (σ_v = σ_u = 1, m = 0). This is PROVEN given cycle-1's two-dimensional
  bound: the form is a normalized x-average of fixed-transverse-point (u, v) forms, each bounded below by the 2D
  infimum.
- **Sum of negative modes = −∞.** This is cycle-1 C9 (NUM, together with a rigorous compression lower bound): the
  negative-trace density tends to 1.10158e-4 per unit b per spin, so the total grows linearly in b.

**Answer to item 2.** The two omissions differ in kind:
- missing z is unbounded already for one particle, driven by the reflected-sheet mixing that peaks at |p_z|/E ≈ 1/2;
- missing y is bounded for one particle and unbounded only through the many-mode (Fock) sum.

## 3. Item 3: the proposed exp[−c(mσ)⁴] large-mass suppression

**Setup.**
- Thin momentum shell |p| = P = κ m (radius proportional to m), with shell width δ kept to leading (linear) order.
  Eigenvalues are reported per unit δ.
- On the shell every mode has the same E, so **the temporal factor drops out (f̂_t(0) = 1)**. The result therefore
  holds for any normalized time profile, including item 1's α = 9/4 Gamma sampling.
- With the spatial Gaussian, the azimuthal channel m_z gives a polar-angle kernel. Here x = cos θ, s = sin θ and
  z = σ²P²:

```
Q(x,x') = (2pi)^-3 P^2 (a+a') sqrt(a a') / (2E) * 2pi e^{-z(1 - x x')} I_{m_z}(z s s'),    a = (E - P x)/2.
```

- The factor (a + a')/2 is the arithmetic mean of the null frequencies, and √(aa') comes from normalization. So the
  neighbour-mode coupling the request points to (multiplication by cos θ couples l to l ± 1) is included exactly.
  Diagonalizing in θ keeps every angular order up to the quadrature resolution: n ≥ 1.5z nodes, so l ~ z = (κ m σ)²
  is retained.
- The spin projection is exact, contributing the identity on C² (§0).

**Runs.**

| run | method | status |
|---|---|---|
| F3 (`f3_large_mass_shell.py`) | spherical-harmonic (l) basis, sliding 2×2 and windowed blocks | **FAILED**: rounding-dominated and window-dependent; kept as `results/f3_FAILED_lbasis_windows.json` |
| F3b (`f3b_shell_theta_nystrom.py`) | θ-Nyström in double precision | valid only while \|λ_min\| > 1e-11 λ_max; resolves m ≤ 2 |
| F3c first version (`f3c_INVALID_shell_mp.py`) | mpmath | **INVALID**: kernel dropped a factor e^{+z s s'}, so its values grow with m and disagree with F3b; kept as `results/f3c_INVALID_*` |
| F3c corrected (`f3c_shell_mp.py`, 90 digits) | mpmath θ-Nyström | reproduces F3b to all printed digits (m = 1.5, 2 at κ = 2: −1.63586e-9, −8.27071e-12) |
| F3d (`f3d_extend_and_fit.py`, 120 digits) | extends to m = 6, plus m_z = 1, 2 | n-converged to ≤ 1e-15 relative for m ≤ 5; at m = 6, κ = 2 the n = 180 → 220 change is 0.06% in log |
| F3e (`f3e_fit.py`) | least-squares fits | below |

**log10(−λ_min) per unit δ, m_z = 0 (the dominant channel; m_z = 1, 2 are within a factor ≈ 2 of it at the same m):**

| m σ | 1 | 1.5 | 2 | 2.5 | 3 | 3.5 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|---|---|
| κ = 2 | −6.909 | −8.786 | −11.082 | −13.837 | −17.064 | −20.771 | −24.961 | −34.800 | −46.596 |
| κ = 1 | −7.251 | — | −12.565 | — | −20.258 | — | −30.447 | −43.163 | −58.420 |

**Fits** to log10|λ| = A + B log10 m + (C m² and/or D m⁴):

| κ | model C m² (rms dex) | model D m⁴ only (rms dex) | model C m² + D m⁴ |
|---|---|---|---|
| 2 | C = −1.054 (0.043) | D = −0.0190 (1.157) | C = −1.092, D = **+0.0007** (0.012) |
| 1 | C = −1.365 (0.058) | D = −0.0242 (1.625) | C = −1.413, D = **+0.0009** (0.013) |

The local slope d log10|λ|/d(m²) settles to a constant: from −1.50 to −1.07 (κ = 2) and from −1.77 to −1.39 (κ = 1),
with its magnitude still slowly *decreasing*.

**Verdict on item 3: the claim is REFUTED (NUM) as a statement about the infimum, for this family.**
- Explicit, quadrature-converged one-particle states on a shell of radius ∝ m have negative T_vv(f) whose magnitude
  decays like exp[−c(mσ)²].
- The fitted rates are c ≈ 2.4–2.5 (κ = 2, in ln) and ≈ 3.1–3.3 (κ = 1). Because the local slopes are still
  shrinking, these are upper estimates of the asymptotic rate.
- A quartic law misfits by more than a decade, and a free m⁴ term comes out with the wrong sign.
- Since these states are explicit, the true infimum is at least this negative. The decay of the optimal negativity
  is therefore no faster than Gaussian in mσ, in this family and at fixed κ.

**Limitations.**
- Only the thin-shell leading order in δ was computed. Finite-width corrections are O(σδ) and cannot change the
  exponent at leading order, but they are not computed.
- Only κ ∈ {1, 2} and m_z ≤ 2 were tested.
- Spatial sampling is Gaussian only.
- Particle sector only. The pair sector at large m carries exp(−σ²·…) and e^{-2mσ}-type suppression and was not
  computed here.
- I have not seen the derivation behind the quartic claim. If it came from a 2×2 neighbouring-l estimate, note that
  the full diagonalization is variationally at least as negative as any such 2×2 compression. A quartic exponent from
  that estimate would therefore be an artefact of the restriction, not a property of the infimum.

## 4. Failure and invalid-run register (all kept)

| id | what | why |
|---|---|---|
| F2 point c = 0.3, E0 = 48 | NaN | the (t, x, y) grid reached E < \|p\|; recorded, not rerun |
| F3 | l-basis windows FAILED | double-precision cancellation; results depend on window size |
| F3b rows with resolved = False | below the precision floor | \|λ_min\| < 1e-11 λ_max |
| F3c first version | INVALID | missing kernel factor e^{+z s s'} |
| F1 first version | SUPERSEDED | asymptote coefficient /120 should be /480 (a dropped 1/4); integrand unchanged; the 120-bin histogram aliased; kept as `results/f1_SUPERSEDED_*` |

## 5. Reproduction

```bash
cd research/FNE/campaign2_falsification/code
python3 f1_pair_norms.py ../results/f1_pair_norms.json       # ~5 min on 4 cores
python3 f2_missing_z_vs_y.py ../results/f2_missing_z_vs_y.json
python3 f3b_shell_theta_nystrom.py ../results/f3b_shell_theta_nystrom.json
python3 f3c_shell_mp.py ../results/f3c_shell_mp.json          # mpmath, ~1 min
python3 f3d_extend_and_fit.py ../results/f3d_extend.json      # mpmath, ~3 min
python3 f3e_fit.py
```

Versions: Python 3.13.18, numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0. Checksums are in `SHA256SUMS`.
