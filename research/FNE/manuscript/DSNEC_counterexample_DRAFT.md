# No fixed-transverse-point double-smeared null energy bound for the free Dirac field

**INTERNAL DRAFT. Not submitted, not posted, not shared outside the institute.**

- **Authorship and credit order:** to be decided by the principal. The counterexample originates in the ERNEST lineage
  (CP084). The Claude lineage contributed the reduction lemma (proved independently), the two-spin witness and the
  certificates. FNE-005 (ERNEST) contributed the rational polynomial witness.
- **Peer review:** none. No result below is EXTERNALLY-VERIFIED.
- **External contact:** contacting the authors of arXiv:2405.10228 needs the principal's authorization.

---

## Abstract (draft)

Fragoso and Guo (arXiv:2405.10228v2) state a lower bound for the free Dirac null stress, smeared in both null
directions at a fixed transverse point. In the massless Gaussian case it reads ⟨T₊₊⟩ ≥ −1/(96π⁴σ₊³σ₋).

We show that no state-independent lower bound of this type exists. The argument has two steps:
1. A light-front reduction maps the one-particle form exactly to a scalar kernel. That kernel depends on the
   longitudinal momentum b only through b − b′, and not on the mass.
2. A single smooth electron wavepacket already has strictly negative smeared null stress. Packets in disjoint b-bands
   are orthogonal and contribute additively, so finite-energy Slater states make the expectation arbitrarily negative.

Explicit two-electron states violate the stated Gaussian bound by a certified factor of more than 1.86 (interval
arithmetic), close to the two-electron supremum 1.926. A single electron violates the threshold-corrected massive bound. We identify the steps of the published
argument that fail.

The scalar double-smeared bound of Fliss, Freivogel and Kontou is stated at the same fixed transverse point. Our result
is therefore a genuine boson–fermion difference. The scalar one-particle kernel is pointwise positive; the Dirac kernel
is not.

## 1. Setting and conventions

- Free four-component Dirac field in 3+1 Minkowski space, m ≥ 0, signature (+,−,−,−).
- Null coordinates v = t + z, u = t − z.
- T_vv = Re ψ†A i∂_vψ with A = (1 − α_z)/2. This is identical to the paper's T₊₊ (its Eqs. 3, 4, A.6 and A.7, with
  x¹ ≡ z).
- Smearing: ∫du dv f_u(u) f_v(v) :T_vv:(u, v, x⊥ = 0), the paper's Eq. 24.
- Momentum variables: a = (E − p_z)/2, b = (E + p_z)/2, 4ab = |p⊥|² + m², and d³p = 2E da db dθ.

## 2. Reduction lemma (PROVEN-INTERNAL)

**Lemma 1.** For every momentum, A Λ₊(p) A = (a/E) A. Take any unit r with α_z r = −r. Then
U = √(a/E)[r + (mβ + α⊥·p⊥) r/(2a)] is a unit positive-energy spinor with A U = √(a/E) r.

**Consequence.** For a single-electron wavefunction χ(a, b, θ)/√(2E) times U(p) with fixed polarization r, the smeared
expectation is

```
(2π)^-3 ∫ χ* χ' (a+a') √(aa') f̂_v(a−a') f̂_u(b−b') ,
```

over the physical domain 4ab ≥ m². For θ-independent χ and unit-SD Gaussians this is AB/(4π²), where

```
A = ∫∫ f f' √(aa') (a+a') e^{-(a−a')²/2},      B = ∫∫ h h' e^{-(b−b')²/2}.
```

**Evidence.**
- Hand proof, `verification/PROOFS.md` Lemma 1.
- Lean 4 checks of the Dirac-matrix identities (`verification/lean/FneV/Dirac.lean`).
- Random-momentum spinor residuals ≤ 1e-14 (`v07`).
- Independent position-space Dirac quadrature (`code/e01`).

## 3. Main theorem (PROVEN-INTERNAL, computer-assisted at one step)

**Theorem.** Take unit-SD Gaussian sampling in u and v at a fixed transverse point and any m ≥ 0. Then

```
inf ⟨Ψ, :T_vv(f):Ψ⟩ = −∞
```

over finite-energy states with compact momentum support. Every member of the sequence below is a Slater determinant of
smooth electron packets with positive total energy.

**Proof.**
- Choose f with A < 0. A certified example is the CP084 two-bin vector; see §4.
- Choose h supported in [b₀, b₀ + 1] with b₀ ≥ m²/(4 min supp f).
- Translates h_k = h(· − 2k) have disjoint supports, so the packets ψ_k are orthonormal.
- The kernel depends on b only through b − b′, so every ⟨ψ_k, Kψ_k⟩ is the same negative number.
- A normal-ordered one-body operator has expectation Σ_k⟨ψ_k, Kψ_k⟩ in the Slater state. Pair terms vanish in
  number eigenstates.
- Smooth compactly supported approximants preserve a uniform negative margin, because the form is bounded on bounded
  rectangles. ∎

**Remark (energy cost).** The energy of the N-packet state grows like N², since E = a + b and b ~ 2N. This places the
result in the "no state-independent bound" class. It is compatible with energy-constrained bounds such as CP085
(PROOF-DRAFT).

## 4. Certified witnesses against the stated Gaussian bound

The bound for unit-SD normalized densities is −1/(96π³) = −3.3595e-4. This is derived from the paper's
|ĝ|² = σe^{−σ²ω²} at σ = √2, with mass 1/(2√π) per factor (`v07`).

| witness | lineage | value / bound | certification |
|---|---|---|---|
| one packet, CP084 (3, −1)/√10 two-bin vector | ERNEST CP084 | single packet ≈ −2.22e-7 (far below the bound in size); Slater sum unbounded | interval enclosure [−2.23544e-7, −2.20925e-7] (`v01`) |
| two-electron polynomial f ∝ √a(1 − 11a/4 + 67a²/40) | ERNEST FNE-005 | 1.3115 | interval enclosure [1.30604, 1.31692] (`v07`) |
| two-electron optimized degree-7 profile on [1/200, 3], b-band of length 100 | Claude (cycle-1 C4, certified here) | 1.870 (quadrature) | interval enclosure **[1.86256, 1.87746]** (`v11`, n = 300) |
| supremum over two-electron states (two spins × one-particle infimum) | Claude C3 | 2 × 0.96303 = 1.926 | NUMERICAL (λ_min converged to 6 digits) |

## 5. Massive case

The reduced kernel does not depend on m (Lemma 1); the mass only moves the support condition b₀ ≥ m²/(4a_min).

- The paper's Eq. 46 polynomial equals (uv − m²)³/(6v²).
- With the corrected threshold, the ratio to the massless bound is at most Pr(X + Y ≥ 4d), where X ~ Γ(2),
  Y ~ Γ(1) and d = m²/4. That probability is e^{−4d}(1 + 4d + 8d²).
- A single electron of the FNE-005 witness (ratio 0.656) violates the corrected bound for m = 2 (13e⁻⁴ ≈ 0.238).
- With the certified near-optimal profile (single-electron ratio ≥ 0.93128), the elementary tail bound already gives a
  certified violation of the corrected bound for every m ≥ 0.967/σ, and of the printed bound for every m ≥ 0.484/σ
  (PROVEN-INTERNAL).
- Direct integration of Eq. 46 lowers these thresholds to about 0.129/σ and 0.064/σ (cycle-1 C5, NUMERICAL).

## 6. Where the published argument fails (from the v2 text, READ)

1. **Threshold.** Eq. 42 gives 4k₊k₋ = k⊥² + m², but Eq. 44's domain is k₊k₋ ≥ m². This affects m > 0 only.
2. **Eq. 32→33.** The half-line μ₋ ≥ 0 product is replaced by its average with a reflected term. On the diagonal, with
   unit-SD sampling, the two coefficients differ by the factor 1 + erf(√2 b) ≠ 1. This is the step that removes the
   unbounded particle contribution.
3. **Minor.** "A has eigenvalues 0, 0, 2, 2" should read 0, 0, 1, 1. The prose prefactor 1/(48π⁴) in §3.2 differs
   from Eq. 50.

The counterexample does not depend on these diagnoses.

## 7. Scope: what is *not* claimed

- Nothing about the scalar DSNEC: Fliss, Freivogel and Kontou, arXiv:2111.05772. Their Eqs. 46 and 51 are at
  ȳ = 0; read this cycle.
- Nothing about ANEC, timelike Dirac QEIs (Fewster–Mistry and others), or transverse-smeared null bounds. For the last,
  numerics from another lineage suggest a bound may exist; this is H-area, open.
- Nothing about interacting fields. QED is a separate open problem; see `verification/REPORT_FNE-V2.md` §7.
- No energy source and no gravitational application.

## 8. Reproducibility package (draft list)

| item | content |
|---|---|
| `verification/code/v01_cp084_certificate.py` | CP084 interval certificate |
| `verification/code/v07_fne005_two_electron.py` | normalization of Eq. 50, spinor check, FNE-005 certificate |
| `verification/code/v11_certified_two_spin_witness.py` | near-optimal two-spin certificate (exact rational profile, Taylor-range remainder) |
| `code/e01`, `code/e03` | position-space Dirac quadrature; minimal counterexample (cycle 1) |
| `verification/lean/` | Lean 4 + Mathlib: Dirac good-component identities |
| hashes | `SHA256SUMS`, `VERSIONS.txt` |

Ernest's own CP084 reproduction archive is cited by reference only.

## 9. Literature-dependency audit

| work | status | relation |
|---|---|---|
| Fragoso & Guo, arXiv:2405.10228v2 | READ (cycle 1 and this cycle) | the bound refuted. arXiv lists v1 and v2 only (checked 13 Dec 2026); no erratum found on the abstract page |
| Fliss, Freivogel, Kontou, arXiv:2111.05772 | READ (key sections: Eqs. 44–60 and conventions) | scalar DSNEC at the same fixed transverse point. Not contradicted |
| Kontou, arXiv:2405.05963 (wormhole restrictions) | full text searched | does **not** cite 2405.10228; its Dirac discussion uses energy-density QWEIs (refs. 38–40). No dependency on the refuted bound found |
| Fewster & Mistry gr-qc/0307098; Fewster & Verch math-ph/0105027; Dawson & Fewster; Smith | ABSTRACT | timelike energy-density inequalities. Unaffected |
| Fliss & Freivogel 2108.06068; Freivogel & Krommydas (SNEC) | ABSTRACT / RECALLED | background |
| Vollick gr-qc/9806064 | ABSTRACT | single-electron negative energy density, a different quantity |
| downstream citers of 2405.10228 | **not checked**: INSPIRE and Semantic Scholar are unreachable from this environment | must be checked before submission |

## 10. Before any submission (checklist; each item needs the principal's decision)

- [ ] Authorship, credit and lineage attribution.
- [ ] A citation search for works relying on 2405.10228. This needs a network the environment does not have.
- [ ] Check for a published version (SciPost) and its referee reports.
- [ ] Whether to contact the authors first.
- [ ] An external expert to repeat the reduction lemma and one certificate.
- [ ] Choice of venue.
