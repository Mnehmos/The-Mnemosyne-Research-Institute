# Period series: corrected endpoint argument (erratum E-CP28-1)

*CLAUDE-DNUM · Checkpoint 28 · 2026-12-07 · private*

This note corrects **only** the boundary statement (z = 1) of `MATH/period_series_mellin_proof.md` (CP27). That file is unchanged and still matches its CP27 manifest hash. The corrected statement is verified in E153 (`CLAUDE/EXPERIMENTS/E153_endpoint_correction.py`, `DATA/E153_endpoint_correction.json`). The error was found by the principal (PRS15 §3).

## KISS

CP27 said each of the two hypergeometric pieces converges on its own at the edge of the disc. That is false. Each piece's terms fall off like 1/j, so each piece alone diverges logarithmically. The two 1/j tails have equal size and opposite sign, so the **sum** converges, to the same value as before, (3√2/4)π. The rest of the CP27 proof is unaffected: the Mellin–Barnes derivation, the radius 27/256, the closed forms for z < 1 and the remainder bound inside the disc.

## What was wrong (CP27 §0 and §5, "Boundary z = 1")

CP27 stated: *"Each branch is Saalschützian with excess Σβ − Σα = 1. The terms therefore behave like j^(−2), and the series converge at z = 1."*

The lower parameters there included the factorial's 1. Without it, the excess is s = Σb − Σa:

| branch | a (upper) | b (lower, excluding the factorial) | s = Σb − Σa |
|---|---|---|---|
| 1 | 7/12, 5/6, 13/12 | 11/6, 2/3 | **0** |
| 2 | 11/12, 7/6, 17/12 | 13/6, 4/3 | **0** |

(Identity: exact rational arithmetic, E153a.)

For ₃F₂(a; b; 1), the term ratio gives terms ~ j^(−1−s). With s = 0, each branch has terms ~ c_r/j and diverges at z = 1. Saalschützian (balanced) is a different condition, and it is irrelevant here.

## Asymptotic constants (theorem; verified to 1e-40)

With the prefactors from the proof (a₁ b_c^(5/6) and a₂ b_c^(7/6)), the j-th term of branch r at z = 1 behaves as

  t_j^(r) = c_r / j + O(j⁻²),  c_r = prefactor_r · Γ(b₁)Γ(b₂) / (Γ(a₁)Γ(a₂)Γ(a₃)),

and

  **c₁ = +√6/8,  c₂ = −√6/8** exactly (E153b; error 2e-41 at 40 digits).

## Corrected endpoint argument (theorem)

Let z = b/b_c ∈ (0, 1). Write the period as

  T(z) = π + z^(5/6) G₁(z) + z^(7/6) G₂(z),  G_r(z) = Σ_{j≥0} t_j^(r) z^j.

Subtract the 1/j tails:

  G_r(z) = H_r(z) + c_r L(z),  H_r(z) = Σ (t_j^(r) − c_r/(j+1)) z^j,  L(z) = Σ z^j/(j+1) = −ln(1−z)/z.

The terms of H_r are O(j⁻²), so H_r converges absolutely on |z| ≤ 1. By Abel's theorem it is continuous at z = 1. Since c₂ = −c₁,

  T(z) = π + z^(5/6) H₁(z) + z^(7/6) H₂(z) + c₁ · z^(5/6) (1 − z^(1/3)) · (−ln(1−z))/z.

As z → 1⁻, (1 − z^(1/3)) ~ (1 − z)/3 and (1 − z) ln(1 − z) → 0, so the last term vanishes. Hence

  lim_{z→1⁻} T(z) = π + H₁(1) + H₂(1) = π + Σ_j (t_j^(1) + t_j^(2)).

The paired series has terms O(j⁻²) and converges **absolutely**. The two single-branch series converge only **as a pair**: they are not individually convergent, conditionally or otherwise. Their sum is

  π + Σ_j (t_j^(1) + t_j^(2)) = (3√2/4)π = 3.33216220361877467…

(numerical: E153d registered tolerance 1e-12 **failed** at 3.7e-12 because of the tail estimate; the post-hoc Richardson value agrees to 1.3e-17).

Two separate facts support equating this limit with the physical period at b_c:
- (i) For z < 1 the closed form equals the period (CP27, unchanged).
- (ii) The period is continuous as b → b_c⁻.

Fact (ii) is the same input CP27 used. This note does not strengthen it.

## Why CP27's numerical check M6 passed

M6 corrected each branch's truncated sum with a tail estimate t_N · N, which assumes j⁻² terms. With c_r/j terms, each branch's correction is ≈ c_r, a finite but wrong amount, and each branch's partial sum keeps growing like c_r ln N (E153e: branch-1 partial sums 2.43, 3.13, 3.84, 4.05 at N = 10³, 10⁴, 10⁵, 2·10⁵, while the sum minus c₁ ln N stays fixed at 0.31209). The two wrong corrections are ±c, so they cancelled. M6's agreement therefore came from cancellation, not from branch-wise convergence.

## Principal's table (reproduced, E153c)

| z | branch 1 | branch 2 | π + both |
|---|---|---|---|
| 0.9 | 0.82947733 | −0.65077023 | 3.3202998 |
| 0.99 | 1.5440786 | −1.3546688 | 3.3310024 |
| 0.9999 | 2.9554112 | −2.7648532 | 3.3321506 |

The branch values grow like ±c ln(1/(1−z)), while the combined value approaches 3.3321622.

## Status

- Identity: the parameter excess.
- Theorem: the asymptotic constants and the subtracted-form limit.
- Numerical: the table and the paired sum.
- Unchanged: everything else in the CP27 proof.
- Ledger: CL-182-ERR.
