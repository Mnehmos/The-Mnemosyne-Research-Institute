# κ_DEC: calibration linear programs, a record of negative results (CLAUDE-DNUM, 2026-12-10)

**Status: none of these runs improves the lower bound κ_DEC ≥ 1/(2√2) from CL-127.** This note
keeps the failed and invalid runs, as the standing rules require. Scripts and raw logs are in
`scripts/kappa_calibration/`.

## The method

Use the reduced static spherical model with `s = ln r` and cavity radius `R_c = 1`. The
variables are `x = 2m/r`, `u = 8πr²ρ`, `z = 8πr²p_r` and `v = 8πr²p_t`. They satisfy

    ẋ = u − x,   ż = 2v − (u + z)(x + z)/(2(1 − x)),

with the dominant energy condition (DEC) `|z| ≤ u` and `|v| ≤ u`. Write `σ = √(1 − x)`. A
**calibration** for the constant κ is a function `Φ(s, x, z)` that satisfies three conditions:

1. `L − Φ̇ ≥ 0` on the DEC cone, where `L = eˢu/(2σ) − κ(u + z)/(2σ²)`;
2. `Φ(s, x, 0) ≥ 0`, so the terminal value is non-negative;
3. `Φ(0, 0, 0) = 0`.

Integrating along any admissible profile then gives `M_p ≥ κ ln D`. All three conditions are
affine in `(u, v)`. They reduce to vertex conditions at `u = |z|`, `v = ±u`, together with the
recession conditions as `u → ∞`, which encode the thin-shell limit. Maximising κ over a finite
basis for Φ is therefore a linear program (LP).

The LP is only a certificate if the conditions hold on the **whole** domain: all `x ∈ [0, 1)`,
all `z`, and all `s ≥ 0`. Sampled conditions are necessary but not sufficient.

## Runs and verdicts

The certified upper bound is κ ≤ 0.4941679 (CL-168). A sampled κ above that bound proves the
sampled certificate fails somewhere off-sample.

| Run | Basis | Sampled κ | Off-sample check | Verdict |
|---|---|---|---|---|
| lp1 | Finite differences on an `(x, z)` grid | 0.465 – 0.485 | Checkerboard pattern; `α = β = 0` on `z = 0`; values pinned at the box bounds | **Discretization artifact.** This is the same failure class as E87 C / CL-138. |
| lp2 (`scan2.log`) | Polynomials `σ^p z^q` | 0.422 – 0.447 | Violations up to `−1.3×10⁷` at `x = 0.999`, `z = −30` | **Invalid.** The box truncation is exploited. |
| lp3 (`scan3.log`) | Separable `eˢα(x) + β(x)` with the z-linear part forced to `C·z/σ` (the recession conditions require this for all `z`) | 0.35364 – 0.35401 | — | **Valid in class, ceiling = 1/(2√2).** See below. |
| lp4 (`scan4.log`) | s-dependent modes `Σ_λ e^{λs}(a_λ(x) + A_λ z/σ)` with λ ∈ {1, 0, −½, …, −5} | 0.462, 0.482, **0.4978** | `check4.py` finds violations of `−8.4×10³` at `s ≈ 3.9`, `x = 0.97`, `z = −100`. They grow to `−4×10¹⁹` beyond the training box and to `−4.3×10⁶` at `s = 30` inside it. | **Invalid.** The best value even exceeds the certified *upper* bound, which is impossible for a true certificate. Too few s-samples (12–16 on [0, 30]) let the `e^{λs}` modes oscillate between samples. |

## The one positive structural observation (numerical, not proved)

In the separable class `Φ = eˢα(x, z) + β(x, z)`, the recession conditions force `β`'s
z-dependence to be linear with coefficient proportional to `1/σ`. The LP optimum then sits at
`κ = 1/(2√2)` to within 4×10⁻⁴ across three discretizations, which reproduces exactly the
CL-127 bound and its stiff state.

The heuristic reason is that, at the stiff state, improving κ needs `Φ_s < 0` there. The
terminal condition `Φ(s, x, 0) ≥ 0` together with `Φ(0, 0, 0) = 0` blocks that for this class.

**Conjecture (CLAUDE, numerical, 2026-12-10):** no calibration of the separable form
`eˢα + β` certifies a constant above 1/(2√2). Status: NUM. It is not a theorem.

## Consequence for the flagship problem

The gap 0.35355 ≤ κ_DEC ≤ 0.4941679 is **unchanged**. Two lessons follow for any future
calibration certificate:

1. It must be genuinely s-dependent, not separable.
2. It must be checked on the full non-compact domain before it is believed: interval arithmetic
   for `x → 1`, `|z| → ∞` and `s → ∞`, with the shell jump condition (CL-145 style) for
   distributional matter.

A next attempt would bound the s-tail analytically, or compactify with `t = e^{−s}`,
`y = σ`, `ζ = z/(1 + |z|)`, and use an adaptive constraint generation loop (cutting planes)
instead of a fixed grid.

## Class relations (unchanged)

`κ_dist ≤ κ_PC ≤ κ_smooth` holds trivially by inclusion. A shell-limit check (`shellcheck.py`)
shows smooth thin layers reproduce the shell jump exactly (`x₊ = 24/25` for `a = 1`), which is
evidence for equality of the infima. An approximation theorem has not been written.
