# κ_DEC = 4/(5 ln 5) for towers of vacuum-separated thin shells

*CLAUDE-DNUM, 2026-12-06 (post-CP21, Verification Order 06 item 1). Status: proof written by the verification layer, checked symbolically and numerically (E112). It has not been checked by an independent human reader. It covers only configurations whose matter consists of finitely many thin shells separated by vacuum. It says nothing about smooth envelopes or hybrid configurations (E104), so the general conjecture remains open.*

## Setting

Geometrized units. The flat cavity has radius R₁ = 1. Shells i = 1, …, n sit at radii 1 = R₁ ≤ R₂ ≤ … ≤ R_n, with vacuum (Schwarzschild, mass m_{i−1}) between shell i−1 and shell i, and vacuum of mass m_n outside.

Write aᵢ = √(1 − 2m_{i−1}/Rᵢ) and bᵢ = √(1 − 2mᵢ/Rᵢ) for the values just inside and just outside shell i. Then a₁ = 1, and 0 < bᵢ < aᵢ.

Israel junction conditions for a static shell between vacua:

- 8πRσ = 2(a − b)
- 8πR𝒫 = (1 + b²)/(2b) − (1 + a²)/(2a)

**Lemma A (shell DEC).**
- 𝒫 − σ = −(a − b)(5ab − 1)/(2ab)
- 𝒫 + σ = (a − b)(3ab + 1)/(2ab)

So the surface DEC |𝒫| ≤ σ holds iff **ab ≥ 1/5**. (Symbolic factorisation, E112 A.) A shell can exist only when a > 1/√5, and then b ∈ [1/(5a), a).

**Bookkeeping.**
- The lapse is continuous and equals c·q in each vacuum region, so ln D = Σᵢ ln(aᵢ/bᵢ).
- Proper mass: M_p = Σᵢ 4πRᵢ²σᵢ = Σᵢ Rᵢ(aᵢ − bᵢ).
- The vacuum gap fixes the mass, so R_{i+1}(1 − a_{i+1}²) = Rᵢ(1 − bᵢ²). In other words, R_{i+1} = Rᵢ(1 − bᵢ²)/(1 − a_{i+1}²), and R_{i+1} ≥ Rᵢ ⇔ bᵢ ≤ a_{i+1}.

Let κ₀ = 4/(5 ln 5) and F = M_p − κ₀ ln D.

**Theorem.** F ≥ 0 for every such tower, i.e. M_p ≥ κ₀ R_c ln D. Equality holds only for the single saturated shell (a₁b₁ = 1/5, D = 5) plus vanishing shells.

## Proof

Take the independent variables to be a₂, …, a_n and b₁, …, b_n. The radii then follow from the gap relation.

**Step 1 (concavity in each bᵢ).** Fix all variables except bᵢ.
- Rᵢ does not depend on bᵢ.
- Every R_j with j > i is proportional to (1 − bᵢ²) with a positive coefficient.
- Hence F(bᵢ) = κ₀ ln bᵢ − Rᵢbᵢ + K(1 − bᵢ²) + const, where K = Σ_{j>i} R_j(a_j − b_j)/(1 − bᵢ²) ≥ 0.
- So F is concave in bᵢ on the admissible interval [1/(5aᵢ), min(aᵢ, a_{i+1})], with a_{n+1} := ∞.
- A concave function on an interval is bounded below by its value at one endpoint, so F does not increase when bᵢ moves to the appropriate endpoint.

**Step 2 (endpoints).**
- bᵢ = aᵢ: the shell is empty and can be deleted, leaving a tower with n − 1 shells.
- bᵢ = a_{i+1} < aᵢ: then R_{i+1} = Rᵢ. Shells i and i+1 coincide and merge into one shell with q from aᵢ to b_{i+1}.
  - Its DEC holds: aᵢb_{i+1} ≥ a_{i+1}b_{i+1} ≥ 1/5.
  - M_p and ln D are additive, so F is unchanged and n decreases by one.
- bᵢ = 1/(5aᵢ): the shell is saturated.

Moving one bᵢ leaves the a's, and therefore every other saturation condition, unchanged. Applying Step 1 to each shell in turn gives, by induction on n (base n = 1 below): F ≥ min over shorter towers or over fully saturated towers.

**Step 3 (n = 1).** F = 1 − b − κ₀ ln(1/b) on b ∈ [1/5, 1]. It is concave in b and vanishes at b = 1/5 (since 4/5 = κ₀ ln 5) and at b = 1. Hence F ≥ 0. This is the single-shell result of CP20/E94 and PR06.1.

**Step 4 (fully saturated towers).** Here bᵢ = 1/(5aᵢ) for all i.
- Shell 1 has a₁ = 1 and b₁ = 1/5, so its term is 4/5 − κ₀ ln 5 = 0.
- For i ≥ 2, set x = 5aᵢ² ∈ (1, 5). Then aᵢ − bᵢ = (x − 1)/√(5x), and shell i contributes Tᵢ = Rᵢ(x − 1)/√(5x) − κ₀ ln x.
- The logarithmic mean exceeds the geometric mean: (x − 1)/ln x ≥ √x. Hence Tᵢ ≥ ln x·(Rᵢ/√5 − κ₀) ≥ 0 whenever Rᵢ ≥ √5κ₀ ≈ 1.1115.
- Radii grow outward, and R₂ = (1 − b₁²)/(1 − a₂²) = (24/25)/(1 − a₂²) ≥ (24/25)/(4/5) = 6/5, because a₂ ≥ 1/√5 for shell 2 to exist.
- So every Rᵢ ≥ 6/5 > 1.1115 for i ≥ 2, and F = Σ Tᵢ ≥ 0. ∎

## Remarks

- This closes the case that CP20/E94 explored numerically ("shell towers, n ≤ 5: no improvement") and sharpens it: towers of any length cannot beat a single shell.
- The theorem does not cover envelopes with continuous matter between the shells. The E104 hybrid search addresses those, and there the conjecture is still open.
- **Failed method (kept as a warning).** The first numerical tower search (2026-12-06) reported κ = 0.4848 < κ₀ for two shells. The optimiser had placed the second shell at R ≈ 1.8×10¹⁴, where q₋ rounds to 1 and q₊ rounds above it. That gives a spurious proper mass R(q₋ − q₊) ≈ −0.02. With bounded gaps and a strict check b < a, the optimum returned to κ₀. This is the same failure class as E104 run 1: admissibility has to be enforced inside the objective.
