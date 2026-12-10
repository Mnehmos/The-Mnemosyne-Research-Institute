# An exact count of two-step switch paths from the N-cycle

## In plain words

Take a ring of $N$ points and rewire it by swapping two of its links. We count the ways to do
this twice in a row, collect the counts in a vector, and ask how fast its length grows. The
answer is an exact polynomial:

$$\|A^2 C_N\|^2 = 3N^4 - 20N^3 + 31N^2 - 8N \qquad (N \ge 7),$$

so $\|A^2 C_N\| / N^2 \to \sqrt{3}$. This settles open question OQ-155 from our DNUM program.
The proof is **computer-assisted**: a written argument reduces the problem to finitely many
cases, and a computer checks every one of them. The proof is not machine-verified end to end,
it has not been peer-reviewed, and we make no claim that the identity is new.

The scripts it cites (`scripts/…`) are in the institute repository under
`research/DNUM/CLAUDE/LEAN/scripts/`.

## Statement

Let `C_N` be the N-cycle on the labelled vertex set `ℤ_N`. A **switch** of a simple graph `G`
picks distinct vertices `a, b, c, d` with `ab, cd ∈ G` and `ac, bd ∉ G`, and replaces `ab, cd`
by `ac, bd`. Switches preserve degrees, so every graph reachable from `C_N` is 2-regular. The
switch from `G` to `H` is unique when it exists, because the removed edges are `G ∖ H`. Let
`p(H)` be the number of graphs `K` with `C_N → K → H`, which is Lean's `paths2 N H`. Then
`‖A²C_N‖² = Σ_H p(H)²`, which is Lean's `normSqA2 N`.

**Theorem.** For every N ≥ 7,

    ‖A²C_N‖² = 3N⁴ − 20N³ + 31N² − 8N.

At N = 6 the value is 630, not 636. Consequently `‖A²C_N‖ / N² = √3 − (10/√3)/N + O(N⁻²) → √3`.

## Proof

**Step 1 (the return term).** `p(C_N) = deg(C_N) = N(N − 4)` for N ≥ 6.

Take two disjoint cycle edges `{i, i+1}` and `{j, j+1}`. There are `N(N − 3)/2` such pairs. Each
pair has two possible rewirings:

- `{i,j}, {i+1,j+1}`. Neither new edge is a cycle edge, because `j ∉ {i−1, i, i+1}`, so this
  rewiring is always valid.
- `{i,j+1}, {i+1,j}`. This rewiring is invalid exactly when the two edges are at distance 2,
  that is `j = i + 2` or `i = j + 2`. Then `{i+1, j}` or `{j+1, i}` is a cycle edge. There are
  exactly N such pairs when N ≥ 6.

Hence `deg = N(N − 3) − N = N(N − 4)`. Every switch can be reversed, so each neighbour `K`
gives exactly one 2-path `C → K → C`.

**Step 2 (the residue `R`).** For `H ≠ C`, let `R(H) = C ∖ H`. Every 2-path to `H` removes at
most four edges of `C`, so `|R| ≤ 4`. By Lemma L, `|R| ≥ 2`.

**Lemma L (locality).** In every 2-path `C → K → H` with `H ≠ C`, each cycle edge removed by
either switch shares a vertex with an edge of `R(H)`. Also `|R(H)| ∈ {2, 3, 4}`.

*Proof (finite reduction plus exhaustive check).* Let `T` be the set of vertices touched by the
two switches, so `|T| ≤ 8`. Three facts depend only on which pairs in `T` are cycle-adjacent:

- whether each switch is valid, which needs the new edges to be absent;
- which edges are removed and added;
- `R` and the touched cycle edges.

List `T` in cyclic order and look at the gaps between consecutive vertices. Gaps of 1 must be
kept exactly. Any gap of at least 2 can be replaced by any other value of at least 2 without
changing which pairs in `T` are cycle-adjacent. The shortest cycle obtained this way has length
at most `2|T| ≤ 16`. Gaps can be lengthened up to their original values, so some N' with
`7 ≤ N' ≤ 16` and `N' ≤ N` carries an isomorphic 2-path with the same local relations.

A violation of Lemma L at some N would therefore produce a violation at some N' ∈ [7, 16]. The
script `scripts/locality.py` enumerates every 2-path of `C_N` for 7 ≤ N ≤ 16 and finds no
violation, with `|R| ∈ {2, 3, 4}` throughout. ∎

So every vertex touched by a 2-path that ends at `H ≠ C` lies in `U(R)`, the closed cycle
1-neighbourhood of the vertex set of `R`. Each edge `{i, i+1} ∈ R` contributes the vertices
`{i−1, …, i+2}`.

**Step 3 (clusters).** List the edges of `R` cyclically, and let `g_1, …, g_k` be the numbers of
non-`R` cycle edges between consecutive `R` edges, so `Σ g_i = N − k`. If two consecutive `R`
edges have gap `g ≥ 4`, their neighbourhoods are disjoint and no cycle edge joins them. Let
`π = (min(g_i, 5))_i` be the **clipped gap pattern**.

Take two placements of `R`, possibly at different N, with the same `π`. There is a bijection
between their sets `U(R)` that preserves cycle-adjacency and non-adjacency. Lemma L confines
every relevant 2-path to `U(R)`, so this bijection carries 2-paths to 2-paths with the same
endpoint `R`, and it preserves the values `p(H)`. Hence

    F(R) := Σ_{H : C∖H = R} p(H)²

depends only on `π`. Write it as `F(π)`.

**Step 4 (polynomiality for N ≥ 21).** Count the pairs (starting edge `e ∈ ℤ_N`, gap vector
`g`). Each `R` with `k` edges arises from exactly `k` such pairs, so

    Σ_{H ≠ C} p(H)² = Σ_k (1/k) Σ_π F(π) · N · G_N(π),

where `G_N(π)` is the number of gap vectors with `Σ g = N − k` and `clip(g) = π`. Let `m` be
the number of entries of `π` equal to 5, and let `S` be the sum of the other entries, each of
which is at most 4.

- If `m = 0`, the pattern occurs only when `N = k + S ≤ 4 + 16 = 20`.
- If `m ≥ 1`, then `G_N(π) = binom(N − k − S − 5m + m − 1, m − 1)`. This is a polynomial in N
  of degree `m − 1`. It equals the true count whenever `N − k − S − 5m ≥ −(m − 1)`, that is
  `N ≥ k + S + 4m + 1`. Over all patterns with `k ≤ 4` the largest threshold is 21.

So for N ≥ 21 the right-hand side is a polynomial in N of degree at most `1 + (m − 1) = m ≤ 4`.
Adding `p(C)² = N²(N − 4)²` from Step 1 shows that `‖A²C_N‖²` agrees with a polynomial of
degree at most 4 for all N ≥ 21.

**Step 5 (data).** `scripts/oq155_enumeration.py` is an exact enumeration with explicit edge
sets. It gives values for 7 ≤ N ≤ 26 that equal `3N⁴ − 20N³ + 31N² − 8N`. That covers
N = 7, …, 20 directly. It also gives six values at N = 21, …, 26, and five of them already fix
the quartic of Step 4, so the identity holds for all N ≥ 21. ∎

**Independent corroboration (not needed for the proof).** `scripts/walk4.c` is a separate C
implementation using a 128-bit Zobrist fingerprint, so it carries a small probabilistic
collision risk. It reproduces every value for N = 6, …, 33 and at N = 40, 48, 56 and 64
(`scripts/oq155_walk4_output.txt`). It also confirms that `deg = N(N − 4)` and that
`max p(H) = 5` for `H ≠ C` throughout, which is D10.

## What remains

- **Kernel verification.** Lemma L's finite check and the N ≤ 26 values can in principle be
  done with `decide` or `native_decide` on a computable `Fin N` model. The reduction in
  Lemma L and the cluster bijection in Step 3 need a formal proof. D8 (Step 1) is the natural
  first Lean target.
- **D10** (`multiplicity_bound_five`) follows by the same reduction: `p(H)` is local and
  `|T| ≤ 8`. The exhaustive maximum is 5 for N ≤ 16, which with the reduction covers all N.
  This argument has not yet been written in the detail of Lemma L. Status: PAPER-sketch.

## Assumptions stated explicitly

1. Python enumeration and the locality checker are correct (two independent counters agree).
2. The clipping argument in Steps 3–4 (written here, not machine-checked).
3. The Lean definitions `Switch`, `paths2` and `normSqA2` express the quantity enumerated. They
   do: the switch relation is a set of states, not a multigraph, and switches are unique.
