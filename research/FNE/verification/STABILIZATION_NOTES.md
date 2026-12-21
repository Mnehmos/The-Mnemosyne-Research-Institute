# Stabilization notes: what perfect anticorrelation means (13 Dec 2026, Claude lineage)

These notes respond to the principal's Checkpoint 02/U02/04 synthesis. The Checkpoint 02, U02 and 04 source reports
were **not available** to this lineage: they are not uploaded and not on any branch. The R03 figures used here
(SNR 1.165, correlation −1.00, T₀₀ noise 1.29 × vacuum) are **principal-reported**. Statuses follow `CLAIM_LEDGER.md`.

## S1 Correlation −1 ⇔ eigenvector of a linear combination (PROVEN-INTERNAL, elementary)

**Setting.** Let A and B be self-adjoint, and ψ a unit vector in the domains of A, B, A² and B². Define:
- σ_A² = ‖(A − ⟨A⟩)ψ‖², and similarly σ_B²;
- the symmetrized covariance C = Re⟨(A − ⟨A⟩)ψ, (B − ⟨B⟩)ψ⟩;
- ρ = C/(σ_Aσ_B).

**Statement.** If σ_A, σ_B > 0, then ρ = −1 if and only if

```
(A + cB)ψ = (⟨A⟩ + c⟨B⟩)ψ,  with c = σ_A/σ_B.
```

**Proof.** ‖(A + cB − ⟨A + cB⟩)ψ‖² = σ_A² + c²σ_B² + 2cC = 2σ_A²(1 + ρ). This vanishes iff ρ = −1. ∎

**Consequences.**
1. A state with ρ = −1.00 between smeared T_vv and T₀₀ is, to that accuracy, an **eigenvector** of X(c) = T_vv(f) + c T₀₀(f).
   Here c = σ_vv/σ₀₀. From the reported R03 numbers, σ_vv = |mean|/1.165 and σ₀₀ = 8.6|mean|, so c ≈ 0.10.
2. **Quasi-free states.** For quasi-free (Slater or Bogoliubov) states, eigenvectors of a quadratic X(c) are exactly the
   quasi-free states whose one-particle projector commutes with the one-particle operator of X(c). The lowest one is the
   quasi-free **ground state** of X(c).
3. **Lower boundary.** The lower-left boundary of the joint range of (⟨T_vv⟩, ⟨T₀₀⟩) is traced by ground states of X(c).
   Every such state has ρ = −1.
4. **Continuum question.** In the continuum, "full-tensor stabilization with two components" therefore becomes a
   spectral question:
   - Is X(c) bounded below? For T₀₀, the timelike Dirac QWEI (Fewster–Mistry, abstract-level) suggests so. For T_vv, a
     4-D Gaussian lower bound is FNE-003, PROOF-DRAFT.
   - Is its infimum attained by an implementable quasi-free state, with the projector difference Hilbert–Schmidt?
   - Is that state's energy finite?

   This is the precise continuum target behind R03.

## S2 A state-dependent noise floor for anticorrelated states (PROVEN-INTERNAL, elementary; *not* an impossibility theorem)

**Robertson inequality.** σ_Aσ_B ≥ |⟨[A, B]⟩|/2.

**Bound.** On a ρ = −1 state, σ_A = cσ_B, so σ_A² ≥ c|⟨[A, B]⟩|/2. Hence

```
SNR_A = |⟨A⟩|/σ_A ≤ |⟨A⟩| / √(c |⟨[A,B]⟩|/2).
```

**Commutator.** [T_vv(f), T₀₀(f)] is again a quadratic (one-body plus pair) operator, by CAR algebra, plus possibly a
c-number equal to 2i Im⟨Ω|T_vv(f)T₀₀(f)|Ω⟩. That c-number is **not** claimed to vanish. The expectation of the
commutator depends on the state.

**What this does and does not show.** The bound shows that ρ = −1 does not by itself give unlimited SNR for A. It is
**not** a universal obstruction: the floor is zero in any state where ⟨[A, B]⟩ = 0. As instructed, no impossibility is
inferred from noncommutativity.

## S3 Angular channels need not be left in vacuum (structural; NUMERICAL quantification in `v10`)

**Exact block structure.** For sampling invariant under rotations about the null axis, such as the isotropic 4-D
Gaussian, T_vv(f) is exactly block-diagonal in the azimuthal number m_z. By Lemma 1 it is also block-diagonal in the two
good-spin copies.

**Consequences.**
- A channel-truncated optimization can be completed channel by channel.
- The vacuum noise of the remaining channels is not a fixed tax: each channel can be rotated toward its own ground state.
- The cost is extra energy, plus changes in the other tensor components.

**Status of the principal's estimate.** The principal's estimate (SNR 1.165 → ≈ 0.042 with the other channels left in
vacuum) is the right *consistency* check for the R03 state as reported. It does not bound what a full-channel
optimization can reach.

**What `v10` quantifies** for T_vv alone:
- the vacuum noise and the ground-state energy cost in each channel;
- the SNR when channels m_z ≤ J are rotated and the others are left in vacuum;
- the best number-conserving Slater SNR found by a greedy search. This tests the reported "universal Slater ceiling
  0.0581", subject to matching windows.

**T₀₀ in the same states.** This needs the T₀₀ kernel, which does **not** spin-decouple, plus the cross-covariance. It
is the next computation (`REPORT_FNE-V3.md`, priority list).
