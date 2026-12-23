# Can a law without an action be the visible part of a larger law with one?

22 December 2026. Working note. **Status: PROOF-DRAFT.** Not independently reviewed. No priority is claimed.
Answers the first question of the "physical organization" redirection document, and assesses its other parts.

## KISS summary

1. **With no restrictions the answer is always yes, so the bare question tells us nothing.** Any equation at all can be
   given an action by adding a hidden partner field.
2. **If the hidden fields are fixed locally by the visible ones, the answer is no.** Eliminating them always leaves a law
   that has an action. So the MPL25 rival cannot arise this way.
3. **If the hidden system carries energy away, the answer can be yes.** Ordinary friction is the exact example.
4. **But that route needs an arrow of time.** A law that treats past and future alike cannot get its missing action from
   energy lost to a normal (positive-energy) hidden system, near any static spacetime.
5. **New fact about the MPL25 rival:** its extra term is invisible, to first order, around every spacetime with a continuous
   symmetry. That includes flat space, stationary black holes and the standard cosmologies.
6. **The document's oscillator example does not show what it is used to show.** Its reduced equation still has an action.

## 1. The oscillator example

The elimination in the document is correct. But apply d²/dt² + b to the reduced equation. The memory integral and the hidden source
both disappear:

    x'''' + (a+b) x'' + (ab − g²) x = 0.

This is local in time and contains only even derivatives, so it is self-adjoint and has an action. The "memory" is the
two extra initial data of a fourth-order equation. The lack of self-adjointness in the integral form comes from choosing to specify y at the
initial time. It is not a property of the set of visible motions.

## 2. Without restrictions: always yes

For any S[g] = T with T given, take the action ∫ k_ab (S^ab[g] − T^ab) dV with a new symmetric tensor k. Varying k gives S[g] = T.
Varying g gives a linear equation for k, which k = 0 solves. So the visible solutions are exactly those of S[g] = T.
This is Bateman's doubling (RECALLED, 1931). For the damped oscillator it gives an exact two-variable action.

The cost: the source is coupled to k and not to g, and the energy is not bounded below. A meaningful question must
exclude one or both.

## 3. Hidden fields fixed locally: never

**Proposition A.** Let W[g,y] be a local functional, with any hidden fields y. Let y = Y[g] be a local (finite-jet) expression that solves
E_y(W) = 0 for every g. Then S[g] := E_g(W)[g, Y[g]] is variational, with action W[g,Y[g]].

*Proof.* By the chain rule for Euler operators, E_g(W[g,Y[g]]) = E_g(W)|_Y + (DY)*( E_y(W)|_Y ), and the last term is zero. ∎

**Corollary.** For λ ≠ 0 the rival S_λ of MPL25 is not obtained from any such W. By Theorem 10 of MPL25 v3, a natural law
obtained this way that has Einstein's trace-free formal histories must be Einstein's law.

The assumption that T couples to g is used: S is the g-equation. Section 2 shows what happens without it.

## 4. Hidden fields that carry energy away: possible

Attach an endless string to an oscillator, with no incoming waves. The string's force on the oscillator is exactly −√(ρT) x′(t).
So a system with an action and positive energy has local friction as its visible law (Lamb's model, RECALLED, 1900). The visible law
is not self-adjoint. A finite number of oscillators with positive total energy cannot do this: their motion is
quasi-periodic and never dies away.

So an action can be hidden, but the missing part must leave through something with endlessly many degrees of freedom.

## 5. The arrow-of-time obstruction

Let g₀ be static with time t. Let L be the linearisation at g₀ of the density of S, and write h′ for the Lie derivative of h along ∂_t.
Call S *passive* at g₀ if

    w(h) := ∫ h′_ab (L h)^ab ≥ 0   for every compactly supported h.

This is the net work done in a cycle. It must be nonnegative if the hidden system has energy bounded below, starts in its lowest state,
and responds linearly to h.

**Proposition B.** Let S be natural under all local diffeomorphisms, including time reflections. If S is passive at a static g₀, then L
is self-adjoint: no failure of reciprocity can be seen at first order around g₀.

*Proof.* The reflection τ: t → −t preserves g₀, so L commutes with it. Since (τh)′ = −τ(h′), w(τh) = −w(h). With w ≥ 0 this gives w ≡ 0.
Polarising ⟨h′, Lh⟩ = −⟨h, ∂_t L h⟩ gives ∂_t L + (∂_t L)* = 0. L commutes with ∂_t because g₀ is static, so (∂_t L)* = −∂_t L*. Hence ∂_t(L − L*) = 0, and
L = L* as differential operators. ∎

Friction escapes because x′ changes sign under time reversal: the law itself contains an arrow. A simple law caught by the
proposition is x″ + y = 0, y″ − x = 0. It is reversible but not reciprocal, and w takes both signs.

## 6. Where MPL25's rival is invisible

**Proposition C.** Let g₀ have a Killing vector field that is not identically zero. Then H = D_g(t) and its first-order variation both vanish at g₀. So S_λ and
Einstein's law agree to first order around g₀, for every kind of source.

*Proof.* The scalars u₁,…,u₄,v are natural, so they are constant along the Killing field. Where that field is nonzero, their gradients
lie in a three-dimensional space, so J = J_i = 0. D_g is the adjoint of W^K(J² P_v − Σ J J_i P_{u_i}), which is quadratic in (J, J_i). So it vanishes to second
order. Where W = 0 the spare powers of W give the same result (K = 100, at most 90 needed). The Killing field's zeros have empty interior, so continuity covers them. ∎

Consequences:
- Tests at first order around flat space, Schwarzschild, Kerr or homogeneous cosmologies cannot separate S_λ from Einstein's law, even for
  matter with nonzero trace.
- Proposition B gives no verdict on S_λ, because S_λ is trivially reciprocal at static backgrounds. Whether S_λ can come from a
  positive-energy hidden system at general backgrounds is **open**.

Exact check: for three random stationary metrics J = J_i = Θ = 0; for three generic metrics none vanish. Metrics for which W has no square root modulo
the prime were redrawn (5 and 2 redraws).

## 7. The rest of the document

| Claim | Assessment |
|---|---|
| Ten fields share the form X′ = F(X,R), R′ = G(X,R) | True but empty as written. Any system can be split into X and R this way, and (X,R) together obey one fixed law. A useful version must say what makes R special, for example slowness, or persistence when X is removed. |
| Existence, accessibility and causal efficacy are independent | A good distinction. Not yet a theorem: each term needs a stated channel and dynamics. |
| Three-cycle product condition | Correct, and established (Kolmogorov's criterion, RECALLED). |
| That condition is related to the inverse variational problem | Supported by one exact example. In both, one asks for a multiplier that makes an operator symmetric. For S_λ such a multiplier exists in the trace-free sector (MPL25 v3, Theorem 5(i)). In both cases no single *local* test is shown to suffice. |
| Holonomy, "chronological information" and energy calibration are the same structure | Analogy only. No map is given. |
| The chain from distinctions to intelligence | A research programme, not a result. The document says so itself. |

## 8. What this suggests

The useful quantity is not "does the law have an action?" but **"where does the missing reciprocity go?"** The three answers are: into a formal partner with no
physical content, nowhere (so there was an action all along), or into outgoing energy, which needs an arrow of time.

Literature on open systems and effective actions was **not searched** for this note. Propositions A and B are short and
may well be known.
