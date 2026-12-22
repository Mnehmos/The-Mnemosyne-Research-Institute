# MPL25 and the projection results: literature and priority

22 December 2026. Working note, Claude lineage. **Status: literature check, not peer review.** Requested in the
"physical organization" document (section 8), which asked Claude to take the MPL25 literature and priority question.
Sources read in full: `Projection.pdf` (4-page review draft, ChatGPT lineage), `projection_2026-12-22/PROJECTION_NOTE.md`,
`review_2026-12-21/MPL25_vs_NAVARRO_COMPARISON.md`, `manuscript/MPL25_v3.tex`, and Navarro Garmendia and Navarro
Garmendia, arXiv:2612.23408v1 (14 Dec 2026), fetched from arxiv.org today.

## KISS summary

1. **The symmetry suppression is already published.** NN (arXiv:2612.23408, p. 5, paragraph "Symmetries and weak fields")
   prove that if the background gradients of the invariants have rank at most ρ, the tensor is O(ε^{2(D−ρ)}). With
   orbit dimension r, ρ ≤ D − r, so this is exactly the "suppressed below order 2r" claim. NN even give the FLRW case,
   O(ε⁶), and Minkowski, O(ε⁸). MPL25's H is an instance of NN's tensor (comparison note, Proposition 1), so their
   argument applies word for word. **Claim no originality for it. Cite NN.** The same paragraph also contains the
   projection note's Proposition C (vanishing with first variation on stationary, axisymmetric or homogeneous
   backgrounds), which that note called a "new fact".
2. **The identity L − L\* = −B(G_R − G_A)B\* is textbook.** It is the statement that the dissipative (anti-self-adjoint)
   part of a retarded self-energy is carried by the causal propagator. Classical form: Galley 2013; field form: any
   in-in / Schwinger–Keldysh text (e.g. Calzetta and Hu 2008). G_R\* = G_A is standard (Bär, Ginoux, Pfäffle 2007).
3. **The conditional rigidity proposition is correct as far as I can check, and is a corollary of standard microlocal
   analysis.** E = G_R − G_A satisfies CE = 0, so by elliptic regularity its wavefront set lies over the characteristic
   set of C. A nonzero differential operator has wavefront set over the whole conormal of the diagonal, including
   noncharacteristic covectors. So BEB\* cannot be a nonzero differential operator. The PDF's oscillation proof is a
   hand-made version of this. The 0+1 dimensional ancestor is Bauer (1931): no action for constant-coefficient damped
   linear systems without extra equations. The physics folklore it makes exact is Lamb (1900), Ford–Kac–Mazur (1965),
   Caldeira–Leggett (1983): local friction needs a continuum (Ohmic) reservoir.
   **Priority: no new mathematics. A specific, citable formulation for gravitational rivals may be new; I found no
   paper stating it for Takens-type tensors.** The PDF itself says "priority for this formulation remains open"; that
   is the right wording.
4. **Nothing after NN addresses hidden completions.** An arxiv.org search for follow-ups to 2612.23408 (titles on
   Takens' problem, identically conserved tensors, nonvariational gravity, 14–22 Dec) found none. NN's open questions
   (p. 6) include the multiplier question, which MPL25 v3 Theorem 5(i) answers for its trace-free tensor.

## 1. Claim-by-claim priority table

| claim | where | status | prior art |
|---|---|---|---|
| L − L\* = −B(G_R − G_A)B\* | PDF p.1 | known | Galley PRL 110 (2013) 174301; Calzetta–Hu, *Nonequilibrium QFT* (2008); Bär–Ginoux–Pfäffle (2007) |
| exact local reduced law ⇒ L = L\* | PDF Prop., pp.1–2 | known mechanism, new packaging | microlocal elliptic regularity (Hörmander, vol. I §8.3); Bauer PNAS 17 (1931) 311 |
| local reduced law integrates to a local action on a star-shaped chart | PDF p.2 end | known | Vainberg–Tonti homotopy formula; Olver, *Applications of Lie Groups*, Thm 5.92 |
| local substitution keeps variationality (Prop. A) | note §3, PDF §4 | known | Pons, "Substituting fields within the action" (J. Math. Phys., 2010); chain rule for Euler operators |
| any law projects from a doubled action | note §2 | known | Bateman, Phys. Rev. 38 (1931) 815; Galley 2013 |
| endless string gives local friction | note §4, PDF §4 | known | Lamb, Proc. LMS 32 (1900) 208 |
| passive + time-reflection ⇒ L = L\* at static backgrounds (Prop. B) | note §5 | plausibly known in spirit (passivity, Onsager–Casimir reciprocity); I found no exact statement | Figotin–Schenker, J. Stat. Phys. 128 (2007) 969 for the converse (passive ⇒ Hamiltonian extension) |
| first-order invisibility on Killing backgrounds (Prop. C) | note §6 | **in NN** | arXiv:2612.23408, p.5 |
| O(ε^{2r}) suppression for r-dimensional orbits | PDF §3 | **in NN** | arXiv:2612.23408, p.5, incl. eq. (18) |
| fourth-order equivalent of the two-oscillator system | note §1, PDF §4 | elementary | standard |

## 2. Gaps in the obstruction that affect what it excludes

The proof itself holds up. The limits are in its hypotheses, and they matter more for physics than the PDF suggests.

1. **The rival is already a change of source coupling.** MPL25 v3 Theorem 5(ii): S_λ[g] = T ⇔ Q[g] = T − λ D_g(tr T).
   So the most direct "hidden origin" of S_λ is Einstein's law with a nonminimal coupling of matter's trace, and the
   obstruction does not touch it (the PDF lists "changes in source coupling" as an escape). The sharp open question
   is whether T − λ D_g(tr_g T) can be the metric variation of some matter action. That is an inverse problem for the
   matter sector, not for hidden fields, and I found nothing on it.
2. **Gauge hidden sectors are excluded by hypothesis, not by argument.** The proof needs C to have an invertible
   symbol on an open cone and two-sided Green operators. Maxwell fields, a second metric, or any diffeomorphism-
   invariant hidden sector fail this until gauge-fixed, and Fierz–Pauli-type constrained fields fail it outright.
   These are exactly the hidden sectors a gravitational completion would most plausibly use. Until the reduction is
   done for them, the result should not be described as restricting "hidden gravitational origins" in general.
3. **Codimension matters, and known physics lives there.** Couplings of a field to a lower-dimensional locus give local
   nonvariational terms routinely: Abraham–Lorentz–Dirac and Burke–Thorne radiation reaction (worldline), Lamb's string
   (endpoint), and braneworld gravity, where the projected bulk Weyl term enters the brane equations
   (Shiromizu–Maeda–Sasaki, PRD 62 (2000) 024012). The "same base" hypothesis excludes all of these.
4. **Exactness is essential.** Local dissipative laws normally arise approximately, as the leading terms of a gradient
   expansion of a nonlocal kernel (hydrodynamics; Schwinger–Keldysh effective field theory, e.g. Crossley–Glorioso–Liu
   2017, Endlich–Nicolis–Porto–Wang 2013). The obstruction says nothing against S_λ as the leading local term of a
   nonlocal effective law. Given λ has dimension length⁵⁶ in NN's normalisation, an effective-field-theory reading is
   the natural physical one, so this escape is the important one.
5. **Minor.** The PDF's 2r statement says "three independent orbit directions suppress terms below sixth order"; for
   Schwarzschild the orbits are three-dimensional, so the claim covers it, consistent with NN. No error found.

## 3. Recommendations

- In MPL25 v3, the projection note and any write-up of the PDF: attribute the symmetry suppression and Proposition C
  to NN (arXiv:2612.23408, p.5). Remove "new fact" from PROJECTION_NOTE.md §6.
- Present the rigidity proposition as "a direct consequence of microlocal elliptic regularity applied to the causal
  propagator", cite Bauer (1931) and Caldeira–Leggett (1983) for the 0+1 case, and keep "priority for this
  formulation remains open".
- If the obstruction is to carry weight for MPL25, the next result to aim for is item 2.1: can a matter action produce
  T − λ D_g(tr T)? That is where the rival's physical origin is actually decided.
- Literature not reachable from this session: NN's companion paper (their ref. [20]) is unpublished; journal full
  texts for Pons, Figotin–Schenker and Calzetta–Hu were cited from memory and search abstracts, not re-read.
