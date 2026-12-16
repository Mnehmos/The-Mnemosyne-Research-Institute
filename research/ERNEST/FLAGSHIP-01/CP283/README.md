# CP283 — Infalling layer: absolute Dirac bound and curvature terms

Continues [CP282](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/303) and [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). Technical checkpoint, not peer review.

## KISS

A published quantum inequality can be used without guessing a vacuum for the falling observer. That removes one obstacle identified in CP282. I calculated two local corrections that enter the comparison when one fixes the stress-energy renormalization prescription. Both generally survive a short measurement. They grow faster as the layer shrinks than the required classical stress does, but slower than the flat-space quantum bound. None of this demonstrates a quantum matter source for the bounce. The actual curved quantum bound must still be evaluated.

## Locked tests

1. Reference dependence: compare two Hadamard reference states at fixed metric, worldline, gate and stress prescription. An uncancelled finite smooth reference contribution would defeat the proposed cancellation.
2. Geometry: test whether the local variations of the integrals of scalar-curvature squared and Ricci-tensor squared are zero or only of order ℓ^-2 after an inner-layer crossing gate. Compare against a coordinate Riemann/Christoffel calculation and exact identities; keep all finite couplings explicit. Do not test a nonsmooth junction.

## Published route and the reference-state cancellation

Primary sources: [Dawson–Fewster, arXiv:gr-qc/0604106](https://arxiv.org/abs/gr-qc/0604106), Eq. (98) and (101)–(103); [Smith, arXiv:0705.2203](https://arxiv.org/abs/0705.2203), Theorem 5.1 and Eq. (92); [Fewster–Mistry, arXiv:gr-qc/0307098](https://arxiv.org/abs/gr-qc/0307098), flat control; [Lobo et al., arXiv:2612.04386](https://arxiv.org/abs/2612.04386), throat benchmark.

Write E[w] for the renormalized timelike average with a real proper-time square gate, and B[w] for the positive reference functional on the right of the difference inequality E[ω]−E[w] ≥ −B[w]. Equation (98) evaluates the difference of two reference energies using the smooth two-point difference ΔW on the positive half-line and −ΔWΓ on the negative half-line, with signed Fourier weight μ. Equation (101) defines B using exactly these signed half-line integrals after taking the negative of the right-hand side. Thus B[w₁]−B[w₀] = E[w₁]−E[w₀] and the sum E[w]−B[w] is invariant under replacement of the Hadamard reference, for a fixed stress prescription. The required cancellation is with the energy of the reference, not within B alone. This argument makes no claim of priority: Smith already published an absolute geometric inequality for massive free Dirac fields, with a finite-order Hadamard parametrix, the state-independent causal Dirac propagator, and local curvature terms. CP282 should not have left the choice of a vacuum as a necessary computational goal. Smith's result does not by itself give the flat coefficient for this varying geometry, a uniform estimate, a global result through a Cauchy horizon, or a bound for a null bundle.

## Local fourth-order ledger

Use signature −+++, R^a_bcd = ∂_c Γ^a_db−∂_d Γ^a_cb+…, and H1 and H2 given by (1/√−g) δ/δg^ab of the integrals of scalar-curvature squared and Ricci-tensor squared. Set S = scalar curvature; the finite fourth-order stress redistribution is ℏ(c1 H1+c2 H2) in this convention, without any choice of c1,c2:
    
    H1_ab = 2 S Ric_ab − 2 ∇_a∇_b S + g_ab(2 □S − S²/2).
    H2_ab = 2 R_acbd Ric^cd + □Ric_ab − ∇_a∇_b S
            + g_ab(□S − Ric_cd Ric^cd)/2.

Use regular advanced coordinates (v,x) with metric −f dv²+2dv dx+R² dΩ², R=a+ℓ h(X), X=x/ℓ, h''=φ, a=r_-−δ, ℓ/δ=η fixed, and f=f(R) with f(r_-)=0, f_R(r_-) = −s <0. Work on a smooth interior compact interval with η h<1 and fixed infall energy e>0. In a smooth angular chart the metric and inverse are bounded; g^xx=f=O(ℓ), first derivatives bounded and second derivatives O(ℓ^-1). The exact scalar is
     
    S = −f_xx − 4(f R_xx + f_x R_x)/R + 2(1−f R_x²)/R²
      = s φ/ℓ + O(1).
     
The expansion has uniform X derivatives on the chosen compact interval. Along the geodesic u^x=−√(e²−f), u^v=1/(e+√(e²−f)). Thus u^a u^b ∇_a∇_b S = e² s φ''/ℓ³+O(ℓ^-2). Algebraic curvature products are O(ℓ^-2) in this regular chart. For □Ric and □S, the only two ordinary x derivatives carry g^xx=O(ℓ); ordinary v derivatives vanish, and connection terms have at most an O(ℓ^-1) derivative of a bounded connection multiplying curvature O(ℓ^-1), or a bounded connection multiplying its O(ℓ^-2) first derivative. This yields O(ℓ^-2), not O(ℓ^-3). Therefore

    H1_uu = −2 e² s φ''/ℓ³ + O(ℓ^-2)
    H2_uu = −  e² s φ''/ℓ³ + O(ℓ^-2)
    (H1−2H2)_uu = O(ℓ^-2).

For a fixed compact gate g(X) and normalized proper-time average, replace φ'' by <φ''>_g = ∫g² φ''/∫g² at leading order because |dτ/dX|=(ℓ/e)(1+O(ℓ)). A fixed proper-time-scaled gate g(−eτ/ℓ) centered at x=0 gives the same leading asymptotic. Integration by parts gives ∫(g²)'' φ, not zero in general. For the CP282 profile φ=15(1−X²)²/8 inside |X|<1, any nonzero smooth gate supported in |X|<1/√3 yields negative <φ''>_g. A source with smooth compact φ and a gate plateau over its support cancels this leading term; not a generic cancellation. The illustrative H² gate g=(1−X²)² on |X|≤1, zero outside, is used only for diagnostic integrals and the independent numerical check; compact smooth interior approximants give the same limiting shape integrals. It is not inserted into Smith's theorem.

## Verification and scale

Rebuild the full metric tensor, connection and Riemann tensor from coordinates with SymPy. Verify the symbolic covariant divergence of H1 and H2 vanishes identically for arbitrary f(x),R(x). Independently form the static-coordinate contractions using u^t=e/f and u^x=−√(e²−f), and integrate using 24-point Gaussian quadrature and 60-digit arithmetic. The controlled RN–AdS example uses r_-=1, Q²=2, AdS length squared 25, M=1.52, e=6/5, η=7/5, h(0)=h'(0)=0. The exact polynomial averages are <φ>=225/143 and <φ''>=−60/11; their ratio is −52/15. At ℓ=10^-7 the two scaled means ℓ³<H1_uu>, ℓ³<H2_uu> are 13.824004265193 and 6.9120043839679 vs limits 13.824 and 6.912. The balanced combination's ℓ²-scaled value tends to a nonzero value near −45.0274, so cancellation removes only the leading order here.

At fixed geometry parameters and fixed finite coefficients, the leading ratio to the required mean −e²<φ>/(4πG r_-ℓ) has magnitude
     
    4π (ℓ_P²/ℓ²) (r_-s) |2c1+c2| |<φ''>/<φ>|,   ℓ_P²=Gℏ (c=1).
     
The local ambiguous contribution scales as ℏs/ℓ³ at fixed geometry and as sℓ (with fixed e/gate/coefficients) relative to CP282's ℏ/ℓ⁴ flat QEI scale. Lower derivative ambiguities are not analyzed here. A shift in the stress prescription is paired with the matching shift in gravitational couplings; it does not create usable matter by convention. This is not an estimate of every fixed geometric term or the curved QWEI itself. No state, matching full tensor, self-consistent semiclassical evolution, anti-trapping, or Cauchy-horizon stability is demonstrated.

## Replay and next falsifier

Run python check_cp283.py; requires SymPy and mpmath. Output cp283_results.json. Next use Smith's state-independent functional in a fixed regular rescaled crossing diamond: track uniform Hadamard coefficients and causal tail, then prove a Fourier-tail bound strong enough to exchange the thin-layer limit and half-line integral. The flat number must not be used to claim a curved impossibility until this is done.
