# CP224 technical proof: homogeneous spectral resource transfer

## Setup and assumptions

Work in one angular channel k≥1 of the reduced massless Dirac operator, on L²((0,∞),dx;C²), with a regular center realization. Write H_j=J∂+v_jσ₁, J=[[0,1],[-1,0]], for the endpoints j=i,f. Assume self-adjointness, a common domain, v_j real and smooth away from zero, and H_f-H_i bounded with compact support away from center. In a neighborhood |E|<a assume only absolutely continuous spectrum with normalized local modes φ_j(E) in dE, and ||1_K φ_j(E)||≤C_K |E|^k on each fixed compact shell K. This is the regular low-energy envelope from CP221 in its tested static class; here it is an explicit hypothesis, not a theorem for all metrics. The high spectrum needs no restriction beyond self-adjointness. Constants may depend on k, the shell, both endpoints, and time. No assertions concern horizon formation or uniform approach to a zero resonance.

Let U(T,0) be the unitary evolution under H_i+V(t), V(t) a Hermitian matrix multiplier smooth in x, continuous in t with uniformly bounded derivatives on a fixed compact shell, time-reversible as a propagator. An endpoint jump is not needed; V can connect 0 to ΔH. For the full power range only the fixed-reference H_i and its own homogeneous form are used.

## 1. Local estimate and endpoint comparison

Write P_lo = 1_{(-a,a)}(H). Spectral Cauchy–Schwarz yields
||1_K P_lo f|| ≤ (∫_|E|<a ||1_K φ(E)||² |E|^{-2s} dE)^{1/2} || |H|^s f||.
The high part obeys ||1_K(1-P_lo)f||≤a^{-s}|| |H|^s f||. The integral is finite for 0≤s<k+1/2. Discrete or singular soft components are excluded; any genuine zero eigenvector with nonzero mass on K contradicts the estimate. Apply this at s=1 to either endpoint. By the triangle inequality,
||H_f f||≤(1+||ΔH|| C_i)||H_i f|| and
||H_i f||≤(1+||ΔH|| C_f)||H_f f|| on their common domain.

Form-squaring gives H_f²≤A² H_i² and the reverse with B². Form-domain Löwner–Heinz (or interpolation of the identity between Hilbert graph scales) yields || |H_f|^s f||≤A^s || |H_i|^s f|| and the reverse with B^s for 0≤s≤1. In particular s=1/2 controls the expectation of |H|, not the signed expectation of H. Comparing to zero-floor CP223, this is a statement about total positive plus negative frequency energy, without separating same-sign diagonal distributions. It does not assert pointwise softness for a packet already soft.

## 2. Finite pulse; every fractional exponent below the threshold for fixed reference

Set H=H_i, and let n be any integer ≥s. Multiplication by V is bounded uniformly on the inhomogeneous graph domains D(H^n). To see this, choose nested local cutoffs, write ∂=J^{-1}(H-vσ₁) on the compact shell, and inductively control local H^n Sobolev norms by Σ_{a≤n}||H^a f||: apply the first derivative identity to H^a f and differentiate the smooth v terms on the shell. Compactly supported products in the resulting local Sobolev space belong to D(H^n) by approximation by smooth compactly supported functions away from center and closedness of H^n. Interpolate between D(H^n) with the inhomogeneous norm and L² to obtain the corresponding bound at s. On the high spectral sector the inhomogeneous s norm is bounded by a constant times the homogeneous one.

On P_lo, differentiate the radial mode ODE φ'(E)=J^{-1}(E-vσ₁)φ(E) on a slightly larger shell. Each finite spatial derivative on the support obeys the local L² envelope O(|E|^k), since coefficients and derivatives there are bounded uniformly at |E|<a. Consequently ||V(t)φ(E)||_{D(H^n)}≤C_n |E|^k. The same weighted Cauchy–Schwarz estimate with D(H^n) norm now gives || |H|^s V(t) P_lo f||≤C|| |H|^s f|| for s<k+1/2. Combining with high frequencies proves a bounded map in the homogeneous norm, without a spectral gap. Duhamel in the complete inhomogeneous graph space follows by convergent Picard iteration (V(t) bounded there), agrees with L² unitarity by uniqueness, and gives homogeneous Grönwall
|| |H|^s U(t,0)f||≤exp(∫_0^t M_s(u)du)|| |H|^s f||.
Time reversal gives the reverse inequality. This argument controls noncommuting matrix multipliers; in a direct commutator proof the derivative term [J,V]∂ cannot be omitted.

Combine this with §1 to compare distinct endpoints for 0≤s≤1; in particular the initial and final first absolute moments bound one another through the finite pulse. The same-reference result for 1<s<k+1/2 is not asserted for distinct endpoints by this proof.

## 3. Sharpness with the same flat endpoints; no spectral-floor or UV mechanism

Let H=J∂+(k/x)σ₁. For q>0 take φ₊(q)=(qx j_{k-1}(qx), qx j_k(qx))/sqrt(π), using spherical Bessel j. This pair gives continuum normalization in dq because each regular Riccati–Bessel component contributes half of the delta distribution; the negative branch changes the lower sign. On fixed shells q^{-k}φ₊(q)→w=(x^k/[sqrt(π)(2k-1)!!],0), locally in every finite spatial derivative norm.

Use V(t,x)=λ b(t)c(x)σ₁ with b(t)=exp(4-1/[t(1-t)]) on (0,1), zero elsewhere, and c(x)=b(x-1). Both are smooth and nonnegative, and ||c||∞=1. Same initial and terminal H. In the interaction picture Sλ=e^{iH}U(1,0), choose normalized unit g in positive band p∈[1,1.2] with spectral amplitude exp(ip/2)/sqrt(.2); test outgoing hard amplitude. The free contribution vanishes for q<a=1/8. The linear coefficient lim_{q→0+} q^{-k}〈g, (Sλ-I)φ₊(q)〉 /λ at λ=0 is -iβ, with

β = (1/sqrt(.2)) ∫_1^1.2 dp ∫_0^1 dt b(t) cos[p(t-1/2)] ∫_1^2 dx c(x) φ₂(p,x) w₁(x) >0.

Symmetry removes the sine; cos>0 over the stated domain. In φ₂, j_k(z)>0 on 0<z≤2.4: the alternating power series starts with a positive term and has first ratio z²/[2(2k+3)]<1, then strictly decreasing ratios. So no numerical sign assumption is needed.

There is a full, exact finite-pulse lower bound. In time-ordered Duhamel, the earliest interaction acts on the normalized soft input and has norm |λ|b(t)||c φ(q)||; the later interaction has operator norm |λ|b(t')||c||∞ and the exact interval propagator is unitary. Hence the error after the linear term is bounded by λ² q^k times a factor tending to
R=||c w|| (∫ b)^2/2 as q→0. The full leading rescaled coefficient exists: in Duhamel the earliest input after c has a strong q^{-k} limit on the shell, and the remaining bounded propagator, kernels and scalar phases admit dominated convergence. The absolute coefficient is at least |λ|β−λ²R, nonzero for every sufficiently small nonzero λ. The size/test may depend on k. For fixed k this is a prescribed positive-lapse geometric pulse with r=x, sqrt(A)=1+(λ/k) x b(t)c(x), metric A(-dt²+dx²)+x²dΩ², and no gauge-identity term. It is not a solution to coupled Einstein–Dirac dynamics.

For η>0 the exact dual norm of the hard functional on soft amplitudes supported [η,a] with norm ||q^s f(q)|| is (∫_η^a |〈g,Sλ φ₊(q)〉|² q^{-2s}dq)^{1/2}, attained by weighted conjugate amplitude up to an overall normalization. In hard output band p≥1 this is a lower bound on the homogeneous output/input operator ratio. At s=k+1/2 it grows Θ(sqrt(log(a/η))); above it grows Θ(η^{k+1/2-s}). On the full soft-to-hard block with output in [1,1.2] the same upper orders follow from Duhamel and local O(q^k). One can use smooth approximations of the sharp-cutoff witnesses; all input norms are finite before η→0. Normalizing the physical L² state does not change the ratio or imply unbounded hard output for a fixed normalized state. Indeed any such normalized packet supported entirely below δ gives hard amplitude at most O(δ^{k+1/2}); the effect is lack of a uniform bound by an excessively high homogeneous moment, not unlimited particle-energy creation.

Thus below moment order 2k+1 all smooth compact drives of this specified type preserve the fixed-endpoint homogeneous resource, while at/above there exist same-endpoint smooth compact geometric drives for which no uniform homogeneous bound holds. Not all drives fail there (zero drive preserves every order). Retaining an L² term restores an inhomogeneous graph bound and is not a counterexample to this theorem.
