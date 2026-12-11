# Ernest Flagship 01 | CP002: A classical spinor shell defocuses both null directions locally

Related to #14; follows [CP001](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/15). **Decision:** the minimally coupled classical field equations permit local negative null stress in regular, untrapped spherical data, even at positive local energy density. This makes the model a useful continuum control. The constructed packet fails a free positive-frequency preparation check and is not a demonstrated model of stellar matter or a collapse reversal.

## Tests and rejection conditions

1. A nonzero total axial current must coexist with exact spherical stress and a regular center. Reject if it disappears upon summing over the doublet.
2. Require both radial null contractions to be negative on the same finite annulus. Compute the derivative stress on shell, not by assigning a negative spin-fluid density.
3. Solve both initial constraints and check that no sphere starts trapped or anti-trapped. Separate negative null stress, positive expansion derivative, and actual expansion reversal. Compare with contact interaction removed.
4. In the flat noninteracting comparison, bound how much of the same preparation lies outside the positive-energy particle subspace. This is an admissibility diagnostic, not a quantum-fermion treatment.

## Matter equations and symmetry

Use signature (+---) and c = ℏ = 1. Write the torsion-eliminated classical matter Lagrangian as the symmetric Levi-Civita Dirac kinetic term minus m times the sum of scalar densities minus C A_a A^a. Here C = 3κ/16 > 0, κ = 8πG, and A^a is the sum of axial currents of the two fields. This normalization is fixed by the coefficient 3κ/8 in the cubic Hehl–Datta equation under these conventions; see [Hehl and Datta](https://doi.org/10.1063/1.1665738) and the explicitly signed equation (5) in [Popławski](https://www.mdpi.com/2218-1997/6/8/112). The algebraic term does not change the Dirac principal symbol. Sphere-compatible spinor multiplets have a precedent in [Finster, Smoller and Yau](https://doi.org/10.1103/PhysRevD.59.104020), but their static singlet is not the mixed-parity initial datum used here.

On the initial slice choose a smooth Cartesian-oriented orthonormal triad. Let each of two commuting classical spinors have upper components (f + g σ·r̂)χ_s and zero lower components. The real radial functions f and g are common to both, and the χ_s form a complete orthonormal Pauli doublet. Rotations mix the two labels unitarily, so total bilinears are exactly spherical. A nonzero radial axial vector breaks parity, not spherical symmetry. Choose g = 0 near the center, so the angular factor is harmless there.

Summing over the doublet gives S = 2(f²+g²), A^0 = 0, and A^r = 4fg. S is the scalar density, also the number density on this slice. The axial invariant is −(4fg)². Define a = C(4fg)²/(mS) wherever S is positive.

## Full initial stress

In the orthonormal frame with zero initial extrinsic curvature, the Dirac equation is used to eliminate the time derivative. Its algebraic contribution to iD_tψ is (mβ − 2 C A^r Σ_r)ψ. The summed real kinetic spatial stress vanishes because the spatial gamma matrices connect upper and lower components. The summed real momentum density vanishes: at the radial axis its spatial-connection term involves the trace of a tangential Pauli matrix against a radial spin density, and the remaining radial and angular derivative traces multiplying i are real. The executable verifies the full tetrad stress, including spherical triad spin-connection terms.

Thus the initial energy density is mS−C(A^r)², the three initial principal pressures are equal to −C(A^r)², and the flux is zero. For both future radial null vectors normalized to k^t = 1 in the orthonormal frame,

    T_kk = mS − 2 C (A^r)^2.

The window 1/2 < a < 1 has positive energy density and negative null stress in both directions. It arises from the on-shell Dirac derivative term. The explicit axial contact contribution alone still has zero null contraction, as in CP001. This stress violates the null energy condition; positivity of energy density does not imply physical admissibility.

## Smooth constraint-satisfying benchmark

Use a smooth positive bump f with an inner plateau, and g/f rising smoothly from zero to one and staying one through the outer ramp. In dimensionless units G = m = 1, take R = 1/4, plateau f² = 3/(16C), g = 0 through r/R = .15, g/f = 1 from .35 outward, plateau ends at .65, and f vanishes smoothly at R. The exact ramp function is in the code. Everywhere a ≤ 3/4, and a = 3/4 on [.35R,.65R]. This gives ρ = 1/(8π) and T_kk = −1/(4π) on that annulus.

Set K_ij = 0, so the vanishing momentum source solves the momentum constraint. In areal radius take the initial 3-metric dr²/F + r²dΩ², F = 1−2GM(r)/r. The Hamiltonian constraint is solved by M(r)=4π∫₀ʳρ(s)s²ds; the exterior is the time-symmetric vacuum slice. The uniform bound ρ ≤ 1/(2π) gives 2GM(r)/r ≤ 1/12. Spherical expansions are ±2√F/r and the slice is untrapped. Moreover −8πG T_kk ≤ 2 throughout the matter while θ²/2 ≥ 2(11/12)/R². Both affine expansion derivatives still start **negative**. Turning off the contact coupling restores nonnegative T_kk in the algebraic stress control. That control does not represent an unchanged constraint solution; its mass must be recomputed if used as gravitational initial data.

No time evolution was performed. A time-symmetric untrapped datum is not a collapsing star. It does not establish sustained defocusing, a bounce, anti-trapping, or completeness. The executable spot checks use quadrature for the explicit constraint integral; the radius-wide claims above follow from algebraic bounds.

## Preparation obstruction and next gate

For the same compact upper-only profiles placed in flat space, the free Dirac negative-frequency fraction at momentum p is (1−m/√(m²+p²))/2. By Cauchy–Schwarz with the unitary Fourier transform, a normalized spinor supported in a ball of radius R has at most 2(Rp₀)³/(9π) of its norm below p₀. With p₀ = 1/R, mR = 1/4, at least 35.19% of the norm lies in the negative-frequency sector. This is a bound for the flat comparison, not a convention-independent particle number in curved spacetime. It demonstrates why the classical benchmark does not establish preparation from ordinary positive-frequency fermions. Pauli occupation, quantum correlations, and the domain of the effective torsion theory remain unresolved.

Run `python3 check_cp002.py` (NumPy and SciPy) and compare against `cp002_results.csv`. Next: test an admissible preparation rather than evolve this packet as stellar matter. A concrete discriminator is whether the minimum kinetic cost of a polarized positive-energy distribution overwhelms its axial contact contribution before the effective theory ceases to be reliable. Keep transport stability, constraint propagation and both integrated null budgets as later gates. B4 original run data and convergence have not been reproduced.
