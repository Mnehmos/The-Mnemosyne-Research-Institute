# Fractional regularity test for the frozen ingoing null dose

## Model and exact reduction

Retain CP238's classical massless, no-contact, real-coefficient conjugate chiral doublet in a regular flat spherical reference box. Put `k_n=n\pi/L`, `x=s-t` for the inward affine ray, and use the CP238 positive-mode normalization `c_n=\sqrt{E} z_n/(4\pi\sqrt n)`, with real `z_n` and `\sum z_n^2=1`. Components on the right are `a=\sum c_n\sin(k_n x)e^{-ik_n t}`, `b=i\sum c_n[\sin(k_n x)/(k_n x)-\cos(k_n x)]e^{-ik_n t}`. The left chiral components equal a,-b for these real coefficients. Write F=a+b. Then for either single chiral component the null contraction is `2\mathrm{Re}(i\bar F \dot F)/x^2`; summing gives `J[w]=-16\pi G\int (w/x)\mathrm{Re}(i\bar F\dot F)dt`. This follows from the archived CP238 source: per right chirality its flux is 2A/x², where A=Re(i psi* psi_x), rho+pr=-4B/x²+2Q/x³, where B=Re(i psi* X psi_x), Q=psi*Y psi with X the component swap and Y the second Pauli matrix. Right evolution gives `\dot F=-2\partial_x F+(a-b)/x` on the ray and `\mathrm{Re}(i\bar F(a-b))=Q`.

Put `\kappa=\pi/L`. The exact Fourier split is
```
P(t) = -i sum c_n exp(i k_n s - 2 i k_n t)
F(t) = P(t) + [sum (c_n/k_n) exp(i k_n s - 2 i k_n t)
                       - sum (c_n/k_n) exp(-i k_n s)]/(2 x).
```
The second term is Q0(t) below, distinct from the angular bilinear Q above. Work on one interval strictly inside 0<x<L and extend the integration functions periodically over period L. Away from the support of w one may replace 1/x by a smooth periodic extension, only for defining Q0. The ultraviolet carrier in P must be exp(-2ik_n t), not constant. Reversing this phase in a candidate expression failed the independent CP238 stress control (see FAILED_PHASE.md).

## Bound for a large class of windows

Let g=w/x, with support away from the endpoints; take the bounded real periodic representative and use Fourier coefficients with period L. Then
```
if sum_{d>=1} d log(2+d) |g_hat(d)|² < infinity,
    |J[w]| <= C_g E, independently of a frequency ceiling.
```
In particular every smooth compactly supported window satisfies this and so does bounded H^(1/2+epsilon) regularity. This is a bound for **both signs** of the frozen classical measurement, not a curved-spacetime energy inequality.

Full lower-order control: norm(P,H^1/2) <= C sqrt(E), norm(Q0,H^3/2) <= C sqrt(E). The scalar sum in Q0 is bounded by Cauchy-Schwarz against n^(-3/2). All terms containing Q0 are uniformly bounded in E whenever g is bounded and in H^1/2. For P*Q0' and Q0*Q0' use the L² derivative pairing and ||g||inf. For Q0*P', use duality H^(1/2) times H^(-1/2), since ||gQ0||_(H^1/2) <= C||g||_(H^1/2)||Q0||_(H^3/2). For the product claim, the weighted Fourier coefficients of Q0 belong to ell¹ because sum (1+|j|)^(-2) is finite; apply weighted convolution.

For the principal term the Hermitian kernel in energy coordinates, after a diagonal phase and fixed positive dimensional factors, is `(n+m)/sqrt(nm) g_hat(n-m)`. Split off `2 g_hat(n-m)`, a bounded compression of multiplication by g. The rest has an exact nonnegative algebraic factor `(sqrt(n)-sqrt(m))²/sqrt(nm)`. Squaring it at fixed d=n-m>0 and summing over m gives at most C d log(2+d): for m<=d use Cd/m; for m>d use Cd^4/m^4. The assumed series hence bounds the Hilbert-Schmidt remainder. This argument does not require the window to straddle or begin at launch.

## A sharp logarithmic family inside bounded, continuous H^1/2

This construction does not classify every H^1/2 window. It proves a positive result and a falsifier **within** one explicitly prescribed family. Choose L=12, s=4, center t0=1/2, and a real even nonnegative smooth periodic autocorrelation chi(u) supported in |u|<.4, nonzero at zero. Here u=t-t0. Let
```
b_n = 1/[n (log(n+1))^beta],      beta > 1/2
S_beta(u) = sum_{n>=1} b_n sin(2 k_n u)
g_beta(t) = chi(t-t0) [C + S_beta(t-t0)]
w_beta(t) = (s-t) g_beta(t).
```
Choose C>sup|S_beta|. Uniform convergence follows by splitting a tail at n ≍1/|2κu|: before that cut use |sin(nv)|<=n|v| and monotonic n b_n->0; after the cut use the Dirichlet partial-sum bound ≤1/|sin(v/2)|. This also proves continuity at the center. The sine coefficients give S_beta in H^1/2 exactly when beta>1/2 (as used here), hence g and w are bounded, continuous, nonnegative and H^1/2. Multiplying by smooth chi preserves that regularity. The window is localized strictly after launch, not at a jump or a geometric endpoint.

In centered Fourier conventions the real part of g_hat(d) is C chi_hat(d), with rapid decay. Its imaginary part is odd and, as d->+infinity,
```
g_hat(d) = C chi_hat(d) - i (chi(0)/2) b_d (1+o(1))
```
where the error after the even term is imaginary. This follows by convolving the odd sequence (+b_d at d>0, -b_|d| at d<0, zero at 0) by chi_hat: for |shift|<=sqrt(d), b_{d-shift}/b_d tends uniformly to one; in the remaining rapidly decreasing tail bound the odd sequence by a constant and divide by b_d. Thus for d != 0, |g_hat(d)| <= C_beta/(|d| log(2+|d|)^beta), after absorbing the smooth even term.

**Bounded if beta>=1.** Near-diagonal (m/2<=n<=2m) the remainder after the Toeplitz term has row and column sums bounded by C, since its algebraic factor is <=C d²/n² and |g_hat(d)|<=C/(1+|d|). On separated blocks its absolute entries are majorized by
```
C / [sqrt(m n) log(2+max(m,n))^beta].
```
The positive Schur weight p_n=1/sqrt(n log(2+n)) bounds this kernel at beta=1, hence for larger beta. The m<=n/2 sum uses ∑_{m<=n}1/(m sqrt(log(2+m)))=O(sqrt(log(2+n))); the m>=2n sum uses the tail ∑_{m>=2n}1/(m log(2+m)^(3/2))=O(1/sqrt(log(2+n))). This includes beta=1, where the preceding Hilbert-Schmidt sufficient test alone does not converge.

**Unbounded in both signs for 1/2<beta<1.** The phase of the principal Fourier carrier at the detector center is exp(i n π/4). Pick two disjoint real energy-coordinate packets supported respectively on
```
exp(X) <= m <= exp(2X),  m = 0 mod 8,
exp(3X) <= n <= exp(4X), n = 2 mod 8.
```
Each packet has coefficients proportional to 1/sqrt(index), is separately normalized, and has harmonic normalization of order sqrt(X). The phases are constant within each packet (1 and i). Each diagonal packet sees only the even part of g, giving bounded self-stress through the smooth-window estimate; the imaginary odd part cancels exactly by symmetry. A fixed common sign of the real cross terms follows from i times the asymptotically negative imaginary g_hat(n-m). Since n>>m, their magnitude is comparable to 1/[sqrt(nm)(log n)^beta]; after weighting by the chosen coefficients and summing, each block contributes a harmonic sum Θ(X). The cross term is therefore Θ(X^(1-beta)) with nonzero constant sign. Using period-normalized Fourier coefficients and the stated c_n normalization, the principal prefactor in J is -GE. More precisely the normalized sum or difference has leading J equal to plus or minus
`(G E chi(0)/16) X^(1-beta) Integral_3^4 q^(-beta) dq`,
up to o(X^(1-beta)); use the harmonic sums on each residue class (density 1/8) and b_n for the large index in every mixed entry. Thus both signs occur. The lower-order Q0 contributions are bounded for all these windows and cannot cancel the divergence. Thus this family has an exact transition at beta=1 despite the whole beta>1/2 family sharing ordinary H^1/2 regularity.

## Independent launch-density constraint

The positive reference energy does not by itself imply nonnegative pointwise ordinary density. Nevertheless the negative/signed examples can retain **any fixed finite value at the launch point**. This is independent of the detector and costs asymptotically negligible energy. For a given finite state, make an arbitrarily small finite-state real perturbation if needed so (u·z,v·z) is not identically zero, using CP238's two independent evaluation rows u,v. Embed it in a much higher disjoint band [H,2H], H much larger than the original cutoff. The Gram of the two weighted restricted rows U,V has eigenvalues Θ(H²), while unweighted row norms on that band are O(1). Solve the two weighted row constraints U·z=V·z=0 there by a minimum-norm tail of size O(1/H), and renormalize. Then tilt along the projected high-band linear density response to reach the prescribed value. Its derivative is Θ(H) for the given initial state; angles O(1/H) suffice (the pure-tail density contribution at these angles is O(1/H)). Orthogonalize the tilt against the modified normalized vector, using U·z=V·z=0. This keeps finite positive frequencies and exactly the specified total energy. With arbitrary bounded g the energy-coordinate quadratic form at cutoff 2H has absolute operator norm O(sqrt(H)), simply by L² norms of F and its first derivative, so the tail and normalization perturbation change J by O(H^(-1/2)). Take H separately for each original finite packet; no uniformity of the H choice is claimed. The density on an interval of positive width, causal coupled geometry, and simultaneous outgoing defocusing are not established.

## Implication and falsifier

A genuinely smooth time weighting prevents arbitrarily large two-sided null dose per unit energy on the fixed radial ray. Less regular but continuous detectors can still measure unbounded signed dose. This does not let one choose the physical gravitational evolution's weight, and it is neither a demonstration of allowed matter nor evidence of collapse reversal. A stronger physical test would enforce the reconstructed metric, initial ordinary density throughout a finite tube, and both light directions. No inference from these fixed-background examples about curved, time-dependent or quantum systems is licensed.
