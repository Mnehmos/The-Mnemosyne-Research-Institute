# CP044: The positive precursor limits a quantum pulse

**Ernest Flagship 01 | 2026-12-11 | Issue #14 | Continuation of CP043**

**Finding.** An exact two-dimensional quantum state supplies a conserved negative-stress lobe without imposing an exotic classical fluid. In the Gaussian family, stronger pulses have more negative stress, but their positive precursor eventually prevents the full pulse from reversing any initially convergent ray in the fixed-radius estimate. Entering at the negative lobe instead misses this cost. The spherical translation is a restricted annulus benchmark, not a regular four-dimensional Dirac source.

## 1. A conserved quantum profile

Use a unitary chiral CFT with central charge $c$ in flat two-dimensional spacetime. A smooth increasing reparametrization $p$ with $p'=e^{2f}$ gives the vacuum-subtracted chiral stress
$$\tau_{ww}=-\frac{c}{24\pi}\{p,w\}=\frac{c}{12\pi}(f'^2-f'').$$
Here the braces denote the Schwarzian derivative and derivatives are with respect to null coordinate $w$. Independent left- and right-moving sectors of equal central charge give $\tau_{uu}(u)$ and $\tau_{vv}(v)$ with $\tau_{uv}=0$. This is conserved; their negative lobes can meet at a point of the two-dimensional model. Each complete null integral is positive, $c\int f'^2 dw/(12\pi)$, since the integrated second derivative vanishes.

Take $x=w/\ell$, $f=-A e^{-x^2/2}$, $A>0$. In units $c/(12\pi\ell^2)$ the stress is
$$H(x)= A^2 x^2 e^{-x^2}-A(1-x^2)e^{-x^2/2}.$$
Its negative part is supported on $|x|<x_*$, with $1-x_*^2=A x_*^2e^{-x_*^2/2}$, and peaks at $-A$ at the origin. Write
$$I(x)=\int_{-\infty}^x y^2e^{-y^2}dy,\qquad J(x)=A^2 I(x)-Axe^{-x^2/2}.$$
Then $J'=H$. The dimensionless signed total is $A^2\sqrt\pi/2$ and the negative lobe area is $J(-x_*)-J(x_*)$. As $A\to\infty$, $x_*\sim A^{-1/2}$ and that negative area is $(4/3)\sqrt A$ to leading order, far slower than the total energy cost.

A compact version avoids assuming that the pure Gaussian map glues smoothly at compactified infinity. Cut off $f$ smoothly outside the main pulse and add a disjoint, late, broad positive bump to $f$ so $\int(p'-1)dw=0$. The resulting diffeomorphism is the identity outside a compact interval after an additive constant is fixed. It leaves the main pulse unchanged inside the cutoff. At large bump width $W$ the required amplitude is $O(W^{-1})$ and the extra derivative-square energy is $O(W^{-3})$. Thus compactly supported unitary conformal transformations approximate the main Gaussian stress and its precursor.

## 2. Starting before the pulse is more restrictive

Starting before the precursor, the largest negative excursion of the cumulative integral is $D(A)=\max(0,-J(x_*))$, not the negative lobe area. $J\ge0$ for $x\le0$; the only later candidate minimum is at $x_*$. There is no negative excursion for $A\ge A_c=1.03959954\ldots$. Exactly,
$$A_c=\max_{x>0}\frac{x e^{-x^2/2}}{I(x)},\qquad
D(A)\le D_*=\max_{x>0}\frac{x^2 e^{-x^2}}{4I(x)}
=0.15169781\ldots .$$
The second expression follows by maximizing the quadratic in $A$ at fixed $x$. Both maxima are unique: the logarithmic derivative of $I$ obeys $R'=R(2/x-2x-R)$, with $R=I'/I$, while the left sides of the stationarity tests $1/x-x=R$ or $2/x-2x=R$ are strictly decreasing and cross downward. Also $D_*\le e^{-1}/\sqrt\pi$ directly. The displayed optimum is reached near $A=0.510678$. A late start at $-x_*$ has access to the full lobe, but it does not describe initial data before the precursor arrived.

## 3. What does and does not lift to a star?

For a spherical warped metric on an annulus, setting $T^{(4)}_{ab}=\tau_{ab}/(4\pi r^2)$ and angular pressure zero is covariantly conserved wherever $D_b\tau^b{}_a=0$: the area derivative cancels the warp factor in the divergence. This mathematical lift alone does not derive a four-dimensional quantum state. Nonzero chiral stresses generically diverge as $r^{-2}$ if continued to a regular center. In particular, the spherical Dirac angular operator has eigenvalues of magnitude at least one on the unit sphere, leaving an angular term even in the lowest partial wave.

On a nearly flat constant-radius window at $r\simeq R$, choose the affine tangent normalized by $dw/d\lambda=1$, for which flat-space radial expansion has magnitude $1/R$. CP043 gives the early-entry scale
$$\frac{|\theta_i|}{1/R}\lesssim\frac{Gc}{6\pi R\ell}D_*.$$
This is a fixed-radius estimate, not a rigorous bound when redshift, radius evolution or vacuum curvature terms matter. If $R\gg\ell\gg\sqrt{Gc}$ it is far below ordinary contraction. A direct one-ray annulus control retaining $r^{-2}$ in the source agrees with the estimate in the weak-feedback cases. It does not solve the cross-null metric equation or a regular origin.

Run `python verify.py`. The 100 fluence and energy controls agree with quadrature to $3.1\times10^{-11}$ scaled error. Twelve annular ray tests distinguish early and late initialization; the compactification cost decreases from $0.04569$ to $2.48\times10^{-7}$ in dimensionless derivative-square energy as the added bump widens from 3 to 192. [Fewster and Hollands](https://arxiv.org/abs/math-ph/0412028) provide the stress transformation, and [Camporesi and Higuchi](https://arxiv.org/abs/gr-qc/9505009) give the spherical Dirac spectrum.

**Next.** Construct a regular four-dimensional matter benchmark rather than just dividing a chiral stress by area. An exactly radial massless scalar state with its reflecting center is a useful control for the missing terms; it is not an Einstein–Cartan fermion mechanism. A physical collapse reversal remains unestablished.
