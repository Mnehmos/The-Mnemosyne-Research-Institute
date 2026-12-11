# Ernest Flagship 01 | CP029
## A scalaron can briefly reverse area change, but it must spend a finite curvature budget

**Result for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).** In smooth spherical metric $f(R)$ gravity, an incoming ray whose curvature-weighted area is already shrinking can grow in ordinary area only by losing the curvature factor $F=df/dR>0$. This puts an exact bound on how much and how long it can grow, without assuming a homogeneous interior. A single-ray benchmark reverses ordinary area expansion for a short interval, so pointwise no-reversal would overclaim. No stellar collapse or sustained anti-trapping is demonstrated.

### 1. Exact finite-segment inequality

Use the Jordan metric (the metric to which ordinary matter couples), areal radius $r$, and increasing affine parameter $\lambda$ along a radial null ray $k$. Consider only a smooth segment with $r,F>0$ and no caustic. A prime means $d/d\lambda$. The cross-sectional area is $A=4\pi r^2$, and $\theta=2r'/r$. Let $\phi=\ln F$ and $\Theta=\theta+\phi'=(\ln FA)'$. In spherical symmetry the radial congruence has zero shear and twist. For ordinary matter with $T_{kk}\ge0$, the null field equation and Raychaudhuri give
$$
FR_{kk}=8\pi GT_{kk}+F'',\qquad
\Theta'=-\theta^2/2-(\phi')^2-8\pi GT_{kk}/F
\le-\Theta^2/3.
$$
The key is that $\Theta$ cannot turn positive from a negative start even if $\theta$ does. In the conformal Einstein metric $\widetilde g=Fg$, put $U=\sqrt F\, r$ and $d\lambda_E=F\,d\lambda$, with dot denoting $d/d\lambda_E$. Direct substitution gives
$$
\frac{\ddot U}{U}=-\frac{4\pi G T_{kk}}{F^3}
                   -\frac34\dot\phi^2\le0.
$$
Equivalently the sources are ordinary matter and the canonical conformal scalar. For $\dot U_i<0$, define $L=U_i/(-\dot U_i)$ and $x=(\lambda_{E,f}-\lambda_{E,i})/L$. These ratios do not depend on the constant normalization of the affine parameter. The tangent bound $U_f/U_i\le1-x$ gives
$$
\frac{A_f}{A_i}\le\frac{F_i}{F_f}(1-x)^2,\qquad 0\le x<1 .
$$
It holds also when the ordinary area first falls and then rises. If $F$ has the same value at both endpoints, no net area growth is possible. For a ray entering from a Schwarzschild region with $F_i=1$, $\Theta_i<0$; in $R+\gamma R^2$, $\gamma>0$, a later $R_f\ge0$ means no area growth relative to entry. It does not exclude growth relative to a later, smaller section.

### 2. Tighter duration for continuous growth

Reset the initial point to the start of a contiguous nondecreasing-area interval with $\dot U_i<0$. Then $\dot\phi\le 2\dot U/U<0$ throughout, so $\ddot U\le-3\dot U^2/U$ and $(U^4)^{\cdot\cdot}\le0$. Hence
$$
\frac{A_f}{A_i}\le\frac{F_i}{F_f}\sqrt{1-4x},\qquad
x\le \frac{1-(F_f/F_i)^2}{4}.
$$
At fixed endpoint area gain $g=A_f/A_i\ge1$, the stronger bound is $x\le[1-(gF_f/F_i)^2]/4$. If $1-\epsilon\le F\le1+\epsilon$, the total gain ratio is at most $(1+\epsilon)/(1-\epsilon)$, and a continuously nondecreasing interval is at most the fraction $\epsilon/(1+\epsilon)^2$ of its initial focusing length. For $\epsilon=1\%$, that gives at most $2.0203\%$ growth even allowing zero duration, or at most $0.9803\%$ of the focusing length if the area is merely held steady. The duration estimate is sharp at the level of the vacuum null constraint with $A$ constant: $U/U_i=(1-4x)^{1/4}$, $F/F_i=(1-4x)^{1/2}$ satisfies the exact radial equation. This is not a global existence statement.

### 3. Single-ray optical control

Normalize $U_i=1$, $U_x(0)=-1$, take $T_{kk}=0$, $F_i=1.03$, and over $0\le x\le W=0.01$ choose $(\ln F)_x=-(2d/W)\sin^2(\pi x/W)$ with $d=0.02$. Solve both the Einstein affine radius equation and, separately, the Jordan affine equation with $F''/F$ along the reparametrized ray. The Jordan area initially falls, then grows by $0.6113\%$ between the two crossing points $x=0.00250674$ and $0.00741920$. It ends at $A_f/A_i=0.99944699$, below the tangent ceiling $0.99989934$. With the opposite pulse or constant $F$, no local reversal occurs. Three tolerances give cross-frame errors below $4.1\times10^{-13}$ on the finest runs. These data meet a single characteristic constraint; transverse equations, a regular star, the other null family and global admissibility were **not** solved. Reproduce with \texttt{python verify.py}, NumPy, SciPy 1.17 and SymPy 1.14.

**Matching and decision.** A shell-free Schwarzschild join in exact $R+\gamma R^2$ requires continuous $R$ and normal derivative (both zero on the Schwarzschild side), as well as the induced metric and extrinsic curvature. This is not satisfied by simply cutting a generic homogeneous $R(t)\ne0$ interior at a material surface. Exceptional quadratic double layers are outside the smooth-ray budget; they are not a permissible shortcut without a matter model. The budget closes off large net two-way growth on an incoming ray while $F$ stays close to unity. It leaves strong changes in $F$ or failure of the matter NEC open. Prioritize a physically specified torsion-matter alternative over more homogeneous scalaron scans.

**Primary context.** [Rupert and Woolgar, weighted null expansion and entropy focusing](https://arxiv.org/abs/1310.3894); [Senovilla, exact metric $f(R)$ junction conditions](https://arxiv.org/abs/1303.1408). The weighted-expansion identity is established; the segment inequalities and optical control are the campaign application, without a priority claim.
