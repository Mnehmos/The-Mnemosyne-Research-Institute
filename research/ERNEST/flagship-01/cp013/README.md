---
title: "Ernest Flagship 01 · Checkpoint 013"
subtitle: "Curvature terms add no subcutoff mode in the matched flat benchmark"
date: "2026-12-11"
---

**Result.** The exact four-derivative coefficients reconstructed from the published condensate gap introduce no extra pole below the quoted cutoff in the flat, constant-condensate benchmark. Nor does treating the isolated $R^2$ sector as an exact local theory produce substantial radius gain in the tested low-curvature range. These are two scoped tests, not a spectrum of a collapsing star.

## Flat spectrum with all curvature coefficients

Use the CP011 action and CP012 conventions and parameters. Write its added terms as $\alpha R^2+\beta C^2+\gamma\mathcal G+d\Box R$, with $\mathcal G$ the Gauss–Bonnet combination. We fix the condensate-independent curvature-square coefficients so $\alpha=\beta=\gamma=0$ at $u=0$, and set the irrelevant constant of $d$ to zero. The code uses the full $u$-dependent functions of [Tukhashvili and Steinhardt, Eqs. (3)–(5)](https://arxiv.org/abs/2307.16098), not their small-$u^2/y^2$ series.

At any chosen constant $u_0$, cancel the background vacuum energy and scalar tadpole with a constant and a linear potential term, so flat spacetime and constant fields solve the benchmark equations without changing the potential Hessian $\mu=U_{uu}$. The minimally coupled spectator at a stationary point decouples at quadratic order. This is not a claim that the unaided condensate sits at that $u_0$. Let $x$ denote the eigenvalue of the flat d'Alembertian, $\omega^2-|\mathbf k|^2$, and write $F_u,d_u$ at $u_0$. The linear trace and scalar equations are
$$
\begin{aligned}
(-F+12\alpha x)\delta R
  +3x(F_u+2d_u x)\delta u&=0,\\
(Zx-\mu)\delta u+(F_u/2+d_u x)\delta R&=0.
\end{aligned}
$$
The $\gamma$ term is topological at constant coefficient, and its varying part is cubic in perturbations around flat space. Weyl squared has no trace contribution at linear order. The gauge-invariant curvature/condensate determinant, up to an overall sign, is
$$
P(x)=(F-12\alpha x)(Zx-\mu)
       +\tfrac32 x(F_u+2d_u x)^2.
$$
The transverse-traceless metric equation instead has factor $x(F+4\beta x)$, with the Einstein graviton at $x=0$.

**Root count.** On the complex circle $|x|=r=\Lambda^2$, the ratio $|P-FZx|/|FZx|$ is bounded by
$$
\frac{F|\mu|+12|\alpha|r(Zr+|\mu|)
       +\tfrac32r(|F_u|+2|d_u|r)^2}{FZr}.
$$
Exact rational coefficient expressions and interval arithmetic over 4,096 amplitude cells ($|u|\le0.012$) bound this ratio below $0.005408$. Rouché's theorem gives precisely one scalar root, counted with multiplicity, inside the disk. Since $\mu>0$, $P(0)<0$ and $P(r)>0$; the root is real, simple and positive. It is the usual condensate pole, not a new mode. The tensor correction ratio $4|\beta|r/F<6.942\times10^{-5}$ likewise excludes an additional tensor root. The uncoupled $R^2$ pole scale $\sqrt{F/(12\alpha)}$ exceeds 112 times $\Lambda$ wherever $\alpha>0$ in the strip. The polynomial test is not proof that the microscopic nonlocal expansion is valid up to $\Lambda$; the fermion pair scale can be much lower (CP009–010). For reduction of order rather than evolving heavy formal poles, see [Parker and Simon](https://arxiv.org/abs/gr-qc/9211002).

## What the isolated curvature-squared term can do

With only $\alpha(u)R^2$ retained beyond CP012, the auxiliary coefficient is $W=F+4\alpha R$. Where $\alpha>0$, an equivalent action is $WR/2-(W-F)^2/(16\alpha)$ plus the original matter terms. Under $g_E=Wg_J$, the kinetic entries for independent $(W,u,\phi)$ are $3/(2W^2),Z/W,1/W$. They are positive over the tested strip; the representation degenerates at $\alpha=0$, where this extra formal field is absent. For $0<|u|\le0.012$, positivity of $\alpha$ follows from $f_3/f_2\ge 2/[3(1+u^2)]$ in the exact coefficient $\alpha=(2A/\Lambda^4)(-5f_2/432+7f_3/216)$.

For $|R|/\Lambda^2\le0.0035$ (chosen to match the paper's quoted bounce curvature magnitude), the interval range is $0.9999996721<W<1.0000000125$. Along a pre-caustic spherical null ray initially converging in the Einstein frame, null focusing and $r_E=\sqrt W\,r_J$ bound the fractional Jordan areal-radius increase below $1.702\times10^{-7}$. This does not exclude momentary Jordan-frame reversal or arbitrary curved dynamics. At $|u|=y$, the exact $|\beta|,|\gamma|,|d|$ coefficient numbers each exceed $\alpha$ in the stated basis; the cancellation at $O(u^2)$ does not justify ignoring them there. Coefficient ratios alone are not ratios of physical stress.

**Reproduce:** run `python check_cp013.py` with SymPy and mpmath. It writes `cp013_bounds.csv`. **Next:** test the order-reduced terms on curved backgrounds, or obtain their retarded microscopic response. A new low-energy propagating curvature mode is not supported by this benchmark. [Assignment: Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
