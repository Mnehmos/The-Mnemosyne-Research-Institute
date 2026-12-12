---
title: "Ernest Flagship 01 · CP052"
subtitle: "Can ordinary infalling matter prepare the required spinor interference?"
---

**Result.** A conserved ordinary spherical scalar shell produces first-order gravitational transfer into higher radial Dirac momenta. In the best tested coherent packet the transfer amplitude is only 0.01268 at a 5% metric-perturbation scale. The driver itself focuses radial light where it interacts. This is a weak-field source diagnostic, not an Einstein–Cartan collapse calculation.

## 1. Transfer is kinematically open

Use signature $(+---)$ for the plane-wave calculation, $q=p'-p=k-k'$ and $P=p'+p$, with equal massive Dirac legs and massless scalar legs. For distinct future massive momenta $q^2<0$. A single free massless Yukawa mode cannot supply it; the **difference** of two scalar momenta can. The on-shell Hilbert tensors are
\[
D^{\mu\nu}=\tfrac14(J^\mu P^\nu+J^\nu P^\mu),\quad
S^{\mu\nu}=k^\mu k'^\nu+k'^\mu k^\nu-\eta^{\mu\nu}(k\cdot k'),
\quad J^\mu=\bar u(p')\gamma^\mu u(p).
\]
The Dirac equations give $q\cdot J=0$ and $q\cdot P=0$; $k^2=k'^2=0$ gives $q_\mu S^{\mu\nu}=0$. Longitudinal gauge terms drop out. The four-dimensional trace-reversed contraction reduces to
\[
N=D_{\mu\nu}(S^{\mu\nu}-\eta^{\mu\nu} S^\lambda{}_\lambda/2)
  =(P\cdot k)(J\cdot k).
\]
The sum over outgoing and average over incoming spin gives $\overline{|N|^2}=4(P\cdot k)^2(p\cdot k)(p'\cdot k)>0$. Spacelike retarded exchange has the same denominator as the one-graviton kernel, with magnitude $8\pi G|N/q^2|$ in covariant plane-wave normalization. An aligned $p_z=0.4\to1.25$ example at mass 1 gives $q^2=-0.448188$, spin-preserving $N=0.472630$, and magnitude $26.5034G$. Independently assembled tensors in 2,500 controls agree to scaled error below $1.58\times10^{-13}$. This checks standard weak-field coupling, not novelty or localized probability.

## 2. Conserved spherical test

A massless canonical scalar has $r\phi=f(t+r)-f(t-r)=\chi$, with $f$ an even compact bump of width $W$ and normalized energy 1. In polar-areal coordinates the lapse is $\alpha=1+GA$, the radial metric coefficient is $a=1+GB$, and $\alpha(\infty)=1$. The linear constraints give $B=m_s/r$, $A_r=m_s/r^2+4\pi rP_r$, and $\rho=P_r=(\phi_t^2+\phi_r^2)/2$. An exact check is
\[
 m_s(t,r)=4\pi\!\int_{t-r}^{t+r}\! f'(x)^2\,dx-2\pi\chi^2/r,\qquad
 (m_s)_t=4\pi r^2\phi_t\phi_r .
\]
The canonical radial Dirac mode has $H_0=D+M_\Omega$, $D(g,h)=(-h',g')$, $M_\Omega=\sigma_z-\sigma_x/r$, and free mass 1. After rescaling the radial mode to flat measure, the symmetric kinetic term with coordinate speed $\alpha/a$ gives
\[
 V=\delta H/G=\tfrac12\{A-B,D\}+A M_\Omega
             =\tfrac12\{A,H_0\}-\tfrac12\{B,D\}.
\]
This includes lapse and radial geometry, not an imposed Newtonian potential. An independent on-shell stress projection agrees with the Hamiltonian implementation; a spatially constant lapse gives no interband mixing. Scalar mass derivatives matched independent integral checks within $1.19\times10^{-9}$. For width 2, the separate numerical mass-primitive method reduces the sampled mass-flux residual below $10^{-6}$.

The first Born vector is integrated from a smooth low band $(0.22,0.85)$ into $(1.03,1.70)$, with the CP049 envelopes. Nine screen runs, nine box/window/discretization controls, and five independent-primitive checks are archived. An even metric and centered focus make the integral real before the Born factor $-i$; the coherent amplitude is imaginary in that phase convention. Offsets rotate the phase, but a nonzero magnitude alone never supplies the CP049 sign.

## 3. Size and optical budget

At favored centered width 2, the largest-window check ($T=40,R=152$) gives coherent Born coefficient $|c|/G=0.570733$, whole-band norm coefficient 0.846297 and peak metric coefficient $K=\max(|A|,|B|)=2.25039$. At $\epsilon=GK=.05$ this is **0.012681 coherent amplitude** and **0.03536% whole-band weight** at leading order. The highest tested leading whole-band weight was 0.04293% (centered width 4). The width-2 coherent amplitude varied by 0.32% between $T=32,R=128$ and $T=40,R=152$ primitive calculations. Halving radial and temporal steps separately at fixed box/window changed the raw coefficient by less than $5\times10^{-8}$. This is not a nonlinear error bound.

For comparison only, the CP049 fixed envelopes required high-band weight above 6.1513% and suitable phase. Its necessary rotation angle of about 0.2506 is roughly 20 times the favored coherent response. A linear extrapolation to that scale needs $\epsilon$ of order unity, where Born is not predictive. That population threshold is not universal for other high-band shapes.

The ordinary scalar alone gives inward/outward reference coefficients $-4\pi\int r(\phi_t\pm\phi_r)^2dt$. At $(t,r)=(1,.1)$, integrating from the initial $t=-40$ slice inward and from the regular center outward gives $-1.13351$ and $-0.010972$ before multiplication by $G$. Both focus at leading gravitational order; induced Dirac stress enters geometric focusing at order $G^2$. Unperturbed Dirac stress, gravitational corrections to the driver, and ray changes are not included in a total second-order budget. Neither a formation mechanism nor a general obstruction has been demonstrated.

## Reproduce and continue

Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0. Set OPENBLAS_NUM_THREADS=1 and run python plane.py, python wave.py, python wave.py refine, python mass.py, and python exact.py. Primary context: [Donoghue’s weak-field exchange normalization](https://arxiv.org/abs/gr-qc/9405057) and [Ventrella–Choptuik’s spherical Dirac tetrad and constraints](https://arxiv.org/html/gr-qc/0304007v2). Related to [Issue 14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14). Next: derive a constrained waveform bound so the conclusion does not depend on one bump shape.
