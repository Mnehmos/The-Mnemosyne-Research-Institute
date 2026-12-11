---
title: "Ernest Flagship 01 · Checkpoint 011"
subtitle: "The condensate gap does not supply the published Friedmann source"
date: "2026-12-11"
---

**Decision.** Do not carry the published homogeneous gap-plus-Friedmann system into stellar collapse. The local scalar gap has a covariant variational completion, but that completion does not produce the retained Friedmann source. Separately, the fixed-metric scalar kinetic coefficient has exactly one positive-amplitude zero. The paper's illustrated trajectory appears well below it, so this zero does not explain or disprove its bounce.

## 1. Variational reconstruction and a mixed-variation test

Use signature $(-+++)$, $s=u^2$, $A=\Lambda^4/(16\pi^2)$ and the functions $f_i$ and curvature invariants $\mathcal R_i^2$ of [Tukhashvili and Steinhardt, Eq. (3)–(5)](https://arxiv.org/pdf/2307.16098). Normalizing to the Hubbard–Stratonovich tree term, the density whose $u$ variation reproduces Eq. (3) times $A$ is
$$
\begin{aligned}
\mathcal L_u/A={}&-\frac{4\pi^2 u^2}{\Lambda^2\xi}+f_4+
\frac{f_0}{\Lambda^2}(\nabla u)^2+\frac{u^2 f_1}{6\Lambda^2}R\\
&+\frac{2}{\Lambda^4}\left(f_1\mathcal R_1^2-f_2\mathcal R_2^2+f_3\mathcal R_3^2\right).
\end{aligned}
$$
Terms independent of $u$ and boundary terms are not fixed by the gap. With $E_u=(1/\sqrt{-g})\delta S_u/\delta u$ and $T_{ab}=-(2/\sqrt{-g})\delta S_u/\delta g^{ab}$, diffeomorphism invariance gives $\nabla^a T_{ab}=E_u\nabla_b u$. For example, the kinetic term fixes $Z=-2Af_0/\Lambda^2$ in $\mathcal L=-Z(\nabla u)^2/2+\cdots$. It contributes $Z\dot u^2/2$ to homogeneous energy even when curvature terms are absent. The linear-curvature term $P(u)R$ fixes $-2[P G_{ab}+(g_{ab}\Box-\nabla_a\nabla_b)P]$ in $T_{ab}$. Retaining it in the gap is not equivalent to retaining it in the joint equations.

**Exact mismatch.** Every displayed $f_i$ is even in $u$, so the reconstructed metric equation has no first variation with respect to $u$ around identically zero $u$ (including no terms in derivatives of its perturbation). The gap likewise vanishes at $u=0$ for every metric. In contrast, the extra density in Eq. (8) is
$$
B(u)=m_\Psi\langle\bar\Psi\Psi\rangle-\xi\langle\bar\Psi\Psi\rangle^2
=-\frac{\Lambda^2}{4\xi}(u^2+yu).
$$
It has $B'(0)=-\Lambda^2 y/(4\xi)\ne0$. A term independent of $u$ cannot repair this discrepancy. Thus the displayed equations are not exactly the pair of variations of the same local action under the stated gap normalization. The paper explicitly drops loop terms from the metric equation. This test does not show that all consistent microscopic completions fail; it identifies a missing matching step. $f_4=2\int_{y^2}^1 x\ln(1+s/x)\,dx$: the written flat part is even and admits a shell-cutoff representation. It does not determine the finite-momentum prescription for a physical mass shift $m_\Psi+\Lambda u$.

## 2. A turning point is not a regular evolution equation

For the paper's reduced FRW system at $H\ne0$, Eq. (9) follows by differentiating Eq. (8) and using Eq. (7). It corresponds to an effective condensate pressure $p_B=-B-\dot B/(3H)$. At a smooth simple bounce with $h_b=\dot H_b>0$, continuous finite pressure requires $\dot B_b=0$. If $B'(u_b)\ne0$, this means $\dot u_b=0$, and differentiation of the constraint gives the stronger test
$$
B'(u_b)\ddot u_b=6h_b^2+3h_b\dot\phi_b^2.
$$
If $B'(u_b)=0$ instead, the same right-hand side would have to equal $B''\dot u_b^2\le0$ for $\xi>0$, impossible. Simultaneous turning is therefore necessary, not a proof of regular passage. The original paper reports turning together and stops at $H=0$; no beyond-bounce continuation or contradiction with its numerical trajectory is claimed here.

## 3. Unique zero of the fixed-metric scalar kinetic term

Rewrite Eq. (5) as
$$
f_0(s)=\int_{y^2}^1 \frac{x(15s^2-6sx-x^2)}{(x+s)^4}\,dx.
$$
With $x=st$, the integrand switches sign at $c=\sqrt{24}-3$: positive for $t<c$, negative for $t>c$. For $s<y^2/c$ the integral is negative, and for $s>1/c$ it is positive. In between, both limits $y^2/s,1/s$ fall as $s$ grows; this adds strictly positive lower-end area and removes strictly negative upper-end area. Thus for each $0<y<1$ there is exactly one zero in $|u|\in(y/\sqrt c,1/\sqrt c)$. The fixed-metric second-order scalar principal coefficient vanishes there, and the ordinary-sign term $Z$ becomes negative beyond it. Coupled metric mixing and higher derivatives can change this conclusion for the full kinetic matrix.

For $y=0.01$, the zero is $|u|=0.298682785$. Figure 4 places the published example near $|u|=0.01$; at $|u|=0.012$, $f_0=-7.27936$. The example does not appear close to this particular obstruction. The exact endpoint formulas and independent quadrature agree on the six tabulated roots to $3.4\times10^{-16}$; the code verifies the integral and continuity identities symbolically.

**Reproduce:** run `python check_cp011.py` with SciPy and SymPy. It writes `cp011_thresholds.csv`. **Next:** audit the principal modes of the variational completion at small condensate amplitude, separately treating the two-derivative theory and higher-curvature terms as a derivative expansion. Require a matched real-time action and conserved stress before testing anti-trapped spheres. [Assignment: Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
