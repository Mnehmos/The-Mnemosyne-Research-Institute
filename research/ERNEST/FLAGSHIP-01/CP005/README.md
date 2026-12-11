---
title: "Ernest Flagship 01 | CP005"
subtitle: "Sharp Pauli bound on the attractive exchange branch"
date: "2026-12-11"
---

**Finding.** Even reversing the sign of the axial interaction does not make the tested normal fermion gas a weak-coupling collapse-reversal mechanism. For a single species, negative null stress requires $g\Lambda^2>3\pi^2$ with attractive coupling $g>0$ and hard occupied momentum cutoff $\Lambda$. No anisotropic momentum rearrangement improves on the filled massless sphere. Just above the threshold that formal extremizer has negative chemical potential and superluminal fluid sound.

## Contact sign in a shared observable

Set $\hbar=c=1$ and use $(+---)$ with positive free-particle energy. [Freidel, Minic and Takeuchi, footnote 4 and Eq. 23](https://arxiv.org/pdf/hep-th/0507253) give the negative axial Lagrangian coefficient at minimal coupling and in the Einstein–Cartan limit. The signed equation used in CP001 is Eq. 5 of [Diether and Christian](https://www.mdpi.com/2218-1997/6/8/112), not a paper by Popławski as previously attributed. [Lucat and Prokopec, Eqs. 9, 11 and 27](https://arxiv.org/pdf/1512.06074) write the opposite axial coefficient, the opposite cubic term and the same metric signature. Reversing the order of the axial gamma matrices negates both currents, leaving the operator unchanged. A metric-sign change does not account for the difference between these stated effective equations.

For $L=L_D-CA^2$ the Hamiltonian contact is $+CA^2$ in the shared convention. Two occupied rest spin modes in a unit volume have normal-ordered contact energy shift $+6C$ (CP004 creation–annihilation control). Thus the respective written actions give opposite shifts under the same particle prescription. This compares effective actions, not their full connection-level derivations or curved-space renormalized vacua. CP004 covers $C>0$. Here take $C=-g<0$ as a separate branch.

## Variational cutoff bound

Use the same homogeneous unpolarized, reflection-symmetric, no-sea Hartree–Fock closure as CP004, with isotropy not required. There is a unique nonnegative mass $M$ solving $M=m-2g\int_f M/E_M$ for $m\ge0$, since the residual increases strictly in $M$. With $0\le f\le1$ per spin state and support $|\mathbf p|\le\Lambda$, the null stress in direction $\hat u$ is
$$
T_{kk} = J_M-g n^2,\qquad
J_M=\int_f\left(E_M+\frac{p_u^2}{E_M}\right),\qquad E_M=\sqrt{\mathbf p^2+M^2}.
$$
At fixed momentum the integrand is nondecreasing in $E_M\ge |p_u|$, so it suffices to bound the massless cost $q=p(1+x^2)$, where $x=|\cos\theta|$. Define the full-ball density $n_\Lambda=\Lambda^3/(3\pi^2)$. At fixed $n$, the least cost fills the sublevel set $q<\Lambda t$ inside the cutoff ball (moving occupation from a higher-cost to a lower-cost state always lowers the cost).

Let $N=n/n_\Lambda$ and $J=J_0/(\Lambda n_\Lambda)$ for that optimizing occupation. Integrate rays with radial extent $\min(1,t/(1+x^2))$ in units of $\Lambda$. Then $J'=tN'$ and $N(t)=\int_0^1\min(1,[t/(1+x^2)]^3)\,dx$. The sign of the derivative of $J/N^2$ is the opposite of the sign of $F=2J-tN$. For $0<t\le1$, homogeneity gives $J=3tN/4$, so $F>0$. For $1<t<2$ let $a=\sqrt{t-1}$ and $I=\int_a^1(1+x^2)^{-3}\,dx$. Then
$$
N''=6tI-\frac{3}{2ta}
\ \le\ \frac{6(1-a)-3t/(2a)}{t^2}<0.
$$
The last step uses $4a(1-a)\le1<t$. Thus $F''=tN''<0$. Since $F(1)>0$ and $F(2)=0$ (the full ball has $J=N=1$), $F>0$ before full occupancy. The ratio decreases to exactly one, yielding the sharp bound
$$
J_M\ge\frac{\Lambda n^2}{n_\Lambda},\qquad T_{kk}<0\quad\Rightarrow\quad g\Lambda^2>3\pi^2.
$$

The proof is for each direction separately. With zero flux it bounds both signs of $k$. Independently occupied species in this spin-saturated sector add separate terms; no coherent exchange enhancement between different species was assumed. The cutoff is on occupied momenta, not a proposed UV completion.

## Formal counterexample and decision

For a massless filled Fermi ball set $X=gn/p_F$. Then $\rho=np_F(3/4-X/2)$, $\rho+P=np_F(1-X)$ and $\mu=p_F(1-X)$. At $X=11/10$, the formal model has positive $\rho$ and negative $\rho+P$. But all occupied frequencies $p-gn$ are negative, and isotropic barotropic $c_s^2=(1/3-X)/(1-X)=23/3$. On approach from ordinary dilute matter the sound-speed squared is already negative for $1/3<X<1$. This is the CP001 gradient/enthalpy obstruction in a separate exchange model, not a proof about general collisionless characteristics.

Run `python check_cp005.py` (Python 3 and NumPy) to check 1,001 optimized sublevel sets with two quadratures and 256 nonspherical occupations. The minimum normalized ratio is 1 at the full ball; the quadrature comparison agrees within $1.2\times10^{-13}$. Exact rational arithmetic checks the formal negative-stress case. No collapse simulation was warranted.

**Decision:** both signs fail the tested normal-state route in weak coupling. Leave the sign-sensitive curved vacuum and paired sectors open. Next inspect a propagating condensate model for whether its kinetic and gravitational coupling can actually supply a sustained radial null budget, rather than assume that homogeneous turnaround implies stellar formation.

