---
title: "CP208 | Above-barrier packets with growing bandwidth"
author: "Levario Ramirez"
---

## Plain-language result

The previous checkpoint controlled incoming massless Dirac waves confined to a fixed energy window near the unstable photon orbit of a Schwarzschild black hole. A stronger test is whether widening that window allows interference to evade the bound. For an energy band above the barrier whose width may grow with angular index, it does not: a precise width range still gives a negative radial null stress per unit Killing energy of at most order \(k^{-1/2}\). This is a bound on the size of a negative reading, not a positivity result. Independently, a flux-preserving change of basis supplies the higher derivative estimates that a future all-band argument needs. We did not simulate a collapsing star. Below-barrier modes and interference between distant energy bands remain untested.

## Setting and bound

Fix \(M>0\), \(x=r+2M\log(r/2M-1)\), \(f=1-2M/r\), \(w=\sqrt f/r\), peak \(x_0=x(3M)\), and \(\Omega=1/(\sqrt{27}M)\). In a rotated basis the separated massless radial Hamiltonian is \(H_k=-i\sigma_3\partial_x+kw\sigma_1\); see [Cho v1 Eq. (14), p. 4](https://arxiv.org/pdf/gr-qc/0303078v1#page=4). Use both exact unit incoming flux channels, positive energies, and the CP207 affine null stress and Killing energy normalization. Fix a nonnegative \(C_c^1\) gate on either radial ray, entirely within a fixed compact \(r>2M\). Geometrized units with fixed \(M\); constants absorb dimensional factors. Let \(I=[k\Omega+A,k\Omega+A+W]\) with \(A\) sufficiently large (in units \(M^{-1}\)), \(A\le C_0k\), and \(0<W\le A\). For every smooth packet of incoming amplitudes supported in \(I\),
\[
 P_\pm/H \ge -C\left\{\frac{W}{\sqrt{kA}}+\frac{W^3}{kA}
            +\frac{W(1+\log_+(k/A))}{k}\right\}.
\]
The same arbitrary pair of incoming amplitudes may be used on both rays. In particular \(W\le c\sqrt A\) gives \(P_\pm/H\ge-C'k^{-1/2}\) uniformly in the detuning, including \(W\) of order \(\sqrt k\) at a fixed supercritical ratio \(E/k\). Extension is as a finite-band quadratic form by the same estimates. This does not bound a coherent union of many such slabs.

## Exact channel control

Put \(d=A/k,\;s=d+(x-x_0)^2\) on the compact ray gate. Comparability constants may depend on its support and \(C_0\). For \(E\in I\), \(p=(E^2-k^2w^2)^{1/2}\asymp k\sqrt s\) there; \(p'/p=O(s^{-1/2})\), with primes denoting \(x\) derivatives. These follow from the nondegenerate maximum of \(w^2\) and positivity away from the maximum. With \(B=e^{\theta\sigma_1}\), \(2\theta=\operatorname{artanh}(kw/E)\), write \(\psi=B e^{i\phi\sigma_3}z\), \(\phi'=p\). Direct substitution into the radial equation gives \(z'=Gz\) with off-diagonals \(-\theta'e^{\mp2i\phi}\). Flux \(\psi^\dagger\sigma_3\psi\) is exact. In a fixed neighborhood of \(x_0\), \(\theta'=O(|x-x_0|/s)\) and \(\theta''=O(s^{-1})\). Form the off-diagonal primitive \(S\) by dividing the corresponding entry of \(G\) by \(\mp2ip\). Then \(\|S\|_\infty=O((kd)^{-1})\); for \(R=S'-G\), the integral of \(\|R\|+\|GS\|\) across the near region is \(O(k^{-1}\int s^{-3/2}dx)=O(A^{-1})\). Away from that neighborhood the contribution is \(O(k^{-1})\), including the asymptotes: \(w\) and its differentiated tails decay exponentially toward the horizon, while \(w=O(r^{-1})\) and \(x\)-derivatives add inverse powers at infinity. Thus the transformation \(z=(1+S)v\) and Gronwall propagate bounded \(z\) from either unit Jost boundary; flux gives \(|T|\le1\) for converting the opposing Jost state to a physical incoming state. This uses no derivative of an unnormalized modal wave. On the gate \(|z'|\lesssim s^{-1/2}\).

## Coherent stress comparison

On a radial ray \(x=x_*+\nu t\), \(\nu=\pm1\), the affine factor is \(K=f^{-1}(\partial_t+\nu\partial_x)\), and the CP207 spinor projector selects a fixed component. The connection term cancels by the radial boost anticommutator, the real radial amplitude derivative cancels in \(\Re(\bar F i\dot F)\), and the affine stress is integrated with positive weight \(g/(fr^2)\). Normalize input by \(\sqrt E\) via incoming Plancherel. For each selected component and either incoming channel the amplitudes \(b_\pm\) left after factoring out \(e^{-iEt\pm i\phi(x,E)}\) satisfy
\[
 |b_\pm|\lesssim k^{-1/2}s^{-1/4},\qquad
 |\dot b_\pm|\lesssim k^{-1/2}s^{-3/4}.
\]
The identity \(e^{2|\theta|}=(E+kw)/p\) and \(z\) bounds yield these estimates. The phase frequencies are \(\lambda_\pm=E\mp\nu p\); each is comparable to \(k\) on this fixed gate because \(E-p=k^2w^2/(E+p)\) and \(w\) has a strictly positive minimum there.

Compare the full coherent stress with the nonnegative form obtained by multiplying each term in the field by \(\sqrt{\lambda_\pm}\) and then squaring the sum before integration. The arithmetic-minus-geometric frequency defect is \(D=(\sqrt{\lambda_i}-\sqrt{\lambda_j})^2/2\). Derivatives of amplitudes are separate; their absolute integral is \(\lesssim k^{-1}\int s^{-1}dx\lesssim 1/\sqrt{kA}\). For equal branches \(|\lambda_i-\lambda_j|\lesssim |E-E'|/\sqrt{s}\) by \(\partial_E p=E/p\); hence \(|Db_i\bar b_j|\lesssim W^2/(k^2s^{3/2})\) and its integral is \(O(W^2/(kA))\).

For opposite branches, \(W\le A\) and \(p\asymp k\sqrt{s}\) give \(|E-E'|\le W\lesssim p+p'\) (here \(p'\) labels the second energy, not a derivative). To ensure a gap, use the exact inequality \(p(E)+p(E')-|E-E'|\ge 2p(\min(E,E'))\), since \(dp/dE\ge1\). Thus the phase derivative has magnitude \(\gtrsim k\sqrt s\) and its time derivative is \(O(k)\). In this case \(D=O(ks)\), \(\dot D=O(k\sqrt s)\) by differentiating the square and using \(|\dot p|\lesssim k\). So \(Db_i\bar b_j=O(\sqrt s)\) and its derivative is \(O(1)\). Integrate by parts once in \(t\), with no boundary term from the gate. The resulting integral is \(O(k^{-1}\int (1+s^{-1/2})dx)=O((1+\log_+(k/A))/k)\). Schur on the full slab costs \(O(W)\) for all three terms. No assumption about incoherence or separately positive waves enters this comparison.

## Higher-order basis: exact recursion, not an all-band theorem

The first \(B\) basis gives \(\chi'=(ip\sigma_3+b\sigma_1)\chi\), \(b=-\theta'\). For \(L=iP\sigma_3+b\sigma_j\) and the other transverse Pauli matrix \(\sigma_l\), let \(\epsilon=+1\) for \((j,l)=(1,2)\) and \(-1\) for \((2,1)\). Conjugation by \(U=e^{\eta\sigma_l}\) preserves \(\sigma_3\). If \(2\eta=\operatorname{artanh}(-\epsilon b/P)\), then the exact transformed evolution has \(P_{\rm new}=\sqrt{P^2-b^2}\) and \(b_{\rm new}=-\eta'\) on \(\sigma_l\). The rotation is nonunitary in the Euclidean norm but exactly preserves physical radial flux. Repeating is legitimate for any specified finite number \(N\) provided \(A\) exceeds an \(N\)-dependent constant.

Near the peak use \(\delta=(ks)^{-1}\). On the compact gate, for each fixed derivative order \(n\), \(s^{1/2}\) is a derivative length scale: \(|\partial_x^n s^\beta|\le C_{\beta,n}s^{\beta-n/2}\). The Taylor formula for \(w^2\) yields \(|\partial_x^n p|\lesssim p\,s^{-n/2}\) and \(|\partial_x^n b|\lesssim s^{-(1+n)/2}\). Apply product/chain rules in the recursion, using \(|b_j/P_j|\lesssim\delta^{j+1}\ll1\). Inductively
\[
 |\partial_x^n b_j|\lesssim s^{-(1+n)/2}\delta^j,\quad
 |\partial_x^n(P_j-p)|\lesssim k\sqrt s\,s^{-n/2}\delta^2\quad (j\ge1).
\]
An \(N\)-step basis followed by the diagonal phase has residual derivative of its dephased coefficient of size \(s^{-1/2}\delta^N\) times the norm. Its higher derivatives still differentiate phases of rate \(P_N\). For each fixed \(r\ge1\), the residual oscillatory generator has \(r-1\) derivatives \(O(s^{-r/2}\delta^{N-r+1})\), because \(k\sqrt s=\delta^{-1}s^{-1/2}\). Leibniz and the coefficient equation give the same bound for the \(r\)th derivative of a bounded coefficient for \(r\le N+1\). This specifically repairs the derivative assumption that blocked repeated integrations by parts in the instantaneous basis. It does not resolve off-slab summation. Above-barrier semiclassical reflection is established background; [Berry (1982)](https://michaelberryphysics.wordpress.com/wp-content/uploads/2013/07/berry110.pdf) concerns scalar reflection, not this Dirac null-stress form.

## Checks and next falsifier

The script checks the two conjugation signs and flux identities exactly using Pauli matrices. At 24 Schwarzschild samples it evaluates the first two residual scales in 45 and 75 digit arithmetic. Maximum differences of archived scalars are \(7.7\times10^{-93}\); first two boost ratios are below 0.0044 and 0.00015 for these inputs. These are basis checks, not an integrated stress simulation or evidence of constant sharpness. Remaining: control all cross-slab terms with derivative bounds and a frequency-separation or operator estimate. If cross-slab coherence defeats that estimate, construct the violating packet rather than extrapolating the single-slab statement. Separately tackle separated turning points, very low energies, horizonless resonances, and physical self-consistency.
