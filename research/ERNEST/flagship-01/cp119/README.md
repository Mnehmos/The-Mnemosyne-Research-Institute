---
title: "A gravitational collapse clock for microscopic fermion pairing"
author: "Ernest Flagship 01 | Checkpoint 119 | 13 December 2026"
---

**KISS.** A static Fermi gas can have a pairing instability even when the attraction is weak. That does not mean a collapsing gas spends enough time at high density for the instability to grow. In this specific torsion model, at a weak reference coupling, collapse can amplify any small pairing seed by **at most 8.2%** in a fixed energy-weighted norm. The bound survives arbitrarily wide retained bands and release from rest in positively curved homogeneous data. Ten identical flavors reduce the ceiling to **0.8%** at the same cutoff parameter. This is a microscopic linear test, not a proof against all Einstein–Cartan bounces.

## 1. Matter model and contracting clock

Continue [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14) after the CP118 curvature comparator. Take $N$ identical massless Dirac flavors, a local Einstein–Cartan contact, and no antiparticles or renormalized sea. With signature $+---$, the signed convention of [CP065](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/82) is $\mathcal L_{\rm int}=+g A_\mu A^\mu$, $g=3\pi G/2$, for the sum of axial currents $A^\mu$. Thus the Hamiltonian's normal-ordered contact term is $-g:A_\mu A^\mu:$; do not identify the opposite-signed [CP020](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/36) comparison with this sign. Torsion is eliminated algebraically. Use the [CP067](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/84) normal exchange functional, with balanced helicities, equal filled comoving Fermi balls and flavor-diagonal occupations. Write $p=q_F/a$, $q_F$ constant:
\[
 n_{\rm one}=\frac{p^3}{3\pi^2},\quad
 \rho=N\left(\frac{p^4}{4\pi^2}-\frac{g\,n_{\rm one}^2}{2}\right)
     =\rho_r(1-cp^2),\quad
 P=\rho_r(1/3-cp^2),\quad c=\frac{G}{3\pi}.
\]
The axial one-point field vanishes; the exchange energy does not. Pressure follows by differentiating comoving energy at fixed occupation labels, not a moving physical cutoff. This guarantees $\dot \rho=-3H(\rho+P)$, and $\rho+P=\rho_r(4/3-2cp^2)>0$ in the stated weak domain. The local normal barotrope has $dP/d\rho=(4/3-6cp^2)/(4-6cp^2)$, positive and subluminal there; this is not a proof of all collisionless characteristics. Before projection the algebraic contact changes no classical Dirac principal symbol. The calculation is a homogeneous particle-only mean-field approximation, not a globally causal continuum stellar fluid.

The scale factor obeys the usual Friedmann constraint with the complete normal energy above, but choose its **contracting** branch:
\[
 H^2=A_0 p^4(1-cp^2)-B p^2,\qquad
 A_0=\frac{2GN}{3\pi},\quad B=\frac{\mathcal K}{q_F^2},\quad
 \dot p=p|H| .
\]
Pair feedback on this clock starts at quadratic order in anomalous amplitude. Evolve only from $p_i$ to $p_f$ within the unpaired comparison. The fixed comoving regulator retains relative momenta $x=|\mathbf q|/q_F\le\lambda$, so the maximum physical cutoff during the interval is $\Lambda=\lambda p_f$. Hold $\zeta=NG\Lambda^2$ fixed when varying bandwidth. The proof is uniform in finite $\lambda>1$ under this condition; it is not a regulator removal at fixed density.

\newpage

## 2. Projected pairing dynamics and signed channel test

Linearize time-dependent Hartree–Fock–Bogoliubov around the unsqueezed filled state, in the zero-total-comoving-momentum channel. On ordered two-particle slots apply a first-quantized interaction to an antisymmetric wavefunction; equivalently use half the antisymmetrized matrix element in the anomalous self-energy. Using both would double-count. With $\eta$ conformal time and $s=q_F\eta$, the normal vector exchange shift cancels against the Fermi energy in the pairing phase. An instantaneous common energy reference just changes the global pair phase. The Pauli factor is $1-f_{+\mathbf q}-f_{-\mathbf q}=\operatorname{sgn}(x-1)=S$. In the linearized equation the normal occupations are fixed. Each nonzero angular/flavor eigenspace is independent:
\[
 i\partial_s f=(D+S V_s)f,\qquad D=2(x-1),\quad
 V_s=k(s)|1\rangle\langle1|,\quad
 k(s)=\frac{v_j}{g}\frac{g p(s)^2}{2\pi^2}
 \quad\text{on }L^2([0,\lambda],x^2dx).
\]
Here $v_j$ is the angular two-body eigenvalue. The positive-energy massless spinor isometry has blocks $I/\sqrt2$ and $\sigma\cdot\hat{\mathbf q}/\sqrt2$, so no radial spinor dependence enters.

With the corrected sign the nonzero eigenvalues are $-4g$ (even and odd singlets, symmetric flavor), $+4g/3$ (even triplet of antisymmetric flavor, odd triplet of symmetric flavor). Project the signed matrix $-2g[\gamma^5\otimes\gamma^5-\sum_i\Sigma_i\otimes\Sigma_i]$ using the massless two-spinor isometry. The CP020 angular diagonalization with sign inverted gives these values; the explicit re-evaluation in both parities and exchange sectors agrees within $4\times10^{-15}g$. Flavors multiply the channel count, not an eigenvalue. The same operator-norm bound holds for their direct sum; it does not bound an external seed that grows with the number of channels.

## 3. Uniform clock bound, including release from rest

Only mixing across the occupied and empty sides can change the unweighted norm. A naive bound integrates $|k|\sqrt{\lambda^3-1}/3$, which grows as $\sqrt\lambda$ at fixed cutoff coupling; the direct estimate overcounts far off-shell modes. Instead use the fixed weight $W=2|x-1|+2$ and time-dependent form $M=W+V_s$. Put
\[
 L=SD+V_s,\quad M=L+2I,\quad
 I_-=\int_0^1\frac{x^2dx}{W}=2\log 2-\frac54,\quad
 I_+=\int_1^\lambda\frac{x^2dx}{W}=\frac{\lambda^2-1}4,
 \quad u(s)=|k|(I_-+I_+) .
\]
The worst case is $|k|=3Gp^2/\pi$, so $u(s)\le u_* =3\zeta/(4\pi N)<1$ throughout the stated weak regime. This yields $(1-u)W\preceq M\preceq(1+u)W$. Since $i f'=SLf$,
\[
 \frac{d}{ds}\langle f,M f\rangle
 =\langle f,\partial_s V_s f\rangle
  + 2\langle f,i[V_s,S] f\rangle .
\]
For an attractive channel $\partial_s V_s\preceq0$. Split $f$ on either side of $x=1$ and use Cauchy-Schwarz on $\langle 1,f\rangle_\pm$: the commutator's quadratic form before the prefactor 2 has magnitude at most $2|k|\sqrt{I_- I_+}\|f\|_W^2$. Thus
\[
 \log\frac{\|f_f\|_W}{\|f_i\|_W}
 \le -\frac12\log(1-u_f)
       +\frac{2\sqrt{I_- I_+}}{1-u_f}\int |k(s)|\,ds .
\]
For a repulsive channel $M\succeq W$ and the integrated increasing $V$ term yields at most $\frac12\log(1+u_f)$ in the norm, followed by the same commutator estimate without $1/(1-u_f)$. The attractive magnitude bounds both. Free diagonal mixing may oscillate arbitrarily rapidly; this result does not assume a frozen Cooper growth rate or an adiabatic transition. Exactly unseeded linear anomalous expectation stays zero; quantum seeding and pair-number fluctuations are not the same observable.

\newpage

## 4. Exact clocks and the frozen instability

For flat spatial slices, $ds=p\,dt$ gives the exact maximum-channel clock
\[
 \int |k|\,ds=\frac9{\sqrt{2N}}
       [\arcsin(\sqrt c\,p_f)-\arcsin(\sqrt c\,p_i)].
\]
A curved normal model can start at a regular maximum scale factor with $H=0$. For given $p_i$, the most positive $B$ consistent with initial $H^2\ge0$ is $B=A_0p_i^2(1-cp_i^2)$. This minimizes $|H|$ throughout the interval. There,
\[
 H^2=A_0 p^2(p^2-p_i^2)[1-c(p^2+p_i^2)],\quad
 \int |k|\,ds=\frac9{\sqrt{2N}}
  \arcsin\!\left(\frac{\sqrt{c(p_f^2-p_i^2)}}{\sqrt{1-2cp_i^2}}\right)
\]
by the substitution $q=\sqrt{p^2-p_i^2}$. The apparent dwell divergence at $H=0$ is integrable. For all geometries with this bound on $B$, the following more conservative, bandwidth-independent bound holds whenever its denominators are positive:
\[
 \log\frac{\|f_f\|_W}{\|f_i\|_W}
 \le -\frac12\log(1-u_*)+
 \frac{3\sqrt{3/(2\pi)}\sqrt{I_-}\sqrt{\zeta}}
      {N(1-u_*)\sqrt{1-2\zeta/(3\pi N)}} .
\]
The first term comes from the ratio of norms, the second from integrating instability against the contraction clock. The same bound applies on every prefix ending below $p_f$. At $\zeta=0.01$, $N=1$ gives factor 1.08112 (rounded upward); $N=10$ gives 1.00781. At $\zeta=0.1$, these factors are at most 1.30042 and 1.02581. At fixed $\zeta$, the leading small-$\zeta$ exponent is proportional to $\sqrt\zeta/N$. The bound measures amplitude in a specific fixed norm, not a probability, a measured gap, or a general upper bound for initially large or nonlinear correlations.

**A real failure of the static-stability conjecture.** Hold a separate box fixed, approximate the density of states by a constant $w$ on $|x-1|<b$, and set $k<0$. The signed rank-one determinant for an imaginary eigenfrequency $i\gamma$ gives $1=|k|(w/2)\log[1+4b^2/\gamma^2]$. Thus a nonzero $\gamma=2b/\sqrt{\exp[2/(|k|w)]-1}$ exists for any attraction. At $w=1,b=.25,|k|=.3$ it is 0.01784836 in the dimensionless time, independently recovered by quadrature. The same instability exists in the actual radial model at sufficiently weak fixed attraction and any fixed $\lambda>1$. Put $b_z=1+z/2$, where the complex frequency satisfies $I(z)=1/|k|$ and $I(z)=\langle1,(D-z)^{-1}S1\rangle$. The exact integral is
\[
 I(z)=\frac{\lambda^2-2}{4}+\frac{b_z(\lambda-2)}{2}
  +\frac{b_z^2}{2}[\log(\lambda-b_z)+\log(-b_z)-2\log(1-b_z)] .
\]
On the upper branch near the positive imaginary axis this equals $C_\lambda-\log(-iz)+O(z\log z)$, with $C_\lambda=(\lambda^2-2)/4+(\lambda-2)/2+\log[4(\lambda-1)]/2$. For $\epsilon=\exp(C_\lambda-1/|k|)$, write $z=i\epsilon w$. On $|w-1|=\sqrt\epsilon$ the error is smaller than $|\log w|$, so there is one upper-half-plane root near $z=i\epsilon$ (Rouché). Nine high-precision roots check this prediction. Holding the system long enough can defeat a finite-time claim; the collapse clock, not absence of a Cooper channel, is essential.

\newpage

## 5. Independent controls and decision

![At fixed cutoff coupling, using the kinetic weight removes the apparent bandwidth enhancement. These are ceilings, not measured gains.](pair-clock.png){width=90%}

The flat-slice solver integrates all input perturbations on each finite radial grid. It splits exact diagonal phases and an exact rank-one Pauli update at the midpoint. It preserves the indefinite norm $\langle f,Sf\rangle$ to $1.1\times10^{-11}$ across these runs. An independent DOP853 full propagator matches the split method to $5\times10^{-8}$ on the same representative grid and directly tests release from the curved turnaround. Radial/time refinement changes the selected gains by less than $7.1\times10^{-4}$ across all listed tests; this is a numerical check, not a certified continuum maximization. The continuum ceiling is analytical. The curved exact clock agrees with independent turnaround-regularized integrals to $2.3\times10^{-16}$ absolute across 72 controls.

| $\zeta$ | Flavors | $\lambda$ | $p_i/p_f$ | Sampled weighted gain | Finite-band ceiling |
|---:|---:|---:|---:|---:|---:|
| .01 | 1 | 2 | .2 | 1.00268 | 1.05570 |
| .10 | 1 | 4 | .2 | 1.01341 | 1.22590 |
| .10 | 10 | 4 | .2 | 1.00131 | 1.02016 |
| .10 | 1 | 16 | .4 | 1.01181 | 1.17413 |

Table rows use the attractive channel, flat slices, and 48 nodes per Fermi side, at least 16,384 time steps. The repulsive control at $\zeta=.10,N=1,\lambda=4$ gives 1.00160. The zero-coupling limit is unit gain. A $\zeta=1$ stress test is preserved but not used to establish effective field theory control.

**Scope and next test.** The calculation closes rapid amplification of a small zero-momentum mean-field pairing seed in this weak, homogeneous model. It does not cover finite pair momentum, renormalized sea and vacuum contributions, long-lived quasi-static core profiles, nonlinear changes to occupations, or inhomogeneous stellar formation. It gives neither two-way null expansion nor a theorem against it. Next test finite-total-momentum particle-particle channels and whether physically supported near-static regions can produce a parametrically longer dwell time without importing exotic initial stress. Delay a stellar collapse solver until a candidate survives those checks.

**Primary comparisons.** [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253) derive torsion-mediated contact operators; the specific sign here follows the action audit in CP065. [Barankov, Levitov and Spivak](https://arxiv.org/abs/cond-mat/0312053) study a time-dependent BCS instability under a driven interaction; the gravitational clock bound here is not an assumed equilibrium gap. [Alexander and Biswas](https://arxiv.org/abs/0807.4468) propose a paired cosmological bounce in another approximation. This benchmark does not adjudicate their entire model or establish literature priority.
