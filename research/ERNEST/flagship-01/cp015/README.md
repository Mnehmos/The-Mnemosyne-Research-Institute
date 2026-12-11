---
title: "Ernest Flagship 01 · Checkpoint 015"
subtitle: "Created fermions focus light after coherence fades"
date: "2026-12-11"
---

**Result.** A cyclic mass pulse can leave a free fermion field with briefly negative null stress even though it deposits positive energy. The negative part comes from coherence between pair and vacuum amplitudes, not from the particles left behind. After that coherence dephases, the remaining particles contribute positive null stress. This removes persistent defocusing *from the produced population* in this flat, homogeneous vacuum benchmark.

## Real-time work and the threshold

Start one massive Dirac field in the flat vacuum. Let a real, spatially uniform external source $j(t)$ change its mass from $m$ to $m+j(t)$ and back. This is a comparator, not an implementation of the regulator of [Tukhashvili and Steinhardt](https://arxiv.org/abs/2307.16098). For related free-field mass transitions, see [Das, Galante and Myers](https://arxiv.org/abs/1602.08547).

The exact energy exchange with the source is $\dot\rho=\dot j\langle\bar\psi\psi\rangle$ with consistent vacuum subtraction. With $\tilde j(\omega)=\int e^{i\omega t}j(t)\,dt$, the absorptive part of the retarded mass Hessian is $-\pi\sigma(\omega^2)$ for $\omega>0$, where
$$
\sigma(s)=\frac{s}{8\pi^2}\left(1-\frac{4m^2}{s}\right)^{3/2}\mathbf{1}_{s>4m^2}.
$$
Real local subtractions do not contribute to the net work of a smooth cyclic pulse. At quadratic order,
$$
\rho^{(2)}=\int_{2m}^\infty\omega\,\sigma(\omega^2)|\tilde j(\omega)|^2\,d\omega\ \ge0.
$$
No quadratic absorption occurs for a source whose Fourier support is strictly below $2m$; this does not exclude nonlinear production. For $j=\epsilon e^{-t^2/(2\tau^2)}$ and $A=2m\tau$ the energy is $\epsilon^2/(8\pi\tau^2)$ times
$$
e^{-A^2}\int_0^\infty \frac{x^{3/2} e^{-x}}{\sqrt{x+A^2}}\,dx .
$$
The factor drops from $0.91363$ at $A=0.25$ to $0.28034$, $0.0097381$ and $0.000048689$ at $A=1,2,3$. The threshold is set by the fermion mass, not by the UV cutoff.

## Exact out-state and a negative transient

For each momentum $p$, a helicity sector has the two-level vacuum Hamiltonian $p\sigma_1+m\sigma_3$. In its energy basis, with $E=\sqrt{p^2+m^2}$, the time-dependent part is $j(t)[(m/E)\sigma_3+(p/E)\sigma_1]$, up to the phase convention. Start the negative-energy level occupied. Let $b_p,a_p$ be the final upper/lower interaction-picture amplitudes, with $|b_p|^2+|a_p|^2=1$ and $n_p=|b_p|^2$. With $\int_p=\int d^3p/(2\pi)^3$ and both spin states included, after the drive
$$
\begin{aligned}
\rho &=4\int_p E n_p,\\
P(t)&=\frac43\int_p \frac{p^2}{E}n_p
-\frac{4m}{3}\operatorname{Re}\int_p \frac{p}{E}
                   b_p^*a_p e^{2iEt}.
\end{aligned}
$$
The first result follows from the fixed final Hamiltonian. The pressure coherence follows by rotating the spatial stress operator $p\sigma_1/3$ into the energy basis. If the coherence weight is integrable after changing variables to $E$ (as for the smooth benchmark), its Fourier integral tends to zero in the continuum. For the dephased state and unit-time null vector, $\rho\le T_{kk}=\rho+P\le4\rho/3$. This bound is independent of pulse strength and tight in the cold and ultrarelativistic limits of the population. It is not a bound on instantaneous stress during or shortly after the pulse.

For $A=1$ and $\epsilon/m=10^{-3}$ the full evolution gives an after-pulse sample $T_{kk}/m^4=-2.351\times10^{-7}$ at $t/\tau=13.4$, versus $+5.380\times10^{-8}$ after dephasing. The interference term is first order in a weak pulse; the produced population is second order. Positive energy alone therefore does not justify deleting transient negative pressure.

## Reproducibility and scientific decision

The executable uses four widths, four positive amplitudes, and a sign-paired weak-amplitude control. Averaging the $+\epsilon$ and $-\epsilon$ results at $|\epsilon|/m=10^{-4}$ cancels the leading odd corrections and agrees with the independently integrated spectral result within $8.84\times10^{-6}$ relative. A tighter momentum/time-domain and solver check changes the sampled transient curve by less than $0.063\%$ of its deposited energy density. The time-series minimum is a sampled value, not a global extremum.

Run `OPENBLAS_NUM_THREADS=1 python check_cp015.py` with SciPy and NumPy; it writes both grids. **Next:** test whether coherent negative stress can provide a net weighted null impulse over a finite interval without treating the external drive as a free energy source. The actual collapse question also needs curved-space backreaction and a dynamical, conserved mass source; this flat-vacuum calculation supplies neither. [Assignment: Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).
