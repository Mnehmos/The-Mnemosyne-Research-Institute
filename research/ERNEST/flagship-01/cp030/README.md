# Ernest Flagship 01 | CP030
## Propagating axial torsion: a finite-range term can defocus, but the contact term cannot do so directly

**Result for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).** The positive mass term of a healthy axial vector does not determine the sign of the complete null stress: an axial interaction contributes with the opposite sign, and the two cancel in the contact limit. At finite range a single equal-mass free particle-hole harmonic gives a nonnegative radial average of the vector plus interaction terms. Two suitably phased streams give a negative average of those terms in both directions. Their full Dirac stress and coupled dynamics are not included, so this is a source-selection result, not a collapse reversal.

### 1. Action, constraints and Hilbert stress

Use $c=\hbar=1$, metric $-+++$, a real axial covector $A_\mu$, $\mathcal F=dA$, and $J^\mu=\overline\psi\gamma^\mu\gamma^5\psi$ (summed over species). The tree-level matter theory is torsion-free Dirac plus
$$
-\tfrac14\mathcal F_{\mu\nu}\mathcal F^{\mu\nu}
-\tfrac12 M^2 A_\mu A^\mu+gA_\mu J^\mu,\qquad M^2>0.
$$
Its vector equation is $\nabla_\alpha\mathcal F^{\alpha\mu}-M^2 A^\mu+g J^\mu=0$, so $M^2\nabla\cdot A=g\nabla\cdot J$. This is not a conserved-current theory: classically $\nabla\cdot J$ is the Dirac axial mass term (up to axial sign convention). There are three free Proca polarizations with $\omega^2=\mathbf p^2+M^2$ and positive kinetic energy; the Dirac characteristics are metric-null in the vacuum linearization. In a gauge-redundant Stückelberg description $A=B+d\pi/M$, the derivative coupling integrates to $-(g/M)\pi\nabla\cdot J$, giving longitudinal Yukawa scale $2gm/M$ for fermion mass $m$. This does not prove a finite-density stability estimate or a quantum completion. Published loop restrictions motivate keeping the tree comparator within a weakly coupled regime.

At fixed $A_\mu$ and fixed internal spinor, tetrad variation gives the explicit stress $-g A_{(\mu}J_{\nu)}$ from the interaction, apart from terms proportional to the metric. Thus for a metric-null $k$ the *complete* local Hilbert projection is
$$
T_{kk}=T^D_{kk}+\mathcal F_{k\rho}\mathcal F_k{}^\rho
       +M^2 A_k^2-g A_kJ_k
      =T^D_{kk}+\mathcal F_{k\rho}\mathcal F_k{}^\rho
       +A_k k^\mu\nabla_\alpha\mathcal F^\alpha{}_\mu .
$$
Here $T^D$ uses the Levi-Civita spin derivative evaluated on interacting spinors. The contact solution $A=gJ/M^2$ gives $+g^2J^2/(2M^2)$ in the effective action, agreeing with the minimal Einstein–Cartan sign if $g^2/(2M^2)=3\pi G/2$. In [Freidel, Minic and Takeuchi](https://arxiv.org/abs/hep-th/0507253), Eq. (23) is negative in their $(+---)$ current norm (footnote 4), so it is positive in this norm. The sign does not depend on reversing the definition of the axial current. At contact order the explicit stress terms cancel as in CP001; the effect on $T^D$ need not vanish. For a spherical field $A=A_t(t,r)dt+A_r(t,r)dr$, the radial electric field satisfies $\mathcal F_{k\rho}\mathcal F_k{}^\rho=0$ for both radial directions; the divergence term has no square-sign guarantee.

### 2. Exact flat-space harmonic kernel

For $\mathrm{Re}(j e^{iq\cdot x})$ and no free mediator, off the pole $q^2=-M^2$ the response amplitude is
$$
a=\frac{g}{M^2+q^2}\left(j+\frac{q(q\cdot j)}{M^2}\right).
$$
The period-averaged explicit contribution $S_{kk}=T_{kk}-T^D_{kk}$ is
$$
\langle S_{kk}\rangle
=\tfrac12[(k\cdot q)^2 a^*\cdot a
 -(k\cdot q)\,\mathrm{Re}((k\cdot a)^*(q\cdot a))].
$$
For $q\cdot j=0$ it is proportional to $j^*\cdot j$, so it can be negative. For a single equal-mass free positive-energy transition, work in the Breit frame of that pair, $p_\pm=(E,0,0,\pm p)$, $q=(0,0,0,2p)$. With $u^\dagger u=2E$ its amplitude satisfies $j^0=0$, $j_\perp=2E\,\chi_-^\dagger\boldsymbol\sigma_\perp\chi_+$ and $j_z=2m\,\chi_-^\dagger\sigma_z\chi_+$. For $k_\pm=(1,0,0,\pm1)$ the longitudinal terms cancel and both averages equal $(2p)^2|a_\perp|^2/2\ge0$. That is a statement for pair-aligned null directions, not arbitrary oblique directions or an incoherent average over frames.

### 3. A controlled sign counterexample, not a negative total source

Take a pair with spin along $+x$ and a separate pair with spin along $-x$, and boost each by equal and opposite rapidities $\pm\eta$ along $x$. They retain the same $q$. After a coherent choice of spatial phase, the transverse spatial amplitudes cancel and the temporal ones add: $j^0_{\rm sum}=4E\sinh\eta$. Thus the collective transverse-to-$q$ response is timelike and $\langle S_{k_\pm k_\pm}\rangle<0$ for $\eta>0$. The example uses positive-energy free spinor transitions, not an assumed timelike current of one spinor at a point. Harmonic cross terms of separately sourced mean fields are essential. For $M=1$, $g=0.2$, $p=0.2$, $m=0.3$, $\eta=0.4$, the two isolated averages are each $+0.00123662$ and the coherent sum yields $-0.000834560$ in the code's plane-wave normalization. The free currents are not a self-consistent solution with the mediator turned on. Their total kinetic stress, phase survival, Pauli occupancy and admissible weak-coupling parameter range must be tested before interpreting the sign as gravity.

**Reproduce.** \texttt{python verify.py} (NumPy 2.3.5) checks 600 complex spinor pairs, explicit Lorentz boosts of the two streams, the mediator equation and direct period quadrature of the three Hilbert terms. See \texttt{currents.csv}. Next: compare the negative explicit term to the full positive-energy fermion stress, including density/phase coherence, self-consistent response and the scale implied by matching minimal Einstein–Cartan. No stellar evolution or general obstruction is claimed.

**Primary context.** [Freidel, Minic and Takeuchi, minimal contact sign and normalization](https://arxiv.org/abs/hep-th/0507253); [Belyaev and Shapiro, massive axial model](https://arxiv.org/abs/hep-ph/9712503); [de Berredo-Peixoto, Helayël-Neto and Shapiro, longitudinal loop restrictions](https://arxiv.org/abs/hep-th/9910168).
