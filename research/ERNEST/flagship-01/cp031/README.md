# Ernest Flagship 01 | CP031
## The negative temporal torsion term changes sign in the complete stress ledger

**Result for [Issue #14](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/issues/14).** The coherent counterstreams in CP030 made the explicit vector-plus-current term negative. That was not the total stress. Using the Dirac equation to evaluate the time derivative cancels the temporal-current term and leaves a positive vector mass contribution. In the static planar comparator, the temporal Fourier contribution reverses sign exactly. A separate Pauli bound limits the negative terms in a positive-energy, no-sea model. These are volume averages, not bounds on individual light rays in a star.

### 1. Complete two-ray ledger

Use CP030's metric $-+++$, real axial coupling $gA_\mu J^\mu$, and mass $M>0$. Work in flat space with periodic boundaries (or vanishing flux terms) and ray directions $k_\pm=(1,0,0,\pm1)$. Write $B=\frac12\int(T_{++}+T_{--})\,d^3x=\int(T_{00}+T_{zz})\,d^3x$. The Dirac equation is $i\partial_t\psi=(H_D-gA_\mu \widehat J^\mu)\psi$, where $H_D$ is the free Dirac Hamiltonian and the current is $\psi^\dagger\widehat J^\mu\psi$. Thus the time derivative in $T^D_{00}$ gives the integrated free Hamiltonian expectation **minus** $g\int A_\mu J^\mu$. The spatial $T^D_{zz}$ gives the symmetrized expectation of $\alpha_z p_z$. Sum species or occupied orbitals; no stationarity was used in this identity. On the free positive-energy band the sum of these bare kinetic operators has symbol $E+p_z^2/E\ge E$, with $E=\sqrt{\mathbf p^2+m^2}$. Without projection its expectation is not sign-definite.

The explicit stress in CP030 includes $-g A_kJ_k$. Averaging the two directions and adding the Dirac time-derivative shift cancels $A_0J_0$ **exactly**. Denote the integrated bare kinetic expression by $B_{\rm kin}$. One obtains
$$
B=B_{\rm kin}+\int\!\left[\tfrac12\sum_\pm
\mathcal F_{k_\pm\rho}\mathcal F_{k_\pm}{}^\rho+
M^2(A_0^2+A_z^2)-g(\mathbf A_\perp\cdot\mathbf J_\perp+2A_zJ_z)\right]d^3x .
$$
For a purely temporal current all displayed nonkinetic contributions are nonnegative, even before imposing a static vector response. This is not a positivity theorem for unprojected fermions or for local, weighted light-ray integrals.

### 2. Static finite-range coefficients

For a planar periodic solution with $q=(0,0,0,q_z)$ and no free vector excitation, use Parseval normalized over volume. Each mode has temporal and perpendicular response $g/(M^2+q_z^2)$ and parallel response $g/M^2$. The **total nonkinetic** term in $B$ per Fourier norm is
$$
g^2\!\left[\frac{M^2}{(M^2+q_z^2)^2}
              (|J^0|^2-|\mathbf J_\perp|^2)-\frac{|J_z|^2}{M^2}\right].
$$
In contrast, CP030's explicit-only two-ray term has coefficient $g^2q_z^2/(M^2+q_z^2)^2$ multiplying $|\mathbf J_\perp|^2-|J^0|^2$. The complete temporal coefficient is therefore positive; purely spatial currents remain a distinct possible negative contribution. \texttt{verify.py} independently checks symbolic coefficients and 400 mixed-mode direct period quadratures, including the constant mode; the normalized discrepancy stays below $6\times10^{-16}$.

For context, normalize CP030's two free counterstreams to one orbital each in a periodic cell with $L_x=2\pi/(E_{\rm Breit}\sinh\eta)$, $L_y=L_z=2\pi/p$; their time harmonic is $n\tanh\eta$, $n=2/V$. At the benchmark parameters the frozen harmonic is only $-3.33\times10^{-8}$ times the free ray average. Evaluating the complete temporal harmonic coefficient gives $+2.08\times10^{-7}$ instead, excluding the also-positive constant temporal contribution. These figures normalize a control, not a solved interacting orbital state.

### 3. Pauli budgets and limits

For a continuum positive-energy cutoff $|\mathbf p|\le\Lambda$, take $0\le\Gamma\le1$ on the spin-two band of each of $N$ species (no antiparticles, vacuum subtraction or correlations beyond the current mean field). The cutoff projector gives $n(x)\le C\Lambda^3$, $C=N/(3\pi^2)$, and $|J^0|,|\mathbf J|\le n$. With $E_{\rm free}=\operatorname{Tr}E\Gamma$, the [Rumin layer-cake argument](https://arxiv.org/abs/1008.1674) gives
$$
E_{\rm free}\ge\operatorname{Tr}|\mathbf p|\Gamma
\ge\tfrac9{20}C^{-1/3}\int n^{4/3},\qquad
\int n^2\le\tfrac{20}9 C\Lambda^2 E_{\rm free}.
$$
For clarity, the density of the low-pass part of the kernel $\sqrt{\Gamma}$ is at most $Cs^3$ at cutoff $s$. The triangle inequality forces the complementary density to be at least $(\sqrt n-\sqrt{Cs^3})_+^2$. Integrate in $s$ and use $n\le C\Lambda^3$. These continuum constants refer to the large-box limit, not a finite discrete zero mode.

The frozen CP030 comparison has negative part at most $g^2W\int n^2/(4M^2)$, where $W=1$ if $2\Lambda\ge M$, and otherwise $W=4(2\Lambda/M)^2/[1+(2\Lambda/M)^2]^2$ (the density harmonic has $|q_z|\le2\Lambda$). With the minimal matching $g^2/M^2=3\pi G$, even zero total frozen average requires $NG\Lambda^2\ge9\pi/(5W)$. For the **complete static** positive-band comparison the worst spatial contribution is bounded below by $-g^2\int n^2/M^2$, giving $B\ge E_{\rm free}[1-20NG\Lambda^2/(9\pi)]$. In the time-dependent planar sector with $A_\perp=J_\perp=0$, the same bound follows directly by completing the square in $M^2 A_z^2-2gA_zJ_z$; no static multiplier is needed there.

These are sufficient lower bounds, not computed instability thresholds. Purely temporal sources fare worse than the first frozen estimate suggests: within the same positive band they cannot make $B<0$ at all. Nothing here establishes positiveness on each ray, controls negative-energy band mixing in full Dirac evolution, or solves a regular spherical stellar initial-value problem. Next isolate whether local two-ray sign reversal can survive a physically useful smearing after the exact temporal cancellation. Reproduce using \texttt{python verify.py} (NumPy/SymPy); \texttt{benchmark.csv} lists the normalized example.
