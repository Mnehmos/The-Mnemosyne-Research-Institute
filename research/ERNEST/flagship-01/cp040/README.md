# CP040: Matching spatial spin and electric response on the lattice

**Ernest Flagship 01 | 2026-12-11 | Issue #14 | Continuation of CP039**

**Finding.** The gauge-respecting Wilson pair reproduces the finite-wavelength static spin response of CP036 in the tested equal-population regime. The temporal and spatial Higgs coefficients require separate vacuum matching at finite lattice spacing. Both matched Higgs coefficients and the physical bare electric coefficient remain positive at the tested cutoffs. These are static benchmarks, not an exclusion of continuum instabilities or evidence of collapse reversal.

## 1. A phase perturbation and an independent check

Use the CP039 two-charge Wilson Hamiltonian with equal Yukawa coupling, common conserved number, and a sinusoid in the charged Higgs phase. At zero background phase write $M_\sigma(\mathbf{k})=W(\mathbf{k})+\sigma m$ and $d_j=\sin k_j/a$, where $\sigma=\pm1$ labels the $\tau_x$ sectors and $a$ is the spatial spacing. Define $E=\sqrt{d^2+M_\sigma^2}$. At momentum $\mathbf{k}'=\mathbf{k}+aq\,\hat z$, primes denote the opposite sector. The linear vertex is $-m\beta\tau_y$ and the quadratic mass derivative is $-m\beta\tau_x$. For energy signs $s,t=\pm1$, the spin-traced squared linear vertex divided by $m^2$ is
$$1+st\frac{-\mathbf d\cdot\mathbf d'+M_\sigma M'_{-\sigma}}{EE'}.$$
Weight this by the static divided difference $[f(sE)-f(tE')]/(sE-tE')$, sum over signs and sectors, and add the expectation of the quadratic mass derivative. Uniform phase just rotates the Hamiltonian, so the two terms cancel at $q=0$ without a fitted correction. For a nonzero wave number the physical link field is half the discrete phase difference per unit length; the stiffness for that field is $K_f(q)=4\Gamma_\theta(q)/\hat q^2$, with $\hat q=2\sin(aq/2)/a$.

A direct 136-state periodic-ring calculation gives the same spectrum in the Higgs-phase and longitudinal-link representations. At amplitude $0.005$, its energy curvature is $0.034158728$ versus $0.034158836$ from the transition sum, with second-order step convergence. The sinusoid has mean square amplitude $1/2$; the two energy curvatures use that same normalization.

## 2. Match the gauge charge, not just total number

The identity vertex probes the conserved total number and preserves $\sigma$. This is useful as a control for the auxiliary vector-current loop, but it is **not** the physical gauge charge. The latter is $\tau_z$, which flips $\sigma$ in this basis. Its vacuum response to a temporal gauge source is
$$P_g(q)=\sum_\sigma\int\frac{2(1-a_g)}{E+E'}\frac{d^3k}{(2\pi a)^3},
\qquad a_g=\frac{\mathbf d\cdot\mathbf d'+M_\sigma M'_{-\sigma}}{EE'}.$$
Here $P_g$ enters the Euclidean electric inverse response with a plus sign. The static mixed charge–phase term vanishes for this benchmark: sign/sector exchange and $\mathbf k\mapsto-\mathbf k-aq\hat z$ reverse the imaginary flavor overlap, leaving energies, spin traces and occupation weights unchanged.

Match at empty $m_*=1.2$, $\phi_*=2$, with reference scalar coefficients $Z_{s,*}=Z_{t,*}=1$ and electric $1/g_*^2=4$. The spatial term is matched to CP039's uniform link derivative. The temporal Higgs term is matched to $P_g(0)$. The physical Maxwell term is matched to the $q^2$ derivative of $P_g$ after reserving the known axial derivative $-1/(6\pi^2)$ of the two equal-mass continuum species. Explicitly, $g_b^{-2}=4-1/(6\pi^2)-\partial_{\hat q^2}P_{g,*}(0)$. This avoids treating the total-number response as the gauge coefficient. A spatial regulator does not enforce the same finite correction to time and space. At $a=0.05$, the matched bare values are $4Z_{s,b}=3.74890$, $4Z_{t,b}=3.79050$ and $1/g_b^2=3.87463$.

## 3. Convergence and falsification

For $m=0.65$, $q=0.7,1.6,2.5$, four decreasing spacings to $a=0.05$ yield matched vacuum spin corrections within $0.00042$ absolute of CP036 at the finest spacing. The auxiliary vector check is within $0.00063$. The **physical** temporal gauge correction, compared with the CP037 vacuum axial-plus-vector sum, is within $0.00177$ absolute. The comparison shows convergence over the tested spacings, not an error bound in the interacting continuum.

At common $\mu=\sqrt{m^2+0.8^2}$, a localized momentum integration lowers the Fermi smearing as its resolution increases. The final $a=0.0375$, $T=0.01$ medium tests at the three wave numbers, including $q=2p_F$, differ from the zero-temperature continuum targets by less than $0.00015$ absolute. An initial octant quadrature failed because the tadpole at $\mathbf k$ alone is not reflection-even about the midpoint of the two Fermi centers. Averaging its contributions at $\mathbf k$ and $\mathbf k'$ leaves the full integral unchanged and restores that symmetry. The failed output and corrected data are preserved.

Run `OPENBLAS_NUM_THREADS=1 python verify.py`. See `checks.csv`, `verification.txt` and `failed-unsymmetrized.txt`. [Kogut and Susskind (1975)](https://doi.org/10.1103/PhysRevD.11.395) provide the canonical spatial-link setting; [Buballa and Carignano (2019)](https://arxiv.org/abs/1809.10066) provide comparison for the continuum static pseudoscalar bubble.

**Next.** Test finite axial amplitudes at conserved total density. These results address the local quadratic Hessian; a separate lower-energy spin phase could exist even if that Hessian is positive. Unequal independently prescribed populations, real-time continuum convergence, and complete radial null stress have not been established.
