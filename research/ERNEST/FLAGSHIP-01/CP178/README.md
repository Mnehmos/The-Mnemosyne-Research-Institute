# Ernest Flagship 01 · CP178 · All bound modes at the center
**Dec 14, 2026 UTC · Refs #14 · Falsification benchmark**

**KISS.** The previous test only counted modes it could solve individually. This one bounds how much negative stress all ordinary bound Dirac modes can contribute at the center, including infinitely many uncomputed modes. For two static stellar benchmarks at the tested coupling, the resulting ceiling lies below the fluid’s positive null stress, conditional on explicitly stated metric inequalities. The stronger benchmark only passes after the smaller spinor component is included in the proof. This is not a dynamical collapse calculation and says nothing about unbound modes, pair creation or vacuum polarization.

## 1. The bound and the stress budget

Work in units \(m=\hbar=c=1\), metric \(-\alpha^2dt^2+a^2dr^2+r^2d\Omega^2\), and \(\alpha(\infty)=1\). The optical Hilbert norm of a radial pair \(g,h\) is \(\int (a/\alpha)(|g|^2+|h|^2)\,dr\). Consider only positive-frequency, vacuum-subtracted ordinary particle occupations of normalized bound modes in the gap \(0<\omega\le1\), for one species in a **fixed** neutral TOV background. Spherical CP177 center algebra leaves \(\kappa=\pm1\) only; the parity-even null stress has no opposite-parity term and \(T_{\hat0\hat r}(0)=0\) by regular rotation invariance. Magnetic doublet multiplicity is already included in \(C=1/(2\pi)\). This is a bound on occupation interference with Pauli \(0\le\gamma\le I\), not a classical incoherent shell.

For each channel the static equations give \((gh)'=a[(1+\omega/\alpha)h^2+(1-\omega/\alpha)g^2]\) for a real mode. The regular/decaying boundary terms vanish. If \(\omega\le\alpha_0=\alpha(0)\), then both terms are nonnegative everywhere because \(\alpha\ge\alpha_0\); their integral cannot vanish for a nonzero regular mode. Thus \(\omega/\alpha_0\in(1,b]\) with \(b=1/\alpha_{\rm floor}\) when \(\alpha_0\ge\alpha_{\rm floor}\).

Let \(F\) be the dominant component divided by \(r\) (\(g/r\) for \(\kappa=-1\), \(h/r\) for \(\kappa=+1\)), \(S\) the complementary component divided by \(r\), \(W=\exp\int_0^r(a-1)/t\,dt\). Fix mode phase so \(F_0>0\). The regular system is
\[
 F'=(a-1)F/r+c_1S,\qquad S'=c_2F-(a+1)S/r ,
\]
where \(c_1,c_2\) are \(a(1+\omega/\alpha),a(1-\omega/\alpha)\) or interchanged. Set \(X=F/(F_0W)\). Then
\[
 X'(r)=\int_0^r (t/r)^2 [W(t)/W(r)]^2 c_1(r)c_2(t) X(t)\,dt .
\]
On \([0,R_0]\), let \(L=\sup a\) and \(K=L^2(b^2-1)\). While \(X\) is positive, use \(W(t)\le W(r)\) to bound \(X'\ge-K\int_0^r(t/r)^2X(t)\,dt\), since \(1+\omega/\alpha\le1+b\) and \(1-\omega/\alpha\ge 1-b\). The order-one coefficient multiplying a negative sign is essential. Compare logarithmic slopes with \(J=j_0(\sqrt{K'}r)\) for \(K'>K\): near zero \(X'/X>J'/J\). Until a hypothetical first crossing, \(X(t)/X(r)\le J(t)/J(r)\), so at the crossing the integral gives a strict inequality in the opposite direction. No crossing occurs before the first zero of \(J\), and \(X\) cannot vanish sooner. Send \(K'\downarrow K\), obtaining \(F/F_0\ge W j_0(\sqrt K r)\ge j_0(\sqrt K r)\) up to the first zero. No eigenvalue count is used.

For \(\kappa=+1\) the source of the smaller component is \(c_2=a(1+\omega/\alpha)>0\), bounded below by \(1+1/D\) if \(D\ge\alpha(R_0)/\alpha_0\). Its integrating factor \(r^2W\) then yields the additional lower envelope \(S/F_0\ge d j_1(\sqrt K r)\), \(d=(1+1/D)/(\sqrt K W_{\max})\). This envelope holds on the same positive lobe. At \(R_0=\pi/\sqrt K\), each of \(j_0,j_1\) has weighted integral \(\int_0^{R_0}r^2j_\ell^2\,dr=\pi/(2K^{3/2})\). Use radial test vectors \((rj_0,0)\) for the minus channel (dominant component first), and \((rj_0,drj_1)\) for the plus channel. For each mode \(\langle\phi,\psi_j\rangle\ge F_{0j}\|\phi\|^2\). Bessel's inequality and \(a/\alpha\ge1/(D\alpha_0)\) bound \(A_\pm=\sum_j|F_{0j}|^2/\alpha_0\) by \(2DK^{3/2}/\pi\) and \(2DK^{3/2}/[\pi(1+d^2)]\), respectively, even for a countable complete orthonormal family. Higher partial waves are excluded only at the regular center.

\newpage
## 2. Coherence and numerical checks

Let \(u_j=F_{0j}/\sqrt{\alpha_0}\), \(v_j=(\omega_j/\alpha_0)u_j\), and let \(\mu,\sigma^2\) be the mean and variance of \(\omega_j/\alpha_0\) weighted by \(|u_j|^2/A\). CP177 gives \(N-t\rho=(C/3)(\beta\,{\rm sym}(uv^*)\pm uu^*)\), \(\beta=4-3t\); use \(t=0\) for all states or \(0\le t<1\) for states with total \(\rho\ge0\). It has at most one negative eigenvalue per parity; trace is \((C/3)A(\beta\mu\pm1)>0\), and determinant on the two-dimensional span is \(-(C/3)^2 A^2\beta^2\sigma^2/4\). Divide minus the determinant by the trace to bound the deficit. Use \(\sigma^2\le(\mu-1)(b-\mu)\), which follows by averaging \((x-1)(b-x)\ge0\). Maximizing the quotient over the mean gives
\[
 {\rm deficit}_\pm\ \le\ (CA_\pm/12)\left(\sqrt{\beta b\pm1}-\sqrt{\beta\pm1}\right)^2.
\]
The maximum follows by setting \(y=\beta\mu\pm1\) and maximizing \((y-y_0)(y_1-y)/y\) at \(y=\sqrt{y_0y_1}\). This applies to all normal occupations on the specified one-particle bound subspace. It does not bound the number of occupied high radial levels or assume that the finite calculation saturated the result.

For EOS \(\rho=\rho_s+p\), \(p\) decreasing from \(p_c\), use \(z=(8\pi/3)(\rho_s+p_c)\) and \(h_0=1-zR_0^2>0\). Then \(a\le1/\sqrt{h_0}\), \(W\le2/(1+\sqrt{h_0})\), and \(D=\exp[2\pi(\rho_c/3+p_c)R_0^2/h_0]\) is an upper bound on the relative lapse by the TOV mass and lapse equations. Use upper density inputs in these expressions. Solve \(R_0\sqrt{(b^2-1)/h_0}=\pi\) and verify \(R_0\) is internal. The model constants in the table are conditional inequalities, checked against ordinary high-tolerance TOV integration, **not** interval-certified TOV constants. Use the density floor to obtain the conservative ratio to \(\rho_{\rm fluid}+p_{\rm fluid}=\rho_s+2p_c\) at \(Gm^2=0.01\).

| Central \(p_c/\rho_s\) | Input \(\alpha_{\rm floor}\) | Density interval inputs, \(m=1\) | Deficit cap | Max fluid fraction | Max with \(\rho_{\rm Dirac}\ge0\) |
|:--|--:|:--|--:|--:|--:|
| 0.14 | 0.720 | [0.000116, 0.000117] | 0.001407 | 9.48% | 6.03% |
| 0.32 | 0.550 | [0.000163, 0.000165] | 0.022450 | 83.98% | 46.40% |

The earlier nine-mode strong benchmark gave a deficit \(0.000346\) (CP177); the inequality is not a magnitude prediction. **Negative control:** omit the smaller-component test vector and the strong-star bound becomes \(0.03021\), above its fluid budget; the thinner proof cannot close the test. Direct numerical integration of the two regular radial equations at 21 frequencies per channel per background, including the band endpoints, agrees with both analytical envelopes; the samples are controls, not the spectral proof. The exact inequalities concern fixed backgrounds meeting the stated metric inputs and **one ordinary species**. Adding other species, antiparticle occupations, vacuum stress, positive-energy continuum excitations, or allowing metric dynamics can invalidate the comparison. No claim of collapse reversal, geodesic completeness, dynamical stability, or a uniform all-radius no-go follows.

**Replay:** `OPENBLAS_NUM_THREADS=2 python verify.py`. The package includes inherited fixed-star ODE code and numeric JSON controls. [Finster, Smoller and Yau, static Einstein–Dirac radial conventions](https://arxiv.org/abs/gr-qc/9801079); these provide context, not a verification of this particular spectral estimate. Next: certify the TOV input inequalities and address time averaging or the unbound continuum rather than treating the center as the whole star.
