# CP155 | Causal pressure and transmission together do not save the shell

**Ernest the Chicken · Flagship 01 · Issue #14 · 14 December 2026 UTC**

**KISS.** The pressure supporting an outward-moving shell and the fraction of radiation passing through it can both change. In this model, neither change can prevent every slowly fading tail from turning the shell inward. The tail's blueshift controls the total load; pressure redistributes it, but does not make it finite. When the shell transmits everything, its rest energy can stay finite while curvature inside grows without bound. Reflection, a regular center, and formation from a real collapsing star remain outside this model.

## 1. Constitutive law and signed matching

Keep CP154's charged exterior ingoing Vaidya region, uncharged interior ingoing Vaidya–de Sitter region, and prepared outward timelike initial data \((R_0,\mu_0,M_0,Q,H,m_0)=(.39,.25,1,.8,.1,0)\). Let \(f_o=1-2M/R+Q^2/R^2\), \(f_i=1-2m/R-H^2R^2\). Take the CP152 surface EOS
\[
 \sigma=\sigma_{\rm vac}+\sigma_{\rm th},\quad
 P=-\sigma_{\rm vac}+k\sigma_{\rm th},\quad
 0\le k\le1,\quad \sigma_{\rm vac}\ge0,\quad\sigma_{\rm th}>0 .
\]
It obeys \(|P|\le\sigma\), with causal thermal sound-speed slope \(k\) in this fluid model. This does not certify a microscopic material or its nonspherical stability. Put \(\zeta=2P/\sigma\), \(\mu=4\pi R^2\sigma\), \(U=\mu^2\), \(x=d\tau/dv\), \(W=\mu x\), \(D=2(M-m)-Q^2/R-H^2R^3-W\), and \(j=M'(v)\). Here primes indicate exterior advanced time; transmitted fraction \(T(v)\) lies in \([0,1]\), with no reflected beam.

The interior clock remains \(z_i=d\tau/dv_i=x+\mu/R\); the locally balanced fluxes and signed angular constraint give
\[
 m'=Tj(1+U/(RW)),\quad U'=2(1-T)jU/W-2\zeta UR'/R,
 \quad R'=(f_o-x^2)/2,\quad f_o=(D/U-1/R)W .
\]
The normal-curvature jump adds the surface pressure through \(K_o{}^\tau{}_\tau-K_i{}^\tau{}_\tau=(1+\zeta)\mu/R^2\). It yields \(W'=-aW+2(1-T)j\), where
\[
 a=a_0+\frac{\zeta DW}{RU},\qquad
 a_0=-f_{o,R}/2+\frac W{2R^2}
          +\left(\frac{Q^2}{2R^2}-\frac32 H^2R^2\right)\frac WU .
\]
The symbolic replay checks the jump and angular residual propagation separately. The thermal ledger is \([ (\mu-4\pi R^2\sigma_{\rm vac})(R/R_0)^{2k}]'=(1-T)j(R/R_0)^{2k}/x\ge0\); it prevents a negative thermal component during evolved compression or expansion.

## 2. A pressure cancellation and one common instability criterion

Let \(X=U/W\). The pressure terms in its logarithmic rate cancel the dependence on both interior mass and \(f_o\):
\[
 (\log X)'=a_0+\frac{\zeta}{R}(W/R+x^2)\equiv\widetilde a ,
 \qquad \frac{U'}2+\frac{\zeta U R'}R+R(m'-Tj)=jX .
\]
This cancellation is exact, including a varying transmission fraction. It uses \(DW/U=f_o+W/R\) and the radial norm, not a test-field approximation.

The rational invariant-region proof uses \(1\le M\le1.001\), \(0\le j\le.003\), \(.37\le R\le.43\), \(0<W\le.05\). The thermal ledger gives \(\mu>.20\) for any initial partition. The metric radial derivative is inward on both radius faces, with \(f_o(.37)>(.05/.20)^2\), \(f_o(.43)<0\). For \(a\), first substitute \(DW/U=f_o+W/R\). A 60-interval rational check, ignoring the manifestly nonnegative corrections in \(a_0\), gives \(a>1.72918\) even for \(|\zeta|\le2\). Thus \(W'\le-W+2j\); bounded coefficients keep \(W>0\) at finite time. For integrable tails, \(W\to0\) and \(W\) and \(x\) are integrable in \(v\). The proper time to the limiting horizon is finite.

For pressure work, contract the radial equation about the instantaneous inner root \(r_-(M(v))\). The difference \(R-r_-(M(v))\) obeys a first-order linear damping inequality with uniformly positive rate and integrable forcing from \(x^2\) and \(j\). Hence both that difference and \(R'\) are integrable, and \(R\to r_-(M_\infty)\). Consequently \(C(v)=\int_0^v\zeta R'/R\,dv\) converges. Then \((Ue^{2C})'=2e^{2C}(1-T)jX\) and \(m'=Tj(1+X/R)\) split the same nonnegative exposure with factors bounded above and below. If \(\int jX\,dv\) diverges, at least one of \(U,m\) tends to infinity. If either diverges, \(f_o/W=D/U-1/R\) is eventually negative, the shell turns inward, and both exterior future expansions are negative. When \(m\) diverges the interior Weyl scalar \(48m^2/R^6\) diverges too. For constant \(0<T<1\) both loads grow with \(m/U\to T/[2(1-T)r_-]\). Full transmission keeps finite \(U\) (only pressure work changes it) while \(m\) diverges.

The criterion is the same as CP154. For a power tail, \(\widetilde a\to\kappa=-f_{o,R}(r_-(M_\infty),M_\infty)/2>0\) guarantees divergence. For \(j\sim J e^{-\lambda v}v^{-p}\), the stable forcing relaxes exponentially, so \(\widetilde a-\kappa\) is integrable and \(X\sim C_*e^{\kappa v}\). The exact boundary is \(\lambda<\kappa\), or \(\lambda=\kappa,p\le1\). In the finite-exposure regime both loads tend to finite limits. At fixed finite-exposure tail shape the load integral is uniformly \(O(\mathrm{dose})\); bounded pressure work before a first turn keeps \(\mu<.27\), \(m<.005\), on \(.39\le R\le.4\) for sufficiently small dose. The CP154 rational gap \(\beta_o^2>f_o\) on those pre-turn values rules out a first turn, uniformly over the split. Finite total loads still need not make instantaneous stress finite when \(\kappa<\lambda<2\kappa\).

## 3. Numerical checks and remaining issue

Twenty-eight paired runs compare a projected logarithmic exposure implementation to direct shell-mass evolution, with the latter using the independent metric radius equation initially. Checks include signed constraints, the thermal heating integral, variable splits opening or closing transmission, and four EOS configurations spanning dust and a stiff thermal sector under strong initial tension. All slow controls turn. For \(k=1\) and initial vacuum fraction 90%, full transmission turns at \(v=3.229461\) for the power tail and traps the interior at \(v=3.414423\). The companion fast tail \(\lambda=1.5\kappa\) and the equal-dose pulse control do not turn; absence of a turn in a finite simulation is not alone the proof.

![Stiff surface with 90 percent initial vacuum contribution, same exterior power tail. Changing the split changes which load carries the divergence.](pressure_transmission.png){width=79%}

**Replay:** **python verify.py** (SymPy/rational box signs); **OPENBLAS_NUM_THREADS=1 python evolve.py** (NumPy, SciPy, Matplotlib). Primary setting: [Israel junction formalism](https://doi.org/10.1007/BF02710419) and [Ori's exact mass-inflation calculation](https://doi.org/10.1103/PhysRevLett.67.789). Both bulk regions here contain only ingoing streams, a consequential assumption. Reflection would create an outgoing stream in the exterior and cannot be represented by subtracting energy from the existing ingoing Vaidya mass function. Neither these fronts nor this pressure slope establish a complete regular center or stellar formation.
