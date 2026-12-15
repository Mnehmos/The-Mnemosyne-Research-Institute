# No regular outer-region rebound for bounded-specific-charge dust

## Assumptions and exact equations

Use four-dimensional Einstein–Maxwell theory, cosmological constant zero, spherical pressureless electrically charged matter. In smooth comoving coordinates with shell label s, write
\[
 g=-e^C dt^2+e^A ds^2+R^2d\Omega^2,\qquad
 U=e^{-C/2}\partial_t R,\qquad
 W=e^{-A/2}\partial_s R .
\]
Here s is a radial coordinate. Use the increasing conserved proper material mass label N wherever positive-density dust is present, with \(N_s=4\pi \varepsilon R^2e^{A/2}\), and denote \(q=Q_N\), \(\mathfrak m\) the active charged mass. Neither N nor \(\mathfrak m\) is to be confused with the effective mass \(m_{\rm eff}=\mathfrak m-\Gamma Qq\). The geometric Misner–Sharp mass equals \(\mathfrak m-Q^2/(2R)\). Use regular origin \(Q(0)=\mathfrak m(0)=0\), with \(Q=O(R^3)\). All profiles on the initial slice are connected to this origin through a regular, untrapped region. Vacuum at the outer surface is handled by limits and spherical electrovac matching; no evolution across a shell crossing is allowed.

In units \(G=c=1\) the comoving equations in [Krasiński and Bolejko, Eqs. (2.4)–(2.10)](https://arxiv.org/pdf/0705.4066#page=3), with time-sign convention exchanged, give
\[
 W=\Gamma-Qq/R,\quad
 \mathfrak m_N=\Gamma,\qquad
 U^2=\Gamma^2-1+\frac{2(\mathfrak m-\Gamma Qq)}{R}
                   +\frac{Q^2(q^2-1)}{R^2}.
\]
The functions \(Q,N,\mathfrak m,\Gamma\) are constant on each fluid worldline. In particular
\[
 F\equiv1-\frac{2\mathfrak m}{R}+\frac{Q^2}{R^2}=W^2-U^2.
\]
In the connected initial regular untrapped region \(F>0\), so regular outward W near the center stays positive. With future outgoing and ingoing null directions proportional to \(u\pm e_{\hat s}\), their expansions are respectively proportional to \(U+W\) and \(U-W\). A turn of U is not equivalent to simultaneous positivity of both expansions.

The sole charge restriction for the theorem is \(|q|\le1\), not \(q\ge0\), \(\Gamma\ge1\), or a predetermined \(\mathfrak m\ge |Q|\). Where N is regular this is a pointwise charge-per-proper-material-energy restriction in geometric units. It is not a consequence of the usual dominant energy condition on matter plus the Maxwell field.

## Neither an overcharged nor an inner untrapped start is allowed in this class

Set \(D=\mathfrak m-|Q|\) and \(B=1-|Q|/R\). These are functions of the initial mass label; \(|Q|\) is absolutely continuous on finite label intervals, with \(q_a=\partial_N |Q|\) satisfying \(|q_a|\le1\) almost everywhere. Since \(Qq=|Q|q_a\) almost everywhere,
\[
 D_N=\sqrt{B^2-2D/R+U^2}-q_a B .
\]
In the connected interval adjacent to the center on which \(R>|Q|\), \(B>0\). If \(D\le0\), the first term is at least B, and so \(D_N\ge0\). This a.e. barrier, with \(D(0)=0\), rules out a negative interval: from the beginning of any negative component integrate \(D_N\ge0\) to contradict a negative value. The first point \(R=|Q|\) at positive R would then have \(F=-2D/R\le0\), contradicting initial untrapping. Thus the entire connected slice starts with \(R>|Q|\) and \(\mathfrak m\ge|Q|\), and each shell lies outside its outer root \(r_+=\mathfrak m+\sqrt{\mathfrak m^2-Q^2}\) (or outside zero for empty interior). In particular signed-changing charge causes no loophole in this argument. This is an initial-slice barrier specific to this matter model and branch, not an unrestricted charged positive-mass theorem.

## At a smooth turning point the force is inward

For a future turning point before a marginal sphere or loss of regular evolution, the shell is still outside its conserved \(r_+\), hence \(F>0,\ W=\sqrt F\) when \(U=0\). Differentiate the radial first integral along the shell at nonzero U and extend by continuity to a smooth turnaround. This gives
\[
 \frac{dU}{d\tau}
  = \frac{Qq W-\mathfrak m+Q^2/R}{R^2}
  = \frac{Qq\sqrt F-(\mathfrak m-Q^2/R)}{R^2}\quad(U=0).
\]
The identity
\[
 (\mathfrak m-Q^2/R)^2-Q^2F=\mathfrak m^2-Q^2
\]
and \(\mathfrak m-Q^2/R>0\) outside \(r_+\) for nonzero mass imply \(dU/d\tau\le0\) since \(Qq\le |Q|\). Strictly negative acceleration cannot take U from negative to nonnegative for a first turn. In the only nonvacuum equality case, \(\mathfrak m=|Q|\) and \(Qq=|Q|>0\); the turning condition gives \(\Gamma=1\) because \(W=1-|Q|/R\). The radial first integral then vanishes identically in R for that shell. It is equilibrium, not a degenerate bounce of an initially infalling shell. Empty interior equality is also trivial. This excludes smooth pre-marginal outward turnaround under these assumptions, without assuming an energy sign for \((\Gamma^2-1)/2\).

The proof covers \(q=\pm1\) and weak charge and does not care whether opposite-signed dust exists elsewhere. Relaxing the pointwise charge restriction invalidates the starting barrier and acceleration argument, as an explicit numerical control illustrates. Strictly speaking the proof excludes bounces on the ordered outer branch; it does not prove an event horizon or no later behavior on a different branch after a marginal sphere. Prior charged-dust work also investigates formal bounces and shell crossings deep inside. Our result is an elementary use of the established reduced equations for a specific exterior-turn question, not a priority claim.

## Constrained data, common-clock evolution, and diagnostics

For the numerical witnesses set \(N=s^3\), \(s\in[0,1]\), and prescribe regular \(R_0=sP_0(s)\), inward \(U_0=sZ_0(s)\) and integrated \(Q(s)\). Solve the initial active mass ODE
\[
 \mathfrak m_s=3s^2\Big[\sqrt{1-2\mathfrak m/R_0+(Q/R_0)^2+U_0^2}+Qq/R_0\Big]
\]
from the center. Positive F and \(R_{0,s}>0\) are checked; the data fix the outward branch W and conserved \(\Gamma\). The proper density is \(\varepsilon=3 W/(4\pi P^2 R_s)\) on the common comoving slice where \(R=sP\). Evolve \(P,U/s\) by the radial acceleration equation with shared coordinate time t normalized to central proper time. At each step reconstruct the lapse \(\mathcal L=e^{C/2}\) by
\[
 \partial_s \log\mathcal L=\frac{Qq\,R_s}{R^2 W}.
\]
This is essential: at equal separately initialized shell proper times the radial derivative generally would not be the comoving derivative. Use exact mass and charge as conserved functions. Verify \(U^2-W_{\rm potential}(R)\) and \(F-(W^2-U^2)\) along the trajectory; the first is a conservation check, while the second is an independently written algebraic consistency check, not a convergence certificate. The time integrator and spatial finite difference/quadrature are refined separately by grid controls. The finite positive \(R_s\) guard is an early warning, not a proved singularity. Stop at a marginal sphere, at the crossing guard \(R_s=0.002\), a radius-scale guard, or the time limit. No simulation is continued through any guard.

The Bonnor-shaped kick uses \(P_0=0.05+(3-s^2)/2,\ Q=s^3\) (the regular static areal profile with a small prescribed inward kick, then solve for the changed mass). Other charge-bounded runs vary specific charge, including a sign change, compactness and velocity gradients. An overcharged positive-density dust example \(q=1.22\) is outside the theorem. It turns outward at finite radius in this simulation, but \(F>0\) during the tracked rebound so the null expansions remain of opposite sign. This checks the physical distinction between outward matter motion and simultaneous two-way null expansion.

The out-of-hypothesis profile can also be checked analytically at the shell level. Use \(q=1.22,\ Q=q s^3,\ R_0=5s,\ U_0=-0.035s\). At \(D=\mathfrak m-Q\ge0\) on the initial slice, \(B=1-Q/R_0\ge0.756\) and \(U_0^2<(q^2-1)B^2\), so \(D_N<0\). Together with regular-center behavior, this puts \(\mathfrak m<Q\) for every \(s>0\). Thus \(F>0\) for every positive R on each shell, independent of the numerical threshold. Also \(\Gamma\ge1+(q-1)Q/R_0>1\). For \(4.8s\le R\le5s\), the acceleration satisfies
\[
 \frac{dU/d\tau}{s}
 \ \ge\ \frac{q(q-1)}{25}\left[1-\frac{(q+1)q}{4.8}\right]
 =0.004678212\ldots .
\]
While coherent fluid evolution remains valid, constant-acceleration comparison gives a maximal inward distance before turning of \(0.035^2 s/(2\cdot0.004678212)<0.131s<0.2s\). The simulated common-clock evolutions check that the trajectories actually remain separated and positive-density in their tested interval. The estimate does not give global absence of shell crossing. Since \(F>0\) and \(W>0\) across the interval, the outward flow is not a finite-sphere anti-trapped phase.
