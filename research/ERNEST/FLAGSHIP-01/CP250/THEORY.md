# CP250: both material flows can turn while both null families keep focusing

## Initial family and uniform quantitative margins

Use the free CP249 constraints: $ds^2=e^{2S}(-dt^2+dx^2)+R^2d\Omega^2$, $S=0$ initially, $P=R_t=-\beta w(R)$, $w(R)=R/(1+(R/L)^2)^{3/2}$ and $L=1.5$. Let $F=1-2Gm/R$ and $R_x^2=F+P^2$. The regular spherical phase pair has the same positive ordinary density, $p_r=0$, $p_t=\rho/2$, and $f=0$ initially. The initial energy-frame and charge-frame areal velocities both equal $P$. The energy frame is the unique future timelike eigendirection of stress in the radial plane; the charge frame is the normalized conserved timelike Dirac vector where it exists.

From CP249 their derivatives along the initial normal, with $\rho>0$, are
$$A_E=(1+P^2-3Gm/R)/R,\qquad A_N=-Gm/R^2-R_x^2\partial_R\log n.$$
This is also the fixed-position time derivative initially: the frame coordinate velocities both initially vanish and $S=0$. The support profile is $B(R)=\exp(4-1/W)$ for $1<R<2$, $W=(R-1)(2-R)$; $n$ is proportional to $RB^2$. For $y=R-1.5$, $1/W\ge4+16y^2$, hence $B^2\le e^{-32y^2}$. Since the free mass law is $m_R=4\pi(\eta/|g_0|)\tan^2\theta\,B^2\cos\alpha$, with $\eta=.75$, $g_0=-.15\pi$, and $\theta=.65$, the Gaussian integral gives $m\le20\tan^2(.65)\sqrt{\pi/32}<4$. The last inequality is bounded via the alternating Taylor series and $\pi<22/7$. On the fixed closed band $I=[1.62,1.70]$,
$$\partial_R\log n=1/R+2(3-2R)/W^2\le -8.03,\quad F\ge1-.8/1.62>0.506,$$
so $A_E>0.15$ and $A_N>3.8$ uniformly in the band. These are conservative bounds, not fit values. At the central contrast $R=1.50$, $\partial_R\log n=1/R>0$, giving the opposite charge acceleration. The full initial free stress is type I with diagonal pressures $0,\rho/2,\rho/2$, so full null and dominant energy conditions hold strictly for $\rho>0$. These strict inequalities, the timelike current and the stress-frame gap persist for some neighborhood of $I$ by continuity, not necessarily at the vacuum edge or all later times.

## A common positive time, not just two unrelated turning events

Locally at $R>0$, the free metric sources are algebraic in spinors, and the semilinear wave and first-order chiral equations have smooth dependence on this initial family. Fix initial areal-radius labels; their conformal coordinates are reconstructed by the constraint, and vary smoothly in $\beta$. For either frame on the fixed spatial strip, or on either of the tracked flow trajectories launched from it, expansion of its areal velocity has the uniform form
$$v_i(t,R,\beta)=-\beta w(R)+t A_i(R,0)+o(t+\beta).$$
For evaluating either frame along either path, the extra spatial derivative term at $\beta=t=0$ vanishes because initial coordinate flow speeds are zero throughout the band. Since $w(R)\le L\,2/(3\sqrt 3)<0.58$, setting $t=5\beta$ makes the leading coefficient strictly positive for both velocities. Compactness of $I$ gives a single sufficiently small positive $\beta$ range and, by strict margins, a common open spacetime neighborhood with both outward while each started inward. Each labeled trajectory of its own frame has a simple earlier zero to leading order $t_i=\beta w/A_i+o(\beta)$, with no requirement of equal zero times. The theorem does not specify a quantitative endpoint for $\beta$, nor say that the two frames follow the same worldline.

## Null conclusion

At $t=0$ on $I$, outgoing $U_+=e^{-2S}(P+R_x)>0$ and ingoing $U_-=e^{-2S}(P-R_x)<0$ because $F>0$. Radial null stress $q_\pm=\rho+p_r\pm2f$ starts at $\rho>0$. Select a compact radial collar of $I$ still inside the free shell. By continuity, choose a common early time for sufficiently small $\beta$ so that every ray launched in $I$ stays in the collar while $q_\pm\ge q_0/2>0$ and $R\ge R_0>0$. Since $D_\pm U_\pm=-4\pi GR q_\pm$, each slope then falls by at least $2\pi G R_0q_0 t$. The incoming slope remains negative; the outgoing slope remains positive on a possibly smaller interval by its initial strict margin. The proof makes simultaneous outward material flow compatible with stronger incoming focusing, even where energy conditions hold. It proves neither a global obstruction nor any claim about prepared quantum matter.

## Primary comparators

[Ventrella and Choptuik](https://arxiv.org/abs/gr-qc/0304007) investigate a different spherical massless Dirac critical-collapse problem. [Hayward](https://arxiv.org/abs/gr-qc/9408002) supplies the invariant trapped-sphere framework. CP249 [draft #270](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/270) is the precise source of the inherited center contrast. No publication or priority claim is made.
