---
title: "When charged dust cannot rebound before trapping"
author: "Levario Ramirez"
date: "15 December 2026"
---

## Result

**In spherical Einstein–Maxwell collapse, regular infalling dust with at most unit charge per unit proper material mass cannot turn outward in its connected outer untrapped region.** The result does not assume a sign for the charge, an initially positive orbital-energy parameter, or a mass–charge inequality as extra input. Those restrictions would make a weaker statement.

A numerical dust model outside the charge restriction does rebound and continue outward during the simulated interval. It stays untrapped: its ingoing light rays continue to converge. That is an ordinary matter rebound, not the formation of a new expanding region.

## Setting and mass barrier

Let \(R\) be areal radius, \(Q\) enclosed charge, \(N\) conserved positive proper material mass label, \(q=dQ/dN\), and \(m\) active charged mass. The geometric Misner–Sharp mass is \(m-Q^2/(2R)\). Define \(U=dR/d\tau\) along a shell and \(W=\partial R/\partial(\text{proper outward distance})\) on a comoving slice. Use geometric units, no cosmological constant, no pressure, and a regular center. The initial slice must be untrapped and connected to that center, and the fluid must remain regular before the proposed turn. With \(|q|\le1\), the [established charged-dust equations (2.4)–(2.10)](https://arxiv.org/pdf/0705.4066#page=3) take the form
\[
 F=1-\frac{2m}{R}+\frac{Q^2}{R^2}=W^2-U^2,\qquad
 W=\Gamma-\frac{Qq}{R},\qquad m_N=\Gamma .
\]
At the center both \(m\) and \(Q\) vanish. Starting in the connected region \(R>|Q|\), put \(D=m-|Q|\) and \(B=1-|Q|/R>0\). Since \(W>0\) on the initial slice,
\[
 D_N=\sqrt{B^2-2D/R+U^2}-(|Q|)_N B.
\]
Whenever \(D\le0\) the derivative is nonnegative. Thus \(D\) cannot first become negative. A first radius \(R=|Q|>0\) would then have \(F\le0\), contradicting untrapping. This establishes \(m\ge|Q|\) and \(R>r_+(m,Q)\) at each shell on the connected initial slice. It is a constraint argument in this model, not a general charged positive-mass theorem.

## Why a turn cannot happen there

At a smooth turning point on the same outer branch, \(U=0\) and \(W=\sqrt F\). Differentiation of the exact shell equation gives the proper acceleration
\[
 R^2\frac{dU}{d\tau}=Qq\sqrt F-\left(m-\frac{Q^2}{R}\right).
\]
But
\[
 \left(m-\frac{Q^2}{R}\right)^2-Q^2F=m^2-Q^2\ge0 ,
\]
and \(m-Q^2/R>0\) outside \(r_+\) for nonzero mass. Therefore the acceleration at a proposed turn is inward or zero. Equality with nonzero mass requires extremality and aligned unit specific charge; the turning condition then fixes \(\Gamma=1\) and the shell equation gives \(U=0\) identically. It is not a degenerate turnaround of an infalling shell. This proves the obstruction **before a marginal sphere or fluid breakdown**. It does not decide what happens on the other side of a horizon.

\newpage

## Constrained numerical test

For each family, prescribe \(N=s^3\), the initial areal radius and inward proper velocity, then solve the mass constraint. Evolve the radial field and velocity on one shared comoving time, reconstructing the lapse on each slice. Comparing different shells at equal separately initialized proper times would not diagnose shell crossing. Here \(R_s>0\) tracks shell ordering at fixed common time. We stop at a first marginal sphere or a positive \(R_s\) guard well before continuing through a crossing.

| Initial family | First event at finest resolution | Central proper time | Minimum \(F\) at event |
|:--|:--|--:|--:|
| Compact Bonnor-shaped star, inward kick | Marginal sphere, close to crossing guard | 2.21808 | 0 |
| Diffuse, unit specific charge | Marginal sphere | 8.09086 | 0 |
| Subunit charge | Marginal sphere | 7.05781 | 0 |
| Charge density changes sign | Marginal sphere | 5.14048 | 0 |
| Steep incoming outer velocity | Crossing guard, still untrapped | 0.31790 | 0.67818 |
| \(q=1.22\), outside hypothesis | All modeled shells outward by 1.77670; then track to 14 | 14.00000 | 0.71330 |

Four radial grids (80 to 640 intervals) and a halved time-step cap were checked. The compact near-extremal case hits the crossing guard first on the two coarsest grids and the marginal sphere first on the two finest grids. At the finest level its \(R_s\) is 0.00258 at the marginal sphere. **No grid shows an outward turn before either event.** The finite crossing guard, nominally 0.002 and repeated at 0.001, is not a singularity claim. Maximum absolute first-integral residual is below \(8\times10^{-15}\) across the tested grids and stress runs; this does not by itself certify the continuum event ordering.

## A rebound outside the charge restriction

The \(q=1.22\) control is not a weakening of the theorem. Its initial constraint gives \(m<|Q|\); a separate acceleration lower bound keeps each shell's formal outward turn above \(R=4.8s\). The common-clock run checks that material actually remains ordered and positive-density in the tracked interval, with \(F>0.63\) throughout. \(U\) becomes outward for all modeled shells, but \(U+W\) and \(U-W\) have opposite signs because \(F=W^2-U^2>0\) and \(W>0\). This is not sustained two-way expansion and does not establish a physically realistic charge distribution or absence of later shell crossings.

Shell-crossing and formal charged-dust bounces are well known; see [Krasiński and Bolejko](https://arxiv.org/abs/gr-qc/0602090). The restricted result here follows from the published equations and an explicit regular-center constraint barrier, not a refutation of that literature. No torsion, pressure response, quantum stress, or formation beyond the marginal sphere is tested.

**Reproduce:** the accompanying proof and code give the shell equations, initial constraints, model parameters, all numerical histories and event checks.
