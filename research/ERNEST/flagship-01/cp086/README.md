---
title: "Ernest Flagship 01 | CP086"
subtitle: "Exact curved optical transport for a compact free-Dirac energy budget"
---

# Result

The finite-momentum square-root bound from CP085 can be transported
exactly to the state-dependent source on a spherical conformally flat
patch. Compact sampling is possible, but the optical weight must be
compensated by the metric. In a radiation-contraction benchmark, the
conformal-vacuum anomaly can reverse the sign of the **net** sampled
source even when the chosen state defocuses both test rays relative to
that vacuum. This is a fixed-background optical calibration, not a
solution of the coupled collapse equations. Related to Issue #14;
follows draft PR #102.

## Compact matter bound

For real g=sqrt(f), use the Fourier transform with kernel exp(-ikx)
and no forward normalization. Let f_v and f_u be smooth nonnegative,
unit-integral compact profiles (sufficient finite Sobolev regularity is
enough). Define
\[
 q_v=\frac1{6\pi}\int_0^\infty k^3|\widehat{\sqrt{f_v}}(k)|^2 dk,
 \quad A_v=\int_0^\infty k^5|\widehat f_v(k)|^2 dk,
 \quad B_u=\int_0^\infty |\widehat f_u(k)|^2 dk.
\]
The proofs of CP085 give a flat bound
\(S_v\geq-D_v\sqrt{N P_u}\), with
\[
 D_v=8 C q_v\sqrt{2\pi\,\|f_u\|_\infty}
       +2C\sqrt{A_v B_u/15},\qquad C=(4\pi^2)^{-1}.
\]
The first term uses the negative-frequency trace in the longitudinal
coordinate and the convolution norm in the other coordinate. The
second is the energy-weighted neutral-pair Hilbert-Schmidt bound;
it includes electron–positron coherence. Exchange u,v for the
opposite ray. This is the same positive-free-momentum restriction as
CP085, not a state-independent double-null inequality.

For the normalized polynomial profiles proportional to
\((1-x^2)^n_+\), even n, the Fourier moments are known analytically
from the Bessel integral, with direct quadrature checks. At unit
halfwidth, n=8 gives D=3.6201939941. It scales with halfwidths as
L_v^(-3) L_u^(-1/2). In RMS units, the symmetric n=6 profile has
coefficient .02076135 vs .02298000 for the Gaussian of CP085.
That comparison is among these profiles, not a proof of optimal
smearing. The n=4 endpoint converges more slowly in the trace
quadrature; the benchmark uses n=8.

## Exact optical response on the conformal patch

Write \(g=\Omega^2(-du\,dv+r_0^2d\Omega_2^2)\), where
\(r_0=(v-u)/2>0\) throughout the compact rectangle and the physical
sphere radius is \(r=\Omega r_0\). Define the radial affine slope
\(q^{\rm opt}_v=\Omega^{-2}\partial_v r\). Its Einstein null
constraint before a caustic is
\[
 \partial_v q^{\rm opt}_v=-4\pi G r\Omega^{-2}T^g_{vv}.
\]
For the difference between two conformally mapped massless free Dirac
states on the **same** metric, the renormalized covariant components
obey \(\Delta T^g_{vv}=\Omega^{-2}\Delta T^\eta_{vv}\). The
local geometric renormalization terms are state-independent and cancel
in this difference. To test the state part of the optical source, choose
the weight
\[
 W=f_u f_v \frac{\Omega^3}{r_0}.
\]
The exact source weight cancels; replacing it by a constant is neither
necessary nor reliable for signed stresses. Let \(d_v\) denote a
primitive along v of the state part \(-4\pi G r\Omega^{-2}\Delta T^g_{vv}\).
This is not the difference in affine slopes between two self-consistent
metrics. Define \(M_v=\frac12\int du\,dv\,|\partial_v W|\).
Then the gain between the normalized negative and positive lobes of
the derivative is
\[
 X_v^{\rm state}=\frac{-\int du\,dv\,(\partial_v W)d_v}{M_v}
             =\frac{-4\pi G}{M_v}\int du\,dv\,f_u f_v\Delta T^\eta_{vv}.
\]
The additive constant in the primitive cancels separately on each ray.
For ordered initial and final edge distributions, require v to have
one maximum of W for each u; otherwise this is only a signed weighted
response, not an early-to-late mean. With the polynomial sampler,
a sufficient condition is
\(\partial_v^2\log(\Omega^3/r_0)<2n/L_v^2\) throughout the rectangle.
The analogous u condition is separate. In the unimodal case M_v is
simply the transverse integral of the per-ray maximum of W.

Define \(X_+^{\rm state}=\max(0,X^{\rm state})\) in each direction.
Combining both independent momentum budgets gives the exact
state-response ellipse
\[
 \left(\frac{M_v X_{v,+}^{\rm state}}{4\pi G D_v}\right)^2+
 \left(\frac{M_u X_{u,+}^{\rm state}}{4\pi G D_u}\right)^2
 \leq N E_\eta.
\]
The reference-state source must be added **separately** to predict
a net gain. When the setup extends to a global conformal image of
Minkowski space with finite excitation charges, E_eta is the
conserved conformal Killing charge of the state difference. This
follows from its tracelessness and conservation, or by multiplying
the factors from the unit normal, tensor and proper volume on a
conformal-time slice. In spatially flat FLRW this physical comoving
excitation energy is E_eta/a_scale on each slice. For general
spatially dependent Omega, no such single physical energy factor
or relation to ADM mass is assumed.

## Falsification controls in fixed backgrounds

The source is the CP084 massless packet plus a reflected copy in a
fixed angular direction, not a spatially spherical source. The
backgrounds have spherical geometry. Use n=8, halfwidths L_v=2.5,
L_u=2, the rectangle centered at (u,v)=(-20,20), and a prescribed
linear radiation-contraction scale a_scale=1-eta/tau. The constraint
primitive and independently integrated compensated source agree.
Comparing two quadrature orders, edge gains differ by at most
5.66e-15 in units of 4 pi G.

For this conformally flat radiation metric, R=0; with the conformal
vacuum and no extra radiation term or geometric finite counterterm
in the matter source, the Dirac Euler anomaly gives rho_ref=6 beta H^4,
rho_ref+P_ref=16 beta H^4, where beta=(11/360)/(16 pi²) for one
Dirac field. The anomaly is positive in both null directions.
In flat-weighted units its reference stress is
\(\Omega^2 T^g_{vv,ref}=4\beta/(\tau^4 a_\mathrm{scale}^4)\).
Conservation and the trace anomaly fix this value in the stated
conformal-vacuum prescription. The state packet contributes about
-2.64e-7 in the sampled v direction (and -2.66e-7 in u) at every tau.
But the **total test-source response** depends on the background:

| tau | v edge gain/(4 pi G) | u edge gain/(4 pi G) |
|---:|---:|---:|
| 6 | -1.04977e-5 | -8.36443e-6 |
| 8 | +2.09508e-6 | +1.73343e-6 |
| 12 | +6.73679e-6 | +5.44865e-6 |

These are changes in a normalized source primitive, not calculations
of an initial negative expansion becoming positive, and the prescribed
metric is not sourced by these packets.

Two further controls reject shortcuts:

- Adding a smooth positive oscillatory spatial/temporal conformal
  warp gives nine extrema per v window rather than one. The
  compensated integral is still exact, but its response no longer
  compares chronological initial and final v edges. No anomaly
  value is asserted in that warped control.
- Near a flat-state cancellation (L_v about 11.6494), applying an
  uncompensated curved sampler and freezing the geometric factor at
  its center changes the tested source sign: exact compensated
  source -3.58358e-9, frozen conversion +1.00316e-8. Normalization
  alone cannot correct a signed stress weighting error.

## Decision

A rigorous patch-level budget is available for this one free conformal
matter model. The new bottleneck is self-consistency: fit the whole
spherical stress tensor and reference state to constraints on the same
geometry, control actual trapping and curvature, and justify any
connection between the conformal charge and a collapsing object's
mass. There is no demonstrated stellar bounce or child universe.

Run `bash reproduce.sh`. Primary references:
[Dappiaggi, Hack and Pinamonti on the Dirac stress and trace anomaly](https://arxiv.org/abs/0904.0612),
[Brown and Ottewill on conformal effective actions](https://doi.org/10.1103/PhysRevD.31.2514),
and [NIST DLMF 10.22.57 for the Bessel moment](https://dlmf.nist.gov/10.22.E57).
