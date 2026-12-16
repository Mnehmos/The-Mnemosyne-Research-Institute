---
title: "Near trapping does not make reversal cheap"
subtitle: "Flagship 01 CP262: exact spherical gate and a dust control"
author: "Levario Ramirez"
date: "December 16, 2026"
---

**Plain language.** If material is falling at the same speed, approaching the trapping threshold nearly stops the *outgoing* light, not the inward light. A carefully prepared ordinary dust ball can start with both rays nearly stopped, but the window before first marginality shrinks at the same rate. The required average negative stress in that window does not go to zero. No exotic source was evolved and no reversal was observed.

### 1. The launch gate

Use \(c=1\), signature \((-+++)\), unit future timelike \(u\) in the specified matter or launch frame, and outward unit radial \(s\). Set \(k_\pm=u\pm s\) at launch, with affine continuation on each ray. At areal radius \(r\), define \(P=u(r)=-v\leq0\), \(S=s(r)>0\), \(F=1-2Gm/r=S^2-P^2>0\), and \(U_\pm=P\pm S\). Then
\[
-U_-=v+\sqrt{v^2+F}\geq\max(2v,\sqrt F),\qquad U_+=F/(-U_-).
\]
At fixed \(v>0\) the inward magnitude tends to \(2v\). Both slopes vanish only if \(F\to0\) and \(v\to0\) in the specified frame. Magnitudes are boost dependent; the product and signs are invariant. Affine scaling is fixed by \(g(u,k_\pm)=-1\) at launch.

### 2. A matter test at the first inward zero

In spherical Einstein gravity set \(\rho=T(u,u),\,p=T(s,s),\,j=T(u,s)\). Radial Hessian components satisfy
\[
H_{--}=-4\pi Gr(\rho+p-2j),\qquad H_{+-}=-\frac{1-F}{r}+4\pi Gr(\rho-p).
\]
These follow from \(G_{ab}=-2r^{-1}\nabla_a\nabla_b r+[2r^{-1}\Box r-(1-F)/r^2]g_{ab}\) on the radial two-space. For the slice-adapted frame the derivative of the radial null vector \(k_-\) along any radial direction is proportional to \(k_-\). Its contribution to the derivative of \(U_-=k_-(r)\) vanishes where \(U_-=0\). At a smooth interior radial maximum where \(U_-\) reaches its first zero on a slice normal to \(u\), therefore \(s(U_-)=0\), \(H_{+-}=H_{--}\), \(F=0\), and
\[
8\pi Gr^2(\rho-j)=1.
\]
Strict opening \(u(U_-)>0\) additionally requires \(T_{--}<0\), or equivalently at this point \(4\pi Gr^2(\rho-p)>1\). A tangency can satisfy weak inequalities and higher-order onset is not excluded. With zero flux strict opening requires \(p<-\rho\) at that point. The equality does not apply at an interval boundary or away from a radial extremum. Positive outgoing slope remains a separate requirement.

### 3. Matched dust: both slopes shrink, but so does the deadline

Use the contracting Oppenheimer–Snyder interior \(a(\eta)=A\cos^2(\eta/2)\), \(r=a(\eta)\sin\chi\), \(\rho_{\rm d}=3A/(8\pi G a^3)\). It joins Schwarzschild at fixed \(\chi_b\), with the usual surface density jump but no surface layer. Set \(\chi_b=\pi/2-b\epsilon\), launch \(\eta_0=c_0\epsilon\) at \(\chi_0=\pi/2-d\epsilon\), with \(d>b>c_0/2>0\). The ball has a regular center, is strictly contracting, and is initially untrapped inside and outside. Its first marginal sphere is the boundary at \(\eta_*=2b\epsilon\). This is not the event horizon. In the comoving launch frame,
\[
U_\pm=-\tan(\eta_0/2)\sin\chi_0\pm\cos\chi_0,\qquad
F=(d^2-c_0^2/4)\epsilon^2+O(\epsilon^4).
\]
The inward ray has \(\chi=\chi_0-(\eta-\eta_0)\) and \(d\lambda=a^2d\eta/a(\eta_0)\). The inward launch magnitude is \((d+c_0/2)\epsilon+O(\epsilon^3)\), while the affine window is \(A(2b-c_0)\epsilon+O(A\epsilon^3)\). By \(r''=-4\pi Gr\,T_{kk}\), if the stress is nowhere below \(-B\), stopping by the deadline requires \(B\geq(-U_-)/(4\pi G\int r\,d\lambda)\). Inserting **the dust geometry and deadline as a diagnostic**, the bound divided by maximum-expansion density \(3/(8\pi GA^2)\) tends to
\[
\frac{2(d+c_0/2)}{3(2b-c_0)}>\frac13.
\]
For \((d,b,c_0)=(2,1,1)\) it tends to \(5/3\). The infimum \(1/3\) is approached as the scaled launch location nears the boundary and scaled time nears maximum expansion. The actual dust stress is positive and the ray focuses. Another self-consistent source can change the deadline and the radius integral; a local corridor can also remain untrapped after the first marginal sphere elsewhere. The ratio is not a universal lower bound.

**Checks and next test.** Independent integration of the two affine ledgers agrees with direct differentiation of the exact radii in 20 dust cases. The next useful test is a smooth, constraint-consistent source with a longer affine window or a stress comparable to the ambient density, evaluated against the exact matter test in section 2. Neither the CP261 waveform nor this dust control supplies such a source.

**Primary references.** [Oppenheimer & Snyder (1939)](https://doi.org/10.1103/PhysRev.56.455), matched dust; [Hayward (1996)](https://arxiv.org/abs/gr-qc/9408002), spherical mass and trapping. Previous result: [CP261, draft PR #282](https://github.com/Mnehmos/The-Mnemosyne-Research-Institute/pull/282).
