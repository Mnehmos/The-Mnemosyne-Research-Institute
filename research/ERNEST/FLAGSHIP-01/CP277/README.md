# CP277 | A traveling state can match the leading bound-state tail
Levario Ramirez · 16 December 2026 · Flagship 01, Issue 14

## Plain-language result
The finite momentum ceiling in CP276 matters. Once it is removed, a different positive-energy state can have the same leading far-away energy density, the same total energy and the same total norm as the original bound state. The leading agreement survives at every fixed time in the prescribed model. A smaller mismatch remains, and the two states are visibly different nearer the center. This is neither an exact launch-profile match nor a stellar collapse reversal.

## Positive continuum construction
Use the CP276 half-line reflecting Dirac operator \(H=J\partial_x+\sigma_x q\tanh x\) with \(v(0)=0\) and \(q=8,10\). Let \(B_q=D_q\cdots D_1\), \(D_j=-\partial_x+j\tanh x\), \(L_q=\partial_x+q\tanh x\), and \(E(p)=\sqrt{p^2+q^2}\) with positive real branch. Fourier transform conventions are unitary. For \(A(p)=e^{-s p^2}/(p^2+\eta^2)\), \(s>0\) and \(0<\eta<q\), set
\[
 F(t)=\frac{1}{\mathcal N}\begin{pmatrix}
 B_q{\cal F}^{-1}(A e^{-itE})\\
 L_q B_q{\cal F}^{-1}(A e^{-itE}/E)
 \end{pmatrix},
 \qquad
 \mathcal N^2=\int_{\mathbb R}|A(p)|^2\prod_{j=1}^q(p^2+j^2)\,dp .
\]
Every real-\(p\) lifted mode has positive continuum energy \(E(p)\ge q\). The even amplitude and even \(q\) give an even upper and odd lower component. Adjacent scalar partner identities give \(\|B_q f\|^2=\int |\widehat f|^2\prod(p^2+j^2)\,dp\) on the full line; the lower component has equal norm since \(L_q^\dagger L_q\) is the upper squared Hamiltonian. Restricting to half-line divides the sum by two. Repeated integration by parts with the partner intertwining also makes these packets orthogonal to the subgap bound states: each bound mode is killed by \(B_q^\dagger\), since its image would otherwise be a full-line square-integrable eigenstate of the free Laplacian. The normalized packet has mean \(C=\int E|A|^2\prod(p^2+j^2)\,dp/\mathcal N^2>q\). Gaussian decay on the real momentum axis gives finite energy moments of every fixed order.

Shift the contour above \(p=i\eta\) but below \(iq\). The residue is proportional to the right-decaying real subgap spinor \((B_q e^{-\eta x},L_qB_q e^{-\eta x}/E(i\eta))\), multiplied by \(e^{-itE(i\eta)}\). Both the packet and its Hamiltonian image have remainder \(O_t(e^{-\alpha x})\) for every fixed \(\eta<\alpha<q\). This follows by applying the finite differential expression to the shifted Fourier integrals; Gaussian decay controls every horizontal derivative at fixed \(t\). For \(\eta=q-4\), this spinor is proportional on the entire half-line to the \(n=4\) bound eigenstate \(\phi_r\), since both solve the same upper second-order equation and decay on the right. It is the analytic continuation of the packet, not an occupied subgap eigenmode. Let \(R\ne0\) be the real residue coefficient after normalization. The factor \(\prod_{j=1}^q(j+\eta)\) keeps it nonzero.

\newpage

## Match norm, mean energy and the leading tail exactly
Let \(\phi_\ell\) be the \(n=2\) bound state and \(E_\ell<E_r<q<C\). Use normalized eigenmodes. Choose
\[
 a=\frac{C-E_r}{E_r-E_\ell},\quad b=1+a,\quad
 c=\sqrt{1-bd^2},\quad w=d e^{i\theta},\quad
 \cos\theta=\frac{(b-R^2)d}{2cR},\quad Z=c+Rw.
\]
For sufficiently small \(d>0\), all coefficient constraints are well-defined; \(|Z|=1\). Let \(u=iZ\sqrt a\,d\) and
\(\psi(t)=c e^{-itE_r}\phi_r+u e^{-itE_\ell}\phi_\ell+wF(t)\).
Orthogonality gives \(\|\psi\|^2=c^2+|u|^2+d^2=1\) and total energy \(c^2 E_r+|u|^2 E_\ell+d^2 C=E_r\). Its far leading spinor is \(Z e^{-itE_r}\phi_r\), and its leading Hamiltonian image equals \(E_r\) times that expression. Hence \(e_\psi(x,t)/e_{\phi_r}(x)\to1\) as \(x\to\infty\) for every fixed finite \(t\), where \(e_\chi=\operatorname{Re}(\chi^\dagger H\chi)\). No uniform-in-time bound is asserted. In contrast, with a pole-free Gaussian the packet remainder can decay faster than the reference, leaving a bound coefficient alone to set the leading density. Moving the pole to either side of \(\eta=q-4\) changes the continuum-only density exponent by twice the displacement.

## Why this family cannot match the whole exterior at launch
At \(t=0\), after removing the pole, the upper packet and lower Hamiltonian image use an entire Gaussian multiplier. The remaining components have square-root branch singularities at \(iq\): local jump is at worst \(O((\operatorname{Im}p-q)^{-1/2})\). Moving onto the two sides of a short cut from \(iq\) to \(i(q+\delta)\) and then to height \(q+\delta\) bounds their remainders by \(O(e^{-qx}/\sqrt{x})\); integrate \(y^{-1/2}e^{-xy}\) for \(0<y<\delta\). The outer line and vertical boundary integrals are controlled by Gaussian decay.

The chosen quadrature phase makes \(\operatorname{Re}(\bar Z u)=0\), so the reference–lower cross term vanishes at launch. The lower diagonal term is positive, proportional to \(e^{-2(q-2)x}\). The largest reference–continuum remainder is \(O(e^{-(q+\eta)x}/\sqrt{x})\), with \(q+\eta=2(q-2)\); it is strictly smaller at large \(x\). Consequently the difference is eventually positive, not identically zero. Choosing another lower-mode phase only adds a slower, nonzero reference–lower interference unless that phase makes its coefficient vanish. This rejects exact matching within the normalized single-pole, two-bound-mode family, not all unbounded continua.

## Verification and scope
For \(q=8,10\), spectral versus direct spatial norm and mean energy agree to better than \(1.1\times10^{-13}\), and independently integrated bound overlaps are below \(5\times10^{-14}\). Real-axis node/range changes give component differences below \(4.6\times10^{-12}\); a shift crossing the pole also reproduces the fields (worst \(4.9\times10^{-8}\)). At \(d=.005\), \(q=8\), the launch energy-density error reaches .001415 on \(0\le x\le6\), but the relative error at \(x=8\) is only \(7.52\times10^{-17}\) in the separated-tail evaluation. This is not a numerical claim of exact equality. The kink spectrum is known ([Charmchi and Gousheh](https://doi.org/10.1103/PhysRevD.89.025002)); imaginary-momentum singularities in positive Dirac packets also have prior discussion ([Barat and Kimball](https://arxiv.org/abs/quant-ph/0111060)). The matched norm/energy/tail construction is the checkpoint result, not a claim of publication priority. More general spectral profiles and self-consistent stellar evolution remain untested. AI-assisted; no independent specialist certification.
