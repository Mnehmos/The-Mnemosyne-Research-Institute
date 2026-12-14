# D001 (S001): full-Fock bound = particle sector + at most a trace-norm pair correction
Status: PROOF-DRAFT (written S001, 2026-12-13; needs independent audit). Numerical checks: X005, X006.

## Setting
One-particle space h = L^2(R x R^2, da d^2p_perp) (x) C^2 (uniform light-front reduction, H1.4, checked in X002):
a > 0 labels positive-frequency modes, a < 0 negative-frequency modes (b has the sign of a, |b| = (p_perp^2+m^2)/(4|a|)).
Smeared null energy (normal ordered, real smearing f, f^ = F(k_v) G(k_u) H(k_perp)):
  :T_vv(f): = dGamma-type quadratic form with one-particle operator M = (2 pi)^-3 {a, K}/2, K(k,k') = F(a-a')G(b-b')H(p-p'),
spin acting as the identity. Vacuum = Fermi sea P_- = 1(a<0), P_+ = 1 - P_-.
Blocks: A = P+ M P+ (particles), C = P- M P- (Dirac sea; holes = antiparticles), B = P+ M P- (pair creation/annihilation).
For a quasi-free state with one-body density 0 <= gamma <= 1, Q = gamma - P_-:  E(gamma) = Tr(M Q)
  = Tr(A Q++) + Tr(C Q--) + 2 Re Tr(B Q-+).
Quadratic Hamiltonians on CAR reach their infimum on quasi-free states, so E0 := inf over states = inf over such gamma.

## Lemma 1 (exact value)  E0 = Tr[M(1(M<0) - P_-)] = -Tr(P+ M^- P+) - Tr(P- M^+ P-).
Proof: the minimiser is gamma = 1(M<0) (Q = Pi - P_-); expand M = M^+ - M^- and P+ + P- = 1. Checked numerically X005 (1e-15).

## Lemma 2 (C-symmetry)  For real f, Tr(C^+) = Tr(A^-) and Tr(P- M^+ P-) = Tr(P+ M^- P+), so E0 = -2 Tr(P+ M^- P+).
Proof: antiunitary (C psi)(a,b,p) = conj psi(-a,-b,-p) swaps h+ and h-; F(-x) = conj F(x) etc. give C M C^-1 = -M.
Checked X005 (both traces equal to 1e-12 relative).

## Lemma 3 (BDF-type inequality)  Q^2 <= Q++ - Q--, hence Q+- Q-+ <= Q++.
Proof: gamma^2 <= gamma gives Q^2 = gamma^2 - gamma P - P gamma + P <= P+ gamma P+ - P- gamma P- + P- = Q++ - Q--.
(Known in Bogoliubov-Dirac-Fock theory: Bach-Barbaroux-Helffer-Siedentop; Hainzl-Lewin-Sere.) Take the ++ block.

## Theorem D001 (sandwich)  2 Tr(A^-) <= |E0| <= 2 Tr(A^-) + 2 ||B||_1.
Upper bound on |E0|: polar form B = |B*| U, Cauchy-Schwarz in Hilbert-Schmidt norm and Lemma 3:
  |Tr(B Q-+)| <= sqrt(||B||_1) sqrt(Tr(|B*| Q++)), so 2 Re Tr(B Q-+) >= -||B||_1 - Tr(|B*| Q++).
Then E >= -Tr((A - |B*|)^-) - Tr(C^+) - ||B||_1 >= -Tr(A^-) - Tr(C^+) - 2||B||_1, using that Z -> Tr(Z^-) =
sup_{0<=Pi<=1} Tr(-Z Pi) is subadditive. Lemma 2 gives Tr(C^+) = Tr(A^-).
Lower bound on |E0|: block-diagonal trial gamma = P_- + 1(A<0) - 1(C>0) has Q+- = 0 and E = -Tr(A^-) - Tr(C^+).
(Unbounded A, C: apply to cut-off operators and take monotone limits; to be written out in the audit.)

## Proposition D001b (pair block is trace class for Gaussian null smearing, any transverse factor |H| <= 1, any m >= 0)
F(x) = exp(-sv^2 x^2/2), G(y) = exp(-su^2 y^2/2), sv, su > 0. For a > 0 > a' (and b > 0 > b'): (a-a')^2 >= a^2 + a'^2,
|a+a'| <= a + |a'|. So |B(k,k')| <= w(k) N(k,k') w(k') with w = exp(-d (sv^2 a^2 + su^2 b^2)), 0 < d < 1/2, and
|N| <= c (a+|a'|)/2 exp(-(1/2-d)(sv^2(a^2+a'^2) + su^2(b^2+b'^2))). Using int d^2p g(b) <= 4 pi |a| int_0^inf g(b) db,
both w (in L^2) and N (Hilbert-Schmidt) are finite, so ||B||_1 <= ||w||_2^2 ||N||_HS < infinity.
Transverse smearing is NOT needed for this step (H = 1 allowed).

## Consequences
1. Pair creation cannot make the unrestricted state-independent bound diverge: E0 is finite iff the particle-sector
   infimum -Tr(A^-) is finite. Pair coherence can only deepen the bound, and by at most 2||B||_1.
2. At fixed x_perp (no transverse smearing, the 2405.10228 DSNEC setting) the full-Fock bound is -infinity, and the
   divergence is purely many-particle: X006 finds Tr(A^-) exactly linear in the b-cutoff (1.03e-3 per 8 units of b,
   single spin) while ||B||_1 = 5.354e-3 and ||B||_2^2 stay fixed. Matches imported CPchk-3 (linear divergence in k-).
3. The sandwich is loose (X006, L=1: pair excess 8.4e-5 vs 2||B||_1 = 4.6e-3 in channel 0), so it proves finiteness,
   not the size of the pair effect. The pair effect itself is NUM: factor 1.62-1.72 per sector (X005/X006).

## Open
- Prove Tr(A^-) < infinity for 4D Gaussian smearing (L > 0). Numerics (X001/X003) converge; analytic proof OPEN (Q2).
- Literature: check whether finiteness of spacetime-smeared Dirac null energy is already known (Dawson-Fewster type
  arguments). Do not claim novelty until checked.
