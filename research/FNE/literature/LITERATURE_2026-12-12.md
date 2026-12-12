# FNE literature record (cycle 1, 2026-12-12)

Access labels:
- **READ**: full text read in this cycle.
- **ABSTRACT**: arXiv abstract page fetched and read in this cycle (arxiv.org); full text not read.
- **RECALLED**: from background knowledge only; not checked in this cycle. Do not cite as verified.
- **REPO**: material inside this repository (other lineages), read in this cycle.

No citation counts or citing-paper lists could be obtained: INSPIRE, Semantic Scholar and Google Scholar are not reachable from this environment. The dependency audit (FNE-05) is therefore limited to arXiv full-text search hits (below). This is a stated limitation, not a finding.

## Primary target

| Ref | Label | Notes |
|---|---|---|
| D. Fragoso, L. Guo, "The fermionic double smeared null energy condition", arXiv:2405.10228v2 (2 Jul 2025) | **READ** (all 15 pp., uploaded PDF) | Smearing in x+ and x- at fixed transverse point (Eq. 24, "all the other inputs to zero"). Main results: Eq. 46 (massive), Eq. 50 (massless Gaussian, -1/(96 pi^4 sigma_+^3 sigma_-) in their Gaussian convention, i.e. -1/(96 pi^3) for unit-SD normalized densities; FNE-E03 re-derives this mapping). Proof issues confirmed in this cycle: domain threshold ab >= m^2 printed (should be m^2/4 from Eq. 42); A = (1-L)/2 has eigenvalues {0,0,1,1}, not {0,0,2,2} as stated after Eq. 12 (harmless to the structure, as A is used through B with B^dag B = A). The paper's own Section 2 already shows one-direction smearing is trivial. |

## Lineage material (REPO)

| Item | Label | Notes |
|---|---|---|
| ERNEST flagship-01 CP084 (`origin/ernest/flagship-01-cp084`, research/ERNEST/flagship-01/cp084/) README, PREREG, audit.json, reproduce.sh | **REPO** | Claimed counterexample: two a-bins, Slater sum over b-bins, both-null-direction massless version, proof audit. Reproduced independently in FNE-E01. |
| CP084 independent-check report (uploaded PDF, 3 pp.) | **READ** | Confirms CP084 numbers; flags the u-direction c-number divergence for mu_+ < 0 as tentative. |
| CP085 README (energy-constrained bound C* = 0.0229800022507) | **REPO** (README head only) | Claims \|S_v\| <= C* sqrt(N P_u / L_u) / L_v^3 including pair terms. Proof NOT audited in this cycle. FNE-E05 numbers are consistent with it and show it is not sharp in the particle sector (factor ~67). |
| CP086–CP089 README heads | **REPO** (heads only) | Curved optical transport, conformal obstruction, spherical pulses. These are outside FNE-01 scope and were not audited. |

## Quantum energy inequality background

| Ref | Label | Relevance |
|---|---|---|
| C. J. Fewster, T. A. Roman, "Null energy conditions in quantum field theory", gr-qc/0209036 (PRD 67, 044003, 2003; erratum PRD 80, 069903) | **ABSTRACT** | Scalar: no QI along null geodesics in 4D; **but** the null-contracted stress tensor averaged over a timelike worldline DOES obey a QI (massive and massless, any globally hyperbolic spacetime). FNE-E04(A) shows the free-Dirac analogue fails, in one-particle states. |
| C. J. Fewster, B. Mistry, "Quantum Weak Energy Inequalities for the Dirac field in Flat Spacetime", gr-qc/0307098 | **ABSTRACT** | Explicit Dirac QWEI for T_00 along timelike curves. Methodological ancestor of 2405.10228. Concerns energy density, not null energy. |
| C. J. Fewster, R. Verch, "A Quantum Weak Energy Inequality for Dirac fields in curved spacetime", math-ph/0105027 | **ABSTRACT** | Dirac/Majorana QWEIs (energy density, timelike curves) in 4D globally hyperbolic spacetimes. Not a null-energy result. |
| S. P. Dawson, C. J. Fewster, gr-qc/0604106; S. P. Dawson, gr-qc/0508058; C. J. Smith, 0705.2203 | **ABSTRACT-LIST** (titles via arXiv search) | Further Dirac energy-density QEIs. Titles show none is a null-energy inequality; abstracts not read. |
| D. N. Vollick, "Negative Energy Density States for the Dirac Field in Flat Spacetime", gr-qc/9806064 | **ABSTRACT** | Superpositions of two single-electron states give energy density unbounded below pointwise; scalar QIs still satisfied by them. Single-particle negativity for Dirac is therefore not new as a phenomenon; the FNE results concern smeared null energy and its scaling. |
| L. H. Ford, A. D. Helfer, T. A. Roman, "Spatially Averaged Quantum Inequalities Do Not Exist in Four-Dimensional Spacetime", gr-qc/0208045 | **ABSTRACT** | Scalar; spatial (fixed-time) averaging fails. Relevant to the open spatial-smearing case in the FNE classification table. |
| J. R. Fliss, B. Freivogel, "Semi-local Bounds on Null Energy in QFT", 2108.06068 | **ABSTRACT** | Proposes dSNEC; light-sheet smearing alone insufficient; transition at correlation length. |
| J. R. Fliss, B. Freivogel, E.-A. Kontou, "The double smeared null energy condition", 2111.05772 | **ABSTRACT** | Rigorous scalar DSNEC from worldvolume bounds (free fields, Minkowski). Whether the scalar proof smears transversally was NOT checked (abstract only). Needed next cycle. |
| E.-A. Kontou, "Wormhole restrictions from quantum energy inequalities", 2405.05963 | **ABSTRACT** | Applies DSNEC (doubled smeared) to a wormhole. If it uses a fermionic DSNEC, it is a dependent work; abstract does not say. Classified "partial/unknown" pending full text. |
| C. J. Fewster, J. Thompson, 2301.01698; C. J. Fewster, M. J. Pfenning, math-ph/0602042 | **ABSTRACT** | Scalar worldline QEIs and local covariance. Background only. |
| B. Freivogel, D. Krommydas, "The smeared null energy condition", JHEP 2018(12):067 | **RECALLED** (cited in 2405.10228 ref. [10]) | SNEC. Not checked. |
| Light-front quantization: good/bad components, with the good component psi_+ the independent field normalized on the null plane | **RECALLED** (textbook light-front QCD material) | FNE-01's reduction (Sec. 2 of the report) is derived from scratch and checked numerically, so it does not depend on this recollection. |

## arXiv searches run (2026-12-12, arxiv.org/search, all fields)

| Query | Hits | Relevant hits |
|---|---|---|
| "fermionic smeared null energy condition" | 1 | 2405.10228 only |
| "double smeared null energy condition" | 4 | 2405.10228, 2405.05963, 2111.05772, 2108.06068 |
| "Dirac null energy quantum inequality" | 0 | none |
| "quantum null energy inequality Dirac" | 0 | none |
| "null energy timelike worldline fermion" | 0 | none |
| "negative null energy fermion" | 3 | none relevant |
| "quantum weak energy inequalities Dirac field" | 5 | listed above |
| "negative energy density Dirac field single particle" | 3 | gr-qc/9806064 |
| "spatially averaged quantum inequalities" | 10 | gr-qc/0208045, gr-qc/0109061 (Borde–Ford–Roman, title only) |

A zero-hit search is weak evidence of absence, since arXiv's search matches its own metadata fields. It is recorded, not promoted to an originality claim.
