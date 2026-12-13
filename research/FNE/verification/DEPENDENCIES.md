# FNE-V dependency graph (Claude lineage)

Each node is a claim. An edge X → Y means "Y uses X". Labels: [P] proven, [Ps] proven (sketch), [L] Lean-checked,
[CAS] computer algebra, [IV] interval arithmetic, [N] numerical, [R] refuted, [U] unsupported or open,
[X] not available for audit.

```mermaid
graph TD
  subgraph Foundations
    S1["CAS S1–S3: A Λ± A = (a/E) A"]
    L1["Lemma 1: exact spin decoupling [P]"]
    L1a["Cor 1a: one-copy kernels Q±, B [P]"]
    L2["Lemma 2: finite-dim quasi-free / BdG infimum [P]"]
    L2c["Lemma 2 continuum caveats: HS pair part, nested truncations"]
    L2p["Lemma 2': BCS product upper bound [P]; pair_eig_root, pair_gain_bound [L]"]
  end
  S1 --> L1 --> L1a
  L1a --> L2p
  L2 --> L2c

  subgraph DSNEC["DSNEC counterexample"]
    C2["cycle-1 C2: light-front one-particle form [P]"]
    E01["cycle-1 E01: position-space reproduction [N]"]
    CERT["CP084 two-bin certificate ≤ −1173005129/1.25e16 [IV ✔]"]
    SLATER["CP084 Slater sum → −∞; 8192 packets ≤ −1.81e-3 [P + IV]"]
    D2["2-D one-particle infimum −3.23533e-4 [N]"]
  end
  L1 --> C2
  C2 --> CERT
  E01 --> CERT
  CERT --> SLATER
  C2 --> D2

  subgraph Anisotropy["Missing-direction classification"]
    L3["Lemma 3: transverse averaging [P | uses D2]"]
    P4["Prop 4: reflected sheets, longitudinal missing ⇒ −∞ [Ps + N]"]
    CK4["Checkpoint 01 §4 'anisotropy subtlety' [R]"]
    C9["cycle-1 C9: missing transverse, Tr Q⁻ = ∞ [N + compression bound]"]
  end
  D2 --> L3
  L1a --> P4
  L3 --> CK4
  P4 --> CK4

  subgraph Temporal["Temporal regularity"]
    T5["Thm 5: ∫ω³|F|² = ∞ under (H) ⇒ unbounded [Ps]"]
    COR5["Gamma α ≤ 2, cusp, two-pole, box, S³: unbounded [Ps]"]
    H2["Checkpoint 01 §2.2: H² necessary [U: data fit H^{3/2}]"]
    A94["α = 9/4 control: N2 = ∞, IW finite [N]; boundedness [U]"]
    RANK4["Checkpoint 01 §2.1: rank-4 covariance not sufficient [confirmed via T5]"]
  end
  L2p --> T5
  L1a --> T5
  T5 --> COR5
  COR5 --> RANK4
  COR5 --> H2
  A94 --> H2

  subgraph Mass["Large mass"]
    SHELL["Campaign II F3c/F3d: thin-shell states ~ exp(−c m²) [N, mp]"]
    ISO["V03: isotropic 4-D particle λ_min(m) [N]"]
    CAL["V03: m=0 calibration −2.21928e-5 vs −2.2132e-5 [N]"]
    QRT["Checkpoint 01 §3.2: particle backflow ~ exp(−c m⁴), m=2 value −6.01e-18 [R]"]
    XOV["Checkpoint 01 §3.2: pair dominates for mσ ≳ 1 [R: pairs ≈ 1% at m = 2]"]
    BDG["V03d: independent full BdG; pair extra matches the checkpoint at m = 0, 1, 2 [N]"]
  end
  L1a --> ISO
  CAL --> ISO
  SHELL --> QRT
  ISO --> QRT
  QRT --> XOV
  BDG --> XOV
  L2 --> BDG

  subgraph CP085["CP085 energy-constrained bound"]
    L7["Lemma 7: K + Q ≥ 0, an exact identity [P + N]"]
    C85["CP085: ⟨S_v⟩ ≥ −C*√(N P_u/L_u)/L_v³, C* = 0.0229800022507 [verified]"]
    E05["cycle-1 E05: optimum 2√S = 3.437e-4, 66.9× below C* [N]"]
  end
  L7 --> C85
  L1 --> C85
  E05 --> C85

  subgraph Resources
    P6["Prop 6: moment family needs p ≥ α [P; moment_family L]"]
    MR["Checkpoint 01 §4: only ⟨H^p⟩, p ≥ 3, restores [necessity P; sufficiency U]"]
  end
  P6 --> MR

  subgraph Missing["Not available to this audit"]
    X1["FNE-001–014 [X]"]
    X2["G01–G04 [X]"]
    X3["CII-04 fluctuation and joint-noise theorems [X]"]
    X4["universal generalization checkpoint [X]"]
    X5["Gaussian rank classification, fixed-energy and energy-moment theorems (source text) [X]"]
  end
```
