# CP41 pre-registration addendum — E311 SI mapping (written before E311 ran)

Written 2026-12-08, after E308–E310 ran and **before any E311 code was executed**. The main pre-registration (`CP41_preregistration.md`, commit 7612cb2) is unchanged. It left three SI parameters of E311e open, and this file fixes them without changing any threshold.

**Scaling (derived).** The E311 model runs in units m_s = 1, R₀ = 1, U₀ = 1, so the time unit is τ = √(m_s R₀²/U₀). With p = aT⁴/3, U₀/m_s = pR/Σ, and a model load power P̂ maps to

  P/m_s = P̂ · (p/Σ)^{3/2} · R^{1/2}.

**Fixed for the E311e verdict**
- T = 2000 K, so p = 4.03e-3 Pa.
- R = 1 m.
- Σ = 1.6e-3 kg/m²: a 1 μm carbon-fibre-class film. The 5 GPa stress-limited thickness pR/(2σ_y) ≈ 4e-13 m is sub-atomic, so the film floor sets Σ.
- Swing |δR|/R ≤ 0.01, because the area strain 2δR/R must stay ≤ 2 % (*recalled* CF failure strain about 1.5–2 %).
- Model P̂ is the steady load power of the best arm with its amplitude clipped to the swing limit, using P ∝ A² in the linear regime.

**Also reported, not the verdict**
- T = 6.5e4 K.
- Σ from 7.6e-7 kg/m² (a graphene monolayer, *recalled*) up to 0.1 kg/m².
- R from 0.1 m to 100 m.

**Known limitation, stated in advance.** The registered model has no elastic shell stiffness: its stiffness comes from the gas and the controlled prestress. An elastic breathing mode with ω = √(2E/(ρ(1−ν)))/R raises the frequency, so P/m scales up by ω_elastic/ω_model. This is computed as a labelled sensitivity. It is not part of the verdict, and it may exceed 1 W/kg.
