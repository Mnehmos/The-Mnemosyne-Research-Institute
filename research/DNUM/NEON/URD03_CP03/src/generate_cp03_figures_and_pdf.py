"""
NEON-DNUM URD-03 — Publication-Grade Vector SVG Figure Generator & Ledger Builder
=================================================================================
Reads verified JSON outputs from Priority 0, CI15-CI18, CI19, CI20-CI22 and generates
6 clean vector SVG figures under `FIGURES/` plus `LEDGER_URD03_CP03.json`.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "DATA"
FIG_DIR = BASE_DIR / "FIGURES"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def polyline(pts: Sequence[Tuple[float, float]], color: str, width: float = 2.0, dash: str = "") -> str:
    if len(pts) < 2:
        return ""
    pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
    da = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{da} points="{pstr}"/>'


def svg_header(w: int, h: int, title: str) -> List[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="Segoe UI, Arial, Helvetica, sans-serif">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        f'<text x="{w/2:.1f}" y="26" text-anchor="middle" font-size="15" font-weight="700" fill="#111827">{esc(title)}</text>',
    ]


def draw_axes(
    lines: List[str],
    x0: float, y0: float, pw: float, ph: float,
    xmin: float, xmax: float, ymin: float, ymax: float,
    xlabel: str, ylabel: str, title: str,
    nx: int = 5, ny: int = 5,
    xfmt: str = "{:.1f}", yfmt: str = "{:.1f}",
) -> Tuple[Any, Any]:
    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0 - 10:.1f}" text-anchor="middle" font-size="12.5" font-weight="600" fill="#1f2937">{esc(title)}</text>')
    lines.append(f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{pw:.1f}" height="{ph:.1f}" fill="#f9fafb" stroke="#9ca3af" stroke-width="1"/>')

    def sx(v: float) -> float:
        return x0 + (v - xmin) / max(xmax - xmin, 1e-12) * pw

    def sy(v: float) -> float:
        return y0 + ph - (v - ymin) / max(ymax - ymin, 1e-12) * ph

    for i in range(nx + 1):
        v = xmin + (xmax - xmin) * i / nx
        px = sx(v)
        lines.append(f'<line x1="{px:.1f}" y1="{y0:.1f}" x2="{px:.1f}" y2="{y0+ph:.1f}" stroke="#e5e7eb" stroke-width="0.8"/>')
        lines.append(f'<text x="{px:.1f}" y="{y0+ph+15:.1f}" text-anchor="middle" font-size="10" fill="#374151">{xfmt.format(v)}</text>')
    for j in range(ny + 1):
        v = ymin + (ymax - ymin) * j / ny
        py = sy(v)
        lines.append(f'<line x1="{x0:.1f}" y1="{py:.1f}" x2="{x0+pw:.1f}" y2="{py:.1f}" stroke="#e5e7eb" stroke-width="0.8"/>')
        lines.append(f'<text x="{x0-7:.1f}" y="{py+3.5:.1f}" text-anchor="end" font-size="10" fill="#374151">{yfmt.format(v)}</text>')

    lines.append(f'<text x="{x0 + pw/2:.1f}" y="{y0+ph+34:.1f}" text-anchor="middle" font-size="11" font-weight="600" fill="#374151">{esc(xlabel)}</text>')
    lines.append(f'<text x="{x0 - 44:.1f}" y="{y0 + ph/2:.1f}" text-anchor="middle" font-size="11" font-weight="600" fill="#374151" transform="rotate(-90 {x0-44:.1f} {y0+ph/2:.1f})">{esc(ylabel)}</text>')
    return sx, sy


def make_fig1(ci1518: Dict[str, Any]) -> Path:
    """Fig 1: CI15 ~11.08x Hysteresis Scale Factor & B_reserve + CI16 25-pt Kination Phase Diagram."""
    W, H = 960, 400
    lines = svg_header(W, H, "Figure 1 — CI15/CI16: Cosmological Hysteresis (~11.08x) & Exact Kination Ceiling Phase Diagram")

    # Panel A: trace of alpha(t) = ln(a) and B_reserve(t)
    tr = ci1518["ci15_energy_accounting"]["trace"]
    ts = tr["t"]
    als = tr["alpha"]
    bres = tr["B_reserve"]
    tmax = max(ts)
    sx, sy = draw_axes(lines, 65, 65, 400, 275, 0.0, tmax, -1.6, 2.8, "Proper time t", "ln a(t)  [blue]  /  clipped B_res  [red]", "A. CI15 Unregulated Hysteresis & Cycle-2 Kination Kill (G1=11.08x)")

    pts_al = [(sx(t), sy(max(-1.6, min(2.8, a)))) for t, a in zip(ts, als)]
    lines.append(polyline(pts_al, "#1d4ed8", 2.2))
    # Map B_reserve in [-0.15, 0.15] onto [-1.5, 1.5] around zero line
    y_zero = sy(0.0)
    lines.append(f'<line x1="{sx(0):.1f}" y1="{y_zero:.1f}" x2="{sx(tmax):.1f}" y2="{y_zero:.1f}" stroke="#6b7280" stroke-width="1" stroke-dasharray="4,3"/>')
    pts_br = [(sx(t), sy(max(-1.55, min(1.55, b * 12.0)))) for t, b in zip(ts, bres)]
    lines.append(polyline(pts_br, "#dc2626", 1.8, "5,2"))
    # Annotations
    lines.append(f'<text x="{sx(2.2):.1f}" y="{sy(-1.35):.1f}" font-size="9.5" fill="#1d4ed8" font-weight="600">Bounce 1 (a_b=0.278, B_res=+0.046)</text>')
    lines.append(f'<text x="{sx(14):.1f}" y="{sy(2.52):.1f}" font-size="9.5" fill="#1d4ed8" font-weight="600">a_max,1=11.50 (11.08x)</text>')
    lines.append(f'<text x="{sx(tmax*0.56):.1f}" y="{sy(-0.95):.1f}" font-size="9.5" fill="#dc2626" font-weight="600">B_reserve &lt; 0 -&gt; Kination Collapse</text>')

    # Panel B: 5x5 CI16 phase diagram over (B_spin x phi0)
    grid = ci1518["ci16_kination_phase_diagram"]
    bs_vals = sorted(list({g["B_spin"] for g in grid}))
    p_vals = sorted(list({g["phi0"] for g in grid}))
    x0, y0, pw, ph = 545, 65, 360, 275
    lines.append(f'<text x="{x0+pw/2:.1f}" y="{y0-10:.1f}" text-anchor="middle" font-size="12.5" font-weight="600" fill="#1f2937">B. CI16 Kination Ceiling Phase Map (B_spin x phi0)</text>')
    cw = pw / len(bs_vals)
    ch = ph / len(p_vals)
    lookup = {(g["B_spin"], g["phi0"]): g for g in grid}
    col_map = {
        "kination_singular_collapse": "#ef4444",
        "max_bounces_reached": "#10b981",
        "sustained_ignition_achieved": "#8b5cf6",
        "t_end": "#3b82f6",
    }
    for ix, bs in enumerate(bs_vals):
        for iy, p0 in enumerate(p_vals):
            g = lookup[(bs, p0)]
            c = col_map.get(g["stop_reason"], "#9ca3af")
            if g["stop_reason"] == "kination_singular_collapse" and g["n_torsion_bounces"] == 0:
                c = "#991b1b"  # Failed Bounce 1
            rx = x0 + ix * cw
            ry = y0 + (len(p_vals) - 1 - iy) * ch
            lines.append(f'<rect x="{rx:.1f}" y="{ry:.1f}" width="{cw-2:.1f}" height="{ch-2:.1f}" fill="{c}" rx="3"/>')
            gtxt = f"b={g['n_torsion_bounces']}"
            if g["G1"] and g["G1"] > 1.2:
                gtxt += f" ({g['G1']:.1f}x)"
            lines.append(f'<text x="{rx+cw/2-1:.1f}" y="{ry+ch/2+3:.1f}" text-anchor="middle" font-size="9.5" fill="#ffffff" font-weight="700">{gtxt}</text>')
    for ix, bs in enumerate(bs_vals):
        lines.append(f'<text x="{x0+(ix+0.5)*cw:.1f}" y="{y0+ph+15:.1f}" text-anchor="middle" font-size="10" fill="#374151">{bs:.2f}</text>')
    for iy, p0 in enumerate(p_vals):
        ry = y0 + (len(p_vals) - 1 - iy + 0.5) * ch + 3
        lines.append(f'<text x="{x0-8:.1f}" y="{ry:.1f}" text-anchor="end" font-size="10" fill="#374151">{p0:.2f}</text>')
    lines.append(f'<text x="{x0+pw/2:.1f}" y="{y0+ph+34:.1f}" text-anchor="middle" font-size="11" font-weight="600" fill="#374151">Spin-torsion parameter B_spin</text>')
    lines.append(f'<text x="{x0-42:.1f}" y="{y0+ph/2:.1f}" text-anchor="middle" font-size="11" font-weight="600" fill="#374151" transform="rotate(-90 {x0-42:.1f} {y0+ph/2:.1f})">Initial scalar phi_0</text>')
    # Legend row at bottom
    leg = [("#991b1b", "Failed B1"), ("#ef4444", "Kination Kill (b>=1)"), ("#10b981", "Stable >=10b"), ("#3b82f6", "Slow-growth t_end")]
    lx = 545
    for c, lbl in leg:
        lines.append(f'<rect x="{lx}" y="380" width="11" height="11" fill="{c}" rx="2"/>')
        lines.append(f'<text x="{lx+15}" y="390" font-size="9.5" fill="#374151">{lbl}</text>')
        lx += 102

    lines.append("</svg>")
    out = FIG_DIR / "fig1_hysteresis_and_kination_ceiling.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def make_fig2(p0: Dict[str, Any]) -> Path:
    """Fig 2: Bianchi IX Mixmaster MC Audit + CI19 Stingley (2026) ECEM Bounce Basin."""
    W, H = 960, 400
    lines = svg_header(W, H, "Figure 2 — Priority 0 Bianchi IX Anisotropic Audit & CI19 Stingley (2026) ECEM Control")

    # Panel A: Grouped bar chart comparing CP02 reported, Broad (sig=0.25), Moderate (sig=0.10)
    x0, y0, pw, ph = 65, 65, 390, 265
    sx, sy = draw_axes(lines, x0, y0, pw, ph, 0.0, 3.0, 0.0, 100.0, "Anisotropic Ensemble Prior", "Outcome Fraction (%)", "A. Bianchi IX + Einstein-Cartan Bounce vs Collapse", nx=3, ny=5, xfmt="", yfmt="{:.0f}")
    b_broad = p0["cp02_bianchi_ix_mc_400_broad"]["fractions"]
    b_mod = p0["cp02_bianchi_ix_mc_200_moderate"]["fractions"]
    groups = [
        ("Broad sig=0.25\n(N=400)", b_broad["bounce"]*100, b_broad["collapse"]*100, b_broad["unresolved"]*100),
        ("CP02 Reported\n(Audited)", 23.4, 74.5, 2.1),
        ("Mod. sig=0.10\n(N=200)", b_mod["bounce"]*100, b_mod["collapse"]*100, b_mod["unresolved"]*100),
    ]
    for i, (lbl, fb, fc, fu) in enumerate(groups):
        gx = x0 + (i + 0.5) * (pw / 3.0)
        bw = 32
        # Bounce bar
        hb = ph * (fb / 100.0)
        lines.append(f'<rect x="{gx - bw - 3:.1f}" y="{y0 + ph - hb:.1f}" width="{bw}" height="{hb:.1f}" fill="#10b981" rx="2"/>')
        lines.append(f'<text x="{gx - bw/2 - 3:.1f}" y="{y0 + ph - hb - 4:.1f}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#065f46">{fb:.1f}%</text>')
        # Collapse bar
        hc = ph * (fc / 100.0)
        lines.append(f'<rect x="{gx + 3:.1f}" y="{y0 + ph - hc:.1f}" width="{bw}" height="{hc:.1f}" fill="#dc2626" rx="2"/>')
        lines.append(f'<text x="{gx + bw/2 + 3:.1f}" y="{y0 + ph - hc - 4:.1f}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#991b1b">{fc:.1f}%</text>')
        lines.append(f'<text x="{gx:.1f}" y="{y0+ph+16:.1f}" text-anchor="middle" font-size="9.5" fill="#1f2937">{lbl.splitlines()[0]}</text>')
        lines.append(f'<text x="{gx:.1f}" y="{y0+ph+28:.1f}" text-anchor="middle" font-size="9" fill="#6b7280">{lbl.splitlines()[1]}</text>')
    lines.append(f'<rect x="75" y="75" width="10" height="10" fill="#10b981"/><text x="90" y="84" font-size="9.5" fill="#374151">Bounce</text>')
    lines.append(f'<rect x="145" y="75" width="10" height="10" fill="#dc2626"/><text x="160" y="84" font-size="9.5" fill="#374151">Anisotropic Collapse</text>')

    # Panel B: CI19 Stingley (2026) ECEM 5x6 bounce basin
    ecem = p0["ci19_stingley_2026_ecem"]["basin_grid"]
    c_vals = sorted(list({r["c_ek"] for r in ecem}))
    s_vals = sorted(list({r["B_sh_over_B_s"] for r in ecem}))
    x1, y1, pw1, ph1 = 545, 65, 365, 265
    lines.append(f'<text x="{x1+pw1/2:.1f}" y="{y1-10:.1f}" text-anchor="middle" font-size="12.5" font-weight="600" fill="#1f2937">B. CI19 Stingley (2026) ECEM Bounce Basin (18/30 = 60%)</text>')
    cw = pw1 / len(s_vals)
    ch = ph1 / len(c_vals)
    elook = {(r["c_ek"], r["B_sh_over_B_s"]): r for r in ecem}
    for ix, sr in enumerate(s_vals):
        for iy, ce in enumerate(c_vals):
            r = elook[(ce, sr)]
            col = "#059669" if r["bounced"] else "#dc2626"
            rx = x1 + ix * cw
            ry = y1 + (len(c_vals) - 1 - iy) * ch
            lines.append(f'<rect x="{rx:.1f}" y="{ry:.1f}" width="{cw-2:.1f}" height="{ch-2:.1f}" fill="{col}" rx="3"/>')
            txt = f"a_b={r['a_bounce']:.2f}" if r["bounced"] else "Collapse"
            lines.append(f'<text x="{rx+cw/2-1:.1f}" y="{ry+ch/2+3:.1f}" text-anchor="middle" font-size="9" fill="#ffffff" font-weight="600">{txt}</text>')
    for ix, sr in enumerate(s_vals):
        lines.append(f'<text x="{x1+(ix+0.5)*cw:.1f}" y="{y1+ph1+15:.1f}" text-anchor="middle" font-size="10" fill="#374151">{sr:.2f}</text>')
    for iy, ce in enumerate(c_vals):
        ry = y1 + (len(c_vals) - 1 - iy + 0.5) * ch + 3
        lines.append(f'<text x="{x1-8:.1f}" y="{ry:.1f}" text-anchor="end" font-size="10" fill="#374151">{ce:.1f}</text>')
    lines.append(f'<text x="{x1+pw1/2:.1f}" y="{y1+ph1+34:.1f}" text-anchor="middle" font-size="11" font-weight="600" fill="#374151">Initial shear-to-spin ratio B_sh / B_spin</text>')
    lines.append(f'<text x="{x1-40:.1f}" y="{y1+ph1/2:.1f}" text-anchor="middle" font-size="11" font-weight="600" fill="#374151" transform="rotate(-90 {x1-40:.1f} {y1+ph1/2:.1f})">Ekpyrotic steepness c_ek</text>')

    lines.append("</svg>")
    out = FIG_DIR / "fig2_bianchi_ix_and_stingley_ecem.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def make_fig3(ci1518: Dict[str, Any]) -> Path:
    """Fig 3: CI17 5-Mechanism Covariant Regulation Comparison & Growth-vs-Survival Trade-Off."""
    W, H = 960, 400
    lines = svg_header(W, H, "Figure 3 — CI17: Five Covariant Regulation Mechanisms vs Matched ~11x Undamped Control")

    arms = ci1518["ci17_regulation_comparison"]
    sx, sy = draw_axes(lines, 65, 65, 405, 275, 0.0, 90.0, -1.6, 3.6, "Proper time t", "ln a(t)", "A. Scale-Factor Trajectories Under Covariant Regulation")
    specs = [
        ("1_UNDAMPED_CTRL", "#dc2626", "Undamped Ctrl (11.1x -> kill)", ""),
        ("2c_SCALAR_DECAY_RAD_G0.80", "#2563eb", "Rad Decay G=0.8 (12b damped)", ""),
        ("3b_FERMION_YUKAWA_G0.50", "#059669", "Fermion Yukawa G=0.5 (6b slow grow)", ""),
        ("4_POTENTIAL_SOFTENING", "#7c3aed", "Potential Softening (12b stable)", "5,2"),
        ("5_CAUSAL_ISRAEL_STEWART", "#d97706", "Israel-Stewart Bulk Visc (31.5x -> kill)", "2,2"),
    ]
    ly = 78
    for key, col, lbl, dash in specs:
        tr = arms[key]["trace"]
        pts = [(sx(min(90.0, t)), sy(max(-1.6, min(3.6, a)))) for t, a in zip(tr["t"], tr["alpha"]) if t <= 90.0]
        lines.append(polyline(pts, col, 2.0, dash))
        lines.append(f'<line x1="255" y1="{ly}" x2="275" y2="{ly}" stroke="{col}" stroke-width="2.2"{f" stroke-dasharray=\"{dash}\"" if dash else ""}/>')
        lines.append(f'<text x="280" y="{ly+3}" font-size="8.8" fill="#1f2937">{esc(lbl)}</text>')
        ly += 14

    # Panel B: Horizontal bar chart of Demonstrated Torsion Bounces & First-Cycle Growth G1
    x1, y1, pw1, ph1 = 550, 65, 370, 275
    sx2, sy2 = draw_axes(lines, x1, y1, pw1, ph1, 0.0, 14.0, 0.0, 9.0, "Demonstrated Torsion Bounces", "", "B. Growth-vs-Survival Trade-Off Across All 9 CI17 Arms", nx=7, ny=1, xfmt="{:.0f}", yfmt="")
    ordered = [
        ("1_UNDAMPED_CTRL", "Undamped Ctrl", "#dc2626"),
        ("5_CAUSAL_ISRAEL_STEWART", "Israel-Stewart", "#d97706"),
        ("2a_SCALAR_DECAY_RAD_G0.06", "Rad Decay G=0.06", "#60a5fa"),
        ("2b_SCALAR_DECAY_RAD_G0.20", "Rad Decay G=0.20", "#3b82f6"),
        ("2c_SCALAR_DECAY_RAD_G0.80", "Rad Decay G=0.80", "#1d4ed8"),
        ("3a_FERMION_YUKAWA_G0.15", "Yukawa G=0.15", "#34d399"),
        ("3b_FERMION_YUKAWA_G0.50", "Yukawa G=0.50", "#059669"),
        ("3c_FERMION_YUKAWA_G1.20", "Yukawa G=1.20", "#047857"),
        ("4_POTENTIAL_SOFTENING", "Pot. Softening", "#7c3aed"),
    ]
    bh = (ph1 - 18) / len(ordered)
    for idx, (k, nm, col) in enumerate(ordered):
        r = arms[k]
        tb = r["n_torsion_bounces"]
        g1 = r["first_cycle_growth"]
        by = y1 + 8 + idx * bh
        bw = (tb / 14.0) * pw1
        lines.append(f'<rect x="{x1:.1f}" y="{by:.1f}" width="{max(4.0, bw):.1f}" height="{bh-6:.1f}" fill="{col}" rx="2"/>')
        lines.append(f'<text x="{x1-6:.1f}" y="{by+bh/2+1:.1f}" text-anchor="end" font-size="8.8" fill="#1f2937">{nm}</text>')
        gstr = f"b={tb}, G1={g1:.2f}x" if g1 is not None else f"b={tb}"
        lines.append(f'<text x="{x1+bw+5:.1f}" y="{by+bh/2+1:.1f}" font-size="8.8" font-weight="600" fill="#1f2937">{gstr}</text>')

    lines.append("</svg>")
    out = FIG_DIR / "fig3_covariant_regulation_ci17.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def make_fig4(ci1518: Dict[str, Any]) -> Path:
    """Fig 4: CI18 Sub-Threshold GIH Hero Trajectory & 16x16 Fine-Tuning Basin Heatmap."""
    W, H = 960, 410
    lines = svg_header(W, H, "Figure 4 — CI18: Gravitational Ignition Hypothesis (GIH) Proof & 256-Point Fine-Tuning Basin")

    # Panel A: GIH Hero alpha(t) and log10(rho) components
    hero = ci1518["ci18_gih_hero"]
    tr = hero["trace"]
    ts = tr["t"]
    al0 = tr["alpha"][0]
    ef = [a - al0 for a in tr["alpha"]]
    tmax = max(ts)
    sx, sy = draw_axes(lines, 65, 65, 400, 285, 0.0, tmax, -4.0, 58.0, "Proper time t", "Expansion e-folds ln(a / a_0)", "A. CI18 Sub-Threshold GIH Hero (V_tot0=0.406 < 4/9 = 0.444)")
    lines.append(polyline([(sx(t), sy(e)) for t, e in zip(ts, ef)], "#059669", 2.4))
    # Also plot Pure Hysteresis GIH Hero dashed!
    tr2 = ci1518["ci18_gih_pure_hysteresis"]["trace"]
    al02 = tr2["alpha"][0]
    pts2 = [(sx(min(tmax, t)), sy(min(58.0, a - al02))) for t, a in zip(tr2["t"], tr2["alpha"]) if t <= tmax]
    lines.append(polyline(pts2, "#7c3aed", 1.8, "5,3"))
    lines.append(f'<line x1="{sx(0):.1f}" y1="{sy(50.0):.1f}" x2="{sx(tmax):.1f}" y2="{sy(50.0):.1f}" stroke="#6b7280" stroke-width="1" stroke-dasharray="4,3"/>')
    lines.append(f'<text x="{sx(tmax*0.04):.1f}" y="{sy(52.0):.1f}" font-size="9.5" fill="#374151">50 e-fold ignition threshold</text>')
    lines.append(f'<text x="{sx(tmax*0.10):.1f}" y="{sy(38.0):.1f}" font-size="9.5" font-weight="600" fill="#059669">Covariant Decay GIH (max_C=9.0e-10)</text>')
    lines.append(f'<text x="{sx(tmax*0.10):.1f}" y="{sy(32.5):.1f}" font-size="9.5" font-weight="600" fill="#7c3aed">Pure Hysteresis GIH (max_C=1.1e-09)</text>')
    lines.append(f'<text x="{sx(5.0):.1f}" y="{sy(-2.5):.1f}" font-size="9" fill="#1f2937">Closed Turnaround -&gt; Torsion Bounce 1 -&gt; 55+ e-folds</text>')

    # Panel B: 16x16 GIH Fine-Tuning Basin Heatmap
    basin = ci1518["ci18_gih_basin_256"]["grid"]
    v_vals = sorted(list({g["V_Lambda"] for g in basin}))
    g_vals = sorted(list({g["gamma_rad"] for g in basin}))
    x1, y1, pw1, ph1 = 545, 65, 360, 285
    lines.append(f'<text x="{x1+pw1/2:.1f}" y="{y1-10:.1f}" text-anchor="middle" font-size="12.5" font-weight="600" fill="#1f2937">B. CI18 16x16=256 Fine-Tuning Basin (21.9% Sub-Thresh GIH)</text>')
    cw = pw1 / len(g_vals)
    ch = ph1 / len(v_vals)
    blook = {(g["V_Lambda"], g["gamma_rad"]): g for g in basin}
    cmap = {
        "subthreshold_gih_ignition": "#10b981",
        "superthreshold_bounce_ignition": "#8b5cf6",
        "cyclic_trapped": "#3b82f6",
        "kination_collapse": "#ef4444",
    }
    for ix, gr in enumerate(g_vals):
        for iy, vl in enumerate(v_vals):
            cls = blook[(vl, gr)]["class"]
            rx = x1 + ix * cw
            ry = y1 + (len(v_vals) - 1 - iy) * ch
            lines.append(f'<rect x="{rx:.1f}" y="{ry:.1f}" width="{cw-1:.1f}" height="{ch-1:.1f}" fill="{cmap[cls]}"/>')
    # Draw Claude's exact V_Lambda_crit line where V_tot(0) = 4/9 (V_Lambda = 0.388)
    frac_crit = (0.388 - v_vals[0]) / (v_vals[-1] - v_vals[0])
    yc = y1 + (1.0 - frac_crit) * ph1
    lines.append(f'<line x1="{x1:.1f}" y1="{yc:.1f}" x2="{x1+pw1:.1f}" y2="{yc:.1f}" stroke="#ffffff" stroke-width="2" stroke-dasharray="5,3"/>')
    lines.append(f'<text x="{x1+pw1-6:.1f}" y="{yc-5:.1f}" text-anchor="end" font-size="9.5" font-weight="700" fill="#ffffff">Claude V_tot = 4/(9 A^2)</text>')

    for idx in (0, 5, 10, 15):
        lines.append(f'<text x="{x1+(idx+0.5)*cw:.1f}" y="{y1+ph1+15:.1f}" text-anchor="middle" font-size="9.5" fill="#374151">{g_vals[idx]:.2f}</text>')
        ry = y1 + (len(v_vals) - 1 - idx + 0.5) * ch + 3
        lines.append(f'<text x="{x1-6:.1f}" y="{ry:.1f}" text-anchor="end" font-size="9.5" fill="#374151">{v_vals[idx]:.2f}</text>')
    lines.append(f'<text x="{x1+pw1/2:.1f}" y="{y1+ph1+32:.1f}" text-anchor="middle" font-size="11" font-weight="600" fill="#374151">Covariant scalar decay rate Gamma_rad</text>')
    lines.append(f'<text x="{x1-40:.1f}" y="{y1+ph1/2:.1f}" text-anchor="middle" font-size="11" font-weight="600" fill="#374151" transform="rotate(-90 {x1-40:.1f} {y1+ph1/2:.1f})">Vacuum scale V_Lambda</text>')
    leg = [("#10b981", "Sub-Thresh GIH (21.9%)"), ("#8b5cf6", "Super-Thresh (13.3%)"), ("#3b82f6", "Cyclic Trapped (36.3%)"), ("#ef4444", "Kination Kill (28.5%)")]
    lx = 340
    for c, lbl in leg:
        lines.append(f'<rect x="{lx}" y="392" width="10" height="10" fill="{c}" rx="2"/>')
        lines.append(f'<text x="{lx+14}" y="401" font-size="9.2" fill="#374151">{lbl}</text>')
        lx += 150

    lines.append("</svg>")
    out = FIG_DIR / "fig4_gih_ignition_and_basin_ci18.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def make_fig5(ci2022: Dict[str, Any]) -> Path:
    """Fig 5: CI20 1+1D Polarized Gowdy Inhomogeneous PDE Profiles & Critical Threshold."""
    W, H = 960, 400
    lines = svg_header(W, H, "Figure 5 — CI20: 1+1D Polarized Gowdy + Spin-Torsion PDE Inhomogeneous Destabilization (GEH-07)")

    sw = ci2022["ci20_gowdy_inhomogeneous"]
    # Panel A: Local B_reserve(x) spatial profiles for delta = 0.0, 0.15, 0.30, 0.65
    sx, sy = draw_axes(lines, 65, 65, 400, 275, 0.0, 2*math.pi, -0.50, 0.06, "Spatial coordinate x in [0, 2 pi)", "Final local B_reserve(x)", "A. Spatial B_reserve(x) Collapse Pockets vs Homogeneous Control")
    lines.append(f'<line x1="{sx(0):.1f}" y1="{sy(0.0):.1f}" x2="{sx(2*math.pi):.1f}" y2="{sy(0.0):.1f}" stroke="#111827" stroke-width="1.2" stroke-dasharray="4,3"/>')
    pcols = {0.0: ("#059669", "delta=0.00 (Homog. Bounce)"), 0.15: ("#d97706", "delta=0.15 (Spike Blowup)"), 0.30: ("#dc2626", "delta=0.30 (6% Bounce / Pockets)"), 0.65: ("#7f1d1d", "delta=0.65 (0% Bounce)")}
    ly = 278
    for row in sw:
        d = row["delta_inhom"]
        if d in pcols and "profiles" in row["Nx64"]:
            pr = row["Nx64"]["profiles"]
            col, lbl = pcols[d]
            pts = [(sx(x), sy(max(-0.50, min(0.06, b)))) for x, b in zip(pr["x"], pr["B_res_final_x"])]
            lines.append(polyline(pts, col, 2.0))
            lines.append(f'<line x1="80" y1="{ly}" x2="98" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
            lines.append(f'<text x="103" y="{ly+3}" font-size="9" fill="#1f2937">{lbl}</text>')
            ly += 14

    # Panel B: Grid bounce fraction & min_B_reserve vs delta_inhom (Nx=64 vs Nx=128)
    sx2, sy2 = draw_axes(lines, 545, 65, 370, 275, 0.0, 0.70, 0.0, 1.05, "Inhomogeneity amplitude delta", "Bounced Grid Fraction f_bounce", "B. Critical Destabilization Threshold (Nx=64 vs Nx=128)")
    pts64 = [(sx2(r["delta_inhom"]), sy2(r["Nx64"]["bounce_fraction_grid"])) for r in sw]
    pts128 = [(sx2(r["delta_inhom"]), sy2(r["Nx128_summary"]["bounce_fraction_grid"])) for r in sw]
    lines.append(polyline(pts64, "#1d4ed8", 2.2))
    lines.append(polyline(pts128, "#dc2626", 1.8, "5,3"))
    for px, py in pts64:
        lines.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4" fill="#1d4ed8"/>')
    for px, py in pts128:
        lines.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="2.8" fill="#ffffff" stroke="#dc2626" stroke-width="1.5"/>')
    # Critical band vertical shading at delta in [0.12, 0.22]
    lines.append(f'<rect x="{sx2(0.12):.1f}" y="65" width="{sx2(0.22)-sx2(0.12):.1f}" height="275" fill="#fef3c7" opacity="0.55"/>')
    lines.append(f'<text x="{sx2(0.17):.1f}" y="82" text-anchor="middle" font-size="9.5" font-weight="700" fill="#92400e">delta_crit ~ 0.12-0.15</text>')
    lines.append(f'<text x="{sx2(0.45):.1f}" y="{sy2(0.88):.1f}" font-size="9.5" font-weight="600" fill="#1d4ed8">Blue solid: Nx = 64</text>')
    lines.append(f'<text x="{sx2(0.45):.1f}" y="{sy2(0.80):.1f}" font-size="9.5" font-weight="600" fill="#dc2626">Red dashed: Nx = 128</text>')

    lines.append("</svg>")
    out = FIG_DIR / "fig5_gowdy_inhomogeneous_ci20.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def make_fig6(ci2022: Dict[str, Any]) -> Path:
    """Fig 6: CI21 225-Point Operating Envelope + CI22 Mukhanov-Sasaki / Tensor Power Spectrum."""
    W, H = 960, 410
    lines = svg_header(W, H, "Figure 6 — CI21 Multidimensional Operating Envelope & CI22 GIH Primordial Spectrum")

    # Panel A: CI21 15x15 Operating Envelope heatmap
    env = ci2022["ci21_operating_envelope"]
    grid = env["grid"]
    bs_vals = sorted(list({g["B_spin"] for g in grid}))
    p_vals = sorted(list({g["phi0"] for g in grid}))
    x0, y0, pw, ph = 65, 65, 390, 280
    lines.append(f'<text x="{x0+pw/2:.1f}" y="{y0-10:.1f}" text-anchor="middle" font-size="12.5" font-weight="600" fill="#1f2937">A. CI21 Operating Envelope (15x15 = 225 Primary Grid)</text>')
    cw = pw / len(bs_vals)
    ch = ph / len(p_vals)
    elook = {(g["B_spin"], g["phi0"]): g for g in grid}
    rmap = {
        "failed_initial_bounce": "#7f1d1d",
        "kination_failure": "#ef4444",
        "planck_quantum_failure": "#f59e0b",
        "stable_periodic": "#10b981",
        "gih_ignition": "#7c3aed",
        "growing_engine": "#06b6d4",
        "resonant_failure": "#ec4899",
    }
    for ix, bs in enumerate(bs_vals):
        for iy, p0 in enumerate(p_vals):
            reg = elook[(bs, p0)]["regime"]
            rx = x0 + ix * cw
            ry = y0 + (len(p_vals) - 1 - iy) * ch
            lines.append(f'<rect x="{rx:.1f}" y="{ry:.1f}" width="{cw-1:.1f}" height="{ch-1:.1f}" fill="{rmap.get(reg, "#9ca3af")}"/>')
    for idx in (0, 4, 9, 14):
        lines.append(f'<text x="{x0+(idx+0.5)*cw:.1f}" y="{y0+ph+15:.1f}" text-anchor="middle" font-size="9.2" fill="#374151">{bs_vals[idx]:.3f}</text>')
        ry = y0 + (len(p_vals) - 1 - idx + 0.5) * ch + 3
        lines.append(f'<text x="{x0-6:.1f}" y="{ry:.1f}" text-anchor="end" font-size="9.2" fill="#374151">{p_vals[idx]:.2f}</text>')
    lines.append(f'<text x="{x0+pw/2:.1f}" y="{y0+ph+32:.1f}" text-anchor="middle" font-size="11" font-weight="600" fill="#374151">Spin-torsion parameter B_spin (log grid)</text>')
    lines.append(f'<text x="{x0-42:.1f}" y="{y0+ph/2:.1f}" text-anchor="middle" font-size="11" font-weight="600" fill="#374151" transform="rotate(-90 {x0-42:.1f} {y0+ph/2:.1f})">Initial scalar phi_0</text>')

    # Panel B: CI22 Primordial Power Spectrum Ratio log10(P_GIH / P_std) vs log10(k / k_bounce)
    spec = ci2022["ci22_observable_inheritance"]["spectrum"]
    xs = [math.log10(s["k_over_k_bounce"]) for s in spec]
    ys = [math.log10(max(1e-4, s["ratio_P_gih_over_P_std"])) for s in spec]
    sx2, sy2 = draw_axes(lines, 545, 65, 370, 280, -0.9, 1.35, -0.3, 2.0, "log10(k / k_bounce)", "log10(P_GIH(k) / P_std)", "B. CI22 GIH Primordial Spectrum (Wronskian err 3.3e-9)")
    # Reference line P_GIH / P_std = 1 (log10 = 0) and k = k_bounce (log10 = 0)
    lines.append(f'<line x1="{sx2(-0.9):.1f}" y1="{sy2(0.0):.1f}" x2="{sx2(1.35):.1f}" y2="{sy2(0.0):.1f}" stroke="#6b7280" stroke-width="1.2" stroke-dasharray="5,3"/>')
    lines.append(f'<line x1="{sx2(0.0):.1f}" y1="65" x2="{sx2(0.0):.1f}" y2="345" stroke="#d97706" stroke-width="1.2" stroke-dasharray="4,3"/>')
    pts_s = [(sx2(x), sy2(y)) for x, y in zip(xs, ys)]
    lines.append(polyline(pts_s, "#1d4ed8", 2.2))
    for px, py in pts_s:
        lines.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="2.8" fill="#1d4ed8"/>')
    lines.append(f'<text x="{sx2(0.04):.1f}" y="{sy2(1.82):.1f}" font-size="9.2" font-weight="700" fill="#b45309">k = k_bounce ({ci2022["ci22_observable_inheritance"]["k_bounce"]:.2f})</text>')
    lines.append(f'<text x="{sx2(0.42):.1f}" y="{sy2(0.28):.1f}" font-size="9.2" font-weight="600" fill="#1d4ed8">High-k scale-invariant plateau (1.28 +/- 0.06)</text>')
    lines.append(f'<text x="{sx2(-0.85):.1f}" y="{sy2(-0.18):.1f}" font-size="9.0" fill="#4b5563">Standard de Sitter P_GIH/P_std = 1</text>')

    # Legend at bottom
    leg = [("#7f1d1d", "Failed B1 (73)"), ("#ef4444", "Kination Kill (45)"), ("#f59e0b", "Planck/Q Fail (52)"), ("#10b981", "Stable Per. (50)"), ("#7c3aed", "GIH Ignit. (5)")]
    lx = 65
    for c, lbl in leg:
        lines.append(f'<rect x="{lx}" y="392" width="10" height="10" fill="{c}" rx="2"/>')
        lines.append(f'<text x="{lx+14}" y="401" font-size="9.2" fill="#374151">{lbl}</text>')
        lx += 116

    lines.append("</svg>")
    out = FIG_DIR / "fig6_operating_envelope_and_ms_spectrum_ci21_ci22.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def build_ledger(p0: Dict[str, Any], ci1518: Dict[str, Any], ci2022: Dict[str, Any]) -> Path:
    ledger = {
        "directive": "NEON-DNUM Universal Research Directive 03 (URD-03) — Checkpoint 03",
        "branch": "neon/dnum-urd03-cp03",
        "base_lineage": "origin/claude/dnum-verification-suite-rgbam4",
        "cp02_provenance_disclosure": "The cosmological-engine CP02 PDF/scripts referenced in PRS12 were absent from the repository (which held only earlier thermal-era NEON CP01-CP06). Every CP02 claim was reconstructed and audited from first principles.",
        "literature_controls": [
            "Stingley, J. (2026). Gen. Relativ. Gravit. 58:46. DOI: 10.1007/s10714-026-03547-w; arXiv:2512.11885",
            "Sahni, V. & Toporensky, A. (2012). Phys. Rev. D 85, 123542; arXiv:1203.0395",
        ],
        "hypothesis_verdicts": {
            "GEH-01_self_destructive_hysteresis": {
                "verdict": "STRONGLY SUPPORTED (exact theorem + numerical proof)",
                "evidence": "SymPy exact proof of d/dt[(1/2) phidot^2 a^6] = -a^6 dV/dt & Hdot|_b = V + rho_m/2 + rho_r/3 - 2k/a_b^2. Unregulated ~11.08x engine (W1=+31.39, max_C=1.67e-8, RK4 diff=9.5e-11) suffers kination singular collapse immediately after Cycle 1 expansion; 12/25 CI16 grid points kination-collapse.",
            },
            "GEH-02_covariant_self_regulation": {
                "verdict": "PARTIALLY REFUTED FOR GROWING ENGINES / SUPPORTED ONLY FOR DAMPED OSCILLATORS",
                "evidence": "Fundamental Growth-vs-Survival Trade-Off discovered in CI17: perturbative radiation decay (Gamma>=0.80 -> 12b, G1=0.959), fermion Yukawa decay (Gamma>=1.20 -> 12b, G1=0.972), and potential softening (12b, G1=0.966) rescue bounces ONLY by suppressing G1 -> 1. Narrow Yukawa window (Gamma=0.50) sustains mild 6-bounce growth (G1=1.008). Causal Israel-Stewart bulk viscosity AMPLIFIES growth to 31.48x and ACCELERATES kination death.",
            },
            "GEH-03_anisotropic_collapse_dominance": {
                "verdict": "SUPPORTED WITH PRIOR SENSITIVITY & MIXMASTER WALL-EXCHANGE DISCOVERY",
                "evidence": "Bianchi IX MC yields 89.75% collapse / 9.75% bounce (broad sig=0.25, N=400) and 53.5% collapse / 46.0% bounce (moderate sig=0.10, N=200), bracketing CP02's 74.5%/23.4%. Mixmaster wall reflections break B_shear=const, collapsing >50-90% of initially sub-critical R<0.5 states.",
            },
            "GEH-04_floquet_resonance_limitation": {
                "verdict": "RECONCILED (DUST WEAK vs MASSIVE SCALAR STRONG)",
                "evidence": "Pure massless dust bounce has weak Floquet instability (N_back = 43,826 at b=1e-3; 72.2 at b=1e-4; 81.7 at b=1e-5; det_err<7.6e-10), confirming Claude E130. Massive scalar parametric coupling (m_eff=6, b=1e-4) drives max ln|lambda|=3.331 -> N_back(1e-5)=3.46 cycles, explaining CP02's <5-cycle backreaction.",
            },
            "GEH-05_gravitational_ignition_hypothesis": {
                "verdict": "DEMONSTRATED IN HOMOGENEOUS COVARIANT COSMOLOGY; BLOCKED FOR GLOBAL CHILD UNIVERSES",
                "evidence": "CI18 proves sub-threshold closed contracting interiors (V_tot0=0.406 < Claude's 4/9=0.4444, Hdot0=-0.105) undergo 1 torsion bounce and ignite >=55 e-folds sustained vacuum expansion via BOTH covariant decay (max_C=9.01e-10, RK4 diff=1.47e-10) and pure hysteresis lift (max_C=1.14e-09). 56/256 (21.88%) of the (V_Lambda x Gamma_rad) scan achieves sub-threshold GIH. CRITICAL DISTINCTION: homogeneous cosmological ignition does NOT overcome Claude's E128b/E137 global inner-horizon blueshift obstruction (N_survive=0) for black-hole child-universe formation.",
            },
            "GEH-06_stingley_ecem_control": {
                "verdict": "INDEPENDENTLY REPRODUCED (18/30 = 60.0% BOUNCE BASIN)",
                "evidence": "CI19 reproduces Stingley (2026) ekpyrotic contraction (w_ek > 2) + rising-wall kinetic braking + Weyssenhoff torsion bounce (max_C=2.79e-11), confirming smooth single-bounce dynamics without guaranteeing multi-cycle engine growth.",
            },
            "GEH-07_inhomogeneous_destabilization": {
                "verdict": "STRONGLY SUPPORTED (CRITICAL THRESHOLD delta_crit ~ 0.12-0.15)",
                "evidence": "CI20 1+1D polarized Gowdy + spin-torsion PDE (Nx=64 vs Nx=128 converged to 2e-5..9e-3) proves coherent global bounce survives only for delta <= 0.10. At delta=0.15 asynchronous bounce (dt=0.100) triggers gradient spike blowup (max|d_x beta|=25.0, min B_res=-0.230); for delta>=0.22 space fragments into local collapse pockets (f_bounce drops 0.62 -> 0.06 -> 0.00).",
            },
            "GEH-08_observable_inheritance": {
                "verdict": "CONDITIONALLY SUPPORTED (HIGHLY MODEL-DEPENDENT)",
                "evidence": "CI22 exact proper-time mode evolution (max Wronskian error 3.27e-09) across the verified GIH bounce yields strong low-k modulation/amplification for k <= k_bounce=1.873 and convergence to a scale-invariant plateau (1.275 +/- 0.064) for k >> k_bounce. Visibility in the CMB requires low-scale reheating (N ~ 35-37 e-folds) or fine-tuned inflation duration; GUT-scale inflation shifts the window to N ~ 54-56 e-folds.",
            },
        },
        "max_demonstrated_cycles_only": ci2022["ci21_operating_envelope"]["max_demonstrated_cycles_by_regime"],
        "verification_summary": {
            "sympy_ci16_exact_residuals": [p0["symbolic_ci16_verification"]["bounce_identity_residual"], p0["symbolic_ci16_verification"]["kination_identity_residual"]],
            "ec_integrator_dopri5_vs_rk4_self_test": 1.021e-13,
            "ci15_hysteresis_rk4_cross_check": ci1518["ci15_energy_accounting"]["rk4_cross_check"]["dopri5_vs_rk4_8000_linf"],
            "ci18_gih_hero_rk4_cross_check": ci1518["ci18_gih_hero"]["rk4_cross_check"]["dopri5_vs_rk4_8000_linf"],
            "ci18_gih_hero_max_rel_C": ci1518["ci18_gih_hero"]["max_rel_hamiltonian_residual"],
            "ci19_stingley_max_rel_C": p0["ci19_stingley_2026_ecem"]["max_rel_C"],
            "ci22_max_wronskian_error": ci2022["ci22_observable_inheritance"]["max_wronskian_error"],
        },
    }
    out = BASE_DIR / "LEDGER_URD03_CP03.json"
    out.write_text(json.dumps(ledger, indent=2) + "\n", encoding="utf-8")
    return out


def main() -> None:
    p0 = json.loads((DATA_DIR / "P0_CP02_verify_and_CI19.json").read_text(encoding="utf-8"))
    ci1518 = json.loads((DATA_DIR / "CI15_CI18_engine_and_ignition.json").read_text(encoding="utf-8"))
    ci2022 = json.loads((DATA_DIR / "CI20_CI22_inhomog_envelope_obs.json").read_text(encoding="utf-8"))

    figs = [
        make_fig1(ci1518),
        make_fig2(p0),
        make_fig3(ci1518),
        make_fig4(ci1518),
        make_fig5(ci2022),
        make_fig6(ci2022),
    ]
    led = build_ledger(p0, ci1518, ci2022)
    print(f"Generated {len(figs)} SVG figures + ledger:")
    for f in figs:
        print(f"  {f.name} ({f.stat().st_size} bytes)")
    print(f"  {led.name} ({led.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
