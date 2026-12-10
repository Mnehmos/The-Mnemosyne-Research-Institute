"""CLAUDE-DNUM E346 — PRS43 number audit (CP44 Track A; registered in CLAUDE/VALIDATION/CP44_preregistration.md)."""
import json, os, math
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D = lambda n: json.load(open(os.path.join(ROOT, "DATA", n)))


def main():
    P = 10.43e3; I = 10.0; L = 1.0e4; rho = 2.82e-8; dens = 2700.0
    R = 0.10 * P / I**2; A = rho * L / R; m = dens * A * L
    S_J = 1361.0 / 5.2**2; area = P / (0.30 * S_J)
    N = 100; inst = N * P; usable_op = inst * 0.70; annual = inst * 0.70 * 0.70 * 8766 / 1e9; life = annual * 5
    tr = D("E343_posthoc_trapped.json"); t2 = [x for x in tr["trapped"] if x["i"] == 2][0]
    rows = [("R_max_ohm", R, 10.43), ("A_mm2", A * 1e6, 27.0), ("m_Al_kg", m, 730.0), ("solar_area_m2", area, 691.0),
            ("fleet_installed_MW", inst / 1e6, 1.04), ("fleet_usable_kW", usable_op / 1e3, 730.1), ("fleet_annual_GWh", annual, 4.48), ("fleet_life_GWh", life, 22.40),
            ("P_el_kW (E343-PH, i=2)", t2["P_el_late_W"] / 1e3, 10.431), ("P_spin_kW", t2["P_spin_late_W"] / 1e3, 13.611), ("P_Io_kW", t2["P_to_Io_W"] / 1e3, 3.180),
            ("theta_star_deg", tr["analytic_equilibrium"]["theta_star_deg"], 23.549), ("E_5yr_MWh", t2["Eel_5yr_MWh"], 457.15)]
    out = [dict(quantity=q, claude=c, principal=p, ratio=c / p) for q, c, p in rows]
    ok = all(abs(r["ratio"] - 1) < 0.01 for r in out)
    note = ("PRS43 'usable operating power' 730.1 kW applies the 70 % loss factor only (power while operating); "
            "the annual 4.48 GWh applies both duty and loss (time-average 511 kW). Consistent once labelled.")
    res = dict(experiment="E346", rows=out, H44_A=bool(ok), note=note, time_average_fleet_kW=inst * 0.49 / 1e3)
    json.dump(res, open(os.path.join(ROOT, "DATA", "E346_prs43_audit.json"), "w"), indent=1)
    for r in out: print(f"{r['quantity']:28s} {r['claude']:12.5g} {r['principal']:10.5g} {r['ratio']:.4f}")
    print("H44-A", ok); return res


if __name__ == "__main__":
    main()
