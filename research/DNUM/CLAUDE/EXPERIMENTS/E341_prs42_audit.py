"""CLAUDE-DNUM E341 — PRS42 number audit (CP43 Track A; registered in CLAUDE/VALIDATION/CP43_preregistration.md).
Recomputes each PRS42 quantitative statement from CP42 inputs and reports ratio to the Principal's value.
"""
import json, os, math
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MU_J = 1.26687e17; OM_J = 2 * math.pi / (9.925 * 3600); A_IO = 4.217e8; B_IO = 1.835e-6
L, I, M, DUTY = 1.0e4, 10.0, 1000.0, 0.70
YEAR_H = 365.25 * 24


def main():
    v_cor = OM_J * A_IO; v_orb = math.sqrt(MU_J / A_IO)
    emf_km = (v_cor - v_orb) * B_IO * 1e3
    P_el = I * L * B_IO * (v_cor - v_orb); F = I * L * B_IO
    P_spin = F * v_cor; P_orb = F * v_orb
    dadt = 2 * A_IO**2 * F * v_orb / (MU_J * M)                    # circular orbit, tangential force
    annual_MWh = P_el * DUTY * YEAR_H / 1e6
    spec = P_el * DUTY / M
    # Principal's route: P_el rounded to 10.40 kW from 104 V/km, F = P_el/(v_cor − v_orb)
    P_el_r = 10.40e3; F_r = P_el_r / (v_cor - v_orb)
    cyc = json.load(open(os.path.join(ROOT, "DATA", "E320_transport.json")))["cycler"]
    maint_exact = cyc["maintenance_dv_kms"]
    maint_round = 2 * 6.40 * math.sin(math.radians(80.2 - 73.3) / 2)
    H0 = math.pi * math.log(1.9) / 200
    mean_H = 0.0  # ∫_0^P sin(2πt/P) dt = 0 exactly
    n = {"Io": 2 * math.pi / (1.769 * 86400), "Europa": 2 * math.pi / (3.551 * 86400), "Ganymede": 2 * math.pi / (7.155 * 86400), "Callisto": 2 * math.pi / (16.69 * 86400)}
    D4 = {k: dict(electrical_fraction=1 - v / OM_J, to_moon_fraction=v / OM_J) for k, v in n.items()}
    rows = [
        ("emf_V_per_km", emf_km, 104.0), ("P_el_kW (10 A, 10 km)", P_el / 1e3, 10.40),
        ("P_spin_kW (Principal route)", F_r * v_cor / 1e3, 13.56), ("P_orb_kW (Principal route)", F_r * v_orb / 1e3, 3.16),
        ("electrical_share", P_el_r / (F_r * v_cor), 0.767), ("orbital_share", v_orb / v_cor, 0.233),
        ("thrust_N", F, 0.183), ("migration_km_per_day", dadt * 86400 / 1e3, 770.0),
        ("annual_MWh (70% duty)", annual_MWh, 63.8), ("specific_W_per_kg", spec, 7.28),
        ("cycler_maint_kms (rounded angles)", maint_round, 0.77), ("H0", H0, 0.01008)]
    out_rows = [dict(quantity=q, claude=c, principal=p, ratio=c / p) for q, c, p in rows]
    ok = all(abs(r["ratio"] - 1) < 0.01 for r in out_rows)
    out = dict(experiment="E341", rows=out_rows, cycler_maint_exact_kms=maint_exact, mean_H_over_cycle=mean_H,
               exact_P_spin_kW=P_spin / 1e3, exact_P_orb_kW=P_orb / 1e3, D4_moon_sink_fractions=D4,
               D4_check_Io_vs_local=dict(n_over_Omega=n["Io"] / OM_J, v_orb_over_v_cor=v_orb / v_cor), H43_A=bool(ok))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E341_prs42_audit.json"), "w"), indent=1)
    for r in out_rows: print(f"{r['quantity']:36s} {r['claude']:12.5g} {r['principal']:10.5g} {r['ratio']:.4f}")
    print("H43-A", ok, "D4 Io", out["D4_check_Io_vs_local"])
    return out


if __name__ == "__main__":
    main()
