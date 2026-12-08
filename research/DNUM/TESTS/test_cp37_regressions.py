"""Regression tests for CP37 (PRS25 / Verification Order 19): E251 connectivity audit, E252 normalisation offset, E253 density
structure, E254 atlas, E255 persistence, E256 wall-mode isolation, E257 recoil reversal, E258 2D discs, E259 junction across
g = 4, E260 thermal gravity, E261/E262 mechanisms and qualification. Registered failures are asserted as failures."""
import json, os, math, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))


def test_E251_principal_numbers_and_withdrawal():
    d = D("E251_254_normalized_geometry.json"); g = d["E251"]["16"]
    assert abs(g["P_squares"] - 0.0028754876) < 1e-9 and abs(g["P_connected"] - 0.3980483948) < 1e-9
    assert d["verdict"]["E251a"] and d["verdict"]["E251c_H37_3"]
    assert 1 - g["P_connected"] > 0.6 and abs(sum(g["size_weighted"].values()) - 1) < 1e-9


def test_E252_offset_identity_small_N():
    os.environ.setdefault("E251_CACHE", "/tmp/e251_cache_test")
    from E251_254_normalized_geometry import orbit_model_D, ground, tstar
    m = orbit_model_D(8, 4); order, Ss, Sh, Dg = m
    f = np.array([8 * 4 + 3 * sum(len(b) == 3 for b in st) + 2 * sum(len(b) == 4 for b in st) for st in order])
    assert np.max(np.abs(Dg - f)) == 0
    for t in (0.3, 3.0, 30.0):
        r = ground(m, "C", t)[0]["E0"] - 4 - ground(m, "B", t)[0]["E0"]; assert -1e-12 <= r <= 1 + 1e-12
    assert abs(tstar(m, "B") - tstar(m, "A") / 8) < 1e-4


def test_E253_density_structure():
    from E251_254_normalized_geometry import e253, Er
    o = e253(); assert all(o[k]["ok"] for k in o)
    assert o["E253b"]["unique_at_rho_third"] and o["E253b"]["degenerate_for_rho_lt_third_enum"]
    for N in (7, 12, 31): assert abs(Er(N, 2) + 4 - (4 - 4 * math.cos(math.pi / N))) < 1e-12 and Er(N, 2) > -4


def test_E254_frozen_then_heldout():
    d = D("E251_254_normalized_geometry.json")
    assert set(d["E254_fits_frozen"]) == {"B_M1", "B_M2", "B_M3", "C_M1", "C_M2", "C_M3"}
    assert not any(x["retained"] for x in d["E254_heldout_N20"].values())   # all frozen models fail the 5 % held-out gate
    assert d["verdict"]["E254a"] and not d["verdict"]["E254b"] and d["verdict"]["E254c"]
    assert d["verdict"]["E252a"] and d["verdict"]["E252b"] and d["verdict"]["E252c"]


def test_E255_conservation_and_no_exact_conservation_of_class():
    d = D("E255_persistence_dynamics.json"); v = d["verdict"]
    assert not v["E255b"]   # registered absolute 1e-10 energy gate failed (max 2.4e-8 absolute, ~1e-10 relative); kept
    for A in d["results"].values():
        for r in A["runs"]:
            for st in r["starts"].values():
                for c in st["krylov_check"]: assert c["diff"] < 1e-9 and c["norm_dev"] < 1e-9 and c["energy_dev"] < 1e-9 * max(1.0, abs(r["E0"]))
    assert v["E255a_kinetic_trapping_CONN"]["16"] and not v["E255a_kinetic_trapping_SQ"]["16"]
    assert not any(x for n in v["exact_conservation_of_class"].values() for x in n.values())


def test_E256_sham_and_decomposition():
    d = D("E256_wall_mode_isolation.json"); S = d["summary"]; v = d["verdict"]
    assert v["E256b"] and not v["E256a"] and not v["E256c_shape_necessary"] and not v["E256c_shape_sufficient"]
    assert abs(S["F"]["delta"][0] - S["B_E232"]["delta"][0]) < 1e-9
    assert d["calibration"]["F"]["max_change"] < 1e-10 and d["calibration"]["E"]["rel"] > 0.02


def test_E257_no_reversal_and_balance():
    d = D("E257_recoil_reversal.json"); v = d["verdict"]
    assert not v["H37_5_supported"] and not v["E257c_registered_prediction_all_heavy_side_reverse"] and v["linear_bookkeeping_sign_agrees"]
    assert all(p["disp_toward_light"] < 0 and p["balance_rel"] < 0.01 for p in d["packets"])


def test_E258_registered_failure():
    d = D("E258_2d_disc_recoil.json"); assert not d["verdict"]["E258a"] and d["rel_change_light"] > 0.02


def test_E259_closed_forms_and_nariai():
    from E259_260_junction_global_thermal import static
    for g in (1e-3, 0.5, 2.0, 7.0, 50.0):
        r = static(g); assert abs(r["R"] - 1 / (1 + 0.75 * g)) < 1e-14 and abs(r["beta_out"] - (1 - g / 4) / (1 + 0.75 * g)) < 1e-12
        assert abs(r["fo_at_R"] - r["beta_out"]**2) < 1e-12 and r["Vpp"] < 0
    r = static(4.0); assert abs(27 * r["m"]**2 * (4 * 4.0 / 3) - 1) < 1e-12 and abs(r["beta_out"]) < 1e-14


def test_E260_E261_E262():
    j = D("E259_260_junction_global_thermal.json"); assert j["verdict"]["E260a"] and j["E260"]["dnum_lattice"]["rho_over_dP"] > 10
    q = D("E261_262_mechanisms_qualification.json"); assert q["verdict"]["E261a"] and q["verdict"]["E262a"]
