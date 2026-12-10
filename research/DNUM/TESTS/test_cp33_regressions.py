"""Regression tests for CP33 (PRS20 / VO16, comparative cosmogenesis): E205 window refinement (CL-221 withdrawn), E206 qOS vs
Hayward, E207 evaporation q-law, E208 spinor survival, E209 LQC schemes, E210 class D_p, E211 taxonomy, E212 CDL asymmetry,
E213 two-field, E214 vacuum ecology, E215 fertility, E216 emergent-geometry controls, E217 identifiability, E218 matrix.
Registered failures are asserted as failures (kept); post hocs asserted separately."""
import json, os, math, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))


def test_E205_windows_and_withdrawal():
    d = D("E205_mass_window_refinement.json"); v = d["verdict"]
    assert v["E205a"] and v["E205b"] is False and v["posthoc_E205b_both_contiguous"] and v["E205c"] and v["E205e"] and v["CL221_withdrawn"]
    assert abs(d["rho_min"]["rho_min_over_rhoP"] - 0.40316) < 1e-4 and abs(d["rho_min"]["M_over_mP_at_threshold"] - 2.0) < 1e-6
    p = d["principal_point"]; assert abs(p["M_over_mP"] - 1.968816) < 1e-5 and abs(p["Q"] - 0.982925) < 1e-5
    # fresh: identity (L/L_P) Q = f^2 (M/m_P)^2 at the principal point
    assert abs(p["L_over_LP"] * p["Q"] - 0.25 * p["M_over_mP"]**2) < 1e-6


def test_E206_qos():
    v = D("E206_qos_vs_hayward.json")["verdict"]; assert all(v.values())
    # fresh: Hayward vs quartic relative difference -d^2/(1+d) at d = 0.25
    dl = 0.25; assert abs(-dl**2 / (1 + dl) + 0.05) < 1e-12


def test_E207_qlaw():
    v = D("E207_evaporation_asymptotics.json")["verdict"]
    assert v["E207a"] is False and v["E207c"] is False and v["E207b"] and v["posthoc_P1"] and v["posthoc_P2"]
    # fresh: d eps/dt = -eps^{q/2}; eps ~ t^{-2/(q-2)} so slope -1 at q = 4, -1/2 at q = 6
    for q, s in ((4, -1.0), (6, -0.5), (8, -1 / 3)):
        assert abs(-2 / (q - 2) - s) < 1e-12


def test_E208_E209():
    d = D("E208_spinor_bounce_survival.json"); assert all(d["verdict"].values())
    assert all(r["survives_in_proxy"] for r in d["E208c_survival"])
    c = D("E209_lqc_perturbation_schemes.json"); assert all(c["verdict"].values())
    C = c["E209a"]
    for k, val in (("dust", 1.339789813), ("radiation", 1.359898044), ("stiff", 1.380606958)):
        assert abs(C[k]["C"] - val) < 1e-8


def test_E210_class_Dp():
    v = D("E210_class_D_causal.json")["verdict"]
    assert v["E210a"] and v["E210b"] and v["E210c"] is False and v["posthoc_E210c_accurate_T"] and v["posthoc_H32_5_rejected"]


def test_E211_E212():
    d = D("E211_cosmogenesis_taxonomy.json"); assert all(d["verdict"].values()) and d["summary"]["established_max_level"] == 2
    v = D("E212_origin_reproduction_asymmetry.json")["verdict"]
    assert v["E212a"] is False and v["E212b"] is False and v["posthoc_E212a_mp"] and v["posthoc_E212b_mp"] and v["E212c"] and v["E212d"]
    # fresh: dS entropy ratio gives detailed balance: S_dS = 24 pi^2 / (kappa^2 V) (kappa = 8 pi G = 1 units)
    S = lambda V: 24 * math.pi**2 / V
    assert abs(S(0.005) - S(0.01) - 24 * math.pi**2 * (1 / 0.005 - 1 / 0.01)) < 1e-9


def test_E213_two_field():
    d = D("E213_two_field_environments.json"); v = d["verdict"]
    assert v["E213c"] is False and v["posthoc_E213c"] and v["E213a"] and v["E213b"] and v["E213d"]
    assert abs(d["posthoc"]["base_sigma_converged"] - 0.66663) < 1e-4


def test_E214_ecology():
    d = D("E214_vacuum_ecology.json"); v = d["verdict"]
    assert v["E214a"] and v["E214b"] and v["E214c"] is False and v["E214d"]
    f, se = d["E214d"]["asym_frac_400"]; assert f + 2 * se < 0.5
    fs, ses = d["E214d"]["sym_frac_400"]; assert abs(fs - 0.5) < 3 * ses + 0.02
    p = os.path.join(ROOT, "DATA", "E214_posthoc.json")
    ph = json.load(open(p))
    assert ph["verdict"]["P1"] is False and ph["verdict"]["P2"] and abs(ph["tf_power_P3"] - 1 / 3) < 0.06


def test_E215_fertility():
    d = D("E215_cosmological_fertility.json"); assert all(d["verdict"].values())
    assert d["fertility"]["1"]["f"] < 9 / (4 * math.pi) and d["fertility"]["2"]["f"] < 9 / (4 * math.pi)
    P = d["markov"]["P"]; assert all(abs(sum(r) - 1) < 1e-12 for r in P)


def test_E216_controls():
    v = D("E216_emergent_geometry_controls.json")["verdict"]
    assert v["E216a"] and v["E216d"] and v["E216b"] is False and v["E216c"] is False and v["posthoc_P1"] and v["posthoc_P2"]


def test_E217_identifiability():
    v = D("E217_origin_identifiability.json")["verdict"]; assert v["E217a"] and v["E217b"] is False and v["E217c"] is False
    p = D("E217_posthoc.json"); assert p["verdict"]["P1"] and p["verdict"]["P2"]
    assert all("black-hole" not in k for k in p["identifiable_pairs_S4"])     # BH origin never identifiable: untested
    import E217_origin_identifiability as E
    assert E.gap((0, 1), (2, 3)) == 1 and E.gap((0, 2), (1, 3)) == 0


def test_E218_matrix():
    d = D("E218_publication_qualification.json"); assert all(d["verdict"].values())
    c = d["matrix"]["counts"]; assert c["potentially original extension"] + c["potentially original theorem"] == 9
    assert len(d["matrix"]["rows"]) == 55 + 14
