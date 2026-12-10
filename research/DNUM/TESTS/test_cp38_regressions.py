"""Regression tests for CP38 (PRS29 / Verification Order 20): E263–E265 switch combinatorics, E266 QGC17 energy audit, E267–E270
locality, E271–E273 extensive geometry, E274 wall-mode repair, E275 reflective walls, E276 ecology, E277–E279 gravity/thermal,
E280 expansion, E281/E282 matrix. Registered failures are asserted as failures."""
import json, os, math, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))


def test_E263_split_count_enumeration():
    from E263_265_switch_combinatorics import ring, switches, components, S_formula
    for N in (10, 13):
        cnt = {}
        for H in switches(ring(N)):
            c = tuple(components(H, N)); cnt[c] = cnt.get(c, 0) + 1
        for L in range(3, N // 2 + 1):
            assert sum(v for k, v in cnt.items() if len(k) == 2 and min(k) >= L) == S_formula(N, L)
    d = D("E263_265_switch_combinatorics.json")["E263"]; assert d["E263a"] and d["E263b"]


def test_E264_coefficient_and_remainder():
    d = D("E263_265_switch_combinatorics.json")["E264"]
    assert d["E264a"] and d["E264b"] and not d["E264c"]            # registered 5 % scatter gate failed (finite-size drift)
    r = [x["normA2_over_N2"] for x in d["remainder"]]
    assert all(r[i + 1] > r[i] for i in range(len(r) - 1)) and r[-1] < math.sqrt(3)


def test_E265_uniqueness_and_degeneracies():
    from E263_265_switch_combinatorics import gf_D
    for m in range(1, 6):
        for s in range(0, 12):
            assert (gf_D(m, s) == 1) == (s in (0, 1) or (m == 1 and s == 2))
    d = D("E263_265_switch_combinatorics.json")["E265"]
    assert d["E265a"] and d["E265b"] and d["E265c"] and d["E265d"]
    v = [h[:2] for h in d["hull_vertices"]]
    assert abs(v[2][0] - 0.5) < 1e-12 and abs(v[2][1] + 1 / math.sqrt(2)) < 1e-12


def test_E266_stale_cache_and_correction():
    d = D("E266_qgc17_energy_audit.json")
    assert d["E266a"] and d["reimplementation_trajectory_identical_in_stale_mode"] and d["E266b"] and d["E266e"]["E266e"]
    e = d["ensembles"]
    assert e["E_combined_local_matter_thermal|stale|free|12"]["surv"] > 0.5
    assert all(v["surv"] == 0.0 for k, v in e.items() if "|fresh|" in k)
    assert e["C_mobile_matter_coupling|stale|free|16"]["dec_changed_frac"] > 0.5
    from E266_qgc17_energy_audit import sim
    assert sim(12, 20.0, 100.0, 0, 0, 3) == sim(12, 20.0, 0.5, 0, 0, 3)          # A ≡ D


def test_E267_intrinsic_locality_conserves_components():
    d = D("E267_270_locality_e267.json")
    assert d["E267a"]
    q = d["E267_quantum"]["rules"]
    assert q["Rmax2"]["topology_changing_allowed"] == 0 and q["X1.0"]["topology_changing_allowed"] == 0
    assert q["U0"]["topology_changing_allowed"] > 0 and q["Bg3"]["topology_changing_allowed"] > 0
    assert d["E267c"]["merges"] == d["E267c"]["merges_at_infinite_distance"]


def test_E268_bfs_orders():
    d = D("E267_270_locality.json"); ks = {(x["N"], x["r"], x["Lmin"]): x["k_star"] for x in d["E268_bfs"] if x["k_star"] is not None}
    assert ks[(16, 3, 4)] == 5 and ks[(20, 3, 5)] == 6 and ks[(24, 3, 6)] == 8
    assert all(x["k_star"] >= x["lower_bound"] for x in d["E268_bfs"] if x["k_star"] is not None)


def test_E271_symmetric_sector_and_ewens():
    d = D("E271_273_extensive_geometry.json")
    assert d["E271_crosscheck"] and d["E271a"]
    assert abs(d["PD_half_mean_largest"] - 0.7578230112684918) < 1e-9
    assert d["E271b_fits"]["P_conn"]["pass"]["M2"] and not d["E271b_fits"]["P_conn"]["pass"]["M1"]
    from E271_273_extensive_geometry import sym_sector
    P, lo, A, deg = sym_sector(10)
    i = P.index((10,)); assert deg[i] == 10 * 6


def test_E272_torus_and_E273_continuum():
    from E271_273_extensive_geometry import torus_separation
    c = torus_separation(8); assert c["components"] == [32, 32] and c["regular"] and c["simple"]
    d = D("E271_273_extensive_geometry.json")
    assert d["E272"]["E272a"] and d["E272"]["torus"][0]["TrA4"] == 640.0 and d["E273"]["E273a"]


def test_E274_repair():
    d = D("E274_wall_mode_repair.json")
    assert d["verdict"]["E274a"] and d["calibration"]["Emp"]["rel"] < 0.02 and d["calibration"]["E"]["rel"] > 0.02


def test_E275_reflection_and_registered_failure():
    from E275_reflective_walls import reflection
    R, T, Rs = reflection(1.9453); assert R > 0.999999 and R > Rs
    d = D("E275_reflective_walls.json")
    assert d["E275a"] and not d["E275b"] and d["n_reversed_above"] == 12 and abs(d["mass_check"]["tension"] - 18.85) < 0.3


def test_E277_E278_E279():
    d = D("E277_279_gravity_thermal.json")
    assert d["E277"]["E277a"] and d["E277"]["E277b"] and d["E278"]["E278a"] and d["E279"]["E279a"] and d["E279"]["E279c"]
    for r in d["E278"]["rows"]:
        assert abs(r["lambda_closed"] - math.sqrt(2) * (1 + 0.75 * r["g"])) < 1e-9


def test_E281_E282():
    d = D("E281_282_matrix_publication.json")
    assert d["verdict"]["E281"] and d["verdict"]["E282a"] and not d["P03_manuscript_present"]


def test_E269_ramps_never_form_two_macro_environments():
    d = D("E267_270_locality_e269.json")["E269"]
    assert d["arrhenius_B"] is None and d["arrhenius_points_used"] < 3          # registered E269a undecidable -> F
    assert [r["tauQ_sweeps"] for r in d["ramps"]] == [100, 1000, 10000] and all(r["runs"] == 40 for r in d["ramps"])
    assert all(x == 1 for r in d["ramps"] for x in r["dist"])


def test_E270_shortcut_transport():
    d = D("E267_270_locality_e270.json")
    assert d["E270a"]
    for N in ("8", "9"):
        b = d["E270"][N]["by_K0"]
        assert abs(b["0.0"]["loglog_slope_small_t"] - 2 * (int(N) // 2)) < 0.2
        assert all(abs(b[k]["loglog_slope_small_t"] - 4) < 0.2 for k in ("0.25", "1.0", "4.0"))
        assert d["E270"][N]["ratio_t05_K1_vs_frozen"] > 10


def test_E276_registered_and_posthoc():
    d = D("E276_domain_ecology.json")
    assert d["E276a_R0_monotone"] and not d["E276a_radiation_shortens"]
    assert all(v["survive"] == 0 for v in d["lattice_summary"].values())
    p = D("E276_posthoc_radial.json")
    assert p["longer"] == 0 and p["shorter"] == 14 and p["n"] == 24


def test_E280_expansion():
    d = D("E280_expansion_selection.json")
    v = d["verdict"]
    assert v["E280_half_common"] and not v["E280_monotone_common"] and not v["conservation"]
    assert v["registered_window_executable_for"] == [0.0, 0.001]
    p = D("E280_posthoc_window.json")["summary"]
    assert p["0.01"]["delta_30_60"][0] < 0.25 * p["0.0"]["delta_30_60"][0]


def test_E269_posthoc_no_macroscopic_separation():
    d = D("E267_270_locality_e269p.json")["E269_posthoc"]
    assert all(r["number_rate"] == 0 and r["sweeps"] == 16000 for r in d["rows"]) and d["B_number_rate"] is None
    assert 0.2 < d["B_list_rate"] < 0.5
