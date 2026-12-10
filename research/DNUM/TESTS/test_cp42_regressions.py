"""Regression tests for CP42 (Verification Order 24): Track A (E319, E320, E324–E328) and Track B (E329–E331, E322).
Registered failures are asserted as failures; invalid runs are asserted to be kept."""
import json, os, math, sys
import pytest
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
EX = lambda f: os.path.exists(os.path.join(ROOT, "DATA", f))


# ------------------------------------------------------------------ Track A
def test_E320_cycler_closure_boarding_and_3body():
    d = D("E320_transport.json")
    c = d["cycler"]
    assert c["reaches_mars"] and c["delta_req_deg"] > c["delta_max_deg"]
    assert 0 < c["maintenance_dv_kms"] < 1.0 and abs(c["e"] - 0.3904) < 1e-3
    assert d["E320a"] and d["E320b"] and d["E320d"] and d["flyby_3body"]["rel"] < 0.05 and d["H42_1"]


def test_E320_maintenance_formula():
    d = D("E320_transport.json")["cycler"]
    dv = 2 * d["vinf_E_kms"] * math.sin(math.radians(d["delta_req_deg"] - d["delta_max_deg"]) / 2)
    assert abs(dv / d["maintenance_dv_kms"] - 1) < 1e-9


@pytest.mark.skipif(not os.path.isdir(os.path.join(ROOT, "DATA", "logs")), reason="logs are excluded from the archive")
def test_E320_run1_invalid_log_kept():
    assert os.path.exists(os.path.join(ROOT, "DATA", "logs", "E320_run1_INVALID_rotating_frame_bug.log"))


def test_E325_tides_extraction_and_classification():
    d = D("E325_reservoirs.json")
    assert d["E325a"] and d["E325b"] and d["E325c"] and d["E325d"] and d["H42_2"]
    b = d["tidal_base"]
    assert abs(b["recession_cm_per_yr"] / 3.8 - 1) < 0.3 and abs(b["dLOD_ms_per_century"] / 2.3 - 1) < 0.3
    assert abs(b["torque_Nm"] * (7.2921159e-5 - math.sqrt(6.6743e-11 * (5.97237e24 + 7.342e22) / 3.844e8 ** 3)) / 3.7e12 - 1) < 1e-12
    assert len(d["reservoirs"]) >= 10


def test_E325_run1_invalid_kept_and_differs():
    r1 = D("E325_reservoirs_run1_INVALID.json")
    assert r1["H42_2"] is False and D("E325_reservoirs.json")["H42_2"] is True


def test_E326_wave_gain_radiance_area():
    d = D("E326_optics.json")
    for r in d["wave"]["rows"]:
        assert r["rel_num"] < 1e-6 and r["rel_closed"] < 1e-6
        b = r["beta"]
        assert abs(r["G_closed"] - 2 * math.pi * b / (1 - math.exp(-2 * math.pi * b))) < 1e-12
    assert d["wave"]["occulter_validation"]["asym_rel_err"] < 0.2
    assert d["radiance"]["rel"] < 1e-6 and d["effective_area"]["rel"] < 0.02 and d["H42_3"]
    a = d["applications"]
    assert a["P_extended_W"] < a["P_point_source_bound_W"] < 1e3 and abs(a["z_focal_Sun_AU"] - 547.7) < 1


def test_E319_scaling_exponents_and_registered_failure():
    d = D("E319_shell_scaling.json")
    ex = d["E319a"]["exponents"]
    assert abs(ex["p"] - 1.5) < 1e-6 and abs(ex["Sigma"] + 1.5) < 1e-6 and abs(ex["R"] - 0.5) < 1e-6
    assert d["E319b"]["E319b"] and d["E319c"]["P_per_m_ratio"] > 1e6
    assert d["E319d"]["E319d"] is False and d["H42_6"] is False          # registered failure preserved


def test_E319_posthoc_threshold_and_linear_efficiency():
    ph = D("E319_posthoc_small_amplitude.json")
    assert ph["label"] == "POST HOC"
    live = [r for r in ph["rows"] if r["amp"] > 1e-6]
    dead = [r for r in ph["rows"] if r["amp"] < 1e-6]
    assert dead and min(r["amp"] for r in live) > 0.01
    for r in live:
        assert 0.25 < r["eta"] / r["amp"] < 0.7


def test_E327_dispersion_slab_scales_gpb():
    d = D("E327_collective_gw.json")
    assert all(r["rel_w"] < 1e-3 and r["rel_G"] < 1e-3 for r in d["E327a"]["rows"])
    assert all(r["rel_wkb"] < 0.01 and r["phase_advance"] for r in d["E327b"]["rows"])
    assert all(r["causal_ok"] for r in d["E327c"]["rows"])
    assert abs(d["E327d"]["GPB_LT_mas_per_yr"] / 39.2 - 1) < 0.1 and d["H42_4"]
    assert D("E327_collective_gw_run1_INVALID.json")["H42_4"] is False


def test_E327_graviton_mass_formula():
    G, c, mu = 6.6743e-11, 299792458.0, 8.0e10
    d = D("E327_collective_gw.json")
    st = [r for r in d["E327c"]["rows"] if r["material"] == "steel"][0]
    assert abs(st["omega_c"] / math.sqrt(16 * math.pi * G * mu / c ** 2) - 1) < 1e-12


def test_E324_audit():
    d = D("E324_cp41_audit.json")
    assert d["E324b"]["E324b"] and d["E324c"]["E324c"] and d["E324d"]["E324d"] and d["H42_A"]
    assert d["E324a"]["attainable_1e10"] is False        # reported: E310's 1e-10 target not attainable
    assert D("E310_resonator.json")["E310a"] is False      # CP41 verdict unchanged


def test_E328_atlas():
    d = D("E328_atlas_v2.json")
    assert d["n_architectures"] >= 26 and d["H42_0_stands"]
    for r in d["atlas"]:
        for f in d["fields"]:
            assert f in r


# ------------------------------------------------------------------ Track B
def test_E329_bitcheck():
    d = D("E329_0_bitcheck.json")
    assert d["bitwise_equal"] if "bitwise_equal" in d else list(d.values())[0]


@pytest.mark.skipif(not EX("E329_independent_replication.json"), reason="Track B not complete")
def test_E329_registered_verdict_recorded():
    d = D("E329_independent_replication.json")
    assert isinstance(d["E329a"], bool)


@pytest.mark.skipif(not EX("E331_mechanism_controls.json"), reason="Track B not complete")
def test_E331_controls_recorded():
    d = D("E331_mechanism_controls.json")
    for k in ("E331a", "E331b", "E331c"):
        assert isinstance(d[k], bool)


def test_trackB_verdicts_H42_5():
    r = D("E329_independent_replication.json")
    q = D("E330_dt_quarter.json")
    assert r["E329a"] and r["paired"]["mean"] < 0 and r["paired"]["z"] < -2       # registered prediction F failed
    assert q["E330a"] and abs(q["paired_dt_quarter"]["mean"] - q["paired_dt_half"]["mean"]) < 2 * q["combined_se"]
    assert r["cons_rel_max"] < 1e-3 and q["cons_rel_max"] < 1e-3


def test_E331_friction_channel():
    m = D("E331_mechanism_controls.json")
    assert m["E331a"] is False and m["E331b"] and m["E331c"]
    assert not m["rows"]["const_a"]["significant"] and m["fraction_of_effect"]["friction_only"] > 1.0


def test_E322_neighbourhood_all_negative():
    n = D("E322_neighbourhood.json")
    assert n["E322a"] and n["n_sig_neg"] == 8 and n["n_sig_pos"] == 0           # registered prediction F failed


def test_E331_a_eff_formula():
    import math
    from scipy.special import i0
    c = math.log(1.9) / 2
    assert abs((math.exp(-2 * c) * i0(2 * c)) ** -0.5 - D("E329_0_bitcheck.json")["a_eff_19"]) < 1e-12
