"""Dimensional and unit-conversion regression tests (Directive 04, item 2).
Each assertion pins an inherited headline number to an independent pint computation.
Run: python3 -m pytest research/DNUM/TESTS -q"""
import os, sys
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "CLAUDE", "IMPLEMENTATIONS"))
pint = pytest.importorskip("pint")
from dnum import units_audit as U

A = U.audit()


def val(q, unit):
    return q.to(unit).magnitude


def test_ballast_mass_flow_is_1e20_kg_per_s():
    assert val(A["ballast_mdot_kg_s"], "kg/s") == pytest.approx(1e20, rel=1e-12)


def test_ballast_in_solar_masses_per_year_is_1p59e_minus3():
    # CLAUDE CP01 C01-6 and NEON CP02 sec. 4: 1.59e-3 Msun/yr. The synthesis's "1,587" is wrong by 1e6.
    v = val(A["ballast_Msun_per_yr"], "Msun/julian_year")
    assert v == pytest.approx(1.587e-3, rel=1e-3)
    assert abs(v - 1587.0) / 1587.0 > 0.999


def test_synthesis_formula_evaluates_to_1p59e_minus3():
    # 1e20 * 31,557,600 / 1.98847e30, the synthesis's own stated expression
    assert val(A["synthesis_formula_evaluated"], "Msun/julian_year") == pytest.approx(1.587e-3, rel=1e-3)


def test_eddington_ratios():
    e = A["eddington"]
    assert val(e["SgrA*"]["mdot_edd_Msun_yr"], "Msun/julian_year") == pytest.approx(0.0888, rel=2e-3)
    assert e["SgrA*"]["ballast_over_edd"].magnitude == pytest.approx(1.79e-2, rel=5e-3)
    assert e["M87*"]["ballast_over_edd"].magnitude == pytest.approx(1.10e-5, rel=5e-3)
    assert e["1e11 Msun"]["ballast_over_edd"].magnitude == pytest.approx(7.15e-7, rel=5e-3)


def test_supply_excess_sgrA():
    assert A["ballast_over_SgrA_supply_1e-8"].magnitude == pytest.approx(1.59e5, rel=5e-3)


def test_liouville_ceiling_and_critical_mass():
    assert val(A["ceiling_SgrA_300K_W"], "W") == pytest.approx(5.44e24, rel=5e-3)
    assert val(A["ceiling_M87_300K_W"], "W") == pytest.approx(1.44e31, rel=5e-3)
    assert val(A["Mcrit_1e26W_300K_Msun"], "Msun") == pytest.approx(1.72e7, rel=5e-3)
    assert val(A["T_needed_SgrA_1e26W_K"], "K") == pytest.approx(621.3, rel=1e-3)


def test_neon_cp01_theorem1_arithmetic():
    assert val(A["neon_cp01_Fcap_W_m2"], "W/m^2") == pytest.approx(24.19, rel=1e-3)
    assert val(A["neon_cp01_Mcrit_Msun"], "Msun") == pytest.approx(5.49e8, rel=2e-3)


def test_observable_arithmetic():
    assert val(A["wien_peak_300K_Hz"], "Hz") == pytest.approx(1.764e13, rel=1e-3)
    assert val(A["wien_peak_300K_eV"], "eV") == pytest.approx(0.0729, rel=1e-3)


def test_thermal_steady_state():
    assert val(A["Qsol0_W"], "W") == pytest.approx(23632, rel=1e-4)
    assert val(A["Tr0_K"], "K") == pytest.approx(343.13, abs=0.01)
    assert val(A["Te0_K"], "K") == pytest.approx(371.70, abs=0.01)


def test_dimensional_errors_are_caught():
    with pytest.raises(pint.DimensionalityError):
        (U.Q_(1e26, "W") / U.Q_(1e6, "J/kg")).to("Msun")      # a mass flow is not a mass
    with pytest.raises(pint.DimensionalityError):
        U.Q_(1.0, "W").to("K")
