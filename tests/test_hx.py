import numpy as np
import pytest

from hxpinch import (Stream, Utility, problem_table, composite_curves, min_units, area_target,
                     Fluid, lmtd, F_1_2N, effectiveness, tube_side, dittus_boelter, rate, design)

SMITH = [Stream("C1", 20, 180, 200), Stream("H1", 250, 40, 150),
         Stream("C2", 140, 230, 300), Stream("H2", 200, 80, 250)]
STEAM, CW = Utility("steam", 260, 259, 5.0, 120), Utility("cooling water", 15, 25, 2.0, 10)


# ------------------------------------------------------------------ pinch
def test_problem_table_textbook_targets():
    """Four-stream example from R. Smith, Chemical Process Design and Integration."""
    r = problem_table(SMITH, 10.0)
    assert r.QH == pytest.approx(7500.0)
    assert r.QC == pytest.approx(10000.0)
    assert (r.pinch_hot, r.pinch_cold) == (150.0, 140.0)


@pytest.mark.parametrize("dT", [5.0, 10.0, 20.0, 35.0])
def test_utilities_satisfy_overall_energy_balance(dT):
    r = problem_table(SMITH, dT)
    hot = sum(s.duty for s in SMITH if s.hot)
    cold = sum(s.duty for s in SMITH if not s.hot)
    assert r.QH - r.QC == pytest.approx(cold - hot)
    assert np.all(r.cascade >= -1e-9)


def test_composite_curves_touch_at_dTmin():
    (Hh, Th), (Hc, Tc), _ = composite_curves(SMITH, 10.0)
    H = np.linspace(max(Hh[0], Hc[0]), min(Hh[-1], Hc[-1]), 4001)
    gap = np.interp(H, Hh, Th) - np.interp(H, Hc, Tc)
    assert gap.min() == pytest.approx(10.0, abs=0.05)


def test_min_units():
    r = problem_table(SMITH, 10.0)
    assert min_units(SMITH, r) == 7   # above: 4 streams + steam -> 4; below: 3 + cw -> 3


def test_area_target_falls_as_dTmin_rises():
    a = [area_target(SMITH, dT, STEAM, CW) for dT in (5, 10, 20, 30)]
    assert all(x > y for x, y in zip(a, a[1:]))


# -------------------------------------------------------------- exchanger
def test_effectiveness_ntu_matches_lmtd_counterflow():
    Ch, Cc, UA = 5000.0, 8000.0, 12000.0
    Th_in, Tc_in = 150.0, 30.0
    eps = effectiveness(UA / Ch, Ch / Cc, "counter")
    Q = eps * Ch * (Th_in - Tc_in)
    Th_out, Tc_out = Th_in - Q / Ch, Tc_in + Q / Cc
    assert Q == pytest.approx(UA * lmtd(Th_in, Th_out, Tc_in, Tc_out), rel=1e-10)


def test_F_factor_consistent_with_shell_and_tube_effectiveness():
    Ch, Cc, UA = 6000.0, 9000.0, 10000.0
    Th_in, Tc_in = 180.0, 40.0
    eps = effectiveness(UA / Ch, Ch / Cc, "shell_1_2")
    Q = eps * Ch * (Th_in - Tc_in)
    Th_out, Tc_out = Th_in - Q / Ch, Tc_in + Q / Cc
    F = F_1_2N(Th_in, Th_out, Tc_in, Tc_out)
    assert 0 < F < 1
    assert Q == pytest.approx(UA * F * lmtd(Th_in, Th_out, Tc_in, Tc_out), rel=1e-8)


def test_gnielinski_close_to_dittus_boelter_in_turbulent_flow():
    water = Fluid("water", 1.0, 4180, 996, 8e-4, 0.615, 25.0)
    for Nt in (5, 10, 20):
        h, _, _, Re = tube_side(water, Nt, 1, 0.01483, 4.0)
        Nu_db = dittus_boelter(Re, water.Pr)
        assert h * 0.01483 / water.k == pytest.approx(Nu_db, rel=0.2)


def test_design_meets_duty_and_limits():
    oil = Fluid("kerosene", 20.0, 2470, 730, 4.0e-4, 0.132, 150.0, 60.0, Rf=2e-4)
    Q = oil.C * 90.0
    cw = Fluid("cooling water", Q / (4180 * 15), 4180, 996, 8.0e-4, 0.615, 25.0, 40.0, Rf=2e-4)
    d = design(cw, oil, dP_tube_max=50e3, dP_shell_max=50e3)
    assert d.excess >= 0 and d.dP_tube <= 50e3 and d.dP_shell <= 50e3
    # rating the chosen geometry again reproduces the same numbers
    again = rate(cw, oil, d.Nt, d.Np, d.L, d.B / d.Ds)
    assert again.area == pytest.approx(d.area)
