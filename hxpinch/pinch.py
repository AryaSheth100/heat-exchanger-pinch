"""Pinch analysis: energy targets, composite curves, area targets and supertargeting.

Units: temperatures in deg C, heat-capacity flowrates CP in kW/K, duties in
kW, film coefficients in kW/m2/K, areas in m2.
"""

from dataclasses import dataclass, field

import numpy as np


@dataclass
class Stream:
    name: str
    Ts: float           # supply temperature
    Tt: float           # target temperature
    CP: float           # heat-capacity flowrate m*cp, kW/K
    h: float = 0.5      # film heat-transfer coefficient, kW/m2/K (for area targeting)

    @property
    def hot(self):
        return self.Ts > self.Tt

    @property
    def duty(self):
        return self.CP * abs(self.Ts - self.Tt)


@dataclass
class PinchResult:
    dTmin: float
    QH: float                       # minimum hot utility
    QC: float                       # minimum cold utility
    pinch_shifted: float            # pinch in shifted temperature (None if threshold problem)
    T_shift: np.ndarray             # interval boundaries (shifted), descending
    cascade: np.ndarray             # feasible heat cascade at each boundary (GCC enthalpy)
    streams: list = field(repr=False, default_factory=list)

    @property
    def pinch_hot(self):
        return None if self.pinch_shifted is None else self.pinch_shifted + self.dTmin / 2

    @property
    def pinch_cold(self):
        return None if self.pinch_shifted is None else self.pinch_shifted - self.dTmin / 2


def _shift(s, dTmin):
    d = -dTmin / 2 if s.hot else dTmin / 2
    return s.Ts + d, s.Tt + d


def problem_table(streams, dTmin):
    """Linnhoff's problem table algorithm.

    1. Shift hot streams down and cold streams up by dTmin/2, so any two
       streams in the same shifted interval can exchange heat with at least
       dTmin of driving force.
    2. In each interval compute the surplus  sum(CP_hot) - sum(CP_cold)  times dT.
    3. Cascade the surpluses from the top. The most negative cumulative value
       is the minimum hot utility needed to make the cascade feasible
       (no negative heat flow); the point where the feasible cascade hits zero
       is the pinch.
    """
    bounds = sorted({t for s in streams for t in _shift(s, dTmin)}, reverse=True)
    T = np.array(bounds)
    surplus = np.zeros(len(T) - 1)
    for k in range(len(T) - 1):
        hi, lo = T[k], T[k + 1]
        net = 0.0
        for s in streams:
            a, b = _shift(s, dTmin)
            if max(a, b) >= hi and min(a, b) <= lo:   # stream spans the interval
                net += s.CP if s.hot else -s.CP
        surplus[k] = net * (hi - lo)
    infeasible = np.concatenate([[0.0], np.cumsum(surplus)])
    QH = max(0.0, -infeasible.min())
    cascade = infeasible + QH
    QC = cascade[-1]
    zero = np.where(np.isclose(cascade, 0.0, atol=1e-9))[0]
    pinch = float(T[zero[0]]) if zero.size and 0 < zero[0] < len(T) - 1 else (
        float(T[zero[0]]) if zero.size and QH > 0 and QC > 0 else None)
    return PinchResult(dTmin, QH, QC, pinch, T, cascade, list(streams))


def _composite(streams):
    """Composite curve (H, T) for a set of streams, H = 0 at the lowest temperature."""
    if not streams:
        return np.array([0.0]), np.array([0.0])
    T = np.array(sorted({t for s in streams for t in (s.Ts, s.Tt)}))
    H = [0.0]
    for k in range(len(T) - 1):
        lo, hi = T[k], T[k + 1]
        cp = sum(s.CP for s in streams if min(s.Ts, s.Tt) <= lo and max(s.Ts, s.Tt) >= hi)
        H.append(H[-1] + cp * (hi - lo))
    return np.array(H), T


def composite_curves(streams, dTmin):
    """Hot and cold composite curves positioned at the energy target.

    The cold curve is shifted right by QC so the two curves are exactly
    dTmin apart at the pinch.
    """
    res = problem_table(streams, dTmin)
    Hh, Th = _composite([s for s in streams if s.hot])
    Hc, Tc = _composite([s for s in streams if not s.hot])
    return (Hh, Th), (Hc + res.QC, Tc), res


def grand_composite(res):
    """Grand composite curve: (net heat flow, shifted temperature)."""
    return res.cascade, res.T_shift


def min_units(streams, res, n_hot_utils=1, n_cold_utils=1):
    """Minimum number of exchangers for maximum energy recovery:
    N = (N_streams_above - 1) + (N_streams_below - 1), counting utilities."""
    if res.pinch_shifted is None:
        n = len(streams) + (res.QH > 0) * n_hot_utils + (res.QC > 0) * n_cold_utils
        return n - 1
    p = res.pinch_shifted
    above = sum(1 for s in streams if max(_shift(s, res.dTmin)) > p + 1e-9) + (res.QH > 0) * n_hot_utils
    below = sum(1 for s in streams if min(_shift(s, res.dTmin)) < p - 1e-9) + (res.QC > 0) * n_cold_utils
    return (above - 1) + (below - 1)


@dataclass
class Utility:
    name: str
    T_in: float
    T_out: float
    h: float = 1.0
    cost: float = 0.0          # $/kW/yr


def area_target(streams, dTmin, hot_util, cold_util):
    """Minimum total area for vertical heat transfer between the balanced
    composite curves (the "Bath formula"):

        A_min = sum over enthalpy intervals  (1 / dT_LM,k) * sum_i (q_i,k / h_i)
    """
    res = problem_table(streams, dTmin)
    all_s = list(streams)
    if res.QH > 1e-9:
        all_s.append(Stream(hot_util.name, hot_util.T_in, hot_util.T_out,
                            res.QH / (hot_util.T_in - hot_util.T_out), hot_util.h))
    if res.QC > 1e-9:
        all_s.append(Stream(cold_util.name, cold_util.T_in, cold_util.T_out,
                            res.QC / (cold_util.T_out - cold_util.T_in), cold_util.h))
    hot = [s for s in all_s if s.hot]
    cold = [s for s in all_s if not s.hot]
    Hh, Th = _composite(hot)
    Hc, Tc = _composite(cold)
    # balanced curves have equal total enthalpy; align both at H = 0 at the cold end
    breaks = np.unique(np.concatenate([Hh, Hc]))
    breaks = breaks[breaks <= min(Hh[-1], Hc[-1]) + 1e-9]
    Thot = np.interp(breaks, Hh, Th)
    Tcold = np.interp(breaks, Hc, Tc)
    area = 0.0
    for k in range(len(breaks) - 1):
        dT1 = Thot[k + 1] - Tcold[k + 1]
        dT2 = Thot[k] - Tcold[k]
        if min(dT1, dT2) <= 0:
            return np.inf
        lm = dT1 if abs(dT1 - dT2) < 1e-9 else (dT1 - dT2) / np.log(dT1 / dT2)
        q_over_h = 0.0
        for group, Tlo, Thi in ((hot, Thot[k], Thot[k + 1]), (cold, Tcold[k], Tcold[k + 1])):
            for s in group:
                lo, hi = min(s.Ts, s.Tt), max(s.Ts, s.Tt)
                overlap = max(0.0, min(hi, Thi) - max(lo, Tlo))
                q_over_h += s.CP * overlap / s.h
        area += q_over_h / lm
    return area


def supertarget(streams, dTmins, hot_util, cold_util, capital=(10000.0, 800.0, 0.8),
                annualization=0.2):
    """Total annualized cost vs dTmin, to choose dTmin before designing the network.

    Capital: N_min exchangers of equal size,  cost = N * (a + b (A/N)^c),
    annualized with the given factor; energy: QH * cost_hot + QC * cost_cold.
    """
    a, b, c = capital
    rows = []
    for dT in dTmins:
        res = problem_table(streams, dT)
        A = area_target(streams, dT, hot_util, cold_util)
        N = max(min_units(streams, res), 1)
        cap = annualization * N * (a + b * (A / N) ** c)
        energy = res.QH * hot_util.cost + res.QC * cold_util.cost
        rows.append((dT, res.QH, res.QC, A, N, cap, energy, cap + energy))
    return np.array(rows)
