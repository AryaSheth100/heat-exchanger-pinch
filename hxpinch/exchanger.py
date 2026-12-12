"""Shell-and-tube heat exchanger rating and design.

SI units throughout: m, kg/s, Pa, W, K (temperature differences), deg C.

* LMTD with the Bowman F-correction for 1 shell pass / even tube passes
* effectiveness-NTU relations for common flow arrangements
* tube-side heat transfer (Gnielinski / Sieder-Tate) and pressure drop
* shell-side heat transfer and pressure drop by Kern's method
* a design search over tube passes, tube length and baffle spacing that
  finds the smallest exchanger meeting the duty and pressure-drop limits
"""

from dataclasses import dataclass

import numpy as np


@dataclass
class Fluid:
    name: str
    m: float          # mass flow, kg/s
    cp: float         # J/kg/K
    rho: float        # kg/m3
    mu: float         # Pa s
    k: float          # W/m/K
    T_in: float       # deg C
    T_out: float = None
    Rf: float = 0.0   # fouling resistance, m2 K/W

    @property
    def Pr(self):
        return self.cp * self.mu / self.k

    @property
    def C(self):
        return self.m * self.cp


# ----------------------------------------------------------- driving force
def lmtd(Th_in, Th_out, Tc_in, Tc_out, counter=True):
    if counter:
        d1, d2 = Th_in - Tc_out, Th_out - Tc_in
    else:
        d1, d2 = Th_in - Tc_in, Th_out - Tc_out
    if d1 <= 0 or d2 <= 0:
        raise ValueError("temperature cross: no positive driving force")
    return d1 if abs(d1 - d2) < 1e-9 else (d1 - d2) / np.log(d1 / d2)


def F_1_2N(Th_in, Th_out, Tc_in, Tc_out):
    """LMTD correction factor for 1 shell pass, 2, 4, ... tube passes (Bowman et al. 1940)."""
    R = (Th_in - Th_out) / (Tc_out - Tc_in)
    P = (Tc_out - Tc_in) / (Th_in - Tc_in)
    s = np.sqrt(R * R + 1.0)
    if abs(R - 1.0) < 1e-6:
        arg = (2 - P * (2 - s)) / (2 - P * (2 + s))
        if P >= 1 or arg <= 0:
            return np.nan
        return s * P / (1 - P) / np.log(arg)
    arg_num = (1 - P) / (1 - R * P)
    arg_den = (2 - P * (R + 1 - s)) / (2 - P * (R + 1 + s))
    if arg_num <= 0 or arg_den <= 0:
        return np.nan  # infeasible in one shell pass
    return s * np.log(arg_num) / ((R - 1) * np.log(arg_den))


def effectiveness(NTU, Cr, arrangement="counter"):
    """epsilon(NTU, Cr) for common arrangements (Cr = Cmin/Cmax)."""
    if Cr < 1e-12:
        return 1 - np.exp(-NTU)
    if arrangement == "counter":
        if abs(Cr - 1) < 1e-9:
            return NTU / (1 + NTU)
        e = np.exp(-NTU * (1 - Cr))
        return (1 - e) / (1 - Cr * e)
    if arrangement == "parallel":
        return (1 - np.exp(-NTU * (1 + Cr))) / (1 + Cr)
    if arrangement == "shell_1_2":
        s = np.sqrt(1 + Cr * Cr)
        e = np.exp(-NTU * s)
        return 2.0 / (1 + Cr + s * (1 + e) / (1 - e))
    if arrangement == "crossflow_unmixed":
        return 1 - np.exp(NTU ** 0.22 / Cr * (np.exp(-Cr * NTU ** 0.78) - 1))
    raise ValueError(f"unknown arrangement {arrangement}")


# ------------------------------------------------------------ correlations
def tube_side(fl, Nt, Np, di, L):
    """Tube-side coefficient (W/m2/K) and pressure drop (Pa)."""
    area = np.pi * di * di / 4 * Nt / Np
    v = fl.m / (fl.rho * area)
    Re = fl.rho * v * di / fl.mu
    Pr = fl.Pr
    if Re > 3000:
        f = (0.790 * np.log(Re) - 1.64) ** -2          # Petukhov (Darcy)
        Nu = (f / 8) * (Re - 1000) * Pr / (1 + 12.7 * np.sqrt(f / 8) * (Pr ** (2 / 3) - 1))
    else:
        f = 64.0 / Re
        Nu = max(3.66, 1.86 * (Re * Pr * di / L) ** (1 / 3))
        if 2300 < Re <= 3000:   # crude blend through transition
            f = max(f, 0.316 * Re ** -0.25)
    h = Nu * fl.k / di
    dP = Np * (f * L / di + 4.0) * fl.rho * v * v / 2.0   # friction + 4 velocity heads/pass for returns
    return h, dP, v, Re


def dittus_boelter(Re, Pr, heating=True):
    return 0.023 * Re ** 0.8 * Pr ** (0.4 if heating else 0.3)


def shell_side_kern(fl, Ds, B, do, pt, layout="triangular", L=None):
    """Kern's method: shell-side coefficient (W/m2/K) and pressure drop (Pa)."""
    if layout == "triangular":
        De = 1.10 / do * (pt * pt - 0.917 * do * do)
    else:
        De = 1.27 / do * (pt * pt - 0.785 * do * do)
    As = (pt - do) * Ds * B / pt
    Gs = fl.m / As
    Re = Gs * De / fl.mu
    h = 0.36 * fl.k / De * Re ** 0.55 * fl.Pr ** (1 / 3)
    Nb = max(int(L / B) - 1, 1) if L else 1
    f = np.exp(0.576 - 0.19 * np.log(Re))
    dP = f * Gs * Gs * Ds * (Nb + 1) / (2 * fl.rho * De)
    return h, dP, Gs / fl.rho, Re


def bundle_diameter(Nt, do, Np, layout="triangular"):
    """Coulson & Richardson bundle diameter correlation (pitch = 1.25 do)."""
    K1, n1 = {
        ("triangular", 1): (0.319, 2.142), ("triangular", 2): (0.249, 2.207),
        ("triangular", 4): (0.175, 2.285), ("triangular", 6): (0.0743, 2.499),
        ("square", 1): (0.215, 2.207), ("square", 2): (0.156, 2.291),
        ("square", 4): (0.158, 2.263), ("square", 6): (0.0402, 2.617),
    }[(layout, Np)]
    return do * (Nt / K1) ** (1 / n1)


# ----------------------------------------------------------------- design
@dataclass
class Design:
    Nt: int
    Np: int
    L: float
    Ds: float
    B: float
    area: float
    U: float
    h_tube: float
    h_shell: float
    dP_tube: float
    dP_shell: float
    v_tube: float
    F: float
    duty: float
    excess: float          # (A_provided / A_required - 1)

    def __str__(self):
        return (f"{self.Nt} tubes x {self.L:.2f} m, {self.Np} tube passes, shell ID {self.Ds * 1000:.0f} mm, "
                f"baffle spacing {self.B * 1000:.0f} mm\n"
                f"area {self.area:.1f} m2 ({100 * self.excess:+.1f}% over required), U = {self.U:.0f} W/m2K, "
                f"F = {self.F:.3f}\n"
                f"h_tube = {self.h_tube:.0f}, h_shell = {self.h_shell:.0f} W/m2K; tube velocity {self.v_tube:.2f} m/s\n"
                f"dP tube = {self.dP_tube / 1e3:.1f} kPa, dP shell = {self.dP_shell / 1e3:.1f} kPa")


def rate(tube, shell, Nt, Np, L, B_frac, do=0.01905, di=0.01483, pt_ratio=1.25, k_wall=45.0,
         layout="triangular", hot_in_tubes=False):
    """Rate one geometry: returns a Design (duty is the required duty)."""
    hot, cold = (tube, shell) if hot_in_tubes else (shell, tube)
    Q = hot.C * (hot.T_in - hot.T_out)
    Db = bundle_diameter(Nt, do, Np, layout)
    Ds = Db + 0.015 + 0.01 * Db         # fixed-tubesheet clearance
    B = B_frac * Ds
    ht, dPt, vt, _ = tube_side(tube, Nt, Np, di, L)
    hs, dPs, _, _ = shell_side_kern(shell, Ds, B, do, pt_ratio * do, layout, L)
    Rw = do * np.log(do / di) / (2 * k_wall)
    U = 1.0 / (1 / hs + shell.Rf + Rw + tube.Rf * do / di + do / (di * ht))
    F = 1.0 if Np == 1 else F_1_2N(hot.T_in, hot.T_out, cold.T_in, cold.T_out)
    dTlm = lmtd(hot.T_in, hot.T_out, cold.T_in, cold.T_out, counter=True)
    A_req = Q / (U * F * dTlm)
    A = Nt * np.pi * do * L
    return Design(Nt, Np, L, Ds, B, A, U, ht, hs, dPt, dPs, vt, F, Q, A / A_req - 1)


def design(tube, shell, dP_tube_max=70e3, dP_shell_max=70e3, hot_in_tubes=False,
           lengths=(2.44, 3.66, 4.88, 6.10), passes=(1, 2, 4), baffle_fracs=(0.3, 0.4, 0.5, 0.7),
           v_min=0.8, v_max=2.5, F_min=0.75, **geom):
    """Search tube passes, lengths and baffle spacing; for each, find the smallest
    tube count that delivers the duty within the pressure-drop limits.
    Returns the feasible design with the smallest area."""
    best = None
    for Np in passes:
        for L in lengths:
            for bf in baffle_fracs:
                for Nt in range(10, 3000, 2 if Np > 1 else 1):
                    try:
                        d = rate(tube, shell, Nt, Np, L, bf, hot_in_tubes=hot_in_tubes, **geom)
                    except ValueError:
                        break
                    if not np.isfinite(d.F) or d.F < F_min:
                        break
                    if d.v_tube < v_min:
                        break                      # more tubes only lowers the velocity further
                    if d.excess >= 0:
                        ok = (d.dP_tube <= dP_tube_max and d.dP_shell <= dP_shell_max
                              and d.v_tube <= v_max)
                        if ok:
                            if best is None or d.area < best.area:
                                best = d
                            break
                        # duty met but pressure drop too high: add tubes and keep looking
    if best is None:
        raise RuntimeError("no feasible design in the search space; relax pressure-drop limits")
    return best
