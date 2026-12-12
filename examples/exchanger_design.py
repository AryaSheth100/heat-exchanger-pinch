"""Design a shell-and-tube cooler for kerosene, then map the F-factor feasibility region."""
import _common  # noqa: F401
import os

import matplotlib.pyplot as plt
import numpy as np

from hxpinch import F_1_2N, Fluid, design

# Typical property values at mean temperature (kerosene ~105 C, water ~32 C)
oil = Fluid("kerosene", m=20.0, cp=2470, rho=730, mu=4.0e-4, k=0.132, T_in=150.0, T_out=60.0, Rf=2e-4)
Q = oil.C * (oil.T_in - oil.T_out)
cw = Fluid("cooling water", m=Q / (4180 * 15), cp=4180, rho=996, mu=8.0e-4, k=0.615,
           T_in=25.0, T_out=40.0, Rf=2e-4)
print(f"duty {Q / 1e6:.2f} MW, cooling water {cw.m:.1f} kg/s (water in tubes, kerosene in shell)")
for limit in (70e3, 35e3, 20e3):
    d = design(cw, oil, dP_tube_max=limit, dP_shell_max=limit)
    print(f"\n-- pressure-drop limit {limit / 1e3:.0f} kPa per side --\n{d}")

# F-factor chart: why multipass exchangers need care
fig, ax = plt.subplots(figsize=(7, 4.8))
P = np.linspace(0.01, 0.99, 400)
for R in (0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0):
    F = []
    for p in P:
        Tc_in, Th_in = 0.0, 1.0
        Tc_out = p
        Th_out = Th_in - R * (Tc_out - Tc_in)
        F.append(F_1_2N(Th_in, Th_out, Tc_in, Tc_out) if Th_out > Tc_in else np.nan)
    ax.plot(P, F, label=f"R = {R}")
ax.axhline(0.75, color="k", ls="--", lw=1)
ax.text(0.02, 0.73, "practical minimum F = 0.75", fontsize=8, va="top")
ax.set_ylim(0.5, 1.01)
ax.set_xlabel("P = (t₂ − t₁)/(T₁ − t₁)")
ax.set_ylabel("F")
ax.set_title("LMTD correction factor, 1 shell pass / 2n tube passes")
ax.legend(fontsize=8, ncol=2)
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(_common.DOCS, "F_factor.png"), dpi=140)
