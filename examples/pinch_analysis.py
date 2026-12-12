"""Pinch analysis of a two-reactor process: targets, composite curves, GCC, supertargeting."""
import _common  # noqa: F401
import os

import matplotlib.pyplot as plt
import numpy as np

from hxpinch import (Stream, Utility, composite_curves, grand_composite, min_units,
                     problem_table, supertarget)

# Four-stream example (R. Smith, Chemical Process Design and Integration). CP in kW/K.
streams = [
    Stream("C1 reactor 1 feed", 20, 180, 200, h=0.2),
    Stream("H1 reactor 1 product", 250, 40, 150, h=0.2),
    Stream("C2 reactor 2 feed", 140, 230, 300, h=0.2),
    Stream("H2 reactor 2 product", 200, 80, 250, h=0.2),
]
steam = Utility("HP steam", 260, 259, h=5.0, cost=100.0)       # $/kW/yr
cw = Utility("cooling water", 15, 25, h=2.0, cost=10.0)

r = problem_table(streams, 10.0)
hot_total = sum(s.duty for s in streams if s.hot)
cold_total = sum(s.duty for s in streams if not s.hot)
print(f"dTmin = 10 C: QH,min = {r.QH / 1e3:.1f} MW, QC,min = {r.QC / 1e3:.1f} MW, "
      f"pinch at {r.pinch_hot:.0f} C (hot) / {r.pinch_cold:.0f} C (cold)")
print(f"without heat recovery: QH = {cold_total / 1e3:.1f} MW, QC = {hot_total / 1e3:.1f} MW "
      f"-> pinch targets save {100 * (1 - r.QH / cold_total):.0f}% of the hot utility")
print(f"minimum number of exchangers (MER design): {min_units(streams, r)}")

dTs = np.arange(2.0, 40.5, 0.5)
st = supertarget(streams, dTs, steam, cw)
i = int(np.argmin(st[:, -1]))
print(f"supertargeting: optimum dTmin = {st[i, 0]:.1f} C, total annual cost ${st[i, -1] / 1e6:.2f}M/yr "
      f"(area {st[i, 3]:.0f} m2, {int(st[i, 4])} units)")

fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
(Hh, Th), (Hc, Tc), _ = composite_curves(streams, 10.0)
ax = axes[0]
ax.plot(Hh / 1e3, Th, color="#c2571a", lw=2, label="hot composite")
ax.plot(Hc / 1e3, Tc, color="#1f5aa6", lw=2, label="cold composite")
ax.axhline(r.pinch_hot, color="0.6", ls=":", lw=1)
ax.axhline(r.pinch_cold, color="0.6", ls=":", lw=1)
ax.annotate("pinch", (2, r.pinch_hot - 9), fontsize=9, color="0.4")
ax.annotate("", xy=(0, 8), xytext=(r.QC / 1e3, 8), arrowprops=dict(arrowstyle="<->", color="#1f5aa6"))
ax.annotate(f"QC,min = {r.QC / 1e3:.1f} MW", (0.5, 12), fontsize=9, color="#1f5aa6")
ax.annotate("", xy=(Hh[-1] / 1e3, 262), xytext=(Hc[-1] / 1e3, 262),
            arrowprops=dict(arrowstyle="<->", color="#c2571a"))
ax.annotate(f"QH,min = {r.QH / 1e3:.1f} MW", (Hh[-1] / 1e3 - 13, 268), fontsize=9, color="#c2571a")
ax.set_ylim(0, 285)
ax.set_xlabel("Enthalpy [MW]")
ax.set_ylabel("Temperature [°C]")
ax.set_title("(a) Composite curves, ΔTmin = 10 °C")
ax.legend(loc="lower right", fontsize=8)

ax = axes[1]
H, Ts = grand_composite(r)
ax.plot(H / 1e3, Ts, "o-", color="#2e8b57", ms=3)
ax.fill_betweenx(Ts, 0, H / 1e3, color="#2e8b57", alpha=0.08)
ax.set_xlabel("Net heat flow [MW]")
ax.set_ylabel("Shifted temperature [°C]")
ax.set_title("(b) Grand composite curve")

ax = axes[2]
ax.plot(st[:, 0], st[:, 6] / 1e6, label="energy", color="#c2571a")
ax.plot(st[:, 0], st[:, 5] / 1e6, label="annualized capital", color="#1f5aa6")
ax.plot(st[:, 0], st[:, 7] / 1e6, label="total", color="k", lw=2)
ax.axvline(st[i, 0], color="0.5", ls="--", lw=1)
ax.set_xlabel("ΔTmin [°C]")
ax.set_ylabel("Cost [$M / yr]")
ax.set_title(f"(c) Supertargeting: optimum ΔTmin ≈ {st[i, 0]:.0f} °C")
ax.legend(fontsize=8)
for ax in axes:
    ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(_common.DOCS, "pinch_analysis.png"), dpi=140)
