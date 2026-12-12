# heat-exchanger-pinch

[![tests](https://github.com/AryaSheth100/heat-exchanger-pinch/actions/workflows/tests.yml/badge.svg)](https://github.com/AryaSheth100/heat-exchanger-pinch/actions/workflows/tests.yml)

Heat integration and heat-exchanger design in Python. **Pinch analysis** (problem table algorithm, composite and grand composite curves, minimum units, Bath-formula area targets and supertargeting of ΔTmin) and **shell-and-tube exchanger design** (LMTD/F-factor and ε-NTU, Gnielinski and Kern correlations, pressure drops, and a search that sizes the smallest exchanger meeting the duty and pressure-drop limits).

![Pinch analysis](docs/pinch_analysis.png)

```text
$ python examples/pinch_analysis.py
dTmin = 10 C: QH,min = 7.5 MW, QC,min = 10.0 MW, pinch at 150 C (hot) / 140 C (cold)
without heat recovery: QH = 59.0 MW, QC = 61.5 MW -> pinch targets save 87% of the hot utility
minimum number of exchangers (MER design): 7
supertargeting: optimum dTmin = 9.0 C, total annual cost $1.66M/yr (area 27674 m2, 7 units)
```

The energy targets match the textbook answer for this four-stream problem (R. Smith, *Chemical Process Design and Integration*), which the tests check.

## Features

**Pinch analysis** (`hxpinch/pinch.py`)
- Problem table algorithm with shifted temperatures: minimum hot and cold utility, pinch temperature
- Hot and cold composite curves at the energy target; grand composite curve for utility placement
- Minimum number of units for a maximum-energy-recovery network (above and below the pinch)
- Area target from balanced composite curves (Bath formula, individual film coefficients)
- Supertargeting: annualized capital + energy cost vs ΔTmin, to choose ΔTmin *before* designing the network

**Exchanger design** (`hxpinch/exchanger.py`)
- LMTD and the Bowman F-correction for 1-shell / 2n-tube-pass exchangers
- ε-NTU for counterflow, parallel flow, 1-2 shell-and-tube and unmixed crossflow
- Tube side: Gnielinski correlation with the Petukhov friction factor (turbulent), Sieder-Tate (laminar), friction + return losses
- Shell side: Kern's method (equivalent diameter, crossflow area, heat-transfer and friction correlations)
- Bundle diameter from the Coulson & Richardson correlation; wall and fouling resistances
- Design search over tube passes, standard tube lengths and baffle spacings, with velocity, F-factor and pressure-drop constraints

## Usage

```bash
pip install numpy scipy matplotlib pytest
python -m pytest -q                       # 12 tests
python examples/pinch_analysis.py         # docs/pinch_analysis.png
python examples/exchanger_design.py       # docs/F_factor.png + three designs
```

```python
from hxpinch import Stream, problem_table, composite_curves, Fluid, design

streams = [Stream("C1", 20, 180, CP=200), Stream("H1", 250, 40, CP=150),
           Stream("C2", 140, 230, CP=300), Stream("H2", 200, 80, CP=250)]
r = problem_table(streams, dTmin=10)          # r.QH, r.QC, r.pinch_hot, r.pinch_cold

oil = Fluid("kerosene", m=20, cp=2470, rho=730, mu=4e-4, k=0.132, T_in=150, T_out=60, Rf=2e-4)
cw = Fluid("water", m=70.9, cp=4180, rho=996, mu=8e-4, k=0.615, T_in=25, T_out=40, Rf=2e-4)
print(design(tube=cw, shell=oil, dP_tube_max=35e3, dP_shell_max=35e3))
```

## How it works

### Energy targets before design

The key idea of pinch analysis is that you can calculate the *minimum* heating and cooling a process needs before designing any heat exchangers.

1. **Shift temperatures.** Move hot streams down and cold streams up by ΔTmin/2. Any hot and cold stream that now overlap in temperature can exchange heat with at least ΔTmin of driving force.
2. **Interval heat balances.** Between consecutive shifted temperatures, the surplus is `(ΣCP_hot − ΣCP_cold)·ΔT`.
3. **Cascade.** Pass each interval's surplus down to the next colder interval. Wherever the cumulative flow goes negative, heat would have to flow uphill. The most negative value is the minimum hot utility; adding it at the top makes the cascade feasible. The point where the feasible cascade reaches zero is the **pinch**, and what's left at the bottom is the minimum cold utility.

The pinch splits the problem in two. Above it the process is a heat sink and below it a heat source. Any heat transferred across it, any cooling above it, or any heating below it costs the same amount of extra hot *and* cold utility. On this example, respecting that rule cuts steam use by 87% compared with no heat recovery.

### Composite and grand composite curves

The **composite curves** combine all hot streams into one T-H curve and all cold streams into another. Sliding the cold curve until the closest vertical approach equals ΔTmin shows the targets directly: the overlap is the recoverable heat, and the overhangs are QH,min and QC,min. The **grand composite curve** (the feasible cascade plotted against shifted temperature) shows at which temperatures utilities are needed, which tells you whether cheaper low-pressure steam could replace high-pressure steam.

### Area targeting and choosing ΔTmin

A smaller ΔTmin saves energy but needs more area. The **Bath formula** estimates the minimum area for a given ΔTmin, assuming *vertical* heat transfer between the balanced composite curves (process streams plus utilities):

```
A_min = Σ over enthalpy intervals  (1/ΔT_LM,k) · Σ_i (q_i,k / h_i)
```

Combining that area with the minimum number of units and a capital cost law gives annualized capital; adding utility costs and sweeping ΔTmin gives the **supertargeting** curve in panel (c), with its optimum near 9 °C for these cost assumptions.

### Shell-and-tube design

![F factor](docs/F_factor.png)

Rating one geometry means:

1. **Tube side.** Velocity → Reynolds number → Gnielinski Nusselt number → h_tube. Pressure drop is pipe friction plus four velocity heads per pass for the return bends.
2. **Shell side.** Kern's method uses an equivalent diameter for the tube layout and the crossflow area between baffles to get h_shell and the shell-side pressure drop.
3. **Overall coefficient.** U adds the film, fouling and wall resistances in series.
4. **Required area.** `A = Q / (U · F · ΔT_LM)`, where F corrects the counterflow LMTD for multipass flow. The chart above shows why F matters: for high P and R, F falls off a cliff, which means the exchanger needs more shells in series.

The `design()` search loops over tube passes, standard tube lengths and baffle spacings. For each combination it adds tubes until the area meets the duty, rejecting designs that break the pressure-drop, tube-velocity or F ≥ 0.75 limits, and keeps the smallest feasible area. Tightening the allowed pressure drop shows the classic trade-off:

| ΔP limit per side | Design | Area | U |
|---|---|---|---|
| 70 kPa | 222 tubes × 6.10 m, 1 pass | 81.0 m² | 842 W/m²K |
| 35 kPa | 310 tubes × 4.88 m, 1 pass | 90.5 m² | 751 W/m²K |
| 20 kPa | 706 tubes × 2.44 m, 2 passes | 103.1 m² | 700 W/m²K |

Lower velocities mean lower heat-transfer coefficients, so you pay for pumping savings with area.

## Validation

| Test | Check |
|---|---|
| Problem table | QH = 7.5 MW, QC = 10 MW, pinch 150/140 °C for the Smith example |
| Energy balance | QH − QC equals total cold minus total hot duty for any ΔTmin; cascade never negative |
| Composite curves | closest vertical approach equals ΔTmin |
| Minimum units | 7 for the example (4 above the pinch, 3 below) |
| Area target | decreases monotonically as ΔTmin increases |
| ε-NTU vs LMTD | identical duty for counterflow |
| F-factor | `Q = U A F ΔT_LM` reproduces the 1-2 shell ε-NTU result exactly |
| Gnielinski | within 20% of Dittus-Boelter in turbulent flow |
| Design | meets duty and pressure-drop limits; re-rating reproduces it |

Fluid properties in the examples are typical values at the mean temperature; swap in your own for real designs.

## References

- B. Linnhoff et al., *A User Guide on Process Integration for the Efficient Use of Energy*, IChemE (1982).
- R. Smith, *Chemical Process Design and Integration*, Wiley.
- D. Q. Kern, *Process Heat Transfer*, McGraw-Hill (1950).
- V. Gnielinski, "New equations for heat and mass transfer in turbulent pipe and channel flow," *Int. Chem. Eng.* 16 (1976) 359–368.
- R. K. Sinnott, *Coulson & Richardson's Chemical Engineering Vol. 6: Design*, Butterworth-Heinemann.
- R. A. Bowman, A. C. Mueller, W. M. Nagle, "Mean temperature difference in design," *Trans. ASME* 62 (1940) 283–294.
