# Rocket Propulsion Analysis

A self-directed series of rocket propulsion simulations in Python, built from first principles and validated against reference data.

## Roadmap
1. **Quasi-1D isentropic nozzle flow solver** (Complete)
2. Chamber thermochemistry with NASA CEA (RocketCEA): propellant trade studies (In Progress)
3. Engine sizing tool and Rao bell nozzle contour
4. Regenerative cooling analysis (Bartz heat-transfer correlation)
5. Injector and feed system analysis
6. Axisymmetric nozzle CFD (SU2/OpenFOAM), validated against the 1D solver

## Milestone 1: quasi-1D isentropic nozzle solver
**Assumptions:** calorically perfect gas, steady, adiabatic, inviscid, 1D, frozen composition.

- **1.1 Area–Mach solver:** M from A/A* and γ, with a subsonic/supersonic flag; bracketed root finder (`scipy.optimize.brentq`) with justified brackets. Check: γ = 1.4, A/A* = 2.0 → M ≈ 0.306 / 2.197.
  - **Resolved:** Gamma: 1.4, A/A* = 2.0 gives M = 0.306 (Subsonic), and M = 2.197 (Supersonic)

- **1.2 Isentropic ratios:** p/p₀, T/T₀, ρ/ρ₀ vs M and γ, checked against a standard table.
  - **Resolved:** Ratios confirmed to match the standard isentropic tables.

- **1.3 Geometry:** conical converging-diverging nozzle r(x) from throat radius, contraction ratio, expansion ratio, and half-angles (15° divergent). Bonus: circular-arc throat blend.
  - **Resolved:** Conical Nozzle Throat Radius: 25 mm, Contraction Ratio: 4, Expansion Ratio Epsilon: 10, convergent half angle = 30°, divergent half angle = 15°.

    ![Conical Nozzle structure with above specs](nozzle_geometry.png)

- **1.4 Flow field:** M(x), p(x), T(x), u(x), switching branches at the throat; stacked-subplot figure.
  - **Resolved:**

    ![Plotted the Mach, pressure, temperature, and flow velocity along the central axis of the nozzle](nozzle_engine.png)

- **1.5 Performance:** mass flow, c*, exit M/p/u, C_F, thrust, Isp (sea level and vacuum), printed as a table with units.
  - **Resolved:** computed mass flow as mdot: 7.7503 kg/s, c* = 1773.41 m/s, Throat Area: 1.9635e-3 m², Exhaust Mach M_e: 3.278, Exhaust Pressure p_e: 87,760.9 Pa (Overexpanded at sea level, underexpanded in vacuum), Exhaust Temp T_e: 1686.95 K, Exhaust Velocity u_e: 2867.49 m/s. Full output under the test case below.

- **1.6 Trade study:** C_F vs ε (2–100) at sea level, 50 kPa, and vacuum; mark and explain the optimum ε. Stretch: locate a normal shock inside an overexpanded nozzle.
  - **Resolved:** Optimum ε = 8.9731 at sea level (C_F = 1.5986) and ε = 15.3546 at 50 kPa (C_F = 1.6829), found with `brentq` where p_e = p_a. Vacuum has no optimum: C_F keeps rising with ε.

    ![C_F vs expansion ratio at sea level, 50 kPa, and vacuum, with optimums marked](cf_trade_study.png)

**Test case**

| Pc | Tc | γ | Molar mass | Throat diameter | ε | Ambient pressure |
|---|---|---|---|---|---|---|
| 7.0 MPa | 3500 K | 1.20 | 22.0 kg/kmol | 50 mm | 10 | 101,325 Pa |

```text
Engine:
Mass Flow..........................     7.750 kg/s
Characteristic Velocity............  1773.409 m/s

Exhaust:
Exhaust Velocity...................  2867.486 m/s
Exhaust Mach.......................     3.278
Exhaust Pressure................... 87760.905 Pa

Sea Level:
Thrust............................. 21957.577 N
Thrust Coefficient.................     1.598
Specific Impulse...................   288.898 s

Vacuum:
Thrust............................. 23947.089 N
Thrust Coefficient.................     1.742
Specific Impulse...................   315.074 s
```

## Setup
```bash
python -m venv .venv
.venv/bin/pip install numpy scipy matplotlib
```

## References
- Sutton & Biblarz, *Rocket Propulsion Elements*
- Huzel & Huang, *Design of Liquid Propellant Rocket Engines* (NASA SP-125)
- Hill & Peterson, *Mechanics and Thermodynamics of Propulsion*
