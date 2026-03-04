# InterconnectedAreas.jl

**Physics-based simulation library for multi-area hydropower frequency dynamics and TSO decision support**

[![Julia](https://img.shields.io/badge/Julia-1.9%2B-blueviolet?logo=julia)](https://julialang.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

---

## What is this?

`InterconnectedAreas.jl` is a Julia package that models the **dynamic frequency behaviour** of interconnected electrical grids with hydropower generation. It is built around a physics-based ODE formulation covering:

- **Swing equation** — rotor inertia and damping for each generator unit
- **IEEEG3 hydro turbine model** — penstock water hammer, non-minimum-phase zero, water starting time `Tw`
- **PID governor + droop control** — primary speed regulation per unit
- **Surge tank hydraulics** — slow reservoir head dynamics coupled to penstock
- **ACE-based secondary frequency control** — automatic generation control (AGC) integral restoring area frequency to nominal
- **Synchronous tie-lines** — inter-area power exchange via COI angle differences

The base model simulates **4 control areas × 5 hydro units = 20 generators / 168 states**, all coupled through a ring topology tie-line network.

---

## Why does this matter for TSOs?

Transmission System Operators (TSOs) must keep grid frequency within tight bands at all times. Every second of operation involves a live balance between generation and load. When that balance breaks — a large unit trips, a wind farm ramps down, or industrial demand surges — frequency deviates and the TSO must respond within seconds to minutes using a hierarchy of reserves.

This library provides TSOs and power system engineers with a **fast, simulation-based tool** to:

| Question | This library helps by... |
|:---|:---|
| How deep will frequency drop after a unit trip? | Simulating frequency nadir and RoCoF from the swing equation |
| How fast do governors respond across areas? | Modelling IEEEG3 hydro turbine dynamics with realistic water starting times |
| Will secondary control restore 50 Hz in time? | Running ACE-integrator AGC to steady state |
| How does a disturbance in Area 1 propagate to Area 4? | Computing tie-line power flows and inter-area oscillation modes |
| What droop setting minimises frequency nadir? | Running parametric sweeps over governor droop `R` |
| What oscillation modes exist in the interconnected system? | Zero-crossing analysis of area-average frequency deviation |

---

## Project structure

```
InterconnectedAreas.jl/
│
├── src/
│   ├── InterconnectedAreas.jl   # Module entry point, exports
│   ├── parameters.jl            # All physical constants (H, D, Tw, Tg, T_sync, …)
│   ├── indices.jl               # State vector layout: gen_state(), area_state(), tie_state()
│   ├── model.jl                 # ODE RHS: hydro_4area!(du, u, p, t)
│   ├── initial_conditions.jl    # build_u0() — staggered pre-disturbance IC
│   ├── simulation.jl            # find_steady_state(), run_dynamic_sim()
│   └── plotting.jl              # plot_summary(), plot_oscillations(), analyze_oscillation_modes()
│
├── examples/
│   ├── 01_basic_four_area.jl    # Baseline +15% load step, summary plots
│   ├── 02_load_step_study.jl    # Nadir vs. step magnitude comparison
│   ├── 03_droop_sensitivity.jl  # Parametric droop sweep
│   ├── 04_oscillation_modes.jl  # Inter-area oscillation mode analysis
│   └── run_all.jl               # Master runner — runs all examples end-to-end
│
├── examples_tso_interconection/
│   ├── 01_nordic_hvdc.jl        # Nordic area (NO/SE/FI/DK1/DK2) + HVDC emergency droop
│   ├── 02_continental_europe.jl # Continental Europe (DE/FR/NL/BE/AT) — N-1 unit trip
│   ├── 03_great_britain_hvdc.jl # Great Britain island + 4 HVDC links, RoCoF analysis
│   ├── 04_baltic_area.jl        # Baltic synchronisation (EE/LV/LT) + Nordic HVDC
│   ├── 05_north_american_eastern.jl  # Eastern Interconnection (PJM/NYISO/ISO-NE/MISO/ON), 60 Hz
│   ├── run_tso_examples.jl      # Master runner for all TSO examples
│   ├── TSO_INTERCONNECTION_STUDY.md  # Detailed write-up with physics insights
│   └── plots/                   # Generated PNG figures (gitignored by default)
│
├── Project.toml
└── Manifest.toml
```

---

## Quick start

### Install dependencies

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
```

### Run the base four-area simulation

```julia
using InterconnectedAreas

# 1. Find pre-disturbance steady state
u_ss, _ = find_steady_state()

# 2. Simulate a +15% load step in Area 1 at t = 10 s
sol = run_dynamic_sim(u_ss)

# 3. Plot
fig1 = plot_summary(sol)        # frequency, tie-lines, Pm, ACE
fig2 = plot_oscillations(sol)   # all 20 generator frequencies, rotor angles, gates, surge

# 4. Analyse oscillation modes
analyze_oscillation_modes(sol)
```

Expected output:
```
  Dominant oscillation modes (zero-crossing analysis):
  ────────────────────────────────────────────────
  Area   f_osc [Hz]   Period [s]   Comment
  ────────────────────────────────────────────────
     1       0.112         8.96    inter-area
     2       0.154         6.50    inter-area
     3       0.113         8.82    inter-area
     4       0.111         9.04    inter-area
```

### Run all examples

```bash
julia --project=. examples/run_all.jl
```

### Run the TSO interconnection studies

```bash
julia --project=. examples_tso_interconection/run_tso_examples.jl
```

---

## The five TSO case studies

The `examples_tso_interconection/` folder contains five self-contained simulations of real transmission areas. Each uses a 5-area aggregated LFC (Load Frequency Control) model with mHz-resolution frequency tracking, tight time-zoomed plots, and HVDC emergency droop where applicable.

### Study 1 — Nordic Synchronous Area + HVDC
**Areas:** Norway · Sweden · Finland · DK1 (Jutland) · DK2 (Zealand)
**Event:** 900 MW wind ramp-down in NO at t = 30 s
**Key features:** Slow hydro governors (Tg = 6–8 s), NorNed and Skagerrak HVDC emergency droop, Nordic AGC (RSM)

![Nordic](examples_tso_interconection/plots/01_nordic_hvdc.png)

---

### Study 2 — Continental Europe (CE)
**Areas:** Germany · France · Netherlands · Belgium · Austria
**Event:** 1000 MW thermal unit trip in DE at t = 60 s (ENTSO-E reference incident)
**Key features:** Strongly meshed grid, fast thermal governors (Tg = 2.5–3.5 s), FCR full deployment within 30 s, aFRR restoration

![CE](examples_tso_interconection/plots/02_continental_europe.png)

---

### Study 3 — Great Britain + HVDC Neighbours
**Areas:** GB (island) · FR · NL · NO · IE (all via HVDC)
**Event:** 1200 MW generation loss in GB at t = 30 s (Sizewell-B equivalent)
**Key features:** Low synchronous inertia (H ≈ 4 s), fast RoCoF, 4 HVDC emergency droop injections, RoCoF panel zoomed to first 20 s post-trip

![GB](examples_tso_interconection/plots/03_great_britain_hvdc.png)

---

### Study 4 — Baltic Area Synchronisation
**Areas:** Estonia · Latvia · Lithuania · Finland · Sweden
**Event:** +400 MW industrial load step in LT at t = 30 s
**Key features:** Small Baltic areas (H ≈ 3.5–4 s), EstLink / NordBalt / LitPol HVDC droop support, post-Baltic-Sync-Project topology

![Baltic](examples_tso_interconection/plots/04_baltic_area.png)

---

### Study 5 — North American Eastern Interconnection (60 Hz)
**Areas:** PJM · NYISO · ISO-NE · MISO · Ontario (IESO)
**Event:** 1500 MW generation trip in PJM at t = 30 s
**Key features:** 60 Hz nominal frequency, NERC BAL-003 compliance window (10 min), large synchronous inertia (H ≈ 5–6 s), no HVDC in this sub-network

![EI](examples_tso_interconection/plots/05_north_american_eastern.png)

---

## Physical model summary

### State vector layout (168 states for 4-area base model)

Each generator `(a, k)` occupies 8 contiguous states:

| Index | Variable | Units | Description |
|:---:|:---|:---:|:---|
| 1 | `δ` | rad | Rotor angle |
| 2 | `ω` | rad/s | Rotor speed deviation |
| 3 | `Pm` | p.u. | Mechanical power (turbine output) |
| 4 | `Pg` | p.u. | Governor valve position |
| 5 | `gate` | p.u. | Wicket gate position |
| 6 | `q` | p.u. | Water flow (penstock) |
| 7 | `∫gov` | p.u. | Governor PID integrator |
| 8 | `hst` | m | Surge tank head |

Plus 4 ACE integrator states and 4 COI tie-line angle states.

### Governing equations (per area, aggregated LFC form)

```
dΔf/dt  = (f₀/2H) · (ΔPm − ΔPtie − D·Δf − ΔP_dist + ΔP_hvdc)
dΔPm/dt = (1/Tg)  · (ΔPref − (1/R)·Δf − ΔPm)
d∫ACE/dt = B·Δf + ΔPtie
dδ/dt   = 2π·Δf
ΔPtie_a  = Σ_b  T_sync[a,b] · (δ_a − δ_b)
```

### Solver

All simulations use `Rodas5P()` — a stiff, 5th-order Rosenbrock-W method from [OrdinaryDiffEq.jl](https://docs.sciml.ai/OrdinaryDiffEq/stable/). Steady-state finding uses `DynamicSS(Rodas5P())` from [SteadyStateDiffEq.jl](https://docs.sciml.ai/SteadyStateDiffEq/stable/).

---

## Dependencies

| Package | Version | Role |
|:---|:---:|:---|
| `OrdinaryDiffEq` | 6 | ODE solver (`Rodas5P`) |
| `SteadyStateDiffEq` | 2 | Pre-disturbance steady state |
| `DiffEqCallbacks` | 3, 4 | `PresetTimeCallback` for load step |
| `Plots` | 1 | Visualisation (GR backend) |
| `Printf` | stdlib | Formatted console output |
| `LinearAlgebra` | stdlib | `norm()` for residual check |

---

## License

MIT — see [LICENSE](LICENSE).

---

## Citation / acknowledgement

If you use this library in academic or professional work, please cite the repository:

```
InterconnectedAreas.jl — Multi-area hydropower frequency dynamics for TSO decision support
https://github.com/pandeysudan1/InterconnectedAreas.jl
```

---

*Built with [Julia](https://julialang.org) · Solver: [SciML / DifferentialEquations.jl](https://sciml.ai)*
