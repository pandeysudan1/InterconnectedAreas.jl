"""
    InterconnectedAreas

Physics-based ODE simulation library for a four-area hydropower system,
designed for inter-machine and inter-area oscillation studies.

# System
- 4 control areas × 5 hydro units = 20 generators (N_GEN = 20)
- IEEEG3 hydro turbine model  (penstock + surge tank)
- PID speed governor with droop
- ACE-based secondary frequency control
- Ring-topology tie-line synchronisation

# Quick start
```julia
using InterconnectedAreas

u_ss, _ = find_steady_state()                   # converge pre-disturbance SS
sol      = run_dynamic_sim(u_ss)                 # +15% load step at t = 10 s
fig1     = plot_summary(sol)                     # 4-panel summary
fig2     = plot_oscillations(sol)                # inter-machine detail
analyze_oscillation_modes(sol)                   # print mode frequencies
```
"""
module InterconnectedAreas

using ModelingToolkit
using OrdinaryDiffEq
using SteadyStateDiffEq
using DiffEqCallbacks
using LinearAlgebra
using Plots
using Printf

# ── MTK symbolic infrastructure (available for future model extensions) ──
@independent_variables t
const D = Differential(t)

# ── Module-private helper ──────────────────────────────────────────────
_mean(x) = sum(x) / length(x)

# ── Source files ───────────────────────────────────────────────────────
include("parameters.jl")
include("indices.jl")
include("model.jl")
include("initial_conditions.jl")
include("simulation.jl")
include("plotting.jl")

# ── Public API ─────────────────────────────────────────────────────────
export
    # Dimension constants
    N_AREAS, N_PER_AREA, N_GEN, N_STATES,
    # Base quantities
    f0, ω_s, S_base,
    # Generator parameters
    H_gen, D_gen,
    # Turbine / governor parameters
    Tw, Tg, Rg, Kp_gov, Ki_gov, Kd_gov, Tf_gov,
    # Operating point
    P_load0, P_gen0,
    # Network
    T_sync, X_int, X_ext,
    # Secondary control
    Ki_ace, B_freq,
    # Hydraulics
    A_surge, H_s0,
    # State-vector offset constants
    NS_GEN,
    IDX_DELTA, IDX_OMEGA, IDX_PM, IDX_GATE,
    IDX_Q, IDX_XI, IDX_XD, IDX_HST,
    # Index helpers
    gen_idx, gen_state, area_state, tie_state,
    # ODE
    hydro_4area!,
    # Initial conditions
    build_u0,
    # Simulation
    find_steady_state, run_dynamic_sim,
    # Plotting / analysis
    plot_summary, plot_oscillations, analyze_oscillation_modes

end # module
