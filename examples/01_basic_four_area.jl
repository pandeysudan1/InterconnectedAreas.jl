# ================================================================
#  Example 01 — Basic Four-Area Simulation
#
#  Demonstrates the minimal workflow:
#    1. Activate the package
#    2. Find a consistent steady-state initial condition
#    3. Apply a +15% load step in Area 1 at t = 10 s
#    4. Save summary and oscillation plots
#
#  Run from the project root:
#    julia --project=. examples/01_basic_four_area.jl
# ================================================================

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using InterconnectedAreas
using Plots
using Printf

mkpath(joinpath(@__DIR__, "plots"))

println("=" ^ 60)
println("  Example 01: Basic Four-Area Simulation")
println("  $(N_AREAS) areas × $(N_PER_AREA) units = $(N_GEN) generators")
println("  State dimension: $(N_STATES)")
println("=" ^ 60)

# ── Step 1: Steady-state initial conditions ──────────────────────
u_ss, _ = find_steady_state(verbose = true)

println("\n  Pre-disturbance operating point:")
for a in 1:N_AREAS
    pm = mean([u_ss[gen_state(gen_idx(a, k), IDX_PM)] for k in 1:N_PER_AREA])
    @printf("    Area %d:  Pm = %.4f p.u.  (load = %.4f p.u.)\n",
            a, pm, P_load0[a] / N_PER_AREA)
end

# ── Step 2: Dynamic simulation (+15% load step at t = 10 s) ─────
sol = run_dynamic_sim(u_ss;
                      tspan   = (0.0, 120.0),
                      ΔP_step = P_load0[1] * 0.15,
                      t_step  = 10.0,
                      verbose = true)

# ── Step 3: Plot ──────────────────────────────────────────────────
fig1 = plot_summary(sol)
fig2 = plot_oscillations(sol)

savefig(fig1, joinpath(@__DIR__, "plots", "01_summary.png"))
savefig(fig2, joinpath(@__DIR__, "plots", "01_oscillations.png"))
println("\nSaved → examples/plots/01_summary.png")
println("Saved → examples/plots/01_oscillations.png")

# ── Step 4: Mode analysis ─────────────────────────────────────────
analyze_oscillation_modes(sol)

println("\n" * "=" ^ 60)
println("  Example 01 complete — retcode: $(sol.retcode)")
println("=" ^ 60)
