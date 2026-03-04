# ================================================================
#  Example 02 — Load Step Magnitude Study
#
#  Compares system response for three disturbance sizes:
#    +5%, +15%, +25% of Area 1's initial load
#
#  Outputs:
#    • Overlay frequency plot for Area 1
#    • Table of frequency nadir and quasi-steady-state error
#
#  Run from the project root:
#    julia --project=. examples/02_load_step_study.jl
# ================================================================

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using InterconnectedAreas
using Plots
using Printf

mkpath(joinpath(@__DIR__, "plots"))

mean(x) = sum(x) / length(x)

println("=" ^ 60)
println("  Example 02: Load Step Magnitude Study")
println("=" ^ 60)

# ── Shared steady state ───────────────────────────────────────────
u_ss, _ = find_steady_state(verbose = false)

step_pcts  = [0.05, 0.15, 0.25]
step_colors = [:steelblue, :firebrick, :seagreen]
solutions  = []

for pct in step_pcts
    ΔP = P_load0[1] * pct
    @printf("  Simulating +%.0f%% load step (ΔP = %.4f p.u.) ...\n", pct * 100, ΔP)
    sol = run_dynamic_sim(u_ss;
                          tspan   = (0.0, 120.0),
                          ΔP_step = ΔP,
                          verbose = false)
    push!(solutions, sol)
end

# ── Plot: Area 1 frequency for all three scenarios ────────────────
p_cmp = plot(title  = "Area 1 Frequency — Load Step Comparison",
             xlabel = "Time [s]", ylabel = "Frequency [Hz]",
             size   = (1000, 420), legend = :bottomright)
hline!(p_cmp, [50.0]; color = :black, lw = 1, ls = :dash, label = "50 Hz")

for (sol, pct, c) in zip(solutions, step_pcts, step_colors)
    tv = sol.t
    f1 = [50.0 + sol[gen_state(gen_idx(1,1), IDX_OMEGA)][j] / ω_s * f0
          for j in eachindex(tv)]
    plot!(p_cmp, tv, f1; color = c, lw = 2,
          label = @sprintf("+%.0f%% (ΔP = %.3f p.u.)", pct * 100, P_load0[1] * pct))
end

# ── Plot: All area frequencies for the +15% case ─────────────────
area_colors = [:steelblue, :firebrick, :seagreen, :darkorange]
sol_ref = solutions[2]   # +15% case
tv_ref  = sol_ref.t

p_areas = plot(title  = "Area Frequency Response to +15% Load Step",
               xlabel = "Time [s]", ylabel = "Frequency [Hz]",
               size   = (1000, 420))
hline!(p_areas, [50.0]; color = :black, lw = 1, ls = :dash, label = "50 Hz")
for a in 1:N_AREAS
    f_a = [50.0 + mean([sol_ref[gen_state(gen_idx(a,k), IDX_OMEGA)][j]
                        for k in 1:N_PER_AREA]) / ω_s * f0
           for j in eachindex(tv_ref)]
    plot!(p_areas, tv_ref, f_a; color = area_colors[a], lw = 2.2,
          label = "Area $a")
end

# ── Nadir table ───────────────────────────────────────────────────
println("\n  Frequency nadir & quasi-SS deviation (Area 1, Gen 1):")
println("  " * "─" ^ 50)
println("  Step     Nadir [Hz]    Δf_nadir [mHz]   Δf_ss [mHz]")
println("  " * "─" ^ 50)
for (sol, pct) in zip(solutions, step_pcts)
    tv = sol.t
    f1 = [50.0 + sol[gen_state(gen_idx(1,1), IDX_OMEGA)][j] / ω_s * f0
          for j in eachindex(tv)]
    nadir = minimum(f1)
    f_ss  = mean(f1[end-50:end])
    @printf("  +%3.0f%%   %10.4f    %+8.1f         %+7.1f\n",
            pct * 100, nadir, (nadir - 50.0) * 1000, (f_ss - 50.0) * 1000)
end

# ── Save ──────────────────────────────────────────────────────────
savefig(p_cmp,   joinpath(@__DIR__, "plots", "02_step_comparison.png"))
savefig(p_areas, joinpath(@__DIR__, "plots", "02_area_frequencies.png"))
println("\nSaved → examples/plots/02_step_comparison.png")
println("Saved → examples/plots/02_area_frequencies.png")
