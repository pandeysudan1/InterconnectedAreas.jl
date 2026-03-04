# ================================================================
#  Example 04 — Oscillation Mode Analysis
#
#  Runs a longer simulation (180 s) then analyses:
#    • Dominant oscillation frequencies via zero-crossing
#    • Area frequency deviation signals
#    • Intra-area rotor angle spread (inter-machine oscillations)
#    • Inter-area angle differences via tie-line COI states
#
#  Run from the project root:
#    julia --project=. examples/04_oscillation_modes.jl
# ================================================================

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using InterconnectedAreas
using Plots
using Printf

mkpath(joinpath(@__DIR__, "plots"))

mean_local(x) = sum(x) / length(x)

println("=" ^ 60)
println("  Example 04: Oscillation Mode Analysis")
println("=" ^ 60)

# ── Simulate with a longer window for clearer modal content ───────
u_ss, _ = find_steady_state(verbose = false)

sol = run_dynamic_sim(u_ss;
                      tspan   = (0.0, 180.0),
                      saveat  = 0.02,
                      verbose = true)

tv = sol.t

# ── Zero-crossing mode analysis (built-in function) ───────────────
analyze_oscillation_modes(sol; t_start = 15.0)

# ─────────────────────────────────────────────────────────────────
#  Panel 1 — Area frequency deviations [mHz]
# ─────────────────────────────────────────────────────────────────
area_colors = [:steelblue, :firebrick, :seagreen, :darkorange]

p_dev = plot(title  = "Area Frequency Deviations Δf  (+15% load step at t = 10 s)",
             xlabel = "Time [s]", ylabel = "Δf [mHz]",
             size   = (1050, 370))
hline!(p_dev, [0.0]; color = :black, lw = 1, ls = :dash, label = "")

for a in 1:N_AREAS
    Δf_mHz = [mean_local([sol[gen_state(gen_idx(a,k), IDX_OMEGA)][j]
                          for k in 1:N_PER_AREA]) / ω_s * f0 * 1000
              for j in eachindex(tv)]
    plot!(p_dev, tv, Δf_mHz; color = area_colors[a], lw = 2, label = "Area $a")
end

# ─────────────────────────────────────────────────────────────────
#  Panel 2 — Intra-area angle differences within Area 1
# ─────────────────────────────────────────────────────────────────
unit_colors = [:royalblue, :dodgerblue, :deepskyblue, :cornflowerblue, :skyblue]

p_intra = plot(title  = "Intra-Area Rotor Angle Differences  (Area 1, Gk − G1)",
               xlabel = "Time [s]", ylabel = "Δδ [°]",
               size   = (1050, 370))
hline!(p_intra, [0.0]; color = :black, lw = 1, ls = :dash, label = "")

δ_ref = rad2deg.(sol[gen_state(gen_idx(1, 1), IDX_DELTA)])
for k in 2:N_PER_AREA
    δ_k = rad2deg.(sol[gen_state(gen_idx(1, k), IDX_DELTA)])
    plot!(p_intra, tv, δ_k .- δ_ref;
          color = unit_colors[k], lw = 1.8, label = "G$k − G1  (Area 1)")
end

# ─────────────────────────────────────────────────────────────────
#  Panel 3 — Inter-area angle differences  (COI)
# ─────────────────────────────────────────────────────────────────
p_inter = plot(title  = "Inter-Area COI Angle Differences  (Area a − Area 1)",
               xlabel = "Time [s]", ylabel = "Δδ_tie [°]",
               size   = (1050, 370))
hline!(p_inter, [0.0]; color = :black, lw = 1, ls = :dash, label = "")

δ_tie1 = rad2deg.(sol[tie_state(1)])
for a in 2:N_AREAS
    δ_tie_a = rad2deg.(sol[tie_state(a)])
    plot!(p_inter, tv, δ_tie_a .- δ_tie1;
          color = area_colors[a], lw = 2, label = "Area $a − Area 1")
end

# ─────────────────────────────────────────────────────────────────
#  Combined figure
# ─────────────────────────────────────────────────────────────────
fig = plot(p_dev, p_intra, p_inter;
           layout        = (3, 1),
           size          = (1100, 1100),
           left_margin   = 8Plots.mm,
           bottom_margin = 5Plots.mm,
           plot_title    = "Oscillation Mode Analysis — Four-Area Hydropower System")

savefig(fig, joinpath(@__DIR__, "plots", "04_oscillation_modes.png"))
println("\nSaved → examples/plots/04_oscillation_modes.png")

# ─────────────────────────────────────────────────────────────────
#  Quantitative summary — intra-area angle spread
# ─────────────────────────────────────────────────────────────────
t_mask = tv .>= 50.0
println("\n  Max intra-area rotor angle spread (t = 50..$(tv[end]) s):")
println("  " * "─" ^ 38)
for a in 1:N_AREAS
    spreads = [maximum(abs.(rad2deg.(sol[gen_state(gen_idx(a,k), IDX_DELTA)][t_mask])
                            .- rad2deg.(sol[gen_state(gen_idx(a,1), IDX_DELTA)][t_mask])))
               for k in 2:N_PER_AREA]
    @printf("  Area %d :  max |Δδ| = %.4f °\n", a, maximum(spreads))
end

println("\n" * "=" ^ 60)
println("  Example 04 complete")
println("=" ^ 60)
