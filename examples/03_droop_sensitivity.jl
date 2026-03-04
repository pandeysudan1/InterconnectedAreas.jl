# ================================================================
#  Example 03 — Governor Droop Sensitivity
#
#  Sweeps the droop setting R ∈ {0.02, 0.05, 0.08, 0.12} across
#  all governors and compares:
#    • Frequency nadir
#    • Quasi-steady-state frequency deviation
#    • Tie-line power oscillations
#
#  Lower droop → stiffer governor response → smaller nadir drop,
#  but larger synchronising forces and potentially more oscillatory.
#
#  Run from the project root:
#    julia --project=. examples/03_droop_sensitivity.jl
# ================================================================

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using InterconnectedAreas
using OrdinaryDiffEq
using DiffEqCallbacks
using Plots
using Printf

mkpath(joinpath(@__DIR__, "plots"))

mean(x) = sum(x) / length(x)

println("=" ^ 60)
println("  Example 03: Governor Droop Sensitivity")
println("=" ^ 60)

# ── Build a closure that overrides the droop for all generators ───
function make_droop_ode(R_val)
    _Rg = fill(R_val, N_GEN)
    function ode!(du, u, p, _t)
        ΔP_load1 = p[1]
        δ    = [u[gen_state(i, IDX_DELTA)] for i in 1:N_GEN]
        Δω   = [u[gen_state(i, IDX_OMEGA)] for i in 1:N_GEN]
        Pm   = [u[gen_state(i, IDX_PM)]    for i in 1:N_GEN]
        gate = [u[gen_state(i, IDX_GATE)]  for i in 1:N_GEN]
        q    = [u[gen_state(i, IDX_Q)]     for i in 1:N_GEN]
        xi   = [u[gen_state(i, IDX_XI)]    for i in 1:N_GEN]
        xd   = [u[gen_state(i, IDX_XD)]    for i in 1:N_GEN]
        h_st = [u[gen_state(i, IDX_HST)]   for i in 1:N_GEN]
        ∫ACE  = [u[area_state(a)] for a in 1:N_AREAS]
        δ_tie = [u[tie_state(a)]  for a in 1:N_AREAS]

        Δω_area = [mean([Δω[gen_idx(a, k)] for k in 1:N_PER_AREA])
                   for a in 1:N_AREAS]

        P_tie_out = [
            sum(T_sync[a,b] * (δ_tie[a] - δ_tie[b])
                for b in 1:N_AREAS if a != b && T_sync[a,b] > 0)
            for a in 1:N_AREAS
        ]

        P_elec = zeros(eltype(u), N_GEN)
        for a in 1:N_AREAS, k in 1:N_PER_AREA
            i    = gen_idx(a, k)
            Pe_i = Pm[i]
            for k2 in 1:N_PER_AREA
                k2 == k && continue
                j = gen_idx(a, k2)
                Pe_i += (1.0 / X_int) * sin(δ[i] - δ[j]) * 0.05
            end
            for b in 1:N_AREAS
                (b == a || T_sync[a,b] == 0) && continue
                for k2 in 1:N_PER_AREA
                    j = gen_idx(b, k2)
                    Pe_i += (1.0 / X_ext) * sin(δ[i] - δ[j]) *
                            T_sync[a,b] * 0.01
                end
            end
            P_elec[i] = Pe_i
        end

        P_load    = collect(P_load0)
        P_load[1] += ΔP_load1

        ACE = [P_tie_out[a] + B_freq[a] * (Δω_area[a] / ω_s) * f0
               for a in 1:N_AREAS]
        ω_ref_corr = [-Ki_ace[a] * ∫ACE[a] / N_PER_AREA for a in 1:N_AREAS]

        for a in 1:N_AREAS, k in 1:N_PER_AREA
            i   = gen_idx(a, k)
            M   = 2 * H_gen[i] / ω_s
            ω_err = -(Δω[i] / ω_s) + ω_ref_corr[a] - _Rg[i] * (Pm[i] - P_gen0[a])
            dxi   = Ki_gov[i] * ω_err
            dxd   = (Kd_gov[i] * ω_err - xd[i]) / Tf_gov[i]
            y_dem = clamp(Kp_gov[i] * ω_err + xi[i] + xd[i] + P_gen0[a], 0.05, 1.0)
            dgate = (y_dem - gate[i]) / Tg[i]
            q_res = sqrt(max(H_s0[i] + h_st[i], 1.0) / H_s0[i])
            dh_st = (q_res - (1.0 + q[i])) * H_s0[i] / A_surge[i]
            Δh    = -2.0 * q[i] + h_st[i] / H_s0[i]
            dq    = (gate[i] - (1.0 + q[i]) + Δh) / Tw[i]
            Pm_new = (gate[i] - Tw[i] * dq) * (1.0 + Δh)
            dΔω   = (Pm[i] - P_elec[i] - D_gen[i] * Δω[i] / ω_s) / M
            dδ    = Δω[i]
            dPm   = (Pm_new - Pm[i]) / 0.01
            du[gen_state(i, IDX_DELTA)] = dδ
            du[gen_state(i, IDX_OMEGA)] = dΔω
            du[gen_state(i, IDX_PM)]    = dPm
            du[gen_state(i, IDX_GATE)]  = dgate
            du[gen_state(i, IDX_Q)]     = dq
            du[gen_state(i, IDX_XI)]    = dxi
            du[gen_state(i, IDX_XD)]    = dxd
            du[gen_state(i, IDX_HST)]   = dh_st
        end
        for a in 1:N_AREAS
            du[area_state(a)] = ACE[a]
            du[tie_state(a)]  = Δω_area[a]
        end
        return nothing
    end
    return ode!
end

# ── Sweep ─────────────────────────────────────────────────────────
droop_vals   = [0.02, 0.05, 0.08, 0.12]
droop_colors = [:royalblue, :firebrick, :seagreen, :darkorange]

u_ss, _ = find_steady_state(verbose = false)
ΔP       = P_load0[1] * 0.15
tspan    = (0.0, 120.0)

p_droop = plot(title  = "Area 1 Frequency — Droop Sensitivity (R sweep)",
               xlabel = "Time [s]", ylabel = "Frequency [Hz]",
               size   = (1000, 440), legend = :bottomright)
hline!(p_droop, [50.0]; color = :black, lw = 1, ls = :dash, label = "50 Hz")

p_tie_droop = plot(title  = "Tie-Line 1→2 Power — Droop Sensitivity",
                   xlabel = "Time [s]", ylabel = "Power [p.u.]",
                   size   = (1000, 380))

println("\n  Droop    Nadir [Hz]   Δf_nadir [mHz]   Δf_ss [mHz]")
println("  " * "─" ^ 52)

for (R, c) in zip(droop_vals, droop_colors)
    ode_fn  = make_droop_ode(R)
    load_cb = PresetTimeCallback([10.0], intg -> (intg.p[1] = ΔP))
    prob    = ODEProblem(ode_fn, u_ss, tspan, [0.0])
    sol     = solve(prob, Rodas5P();
                    callback = load_cb, initializealg = NoInit(),
                    abstol = 1e-7, reltol = 1e-7,
                    dtmax = 0.02, saveat = 0.02, maxiters = 5_000_000)

    tv = sol.t
    f1 = [50.0 + sol[gen_state(gen_idx(1,1), IDX_OMEGA)][j] / ω_s * f0
          for j in eachindex(tv)]
    tie12 = T_sync[1,2] .* (sol[tie_state(1)] .- sol[tie_state(2)])

    nadir = minimum(f1)
    f_ss  = mean(f1[end-50:end])
    @printf("  R=%.2f   %9.4f    %+8.1f         %+7.1f\n",
            R, nadir, (nadir - 50.0) * 1000, (f_ss - 50.0) * 1000)

    plot!(p_droop,    tv, f1;    color = c, lw = 2, label = "R = $R")
    plot!(p_tie_droop, tv, tie12; color = c, lw = 2, label = "R = $R")
end

savefig(p_droop,     joinpath(@__DIR__, "plots", "03_droop_frequency.png"))
savefig(p_tie_droop, joinpath(@__DIR__, "plots", "03_droop_tieline.png"))
println("\nSaved → examples/plots/03_droop_frequency.png")
println("Saved → examples/plots/03_droop_tieline.png")
