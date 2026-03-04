# ================================================================
#  run_all.jl — Generate all example plots and results
#
#  Usage:
#    julia --project=<path-to-InterconnectedAreas.jl> examples/run_all.jl
# ================================================================

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
Pkg.instantiate()

using InterconnectedAreas
using OrdinaryDiffEq
using DiffEqCallbacks
using Plots
using Printf
using LinearAlgebra

gr()   # use GR backend (no display required)

mkpath(joinpath(@__DIR__, "plots"))

mean(x) = sum(x) / length(x)
# Correct ODE solution indexing: sol[state_idx, :] = time series for state_idx
_s(sol, idx) = sol[idx, :]

println("=" ^ 65)
println("  InterconnectedAreas.jl — Full Example Run")
println("  $(N_AREAS) areas × $(N_PER_AREA) units  |  $(N_STATES) states")
println("=" ^ 65)

# ================================================================
#  STEADY-STATE INITIAL CONDITIONS
# ================================================================
println("\n[1/6] Finding steady-state initial conditions ...")
u_ss, _ = find_steady_state(verbose = true)

println("\n  Pre-disturbance operating point:")
for a in 1:N_AREAS
    pm = mean([u_ss[gen_state(gen_idx(a,k), IDX_PM)] for k in 1:N_PER_AREA])
    @printf("    Area %d :  Pm = %.4f p.u.   load = %.4f p.u.\n",
            a, pm, P_load0[a] / N_PER_AREA)
end

# ================================================================
#  EXAMPLE 01 — +15% load step baseline
# ================================================================
println("\n[2/6] Example 01 — Baseline +15% load step simulation ...")
sol = run_dynamic_sim(u_ss; tspan = (0.0, 120.0), verbose = true)

fig_summary      = plot_summary(sol)
fig_oscillations = plot_oscillations(sol)

savefig(fig_summary,      joinpath(@__DIR__, "plots", "01_summary.png"))
savefig(fig_oscillations, joinpath(@__DIR__, "plots", "01_oscillations.png"))
println("  Saved → 01_summary.png, 01_oscillations.png")

analyze_oscillation_modes(sol)

# ================================================================
#  EXAMPLE 02 — Load step magnitude comparison
# ================================================================
println("\n[3/6] Example 02 — Load step magnitude study ...")

step_pcts   = [0.05, 0.15, 0.25]
step_colors = [:steelblue, :firebrick, :seagreen]
solutions   = []

for pct in step_pcts
    ΔP = P_load0[1] * pct
    @printf("  Simulating +%.0f%% (ΔP = %.4f p.u.) ...\n", pct*100, ΔP)
    s = run_dynamic_sim(u_ss; tspan=(0.0,120.0), ΔP_step=ΔP, verbose=false)
    push!(solutions, s)
end

area_colors = [:steelblue, :firebrick, :seagreen, :darkorange]

p_cmp = plot(title="Area 1 Frequency — Load Step Comparison",
             xlabel="Time [s]", ylabel="Frequency [Hz]",
             size=(1000, 420), legend=:bottomright)
hline!(p_cmp, [50.0]; color=:black, lw=1, ls=:dash, label="50 Hz")
for (s, pct, c) in zip(solutions, step_pcts, step_colors)
    f1 = 50.0 .+ _s(s, gen_state(gen_idx(1,1), IDX_OMEGA)) ./ ω_s .* f0
    plot!(p_cmp, s.t, f1; color=c, lw=2,
          label=@sprintf("+%.0f%% (ΔP = %.3f p.u.)", pct*100, P_load0[1]*pct))
end

sol_ref = solutions[2]   # +15% reference
p_areas = plot(title="Area Frequency Response to +15% Load Step",
               xlabel="Time [s]", ylabel="Frequency [Hz]",
               size=(1000, 420))
hline!(p_areas, [50.0]; color=:black, lw=1, ls=:dash, label="50 Hz")
for a in 1:N_AREAS
    f_a = [50.0 + mean(_s(sol_ref, gen_state(gen_idx(a,k), IDX_OMEGA))[j]
                       for k in 1:N_PER_AREA) / ω_s * f0
           for j in eachindex(sol_ref.t)]
    plot!(p_areas, sol_ref.t, f_a; color=area_colors[a], lw=2.2, label="Area $a")
end

savefig(p_cmp,   joinpath(@__DIR__, "plots", "02_step_comparison.png"))
savefig(p_areas, joinpath(@__DIR__, "plots", "02_area_frequencies.png"))
println("  Saved → 02_step_comparison.png, 02_area_frequencies.png")

println("\n  Nadir / quasi-SS table:")
println("  " * "─" ^ 52)
println("  Step      Nadir [Hz]   Δf_nadir [mHz]   Δf_ss [mHz]")
println("  " * "─" ^ 52)
for (s, pct) in zip(solutions, step_pcts)
    f1    = 50.0 .+ _s(s, gen_state(gen_idx(1,1), IDX_OMEGA)) ./ ω_s .* f0
    nadir = minimum(f1)
    f_ss  = mean(f1[end-50:end])
    @printf("  +%3.0f%%   %10.4f    %+8.1f         %+7.1f\n",
            pct*100, nadir, (nadir-50.0)*1000, (f_ss-50.0)*1000)
end

# ================================================================
#  EXAMPLE 03 — Droop sensitivity
# ================================================================
println("\n[4/6] Example 03 — Governor droop sensitivity sweep ...")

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
        Δω_area = [mean([Δω[gen_idx(a,k)] for k in 1:N_PER_AREA]) for a in 1:N_AREAS]
        P_tie_out = [sum(T_sync[a,b]*(δ_tie[a]-δ_tie[b])
                         for b in 1:N_AREAS if a!=b && T_sync[a,b]>0)
                     for a in 1:N_AREAS]
        P_elec = zeros(eltype(u), N_GEN)
        for a in 1:N_AREAS, k in 1:N_PER_AREA
            i=gen_idx(a,k); Pe_i=Pm[i]
            for k2 in 1:N_PER_AREA
                k2==k && continue
                j=gen_idx(a,k2); Pe_i+=(1/X_int)*sin(δ[i]-δ[j])*0.05
            end
            for b in 1:N_AREAS
                (b==a||T_sync[a,b]==0) && continue
                for k2 in 1:N_PER_AREA
                    j=gen_idx(b,k2)
                    Pe_i+=(1/X_ext)*sin(δ[i]-δ[j])*T_sync[a,b]*0.01
                end
            end
            P_elec[i]=Pe_i
        end
        P_load=collect(P_load0); P_load[1]+=ΔP_load1
        ACE=[P_tie_out[a]+B_freq[a]*(Δω_area[a]/ω_s)*f0 for a in 1:N_AREAS]
        ω_ref_corr=[-Ki_ace[a]*∫ACE[a]/N_PER_AREA for a in 1:N_AREAS]
        for a in 1:N_AREAS, k in 1:N_PER_AREA
            i=gen_idx(a,k); M=2*H_gen[i]/ω_s
            ω_err=-(Δω[i]/ω_s)+ω_ref_corr[a]-_Rg[i]*(Pm[i]-P_gen0[a])
            dxi=Ki_gov[i]*ω_err
            dxd=(Kd_gov[i]*ω_err-xd[i])/Tf_gov[i]
            y_dem=clamp(Kp_gov[i]*ω_err+xi[i]+xd[i]+P_gen0[a],0.05,1.0)
            dgate=(y_dem-gate[i])/Tg[i]
            q_res=sqrt(max(H_s0[i]+h_st[i],1.0)/H_s0[i])
            dh_st=(q_res-(1.0+q[i]))*H_s0[i]/A_surge[i]
            Δh=-2.0*q[i]+h_st[i]/H_s0[i]
            dq=(gate[i]-(1.0+q[i])+Δh)/Tw[i]
            Pm_new=(gate[i]-Tw[i]*dq)*(1.0+Δh)
            dΔω=(Pm[i]-P_elec[i]-D_gen[i]*Δω[i]/ω_s)/M
            dδ=Δω[i]; dPm=(Pm_new-Pm[i])/0.01
            du[gen_state(i,IDX_DELTA)]=dδ; du[gen_state(i,IDX_OMEGA)]=dΔω
            du[gen_state(i,IDX_PM)]=dPm;   du[gen_state(i,IDX_GATE)]=dgate
            du[gen_state(i,IDX_Q)]=dq;     du[gen_state(i,IDX_XI)]=dxi
            du[gen_state(i,IDX_XD)]=dxd;   du[gen_state(i,IDX_HST)]=dh_st
        end
        for a in 1:N_AREAS
            du[area_state(a)]=ACE[a]; du[tie_state(a)]=Δω_area[a]
        end
        return nothing
    end
    return ode!
end

droop_vals   = [0.02, 0.05, 0.08, 0.12]
droop_colors = [:royalblue, :firebrick, :seagreen, :darkorange]
ΔP_droop     = P_load0[1] * 0.15

p_droop = plot(title="Area 1 Frequency — Droop Sensitivity",
               xlabel="Time [s]", ylabel="Frequency [Hz]",
               size=(1000, 440), legend=:bottomright)
hline!(p_droop,[50.0]; color=:black,lw=1,ls=:dash,label="50 Hz")

p_tie_d = plot(title="Tie-Line 1→2 Power — Droop Sensitivity",
               xlabel="Time [s]", ylabel="Power [p.u.]",
               size=(1000, 380))

println("  R       Nadir [Hz]   Δf_nadir [mHz]   Δf_ss [mHz]")
println("  " * "─" ^ 52)
for (R, c) in zip(droop_vals, droop_colors)
    ode_fn  = make_droop_ode(R)
    load_cb = PresetTimeCallback([10.0], intg -> (intg.p[1] = ΔP_droop))
    prob    = ODEProblem(ode_fn, u_ss, (0.0,120.0), [0.0])
    s       = solve(prob, Rodas5P();
                    callback=load_cb, initializealg=NoInit(),
                    abstol=1e-7, reltol=1e-7, dtmax=0.02,
                    saveat=0.02, maxiters=5_000_000)
    f1    = 50.0 .+ _s(s, gen_state(gen_idx(1,1), IDX_OMEGA)) ./ ω_s .* f0
    tie12 = T_sync[1,2] .* (_s(s, tie_state(1)) .- _s(s, tie_state(2)))
    nadir = minimum(f1); f_ss = mean(f1[end-50:end])
    @printf("  R=%.2f  %9.4f    %+8.1f         %+7.1f\n",
            R,nadir,(nadir-50.0)*1000,(f_ss-50.0)*1000)
    plot!(p_droop, s.t, f1;    color=c, lw=2, label="R = $R")
    plot!(p_tie_d, s.t, tie12; color=c, lw=2, label="R = $R")
end

savefig(p_droop, joinpath(@__DIR__, "plots", "03_droop_frequency.png"))
savefig(p_tie_d, joinpath(@__DIR__, "plots", "03_droop_tieline.png"))
println("  Saved → 03_droop_frequency.png, 03_droop_tieline.png")

# ================================================================
#  EXAMPLE 04 — Oscillation mode analysis (180 s)
# ================================================================
println("\n[5/6] Example 04 — Oscillation mode analysis (180 s window) ...")
sol_long = run_dynamic_sim(u_ss; tspan=(0.0,180.0), saveat=0.02, verbose=false)
tv_long  = sol_long.t

p_dev = plot(title="Area Frequency Deviations Δf",
             xlabel="Time [s]", ylabel="Δf [mHz]", size=(1050,370))
hline!(p_dev,[0.0];color=:black,lw=1,ls=:dash,label="")
for a in 1:N_AREAS
    Δf_mHz = [mean(_s(sol_long, gen_state(gen_idx(a,k), IDX_OMEGA))[j]
                   for k in 1:N_PER_AREA) / ω_s * f0 * 1000
              for j in eachindex(tv_long)]
    plot!(p_dev, tv_long, Δf_mHz; color=area_colors[a], lw=2, label="Area $a")
end

δ_ref_long = rad2deg.(_s(sol_long, gen_state(gen_idx(1,1), IDX_DELTA)))
unit_colors = [:royalblue,:dodgerblue,:deepskyblue,:cornflowerblue,:skyblue]
p_intra = plot(title="Intra-Area Angle Differences (Area 1, Gk − G1)",
               xlabel="Time [s]", ylabel="Δδ [°]", size=(1050,370))
hline!(p_intra,[0.0];color=:black,lw=1,ls=:dash,label="")
for k in 2:N_PER_AREA
    δ_k = rad2deg.(_s(sol_long, gen_state(gen_idx(1,k), IDX_DELTA)))
    plot!(p_intra, tv_long, δ_k .- δ_ref_long;
          color=unit_colors[k], lw=1.8, label="G$k−G1")
end

δ_tie1_long = rad2deg.(_s(sol_long, tie_state(1)))
p_inter = plot(title="Inter-Area COI Angle Differences",
               xlabel="Time [s]", ylabel="Δδ_tie [°]", size=(1050,370))
hline!(p_inter,[0.0];color=:black,lw=1,ls=:dash,label="")
for a in 2:N_AREAS
    δ_tie_a = rad2deg.(_s(sol_long, tie_state(a)))
    plot!(p_inter, tv_long, δ_tie_a .- δ_tie1_long;
          color=area_colors[a], lw=2, label="Area $a − 1")
end

fig_modes = plot(p_dev, p_intra, p_inter;
                 layout=(3,1), size=(1100,1100),
                 left_margin=8Plots.mm, bottom_margin=5Plots.mm,
                 plot_title="Oscillation Mode Analysis")
savefig(fig_modes, joinpath(@__DIR__, "plots", "04_oscillation_modes.png"))
println("  Saved → 04_oscillation_modes.png")

analyze_oscillation_modes(sol_long; t_start=15.0)

# ================================================================
#  COMBINED SUMMARY FIGURE (all key panels in one)
# ================================================================
println("\n[6/6] Composing master summary figure ...")

tv = sol.t
p_fa2 = plot(title="Area Frequency", xlabel="Time [s]", ylabel="Hz")
hline!(p_fa2,[50.0];c=:black,lw=1,ls=:dash,label="")
for a in 1:N_AREAS
    f_a = [50.0 + mean(_s(sol, gen_state(gen_idx(a,k), IDX_OMEGA))[j]
                       for k in 1:N_PER_AREA) / ω_s * f0
           for j in eachindex(tv)]
    plot!(p_fa2, tv, f_a; color=area_colors[a], lw=2, label="Area $a")
end

p_tl2 = plot(title="Tie-Line Flows", xlabel="Time [s]", ylabel="p.u.")
plot!(p_tl2,tv,T_sync[1,2].*(_s(sol,tie_state(1)).-_s(sol,tie_state(2)));c=area_colors[1],lw=2,label="1→2")
plot!(p_tl2,tv,T_sync[2,3].*(_s(sol,tie_state(2)).-_s(sol,tie_state(3)));c=area_colors[2],lw=2,label="2→3")
plot!(p_tl2,tv,T_sync[3,4].*(_s(sol,tie_state(3)).-_s(sol,tie_state(4)));c=area_colors[3],lw=2,label="3→4")
plot!(p_tl2,tv,T_sync[1,4].*(_s(sol,tie_state(1)).-_s(sol,tie_state(4)));c=area_colors[4],lw=2,label="1→4")

fig_master = plot(p_fa2, p_tl2, p_cmp, p_droop;
                  layout=(4,1), size=(1200,1500),
                  left_margin=8Plots.mm, bottom_margin=5Plots.mm,
                  plot_title="InterconnectedAreas.jl — Master Summary")
savefig(fig_master, joinpath(@__DIR__, "plots", "00_master_summary.png"))
println("  Saved → 00_master_summary.png")

println("\n" * "=" ^ 65)
println("  All examples complete.  Plots in examples/plots/")
println("=" ^ 65)
