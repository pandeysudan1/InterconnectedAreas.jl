# ================================================================
#  Example 05 — North American Eastern Interconnection
# ================================================================
#
#  The Eastern Interconnection (EI) is the largest synchronous grid
#  in the world by area (~7 million km²). Five representative ISO/RTO
#  control areas:
#   PJM      (PJM Interconnection — Mid-Atlantic/Midwest, ~65 GW peak)
#   NYISO    (New York ISO — ~35 GW peak)
#   ISO-NE   (New England — ~30 GW peak)
#   MISO     (Midcontinent ISO — ~130 GW peak)
#   Ontario  (IESO — ~25 GW peak)
#
#  Key differences from European systems:
#   • f₀ = 60 Hz (not 50 Hz)
#   • NERC BAL-003 requires ACE balancing within 10 min (vs ENTSO-E 15 min)
#   • No HVDC within this subsection (all synchronous AC ties)
#   • Primary frequency response obligation (PJM/MISO: 0.036 Hz/p.u. droop)
#   • Balancing Authority (BA) coordination via e-TAG scheduling
#
#  Scenario: 1500 MW generation trip in PJM (loss of large coal unit).
#  Primary frequency response from all BAs; NERC-standard frequency
#  nadir target: ≥ 59.95 Hz (no UFLS); secondary restoration in 10 min.
#
#  State vector (20 states): [Δf_a, ΔPm_a, ∫ACE_a, δ_a], a = 1..5
# ================================================================

using OrdinaryDiffEq, DiffEqCallbacks, Plots, Printf

const PLOT_DIR = joinpath(@__DIR__, "plots")
mkpath(PLOT_DIR)

const AREAS  = ["PJM", "NYISO", "ISO-NE", "MISO", "Ontario"]
const N      = 5
const COLORS = [:steelblue, :firebrick, :darkorange, :seagreen, :purple]
const f0     = 60.0   # North American standard frequency [Hz]

# ── System parameters ─────────────────────────────────────────────
# Inertia for large thermal-dominated US grid (thermal, nuclear, gas)
# PJM/MISO: high H (large thermal fleet)
# NYISO/ISO-NE: medium H (mix of gas, hydro, nuclear)
# Ontario: medium-high H (nuclear dominant + hydro)
const H_s  = [5.5, 5.0, 4.5, 6.0, 5.5]   # [s]
const D_s  = [1.5, 1.4, 1.3, 1.6, 1.4]   # [p.u./Hz]
# NERC standard droop: R = 0.05 (5%); some BAs use 4%
const R_s  = [0.05, 0.05, 0.04, 0.05, 0.05]
# Governor time constants: gas turbines ~2-3 s, steam ~5-8 s, hydro ~4-6 s
const Tg_s = [4.0, 3.5, 3.0, 4.5, 4.0]
const B_s  = 1.0 ./ R_s .+ D_s
# NERC BAL-003: 10-minute area control. Ki tuned accordingly
const Ki_s = [0.04, 0.045, 0.05, 0.035, 0.04]

# System base: 300 GW (total EI peak ~700 GW; model subset)
const Sbase = 300_000.0   # [MW]

# ── Tie-line synchronizing coefficients [p.u./rad] ───────────────
# EI is a strongly meshed grid; key 345/500 kV tie corridors
let
    global T_sync = zeros(N, N)
    T_sync[1,2] = T_sync[2,1] = 0.35   # PJM–NYISO (Ramapo, Linden 500 kV)
    T_sync[2,3] = T_sync[3,2] = 0.20   # NYISO–ISO-NE (Northport, CL&P)
    T_sync[1,4] = T_sync[4,1] = 0.45   # PJM–MISO (Midwest corridor, very strong)
    T_sync[1,5] = T_sync[5,1] = 0.15   # PJM–Ontario (St. Clair, Keith–Waterman)
    T_sync[4,5] = T_sync[5,4] = 0.20   # MISO–Ontario (Michigan border ties)
end

# ── State helpers ─────────────────────────────────────────────────
idx_df(a)    = 4*(a-1) + 1
idx_dPm(a)   = 4*(a-1) + 2
idx_iACE(a)  = 4*(a-1) + 3
idx_delta(a) = 4*(a-1) + 4

# ── ODE ──────────────────────────────────────────────────────────
function eastern_lfc!(du, u, p, _t)
    ΔP_dist = p[1]

    Δf   = [u[idx_df(a)]    for a in 1:N]
    ΔPm  = [u[idx_dPm(a)]   for a in 1:N]
    iACE = [u[idx_iACE(a)]  for a in 1:N]
    δ    = [u[idx_delta(a)] for a in 1:N]

    ΔPtie = [sum(T_sync[a,b] * (δ[a] - δ[b]) for b in 1:N) for a in 1:N]
    ACE   = [B_s[a] * Δf[a] + ΔPtie[a]           for a in 1:N]
    ΔPref = [-Ki_s[a] * iACE[a]                   for a in 1:N]

    for a in 1:N
        ΔP_dist_a = (a == 1) ? ΔP_dist : 0.0   # loss in PJM
        du[idx_df(a)]    = (f0 / (2*H_s[a])) *
                           (ΔPm[a] - ΔPtie[a] - D_s[a]*Δf[a] - ΔP_dist_a)
        du[idx_dPm(a)]   = (1.0/Tg_s[a]) * (ΔPref[a] - (1.0/R_s[a])*Δf[a] - ΔPm[a])
        du[idx_iACE(a)]  = ACE[a]
        du[idx_delta(a)] = 2π * Δf[a]
    end
end

# ── Simulation ────────────────────────────────────────────────────
tspan   = (0.0, 600.0)   # 10 minutes (NERC BAL-003 window)
t_event = 30.0
ΔP_trip = -1500.0 / Sbase   # −1500 MW on 300 GW base = −0.005 p.u.

u0 = zeros(4*N)
dist_cb = PresetTimeCallback([t_event], intg -> (intg.p[1] = ΔP_trip))

prob = ODEProblem(eastern_lfc!, u0, tspan, [0.0])
println("[Eastern Interconnection] Solving LFC ODE ...")
sol = solve(prob, Rodas5P();
            callback      = dist_cb,
            initializealg = NoInit(),
            abstol=1e-9, reltol=1e-9,
            dtmax=0.5, maxiters=2_000_000,
            saveat=0.5)
println("  retcode : ", sol.retcode)

tv   = sol.t
freq = [f0 .+ sol[idx_df(a),:] for a in 1:N]

println("\n  Post-trip frequency nadirs:")
for a in 1:N
    nadir_a = minimum(freq[a][tv .>= t_event])
    @printf("    %-10s  %.4f Hz  (Δf = %+.5f Hz)\n",
            AREAS[a], nadir_a, nadir_a - f0)
end

# NERC BAL-003 compliance: ACE neutralisation within 10 minutes
ace_at_end = [B_s[a] * sol[idx_df(a),end] +
              sum(T_sync[a,b]*(sol[idx_delta(a),end]-sol[idx_delta(b),end])
                  for b in 1:N) for a in 1:N]
println("\n  ACE at t=600 s (NERC target: |ACE| < 10-min average ≈ 0):")
for a in 1:N
    @printf("    %-10s  ACE = %+.6f p.u. (= %+.1f MW)\n",
            AREAS[a], ace_at_end[a], ace_at_end[a]*Sbase)
end

# ── Zoom helpers ──────────────────────────────────────────────────
_yz(vecs...; mg=0.20, ms=1e-9) = let vals = vcat(vecs...),
        lo = minimum(vals), hi = maximum(vals),
        sp = max(hi - lo, ms), p = mg * sp; (lo - p, hi + p) end
_tz(tv, te; pre=5.0, post=180.0) = (tv .>= te - pre) .& (tv .<= te + post)

# ── Plots ─────────────────────────────────────────────────────────
zm  = _tz(tv, t_event; pre=10.0, post=10.0)   # t=20→40 s window
tvz = tv[zm]

# Frequency deviation [mHz] — EI has tiny deviations so mHz is essential
Δf_mHz = [sol[idx_df(a), zm] .* 1000.0 for a in 1:N]

# Panel 1 — Frequency deviation [mHz], tight zoom
p_f = plot(title  = "EI Frequency Deviation — 1500 MW Trip in PJM (60 Hz)",
           xlabel = "Time [s]", ylabel = "Δf [mHz]",
           ylims  = _yz(Δf_mHz...; ms=0.01))
hline!(p_f, [0.0];    color=:black,  lw=1, ls=:dash, label="f₀ = 60 Hz")
hline!(p_f, [-50.0];  color=:orange, lw=1, ls=:dot,  label="59.95 Hz (NERC nadir)")
hline!(p_f, [-100.0]; color=:red,    lw=1, ls=:dot,  label="59.90 Hz (UFLS)")
vline!(p_f, [t_event]; color=:gray,  lw=1, ls=:dot,  label="Trip")
for a in 1:N
    plot!(p_f, tvz, Δf_mHz[a]; color=COLORS[a], lw=2, label=AREAS[a])
end

# Panel 2 — Turbine power [p.u.], tight zoom
pm_z = [sol[idx_dPm(a), zm] for a in 1:N]
p_pm = plot(title  = "Primary (FCR) + Secondary (AGC) Reserve Activation",
            xlabel = "Time [s]", ylabel = "ΔPm [p.u.]",
            ylims  = _yz(pm_z...; ms=1e-7))
hline!(p_pm, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_pm, [t_event]; color=:gray,   lw=1, ls=:dot, label="Trip")
vline!(p_pm, [t_event+600.0]; color=:orange, lw=1, ls=:dot, label="NERC 10-min window end")
for a in 1:N
    plot!(p_pm, tvz, pm_z[a]; color=COLORS[a], lw=2, label=AREAS[a])
end

# Panel 3 — Tie-line flows [p.u.], tight zoom
pairs_tl = [(1,2,"PJM–NYISO",:steelblue), (1,4,"PJM–MISO",:seagreen),
            (2,3,"NYISO–ISO-NE",:firebrick), (4,5,"MISO–Ontario",:purple)]
tie_vecs2 = Vector{Vector{Float64}}()
for (a,b,_,_) in pairs_tl
    push!(tie_vecs2, [T_sync[a,b]*(sol[idx_delta(a),j]-sol[idx_delta(b),j]) for j in eachindex(tv)][zm])
end
p_tl = plot(title  = "Inter-BA Tie-Line Power Deviations",
            xlabel = "Time [s]", ylabel = "ΔP_tie [p.u.]",
            ylims  = _yz(tie_vecs2...; ms=1e-9))
hline!(p_tl, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_tl, [t_event]; color=:gray, lw=1, ls=:dot, label="")
for (k,(a,b,lbl,col)) in enumerate(pairs_tl)
    plot!(p_tl, tvz, tie_vecs2[k]; color=col, lw=2, label=lbl)
end

# Panel 4 — ACE [p.u.], tight zoom
ace_vecs2 = Vector{Vector{Float64}}()
for a in 1:N
    ΔPtie_a = [sum(T_sync[a,b]*(sol[idx_delta(a),j]-sol[idx_delta(b),j])
                   for b in 1:N) for j in eachindex(tv)]
    ace_a   = B_s[a] .* sol[idx_df(a),:] .+ ΔPtie_a
    push!(ace_vecs2, ace_a[zm])
end
p_ace = plot(title  = "ACE per Balancing Authority (NERC BAL-003 compliance)",
             xlabel = "Time [s]", ylabel = "ACE [p.u.]",
             ylims  = _yz(ace_vecs2...; ms=1e-9))
hline!(p_ace, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_ace, [t_event]; color=:gray, lw=1, ls=:dot, label="")
for a in 1:N
    plot!(p_ace, tvz, ace_vecs2[a]; color=COLORS[a], lw=1.5, label=AREAS[a])
end

fig = plot(p_f, p_pm, p_tl, p_ace;
           layout        = (4,1),
           size          = (1100, 1300),
           left_margin   = 8Plots.mm,
           bottom_margin = 5Plots.mm,
           plot_title    = "TSO Study 5 — North American Eastern Interconnection (60 Hz, PJM/NYISO/ISO-NE/MISO/Ontario)")

savefig(fig, joinpath(PLOT_DIR, "05_north_american_eastern.png"))
println("\n  Saved → plots/05_north_american_eastern.png")
