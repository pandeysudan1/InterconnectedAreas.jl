# ================================================================
#  Example 02 — Continental Europe Synchronous Area
# ================================================================
#
#  Five representative TSO zones:
#   DE (50Hertz + Amprion + TenneT DE + TransnetBW)
#   FR (RTE)
#   NL (TenneT NL)
#   BE (Elia)
#   AT (APG)
#
#  Scenario: Unexpected 1000 MW thermal-unit trip in DE (Kraftwerk Biblis-B
#  equivalent). Primary reserves activate across CE; FCR responds within 30 s;
#  aFRR (automatic Frequency Restoration Reserve) restores in ~15 min.
#
#  Model: 5-area LFC with mixed thermal/nuclear governors (faster Tg),
#  strong mesh topology representing the CE meshed grid.
#
#  State vector (20 states, 4 per area, order: DE FR NL BE AT):
#   [Δf_a, ΔPm_a, ∫ACE_a, δ_a]
# ================================================================

using OrdinaryDiffEq, DiffEqCallbacks, Plots, Printf
using LinearAlgebra: norm

const PLOT_DIR = joinpath(@__DIR__, "plots")
mkpath(PLOT_DIR)

const AREAS  = ["DE", "FR", "NL", "BE", "AT"]
const N      = 5
const COLORS = [:steelblue, :firebrick, :darkorange, :seagreen, :purple]
const f0     = 50.0

# ── System parameters (CE mixed thermal/nuclear) ──────────────────
# DE: large diverse mix, moderate H
# FR: nuclear dominated, high capacity, stiff response
# NL: gas-heavy, lower H
# BE: nuclear + gas, medium H
# AT: hydro + gas, faster hydro response
const H_s  = [5.5, 6.0, 4.5, 4.5, 5.0]  # [s]  on area base
const D_s  = [1.5, 1.6, 1.2, 1.3, 1.1]  # [p.u./Hz]
const R_s  = [0.05, 0.04, 0.05, 0.05, 0.05]  # droop
const Tg_s = [3.0, 2.5, 3.5, 3.0, 2.5]      # [s] faster than Nordic hydro
const B_s  = 1.0 ./ R_s .+ D_s
const Ki_s = [0.06, 0.07, 0.06, 0.065, 0.07]

# Rated MW per area on 50 GW common base
const Pm0  = [14.0, 12.0, 3.5, 3.0, 2.5] ./ 50.0   # [p.u.]

# ── Tie-line synchronizing coefficients [p.u./rad] ───────────────
# CE meshed grid — strong interconnections
let
    global T_sync = zeros(N, N)
    T_sync[1,2] = T_sync[2,1] = 0.40   # DE–FR (Uchtelfangen, Vigy lines)
    T_sync[1,3] = T_sync[3,1] = 0.30   # DE–NL (Borken, Wesel)
    T_sync[1,4] = T_sync[4,1] = 0.25   # DE–BE (Aachen)
    T_sync[1,5] = T_sync[5,1] = 0.20   # DE–AT (Salzburg corridor)
    T_sync[2,4] = T_sync[4,2] = 0.20   # FR–BE (Avelin, Lonny)
    T_sync[3,4] = T_sync[4,3] = 0.15   # NL–BE (Zandvliet)
    T_sync[2,5] = T_sync[5,2] = 0.15   # FR–AT (via CH)
end

# ── State helpers ─────────────────────────────────────────────────
idx_df(a)    = 4*(a-1) + 1
idx_dPm(a)   = 4*(a-1) + 2
idx_iACE(a)  = 4*(a-1) + 3
idx_delta(a) = 4*(a-1) + 4

# ── ODE ──────────────────────────────────────────────────────────
function ce_lfc!(du, u, p, _t)
    ΔP_dist = p[1]

    Δf   = [u[idx_df(a)]    for a in 1:N]
    ΔPm  = [u[idx_dPm(a)]   for a in 1:N]
    iACE = [u[idx_iACE(a)]  for a in 1:N]
    δ    = [u[idx_delta(a)] for a in 1:N]

    ΔPtie = [sum(T_sync[a,b] * (δ[a] - δ[b]) for b in 1:N) for a in 1:N]
    ACE   = [B_s[a] * Δf[a] + ΔPtie[a]            for a in 1:N]
    ΔPref = [-Ki_s[a] * iACE[a]                    for a in 1:N]

    for a in 1:N
        ΔP_dist_a = (a == 1) ? ΔP_dist : 0.0
        du[idx_df(a)]    = (f0 / (2*H_s[a])) *
                           (ΔPm[a] - ΔPtie[a] - D_s[a]*Δf[a] - ΔP_dist_a)
        du[idx_dPm(a)]   = (1.0/Tg_s[a]) * (ΔPref[a] - (1.0/R_s[a])*Δf[a] - ΔPm[a])
        du[idx_iACE(a)]  = ACE[a]
        du[idx_delta(a)] = 2π * Δf[a]
    end
end

# ── Simulation ────────────────────────────────────────────────────
tspan   = (0.0, 900.0)   # 15 minutes
t_event = 60.0
ΔP_trip = -1000.0 / 50_000.0   # −1000 MW on 50 GW base = −0.02 p.u.

u0 = zeros(4*N)
dist_cb = PresetTimeCallback([t_event], intg -> (intg.p[1] = ΔP_trip))

prob = ODEProblem(ce_lfc!, u0, tspan, [0.0])
println("[CE] Solving LFC ODE ...")
sol = solve(prob, Rodas5P();
            callback      = dist_cb,
            initializealg = NoInit(),
            abstol=1e-9, reltol=1e-9,
            dtmax=0.5, maxiters=2_000_000,
            saveat=0.5)
println("  retcode : ", sol.retcode)

tv = sol.t
freq = [f0 .+ sol[idx_df(a), :] for a in 1:N]
nadir = [minimum(freq[a][tv .>= t_event]) for a in 1:N]
println("\n  Post-trip frequency nadirs:")
for a in 1:N
    @printf("    %-5s  f_nadir = %.4f Hz\n", AREAS[a], nadir[a])
end

# ── FCR response time (time to reach 50% of primary reserve) ──────
# Primary reserve fully deployed within 30 s per ENTSO-E standard
t_fcr_idx = findlast(t -> t <= t_event + 30.0, tv)
pm_at_30s = [sol[idx_dPm(a), t_fcr_idx] for a in 1:N]
println("\n  Turbine power mobilised at t+30 s (FCR window):")
for a in 1:N
    @printf("    %-5s  ΔPm(t+30) = %+.5f p.u. (= %+.1f MW)\n",
            AREAS[a], pm_at_30s[a], pm_at_30s[a] * 50_000.0)
end

# ── Zoom helpers ──────────────────────────────────────────────────
_yz(vecs...; mg=0.20, ms=1e-9) = let vals = vcat(vecs...),
        lo = minimum(vals), hi = maximum(vals),
        sp = max(hi - lo, ms), p = mg * sp; (lo - p, hi + p) end
_tz(tv, te; pre=5.0, post=180.0) = (tv .>= te - pre) .& (tv .<= te + post)

# ── Plots ─────────────────────────────────────────────────────────
zm  = _tz(tv, t_event; pre=10.0, post=10.0)   # ±10 s around trip
tvz = tv[zm]

Δf_mHz = [sol[idx_df(a), zm] .* 1000.0 for a in 1:N]  # [mHz]

# Panel 1 — Frequency deviation [mHz], tight zoom
p_f = plot(title  = "CE Frequency Deviation — 1000 MW Trip in DE",
           xlabel = "Time [s]", ylabel = "Δf [mHz]",
           ylims  = _yz(Δf_mHz...; ms=0.001))
hline!(p_f, [0.0];    color=:black,  lw=1, ls=:dash, label="f₀ = 50 Hz")
hline!(p_f, [-200.0]; color=:red,    lw=1, ls=:dot,  label="49.8 Hz (ENTSO-E alert)")
vline!(p_f, [t_event]; color=:gray,  lw=1, ls=:dot,  label="Trip")
vline!(p_f, [t_event+30.0]; color=:orange, lw=1, ls=:dot, label="FCR full (t+30 s)")
for a in 1:N
    plot!(p_f, tvz, Δf_mHz[a]; color=COLORS[a], lw=2, label=AREAS[a])
end

# Panel 2 — Turbine power [p.u.], tight zoom
pm_z = [sol[idx_dPm(a), zm] for a in 1:N]
p_pm = plot(title  = "Primary (FCR) + Secondary (aFRR) Reserve Activation",
            xlabel = "Time [s]", ylabel = "ΔPm [p.u.]",
            ylims  = _yz(pm_z...; ms=1e-6))
hline!(p_pm, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_pm, [t_event, t_event+30.0]; color=[:gray,:orange], lw=1, ls=:dot,
       label=["Trip" "FCR full"])
for a in 1:N
    plot!(p_pm, tvz, pm_z[a]; color=COLORS[a], lw=2, label=AREAS[a])
end

# Panel 3 — Tie-line deviations [p.u.], tight zoom
pairs = [(1,2,"DE–FR",:steelblue), (1,3,"DE–NL",:darkorange),
         (1,4,"DE–BE",:seagreen),  (2,4,"FR–BE",:purple)]
tie_vecs = Vector{Vector{Float64}}()
for (a,b,_,_) in pairs
    dtie = [T_sync[a,b]*(sol[idx_delta(a),j]-sol[idx_delta(b),j]) for j in eachindex(tv)]
    push!(tie_vecs, dtie[zm])
end
p_tl = plot(title  = "Tie-Line Power Deviations (cross-border exchange)",
            xlabel = "Time [s]", ylabel = "ΔP_tie [p.u.]",
            ylims  = _yz(tie_vecs...; ms=1e-8))
hline!(p_tl, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_tl, [t_event]; color=:gray, lw=1, ls=:dot, label="")
for (k,(a,b,lbl,col)) in enumerate(pairs)
    plot!(p_tl, tvz, tie_vecs[k]; color=col, lw=2, label=lbl)
end

# Panel 4 — ACE, tight zoom
ace_vecs = Vector{Vector{Float64}}()
for a in 1:N
    ΔPtie_a = [sum(T_sync[a,b]*(sol[idx_delta(a),j]-sol[idx_delta(b),j])
                   for b in 1:N) for j in eachindex(tv)]
    ace_a   = B_s[a] .* sol[idx_df(a),:] .+ ΔPtie_a
    push!(ace_vecs, ace_a[zm])
end
p_ace = plot(title  = "ACE — Basis for aFRR Activation Decisions",
             xlabel = "Time [s]", ylabel = "ACE [p.u.]",
             ylims  = _yz(ace_vecs...; ms=1e-8))
hline!(p_ace, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_ace, [t_event]; color=:gray, lw=1, ls=:dot, label="")
for a in 1:N
    plot!(p_ace, tvz, ace_vecs[a]; color=COLORS[a], lw=1.5, label=AREAS[a])
end

fig = plot(p_f, p_pm, p_tl, p_ace;
           layout        = (4,1),
           size          = (1100, 1300),
           left_margin   = 8Plots.mm,
           bottom_margin = 5Plots.mm,
           plot_title    = "TSO Study 2 — Continental Europe (DE/FR/NL/BE/AT) — N-1 Unit Trip")

savefig(fig, joinpath(PLOT_DIR, "02_continental_europe.png"))
println("\n  Saved → plots/02_continental_europe.png")
