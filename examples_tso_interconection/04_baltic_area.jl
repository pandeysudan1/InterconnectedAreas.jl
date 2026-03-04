# ================================================================
#  Example 04 — Baltic Synchronous Area + Nordic HVDC Links
# ================================================================
#
#  The Baltic states (Estonia, Latvia, Lithuania) currently operate
#  synchronously with the IPS/UPS (Russian) grid but are completing
#  the Baltic Synchronisation Project to desynchronise and join
#  the Continental European grid via HVDC. This example models the
#  target topology post-synchronisation:
#
#  Five control areas:
#   EE  (Elering — Estonia)
#   LV  (AST — Latvia)
#   LT  (Litgrid — Lithuania)
#   FI  (Fingrid — Finland, synchronous with Nordel)
#   SE  (Svenska Kraftnät — Sweden, main AC coupling to FI)
#
#  Baltic–Nordic connection: EstLink 1+2 HVDC (EE↔FI, 1000 MW total)
#  Baltic–CE connection:     LitPol Link HVDC (LT↔PL, 500 MW)
#                            NordBalt HVDC (LT↔SE, 700 MW)
#
#  Scenario: 400 MW load step in LT (industrial demand surge).
#  Small inertia in Baltic areas (heavy wind penetration, small area size)
#  → large frequency swings. HVDC links provide fast frequency support.
#
#  State vector (20 states): [Δf_a, ΔPm_a, ∫ACE_a, δ_a] for each area
# ================================================================

using OrdinaryDiffEq, DiffEqCallbacks, Plots, Printf

const PLOT_DIR = joinpath(@__DIR__, "plots")
mkpath(PLOT_DIR)

const AREAS  = ["EE", "LV", "LT", "FI", "SE"]
const N      = 5
const COLORS = [:steelblue, :seagreen, :firebrick, :darkorange, :purple]
const f0     = 50.0

# ── System parameters ─────────────────────────────────────────────
# Baltic areas: small grids, low H (wind-heavy), faster dynamics
# FI/SE: large Nordic areas with high inertia
const H_s  = [3.5, 3.8, 4.0, 5.0, 5.5]   # [s]
const D_s  = [0.8, 0.9, 1.0, 1.2, 1.3]   # [p.u./Hz]
const R_s  = [0.05, 0.05, 0.05, 0.05, 0.05]
const Tg_s = [3.0, 3.0, 3.5, 5.0, 5.5]   # [s] Baltic: gas/CHP; FI/SE: hydro
const B_s  = 1.0 ./ R_s .+ D_s
const Ki_s = [0.07, 0.07, 0.08, 0.06, 0.06]

# System base: 5 GW (covers Baltic + Finnish + some Swedish capacity)
const Sbase = 5_000.0   # [MW]
const Pm0   = [1.5, 2.0, 3.5, 8.0, 12.0] ./ Sbase  # approximate [p.u.]

# ── Tie-line synchronizing coefficients [p.u./rad] ───────────────
# Baltic internal AC grid (Eesti–Latvian–Lithuanian corridor)
# + HVDC modelled separately as state injections
let
    global T_sync = zeros(N, N)
    # Baltic internal AC interconnections
    T_sync[1,2] = T_sync[2,1] = 0.25   # EE–LV (Kilingi–Nõmme 330 kV)
    T_sync[2,3] = T_sync[3,2] = 0.30   # LV–LT (Kruonis corridor)
    # Nordic AC backbone
    T_sync[4,5] = T_sync[5,4] = 0.40   # FI–SE (Fenno-Skan AC)
    # No direct AC Baltic↔Nordic (HVDC only — handled separately)
end

# ── HVDC links (droop-controlled power injections) ────────────────
# EstLink EE↔FI: positive = power from FI into EE
# NordBalt LT↔SE: positive = power from SE into LT
const ESTLINK_DROOP = 0.020   # [p.u./Hz] on Sbase
const NORDBALT_DROOP= 0.014   # [p.u./Hz] on Sbase
const LITPOL_DROOP  = 0.010   # [p.u./Hz] on Sbase (LT↔PL, PL not modelled)

# ── State helpers ─────────────────────────────────────────────────
idx_df(a)    = 4*(a-1) + 1
idx_dPm(a)   = 4*(a-1) + 2
idx_iACE(a)  = 4*(a-1) + 3
idx_delta(a) = 4*(a-1) + 4

# ── ODE ──────────────────────────────────────────────────────────
function baltic_lfc!(du, u, p, _t)
    ΔP_dist = p[1]

    Δf   = [u[idx_df(a)]    for a in 1:N]
    ΔPm  = [u[idx_dPm(a)]   for a in 1:N]
    iACE = [u[idx_iACE(a)]  for a in 1:N]
    δ    = [u[idx_delta(a)] for a in 1:N]

    ΔPtie = [sum(T_sync[a,b] * (δ[a] - δ[b]) for b in 1:N) for a in 1:N]

    # HVDC injections (area index: EE=1, LV=2, LT=3, FI=4, SE=5)
    # EstLink: droop on average Baltic frequency deviation vs FI
    P_estlink = ESTLINK_DROOP * (Δf[4] - Δf[1])   # FI exports to EE if Δf_FI > Δf_EE
    # NordBalt: SE exports to LT
    P_nordbalt = NORDBALT_DROOP * (Δf[5] - Δf[3])
    # LitPol: external source (PL modelled as infinite bus at f=50Hz)
    P_litpol = LITPOL_DROOP * (-Δf[3])   # always injects when LT below 50 Hz

    # HVDC injection per area — computed inline to preserve ForwardDiff compatibility
    # (avoids zeros(N) which would be Float64 during dual-number differentiation)
    hvdc_a(a) = a == 1 ?  P_estlink :
                a == 3 ?  P_nordbalt + P_litpol :
                a == 4 ? -P_estlink :
                a == 5 ? -P_nordbalt : zero(eltype(u))

    ACE   = [B_s[a] * Δf[a] + ΔPtie[a]  for a in 1:N]
    ΔPref = [-Ki_s[a] * iACE[a]          for a in 1:N]

    for a in 1:N
        ΔP_dist_a = (a == 3) ? ΔP_dist : 0.0   # disturbance in LT (area 3)
        du[idx_df(a)]    = (f0 / (2*H_s[a])) *
                           (ΔPm[a] - ΔPtie[a] - D_s[a]*Δf[a] - ΔP_dist_a + hvdc_a(a))
        du[idx_dPm(a)]   = (1.0/Tg_s[a]) * (ΔPref[a] - (1.0/R_s[a])*Δf[a] - ΔPm[a])
        du[idx_iACE(a)]  = ACE[a]
        du[idx_delta(a)] = 2π * Δf[a]
    end
end

# ── Simulation ────────────────────────────────────────────────────
tspan   = (0.0, 600.0)
t_event = 30.0
ΔP_load = 400.0 / Sbase   # +400 MW on 5 GW base = +0.08 p.u.

u0 = zeros(4*N)
dist_cb = PresetTimeCallback([t_event], intg -> (intg.p[1] = ΔP_load))

prob = ODEProblem(baltic_lfc!, u0, tspan, [0.0])
println("[Baltic] Solving LFC ODE ...")
sol = solve(prob, Rodas5P();
            callback      = dist_cb,
            initializealg = NoInit(),
            abstol=1e-9, reltol=1e-9,
            dtmax=0.2, maxiters=2_000_000,
            saveat=0.2)
println("  retcode : ", sol.retcode)

tv   = sol.t
freq = [f0 .+ sol[idx_df(a),:] for a in 1:N]

println("\n  Post-event frequency nadirs:")
for a in 1:N
    nadir_a = minimum(freq[a][tv .>= t_event])
    @printf("    %-5s  %.4f Hz  (Δf = %+.4f Hz)\n",
            AREAS[a], nadir_a, nadir_a - f0)
end

# Settling time: time for LT freq to return within ±0.05 Hz of 50 Hz
lt_dev = abs.(freq[3][tv .>= t_event] .- f0)
t_settle_idx = findfirst(lt_dev .< 0.05)
if t_settle_idx !== nothing
    t_settle = tv[tv .>= t_event][t_settle_idx]
    @printf("\n  LT frequency settles within ±0.05 Hz at t = %.1f s\n", t_settle)
end

# ── Zoom helpers ──────────────────────────────────────────────────
_yz(vecs...; mg=0.20, ms=1e-9) = let vals = vcat(vecs...),
        lo = minimum(vals), hi = maximum(vals),
        sp = max(hi - lo, ms), p = mg * sp; (lo - p, hi + p) end
_tz(tv, te; pre=5.0, post=180.0) = (tv .>= te - pre) .& (tv .<= te + post)

# ── Plots ─────────────────────────────────────────────────────────
zm  = _tz(tv, t_event; pre=10.0, post=10.0)   # t=20→40 s window
tvz = tv[zm]

Δf_mHz = [sol[idx_df(a), zm] .* 1000.0 for a in 1:N]

# Panel 1 — Frequency deviation [mHz], tight zoom
p_f = plot(title  = "Baltic Frequency Deviation — +400 MW Load Step in LT",
           xlabel = "Time [s]", ylabel = "Δf [mHz]",
           ylims  = _yz(Δf_mHz...; ms=0.5))
hline!(p_f, [0.0];    color=:black, lw=1, ls=:dash, label="f₀ = 50 Hz")
hline!(p_f, [-500.0]; color=:red,   lw=1, ls=:dot,  label="49.5 Hz (ENTSO-E alert)")
vline!(p_f, [t_event]; color=:gray, lw=1, ls=:dot,  label="Event")
for a in 1:N
    plot!(p_f, tvz, Δf_mHz[a]; color=COLORS[a], lw=2, label=AREAS[a])
end

# Panel 2 — HVDC injections [MW], tight zoom
P_el = [ESTLINK_DROOP  * (sol[idx_df(4),j] - sol[idx_df(1),j]) * Sbase for j in eachindex(tv)]
P_nb = [NORDBALT_DROOP * (sol[idx_df(5),j] - sol[idx_df(3),j]) * Sbase for j in eachindex(tv)]
P_lp = [LITPOL_DROOP   * (-sol[idx_df(3),j]) * Sbase for j in eachindex(tv)]
p_hvdc = plot(title  = "HVDC Droop Injection (EstLink, NordBalt, LitPol)",
              xlabel = "Time [s]", ylabel = "Power [MW]",
              ylims  = _yz(P_el[zm], P_nb[zm], P_lp[zm]; ms=0.1))
hline!(p_hvdc, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_hvdc, [t_event]; color=:gray, lw=1, ls=:dot, label="")
plot!(p_hvdc, tvz, P_el[zm]; color=:steelblue, lw=2, label="EstLink (FI→EE)")
plot!(p_hvdc, tvz, P_nb[zm]; color=:purple,    lw=2, label="NordBalt (SE→LT)")
plot!(p_hvdc, tvz, P_lp[zm]; color=:firebrick, lw=2, label="LitPol (PL→LT)")

# Panel 3 — Governor response, tight zoom
pm_z = [sol[idx_dPm(a), zm] for a in 1:N]
p_pm = plot(title  = "Governor Response per Area",
            xlabel = "Time [s]", ylabel = "ΔPm [p.u.]",
            ylims  = _yz(pm_z...; ms=1e-6))
hline!(p_pm, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_pm, [t_event]; color=:gray, lw=1, ls=:dot, label="")
for a in 1:N
    plot!(p_pm, tvz, pm_z[a]; color=COLORS[a], lw=2, label=AREAS[a])
end

# Panel 4 — Tie-line flows, tight zoom
tie_ee_lv = [T_sync[1,2]*(sol[idx_delta(1),j]-sol[idx_delta(2),j]) for j in eachindex(tv)]
tie_lv_lt = [T_sync[2,3]*(sol[idx_delta(2),j]-sol[idx_delta(3),j]) for j in eachindex(tv)]
tie_fi_se = [T_sync[4,5]*(sol[idx_delta(4),j]-sol[idx_delta(5),j]) for j in eachindex(tv)]
p_tie = plot(title  = "Baltic Internal AC Tie-Line Flows",
             xlabel = "Time [s]", ylabel = "ΔP_tie [p.u.]",
             ylims  = _yz(tie_ee_lv[zm], tie_lv_lt[zm], tie_fi_se[zm]; ms=1e-7))
hline!(p_tie, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_tie, [t_event]; color=:gray, lw=1, ls=:dot, label="")
plot!(p_tie, tvz, tie_ee_lv[zm]; color=:steelblue, lw=2, label="EE→LV")
plot!(p_tie, tvz, tie_lv_lt[zm]; color=:seagreen,  lw=2, label="LV→LT")
plot!(p_tie, tvz, tie_fi_se[zm]; color=:orange,    lw=2, label="FI→SE")

fig = plot(p_f, p_hvdc, p_pm, p_tie;
           layout        = (4,1),
           size          = (1100, 1300),
           left_margin   = 8Plots.mm,
           bottom_margin = 5Plots.mm,
           plot_title    = "TSO Study 4 — Baltic Area Synchronisation (EE/LV/LT + Nordic HVDC)")

savefig(fig, joinpath(PLOT_DIR, "04_baltic_area.png"))
println("\n  Saved → plots/04_baltic_area.png")
