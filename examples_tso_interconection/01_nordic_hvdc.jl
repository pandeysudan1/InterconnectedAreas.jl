# ================================================================
#  Example 01 — Nordic Synchronous Area + HVDC Neighbours
# ================================================================
#
#  Five control areas:  NO (Norway), SE (Sweden), FI (Finland),
#                       DK1 (Jutland/Germany), DK2 (Zealand/DK East)
#
#  Scenario: A 900 MW wind-power ramp-down in NO causes a primary-frequency
#  event. NorNed and Skagerrak HVDC links inject emergency power.
#  Secondary AGC (Nordic RSM) restores frequency over 10 minutes.
#
#  Model: 5-area aggregated LFC with:
#   • swing equation  (2nd order generator equivalent per area)
#   • 1st-order turbine-governor (hydro dominant in NO/SE)
#   • ACE integrator  (secondary frequency control / AGC)
#   • COI tie-line angle (for inter-area power)
#   • Two HVDC emergency droop injections (NorNed → NO, Skagerrak → DK1)
#
#  State vector (20 states, 4 per area, order: NO SE FI DK1 DK2):
#   [Δf_a, ΔPm_a, ∫ACE_a, δ_a]  for a = 1..5
# ================================================================

using OrdinaryDiffEq, DiffEqCallbacks, Plots, Printf
using LinearAlgebra: norm

# ── Output directory ──────────────────────────────────────────────
const PLOT_DIR = joinpath(@__DIR__, "plots")
mkpath(PLOT_DIR)

# ── Area labels ───────────────────────────────────────────────────
const AREAS  = ["NO", "SE", "FI", "DK1", "DK2"]
const N      = 5
const COLORS = [:steelblue, :seagreen, :firebrick, :darkorange, :purple]

# ── System parameters ─────────────────────────────────────────────
# Inertia constants H [s], damping D [p.u./Hz], droop R [Hz/p.u.],
# governor time constant Tg [s], frequency bias B [p.u./Hz]
#
# NO: dominated by slow hydro, high inertia
# SE: mixed hydro/nuclear, high inertia
# FI: nuclear + CHP, medium inertia
# DK1/DK2: wind-heavy, lower synchronous inertia
const H_s  = [7.0, 6.0, 5.5, 3.0, 2.5]  # [s]
const D_s  = [1.0, 1.2, 1.1, 0.9, 0.8]  # [p.u./Hz]
const R_s  = [0.05, 0.05, 0.05, 0.04, 0.04]  # [Hz/p.u.]  (droop = R·f0/Pm0)
const Tg_s = [8.0, 6.0, 4.0, 3.0, 3.0]  # [s] (hydro Tw~4-8 s in NO/SE)
const B_s  = 1.0 ./ R_s .+ D_s           # frequency bias [p.u./Hz]

# AGC integral gain per area [p.u./(Hz·s)]
const Ki_s = [0.05, 0.06, 0.07, 0.08, 0.08]

# Nominal frequency
const f0 = 50.0   # [Hz]
const ωs = 2π * f0

# Rated load per area [p.u.] (on 10 GW common base)
const Pm0 = [4.0, 3.5, 1.5, 1.2, 0.4]   # [p.u.] approx MW / 10 GW

# ── Tie-line synchronizing coefficients T_ab [p.u./rad] ──────────
# Nordic ring: NO↔SE↔FI and NO↔DK1↔DK2 plus SE↔DK2
let
    global T_sync = zeros(N, N)
    # Nordel main corridor
    T_sync[1,2] = T_sync[2,1] = 0.30   # NO–SE  (Hasle, Nea, Tunnsjødal)
    T_sync[2,3] = T_sync[3,2] = 0.20   # SE–FI  (Fenno-Skan AC equivalent)
    T_sync[1,4] = T_sync[4,1] = 0.05   # NO–DK1 (Kvilldal AC)
    T_sync[2,5] = T_sync[5,2] = 0.08   # SE–DK2 (Øresund AC)
    T_sync[4,5] = T_sync[5,4] = 0.10   # DK1–DK2 (Store Bælt)
end

# ── HVDC emergency droop settings ────────────────────────────────
# NorNed:    NO ↔ NL (700 MW rated); modelled as Δf_NO droop injection into NO
# Skagerrak: NO ↔ DK1 (1632 MW rated HVDC); modelled as Δf_NO droop into DK1
const HVDC_RAMP_RATE  = 50.0   # [MW/s] = 0.005 p.u./s on 10 GW base → 0.005
const HVDC_DROOP_NN   = 0.015  # NorNed droop gain  [p.u./Hz] on 10 GW base
const HVDC_DROOP_SK   = 0.020  # Skagerrak droop gain

# ── State layout helpers ──────────────────────────────────────────
# State index for area a (1-based):  [Δf, ΔPm, ∫ACE, δ]
idx_df(a)   = 4*(a-1) + 1   # frequency deviation [Hz]
idx_dPm(a)  = 4*(a-1) + 2   # turbine power deviation [p.u.]
idx_iACE(a) = 4*(a-1) + 3   # ACE integral [p.u.]
idx_delta(a)= 4*(a-1) + 4   # COI angle deviation [rad]

# ── ODE right-hand side ───────────────────────────────────────────
function nordic_lfc!(du, u, p, t)
    ΔP_dist = p[1]   # disturbance in Area 1 (NO) [p.u.]

    # Unpack states
    Δf   = [u[idx_df(a)]    for a in 1:N]
    ΔPm  = [u[idx_dPm(a)]   for a in 1:N]
    iACE = [u[idx_iACE(a)]  for a in 1:N]
    δ    = [u[idx_delta(a)] for a in 1:N]

    # Tie-line power exchange for each area
    ΔPtie = [sum(T_sync[a,b] * (δ[a] - δ[b]) for b in 1:N) for a in 1:N]

    # HVDC emergency power injection (positive = power into area)
    P_hvdc_NO  =  HVDC_DROOP_NN * Δf[1]   # NorNed: reduces Δf_NO by injecting
    P_hvdc_DK1 = -HVDC_DROOP_SK * Δf[1]   # Skagerrak: exports from NO to DK1

    # ACE per area: ACE_a = B_a * Δf_a + ΔPtie_a
    ACE = [B_s[a] * Δf[a] + ΔPtie[a] for a in 1:N]

    # Governor set-point from AGC: ΔPref_a = -Ki_a * ∫ACE_a
    ΔPref = [-Ki_s[a] * iACE[a] for a in 1:N]

    for a in 1:N
        # Swing equation: dΔf/dt = (f0/(2H)) * (ΔPm - ΔPtie - D*Δf - ΔP_dist)
        ΔP_dist_a = (a == 1) ? ΔP_dist : 0.0
        hvdc_a    = (a == 1) ? P_hvdc_NO : (a == 4 ? P_hvdc_DK1 : 0.0)
        du[idx_df(a)]    = (f0 / (2 * H_s[a])) *
                           (ΔPm[a] - ΔPtie[a] - D_s[a] * Δf[a] - ΔP_dist_a + hvdc_a)

        # Turbine-governor: dΔPm/dt = (1/Tg) * (ΔPref - (1/R)*Δf - ΔPm)
        du[idx_dPm(a)]   = (1.0 / Tg_s[a]) * (ΔPref[a] - (1.0/R_s[a]) * Δf[a] - ΔPm[a])

        # ACE integrator: d(∫ACE)/dt = ACE
        du[idx_iACE(a)]  = ACE[a]

        # COI angle: dδ/dt = 2π * Δf
        du[idx_delta(a)] = 2π * Δf[a]
    end
end

# ── Initial conditions (all at steady state) ─────────────────────
u0 = zeros(4 * N)

# ── Simulation ────────────────────────────────────────────────────
tspan   = (0.0, 600.0)   # 10 minutes
t_event = 30.0
ΔP_wind = -0.09          # −900 MW on 10 GW base (wind ramp-down in NO)

dist_cb = PresetTimeCallback(
    [t_event],
    intg -> (intg.p[1] = ΔP_wind)
)

prob = ODEProblem(nordic_lfc!, u0, tspan, [0.0])
println("[Nordic] Solving LFC ODE ...")
sol = solve(prob, Rodas5P();
            callback      = dist_cb,
            initializealg = NoInit(),
            abstol        = 1e-9, reltol = 1e-9,
            dtmax         = 0.5,
            maxiters      = 2_000_000,
            saveat        = 0.5)

println("  retcode : ", sol.retcode)
println("  nsteps  : ", length(sol.t))

# ── Post-processing ───────────────────────────────────────────────
tv = sol.t

# Frequency deviation → absolute frequency
freq = [f0 .+ sol[idx_df(a), :] for a in 1:N]

# Nadir (minimum frequency per area after event)
nadir = [minimum(freq[a][tv .>= t_event]) for a in 1:N]
println("\n  Area-frequency nadirs (post-event):")
for a in 1:N
    @printf("    %-5s  f_nadir = %.4f Hz   Δf = %.4f Hz\n",
            AREAS[a], nadir[a], nadir[a] - f0)
end

# Steady-state frequency at t=600 s
f_ss = [sol[idx_df(a), end] + f0 for a in 1:N]
println("\n  Frequency at t=600 s (should be ~50 Hz if AGC active):")
for a in 1:N
    @printf("    %-5s  f_ss = %.5f Hz\n", AREAS[a], f_ss[a])
end

# ── Zoom helpers ──────────────────────────────────────────────────
# Tight ylims from data: margin = fraction of data span, min_span guards flat signals
_yz(vecs...; mg=0.20, ms=1e-9) = let vals = vcat(vecs...),
        lo = minimum(vals), hi = maximum(vals),
        sp = max(hi - lo, ms), p = mg * sp; (lo - p, hi + p) end
# Time-zoom mask: from just before event to t_end
_tz(tv, te; pre=5.0, post=180.0) = (tv .>= te - pre) .& (tv .<= te + post)

# ── Plots ─────────────────────────────────────────────────────────
zm = _tz(tv, t_event; pre=10.0, post=10.0)   # t=20→40 s window
tvz = tv[zm]

# Frequency deviation in mHz for each area (zoomed window)
Δf_mHz = [sol[idx_df(a), zm] .* 1000.0 for a in 1:N]
P_nn  = [HVDC_DROOP_NN  * sol[idx_df(1), j] * Pm0[1] * 1e4 for j in eachindex(tv)]  # → MW on 10 GW
P_sk  = [-HVDC_DROOP_SK * sol[idx_df(1), j] * Pm0[1] * 1e4 for j in eachindex(tv)]

# Panel 1 — Frequency deviation [mHz], zoomed
p_f = plot(title  = "Nordic Frequency Deviation — 900 MW Wind Ramp-Down in NO",
           xlabel = "Time [s]", ylabel = "Δf [mHz]",
           ylims  = _yz(Δf_mHz...))
hline!(p_f, [0.0]; color=:black, lw=1, ls=:dash, label="f₀ = 50 Hz")
vline!(p_f, [t_event]; color=:gray, lw=1, ls=:dot, label="Event (t=$(t_event) s)")
for a in 1:N
    plot!(p_f, tvz, Δf_mHz[a]; color=COLORS[a], lw=2, label=AREAS[a])
end

# Panel 2 — Turbine power response (zoomed)
pm_z = [sol[idx_dPm(a), zm] for a in 1:N]
p_pm = plot(title  = "Turbine-Governor Response",
            xlabel = "Time [s]", ylabel = "ΔPm [p.u.]",
            ylims  = _yz(pm_z...; ms=1e-6))
hline!(p_pm, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_pm, [t_event]; color=:gray, lw=1, ls=:dot, label="")
for a in 1:N
    plot!(p_pm, tvz, pm_z[a]; color=COLORS[a], lw=2, label=AREAS[a])
end

# Panel 3 — HVDC injections (scale to MW, full time to show droop evolution)
P_nn_z = P_nn[zm]; P_sk_z = P_sk[zm]
p_hvdc = plot(title  = "HVDC Emergency Droop Injection",
              xlabel = "Time [s]", ylabel = "Power [MW]",
              ylims  = _yz(P_nn_z, P_sk_z; ms=0.01))
hline!(p_hvdc, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_hvdc, [t_event]; color=:gray, lw=1, ls=:dot, label="")
plot!(p_hvdc, tvz, P_nn_z; color=:navy,   lw=2, label="NorNed → NO")
plot!(p_hvdc, tvz, P_sk_z; color=:orange, lw=2, label="Skagerrak → DK1")

# Panel 4 — ACE (zoomed, in mHz equivalent)
p_ace = plot(title  = "Area Control Error × B  (ACE signal driving AGC)",
             xlabel = "Time [s]", ylabel = "ACE [p.u.]")
hline!(p_ace, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_ace, [t_event]; color=:gray, lw=1, ls=:dot, label="")
ace_all = Vector{Vector{Float64}}()
for a in 1:N
    ΔPtie_a = [sum(T_sync[a,b]*(sol[idx_delta(a),j]-sol[idx_delta(b),j]) for b in 1:N)
               for j in eachindex(tv)]
    ace_a   = B_s[a] .* sol[idx_df(a),:] .+ ΔPtie_a
    push!(ace_all, ace_a[zm])
    plot!(p_ace, tvz, ace_a[zm]; color=COLORS[a], lw=1.5, label=AREAS[a])
end
ylims!(p_ace, _yz(ace_all...; ms=1e-8))

fig = plot(p_f, p_pm, p_hvdc, p_ace;
           layout        = (4, 1),
           size          = (1100, 1300),
           left_margin   = 8Plots.mm,
           bottom_margin = 5Plots.mm,
           plot_title    = "TSO Study 1 — Nordic Synchronous Area + HVDC (NO/SE/FI/DK1/DK2)")

savefig(fig, joinpath(PLOT_DIR, "01_nordic_hvdc.png"))
println("\n  Saved → plots/01_nordic_hvdc.png")
