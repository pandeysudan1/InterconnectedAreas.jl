# ================================================================
#  Example 03 — Great Britain + HVDC Neighbours
# ================================================================
#
#  Great Britain is an island synchronous area connected to continental
#  Europe and Ireland via HVDC:
#   GB   (National Grid ESO — England, Scotland, Wales)
#   FR   (RTE — IFA1/IFA2: 2 GW + ElecLink: 1 GW)
#   NL   (TenneT NL — BritNed: 1 GW)
#   NO   (Statnett — NSL North Sea Link: 1.4 GW)
#   IE   (EirGrid — EWIC East–West Interconnector: 0.5 GW)
#
#  Scenario: Sudden loss of 1200 MW generation in GB (Sizewell B NPP
#  equivalent). GB frequency drops; HVDC interconnectors respond within
#  their emergency-droop window (±200 MW/Hz); GB AGC calls for RoCoF
#  management and secondary reserve.
#
#  Key GB feature: lowest synchronous inertia of any major TSO area
#  (H ≈ 4 s due to inverter-based renewables), fast RoCoF.
#  ENTSO-E-style RoCoF limit: 0.125 Hz/s (GB: ±0.5 Hz/s).
#
#  Model: GB as primary area; FR/NL/NO/IE as external HVDC neighbours
#  (no synchronous tie — HVDC links modelled as droop-controlled
#  power injections into GB, with a 200 ms ramp-rate limit).
#
#  State vector (8 states, GB only has swing + governor + ACE + angle;
#  the 4 external areas each have a HVDC power state):
#   GB:            [Δf_GB, ΔPm_GB, ∫ACE_GB, δ_GB]
#   FR,NL,NO,IE:   [P_hvdc_i]  (1 state each — HVDC power ramp)
#  Total: 4 + 4 = 8 states
# ================================================================

using OrdinaryDiffEq, DiffEqCallbacks, Plots, Printf

const PLOT_DIR = joinpath(@__DIR__, "plots")
mkpath(PLOT_DIR)

const f0 = 50.0
const COLORS_HVDC = [:firebrick, :darkorange, :steelblue, :seagreen]
const HVDC_LABELS = ["IFA (FR)", "BritNed (NL)", "NSL (NO)", "EWIC (IE)"]

# ── GB system parameters ──────────────────────────────────────────
# Low H reflects inverter-heavy GB grid (wind, solar, battery)
const H_GB  = 4.0    # [s]  effective synchronous inertia
const D_GB  = 1.0    # [p.u./Hz]
const R_GB  = 0.05   # droop
const Tg_GB = 4.0    # [s] mixed CCGT + pumped-storage governor
const B_GB  = 1.0/R_GB + D_GB
const Ki_GB = 0.08
const Pm0_GB = 28_000.0  # MW (system base = 70 GW)
const Sbase  = 70_000.0  # [MW]

# ── HVDC link parameters ──────────────────────────────────────────
# Emergency droop gain [p.u./Hz] on Sbase, ramp-rate time constant [s]
# Positive = power injection INTO GB
const HVDC_DROOP = [0.030, 0.015, 0.020, 0.007]  # FR, NL, NO, IE
const HVDC_Tramp = [0.3,   0.3,   0.4,   0.3  ]  # [s] first-order ramp

# ── State indices ─────────────────────────────────────────────────
const IDX_DF   = 1   # GB frequency deviation [Hz]
const IDX_PM   = 2   # GB turbine power deviation [p.u.]
const IDX_ACE  = 3   # GB ACE integral [p.u.]
const IDX_DELTA= 4   # GB COI angle [rad]
const IDX_HVDC = 5:8 # HVDC power states [p.u.], one per link

# ── ODE ──────────────────────────────────────────────────────────
function gb_lfc!(du, u, p, _t)
    ΔP_dist = p[1]

    Δf_GB  = u[IDX_DF]
    ΔPm_GB = u[IDX_PM]
    iACE   = u[IDX_ACE]
    P_hvdc = u[IDX_HVDC]   # current HVDC injection [p.u.]

    # Total HVDC injection into GB
    P_hvdc_total = sum(P_hvdc)

    # HVDC set-points from droop
    P_hvdc_sp = [HVDC_DROOP[i] * (-Δf_GB) for i in 1:4]  # negative Δf → positive injection

    # GB swing equation
    ACE_GB = B_GB * Δf_GB
    ΔPref  = -Ki_GB * iACE

    du[IDX_DF]    = (f0 / (2*H_GB)) *
                    (ΔPm_GB - D_GB*Δf_GB - ΔP_dist + P_hvdc_total)
    du[IDX_PM]    = (1.0/Tg_GB) * (ΔPref - (1.0/R_GB)*Δf_GB - ΔPm_GB)
    du[IDX_ACE]   = ACE_GB
    du[IDX_DELTA] = 2π * Δf_GB

    # HVDC ramp dynamics: first-order lag toward droop set-point
    for i in 1:4
        du[IDX_HVDC[i]] = (1.0/HVDC_Tramp[i]) * (P_hvdc_sp[i] - P_hvdc[i])
    end
end

# ── Simulation ────────────────────────────────────────────────────
tspan   = (0.0, 600.0)
t_event = 30.0
ΔP_trip = -1200.0 / Sbase   # −1200 MW on 70 GW base

u0 = zeros(8)
dist_cb = PresetTimeCallback([t_event], intg -> (intg.p[1] = ΔP_trip))

prob = ODEProblem(gb_lfc!, u0, tspan, [0.0])
println("[GB] Solving LFC ODE ...")
sol = solve(prob, Rodas5P();
            callback      = dist_cb,
            initializealg = NoInit(),
            abstol=1e-9, reltol=1e-9,
            dtmax=0.2, maxiters=2_000_000,
            saveat=0.2)
println("  retcode : ", sol.retcode)

tv    = sol.t
f_GB  = f0 .+ sol[IDX_DF, :]
f_nadir = minimum(f_GB[tv .>= t_event])
@printf("\n  GB frequency nadir: %.4f Hz (Δf = %.4f Hz)\n",
        f_nadir, f_nadir - f0)

# RoCoF estimate (first 500 ms after event)
t1 = findfirst(t -> t >= t_event,       tv)
t2 = findfirst(t -> t >= t_event + 0.5, tv)
rocof = (f_GB[t2] - f_GB[t1]) / (tv[t2] - tv[t1])
@printf("  Estimated RoCoF (0–0.5 s): %.4f Hz/s  (GB limit: ±0.5 Hz/s)\n", rocof)

# HVDC contribution at nadir
nadir_idx = argmin(f_GB[tv .>= t_event]) + findfirst(t -> t >= t_event, tv) - 1
@printf("\n  HVDC injection at nadir:\n")
for i in 1:4
    p_mw = sol[IDX_HVDC[i], nadir_idx] * Sbase
    @printf("    %-15s  %+.1f MW\n", HVDC_LABELS[i], p_mw)
end

# ── Zoom helpers ──────────────────────────────────────────────────
_yz(vecs...; mg=0.20, ms=1e-9) = let vals = vcat(vecs...),
        lo = minimum(vals), hi = maximum(vals),
        sp = max(hi - lo, ms), p = mg * sp; (lo - p, hi + p) end
_tz(tv, te; pre=5.0, post=180.0) = (tv .>= te - pre) .& (tv .<= te + post)

# ── Plots ─────────────────────────────────────────────────────────
zm  = _tz(tv, t_event; pre=10.0, post=10.0)   # t=20→40 s window
tvz = tv[zm]
df_dt = diff(f_GB) ./ diff(tv)

# Frequency deviation [mHz]
Δf_mHz_GB = sol[IDX_DF, zm] .* 1000.0

# Panel 1 — Frequency deviation [mHz], tight zoom
p_f = plot(title  = "GB Frequency Deviation — 1200 MW Generation Loss (Sizewell-B)",
           xlabel = "Time [s]", ylabel = "Δf [mHz]",
           ylims  = _yz(Δf_mHz_GB; ms=0.05))
hline!(p_f, [0.0];    color=:black,  lw=1, ls=:dash, label="f₀ = 50 Hz")
hline!(p_f, [-500.0]; color=:red,    lw=1, ls=:dot,  label="49.5 Hz (GB relay)")
hline!(p_f, [-200.0]; color=:orange, lw=1, ls=:dot,  label="49.8 Hz (pre-alert)")
vline!(p_f, [t_event]; color=:gray,  lw=1, ls=:dot,  label="Trip")
plot!(p_f, tvz, Δf_mHz_GB; color=:steelblue, lw=2.5, label="GB")

# Panel 2 — HVDC injections [MW], tight zoom
hvdc_mw = [sol[IDX_HVDC[i], zm] .* Sbase for i in 1:4]
total_hvdc = [sum(sol[IDX_HVDC[i], j] for i in 1:4) * Sbase for j in eachindex(tv)]
p_hvdc = plot(title  = "HVDC Emergency Injection into GB",
              xlabel = "Time [s]", ylabel = "Power [MW]",
              ylims  = _yz(hvdc_mw..., total_hvdc[zm]; ms=0.5))
hline!(p_hvdc, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_hvdc, [t_event]; color=:gray, lw=1, ls=:dot, label="Trip")
for i in 1:4
    plot!(p_hvdc, tvz, hvdc_mw[i]; color=COLORS_HVDC[i], lw=2, label=HVDC_LABELS[i])
end
plot!(p_hvdc, tvz, total_hvdc[zm]; color=:black, lw=2, ls=:dash, label="Total HVDC")

# Panel 3 — Governor + AGC [p.u.], tight zoom
pm_z   = sol[IDX_PM, zm]
agc_z  = -Ki_GB .* sol[IDX_ACE, zm]
p_pm = plot(title  = "GB Governor Response + AGC Set-Point",
            xlabel = "Time [s]", ylabel = "ΔPm [p.u.]",
            ylims  = _yz(pm_z, agc_z; ms=1e-6))
hline!(p_pm, [0.0]; color=:black, lw=1, ls=:dash, label="")
vline!(p_pm, [t_event]; color=:gray, lw=1, ls=:dot, label="")
plot!(p_pm, tvz, pm_z;  color=:steelblue, lw=2,   label="GB ΔPm")
plot!(p_pm, tvz, agc_z; color=:orange,   lw=2, ls=:dash, label="AGC set-point")

# Panel 4 — RoCoF [Hz/s], tight zoom on first 20 s post-event
zm_r = _tz(tv[1:end-1], t_event; pre=10.0, post=10.0)
rocof_z = df_dt[zm_r]
tvz_r   = tv[1:end-1][zm_r]
p_rocof = plot(title  = "Rate of Change of Frequency (RoCoF) — First 20 s",
               xlabel = "Time [s]", ylabel = "RoCoF [Hz/s]",
               ylims  = _yz(rocof_z; ms=0.001))
hline!(p_rocof, [0.0];         color=:black, lw=1, ls=:dash, label="")
hline!(p_rocof, [0.5, -0.5];   color=:red,   lw=1, ls=:dot,  label="±0.5 Hz/s limit")
vline!(p_rocof, [t_event];     color=:gray,  lw=1, ls=:dot,  label="Trip")
plot!(p_rocof, tvz_r, rocof_z; color=:steelblue, lw=1.5, label="RoCoF(t)")

fig = plot(p_f, p_hvdc, p_pm, p_rocof;
           layout        = (4,1),
           size          = (1100, 1300),
           left_margin   = 8Plots.mm,
           bottom_margin = 5Plots.mm,
           plot_title    = "TSO Study 3 — Great Britain + HVDC Interconnectors")

savefig(fig, joinpath(PLOT_DIR, "03_great_britain_hvdc.png"))
println("\n  Saved → plots/03_great_britain_hvdc.png")
