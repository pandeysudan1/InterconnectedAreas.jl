# ================================================================
#  Post-Processing and Visualisation
# ================================================================

const _AREA_COLORS = [:steelblue, :firebrick, :seagreen, :darkorange]

# ── Per-machine signal extractors ─────────────────────────────────
# sol[state_idx, :] returns the time series for state component state_idx
_freq(sol, a, k)  = f0 .+ sol[gen_state(gen_idx(a,k), IDX_OMEGA), :] ./ ω_s .* f0
_angle(sol, a, k) = rad2deg.(sol[gen_state(gen_idx(a,k), IDX_DELTA), :])
_power(sol, a, k) = sol[gen_state(gen_idx(a,k), IDX_PM),   :]
_gate(sol, a, k)  = sol[gen_state(gen_idx(a,k), IDX_GATE), :]
_surge(sol, a, k) = sol[gen_state(gen_idx(a,k), IDX_HST),  :]

# ── Area-average helpers ───────────────────────────────────────────
function _area_avg(sol, extractor, a)
    sigs = [extractor(sol, a, k) for k in 1:N_PER_AREA]
    return [sum(s[j] for s in sigs) / N_PER_AREA for j in eachindex(sigs[1])]
end

_freq_area(sol, a)  = _area_avg(sol, _freq,  a)
_power_area(sol, a) = _area_avg(sol, _power, a)
_surge_area(sol, a) = _area_avg(sol, _surge, a)

# ── Tie-line flow helper ───────────────────────────────────────────
_tie(sol, a, b) = T_sync[a,b] .* (sol[tie_state(a), :] .- sol[tie_state(b), :])

# ================================================================

"""
    plot_summary(sol) → Plots.Plot

Four-panel summary figure:
1. Area-average frequency [Hz]
2. Tie-line power flows [p.u.]
3. Mechanical power output (area averages + individual traces) [p.u.]
4. ACE integrator states [p.u.]
"""
function plot_summary(sol)
    tv = sol.t

    # Panel 1 — area-average frequency
    p_fa = plot(title  = "Area-Average Frequency",
                xlabel = "Time [s]", ylabel = "Frequency [Hz]")
    hline!(p_fa, [50.0]; color = :black, lw = 1, ls = :dash, label = "50 Hz")
    for a in 1:N_AREAS
        plot!(p_fa, tv, _freq_area(sol, a);
              color = _AREA_COLORS[a], lw = 2.5, label = "Area $a")
    end

    # Panel 2 — tie-line power
    p_tl = plot(title  = "Tie-Line Power Flows",
                xlabel = "Time [s]", ylabel = "Power [p.u.]")
    plot!(p_tl, tv, _tie(sol,1,2); color = _AREA_COLORS[1], lw = 2, label = "1→2")
    plot!(p_tl, tv, _tie(sol,2,3); color = _AREA_COLORS[2], lw = 2, label = "2→3")
    plot!(p_tl, tv, _tie(sol,3,4); color = _AREA_COLORS[3], lw = 2, label = "3→4")
    plot!(p_tl, tv, _tie(sol,1,4); color = _AREA_COLORS[4], lw = 2, label = "1→4 (ring)")

    # Panel 3 — mechanical power
    p_pm = plot(title  = "Mechanical Power (turbine-governor response)",
                xlabel = "Time [s]", ylabel = "Power [p.u.]")
    for a in 1:N_AREAS
        for k in 1:N_PER_AREA
            plot!(p_pm, tv, _power(sol, a, k);
                  color = _AREA_COLORS[a], lw = 0.7, alpha = 0.35, label = "")
        end
        plot!(p_pm, tv, _power_area(sol, a);
              color = _AREA_COLORS[a], lw = 2.5, label = "Area $a avg")
    end

    # Panel 4 — ACE integrals
    p_ace = plot(title  = "ACE Integral States (secondary frequency control)",
                 xlabel = "Time [s]", ylabel = "∫ACE [p.u.]")
    for a in 1:N_AREAS
        plot!(p_ace, tv, sol[area_state(a), :];
              color = _AREA_COLORS[a], lw = 2, label = "Area $a")
    end

    plot(p_fa, p_tl, p_pm, p_ace;
         layout        = (4, 1),
         size          = (1200, 1400),
         left_margin   = 8Plots.mm,
         bottom_margin = 5Plots.mm,
         plot_title    = "Four-Area Hydropower — Load Step Response Summary")
end

# ================================================================

"""
    plot_oscillations(sol) → Plots.Plot

Four-panel inter-machine oscillation detail:
1. All 20 generator frequencies [Hz]
2. Rotor angles relative to Area 1 Gen 1 [°]
3. Gate positions [p.u.]
4. Surge tank head deviations [m] (area averages)
"""
function plot_oscillations(sol)
    tv    = sol.t
    δ_ref = _angle(sol, 1, 1)

    # Panel 1 — all 20 generator frequencies
    p_f = plot(title  = "Generator Frequencies — All 20 Units\n(+15% load step in Area 1 at t = 10 s)",
               xlabel = "Time [s]", ylabel = "Frequency [Hz]",
               ylims  = (49.3, 50.5))
    hline!(p_f, [50.0]; color = :black, lw = 1, ls = :dash, label = "f₀ = 50 Hz")
    for a in 1:N_AREAS, k in 1:N_PER_AREA
        plot!(p_f, tv, _freq(sol, a, k);
              color = _AREA_COLORS[a], lw = 1.2, alpha = 0.75,
              label = k == 1 ? "Area $a" : "")
    end

    # Panel 2 — relative rotor angles
    p_d = plot(title  = "Rotor Angles Relative to Area 1 Gen 1",
               xlabel = "Time [s]", ylabel = "Δδ [°]")
    for a in 1:N_AREAS, k in 1:N_PER_AREA
        plot!(p_d, tv, _angle(sol, a, k) .- δ_ref;
              color = _AREA_COLORS[a], lw = 1.2, alpha = 0.75,
              label = k == 1 ? "Area $a" : "")
    end

    # Panel 3 — gate positions
    p_gv = plot(title  = "Gate Positions (governor + servo)",
                xlabel = "Time [s]", ylabel = "Gate [p.u.]")
    for a in 1:N_AREAS, k in 1:N_PER_AREA
        plot!(p_gv, tv, _gate(sol, a, k);
              color = _AREA_COLORS[a], lw = 1.2, alpha = 0.70,
              label = k == 1 ? "Area $a" : "")
    end

    # Panel 4 — surge tank heads
    p_st = plot(title  = "Surge Tank Head Deviation (area averages)",
                xlabel = "Time [s]", ylabel = "Δh_st [m]")
    for a in 1:N_AREAS
        plot!(p_st, tv, _surge_area(sol, a);
              color = _AREA_COLORS[a], lw = 2, label = "Area $a")
    end

    plot(p_f, p_d, p_gv, p_st;
         layout        = (4, 1),
         size          = (1200, 1400),
         left_margin   = 8Plots.mm,
         bottom_margin = 5Plots.mm,
         plot_title    = "Four-Area Hydropower — Inter-Machine Oscillations")
end

# ================================================================

"""
    analyze_oscillation_modes(sol; t_start = 15.0) → nothing

Print dominant oscillation frequencies for each area using zero-crossing
analysis of the area-average frequency deviation signal.
Only crossings after `t_start` [s] are used to avoid the transient onset.
"""
function analyze_oscillation_modes(sol; t_start = 15.0)
    tv = sol.t
    println("\n  Dominant oscillation modes (zero-crossing analysis):")
    println("  " * "─"^48)
    println("  Area   f_osc [Hz]   Period [s]   Comment")
    println("  " * "─"^48)
    for a in 1:N_AREAS
        Δf = _freq_area(sol, a) .- 50.0
        zc = findall(j -> Δf[j] * Δf[j+1] < 0 && tv[j] > t_start,
                     1:length(tv)-1)
        if length(zc) >= 2
            T_osc = 2 * _mean(diff(tv[zc]))
            f_osc = 1.0 / T_osc
            band  = f_osc < 0.1  ? "very-low-freq" :
                    f_osc < 0.5  ? "inter-area"    :
                    f_osc < 2.0  ? "local"         : "high-freq"
            @printf("  %4d   %9.3f    %9.2f    %s\n", a, f_osc, T_osc, band)
        else
            @printf("  %4d   (insufficient zero-crossings after t=%.0f s)\n",
                    a, t_start)
        end
    end
end
