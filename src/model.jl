# ================================================================
#  ODE Right-Hand Side — hydro_4area!
#
#  168-state physics-based formulation:
#    • Swing equation (2nd-order) per machine
#    • IEEEG3 hydro turbine (penstock + non-minimum-phase zero)
#    • PID governor with droop and ACE correction
#    • Surge tank (slow hydraulic reservoir)
#    • ACE integrator + tie-line COI angle per area
# ================================================================

"""
    hydro_4area!(du, u, p, t)

In-place ODE for the four-area hydropower system ($(N_STATES) states).

# Parameters
- `p[1]`: extra load applied to Area 1 [p.u.], normally 0; set by callback.

# State layout
See `indices.jl` for the complete offset map.
"""
function hydro_4area!(du, u, p, _t)

    ΔP_load1 = p[1]

    # ── Unpack state blocks ────────────────────────────────────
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

    # ── Area-average speed deviation ───────────────────────────
    Δω_area = [_mean([Δω[gen_idx(a, k)] for k in 1:N_PER_AREA])
               for a in 1:N_AREAS]

    # ── Net tie-line export per area  [p.u.] ──────────────────
    P_tie_out = [
        sum(T_sync[a, b] * (δ_tie[a] - δ_tie[b])
            for b in 1:N_AREAS if a != b && T_sync[a, b] > 0)
        for a in 1:N_AREAS
    ]

    # ── Electrical power per machine (classical model + coupling) ──
    P_elec = zeros(eltype(u), N_GEN)
    for a in 1:N_AREAS, k in 1:N_PER_AREA
        i    = gen_idx(a, k)
        Pe_i = Pm[i]

        # Intra-area synchronising torque
        for k2 in 1:N_PER_AREA
            k2 == k && continue
            j     = gen_idx(a, k2)
            Pe_i += (1.0 / X_int) * sin(δ[i] - δ[j]) * 0.05
        end

        # Inter-area coupling through tie-lines
        for b in 1:N_AREAS
            (b == a || T_sync[a, b] == 0) && continue
            for k2 in 1:N_PER_AREA
                j     = gen_idx(b, k2)
                Pe_i += (1.0 / X_ext) * sin(δ[i] - δ[j]) *
                        T_sync[a, b] * 0.01
            end
        end

        P_elec[i] = Pe_i
    end

    # ── Load (with Area-1 step disturbance) ────────────────────
    P_load    = collect(P_load0)
    P_load[1] += ΔP_load1

    # ── ACE and secondary frequency control ───────────────────
    ACE = [
        P_tie_out[a] + B_freq[a] * (Δω_area[a] / ω_s) * f0
        for a in 1:N_AREAS
    ]
    ω_ref_corr = [-Ki_ace[a] * ∫ACE[a] / N_PER_AREA for a in 1:N_AREAS]

    # ================================================================
    #  Generator ODEs  (per machine)
    # ================================================================
    for a in 1:N_AREAS, k in 1:N_PER_AREA
        i = gen_idx(a, k)
        M = 2 * H_gen[i] / ω_s   # inertia coefficient [s²/rad]

        # Speed error: droop + ACE reference correction
        ω_err = -(Δω[i] / ω_s) + ω_ref_corr[a] - Rg[i] * (Pm[i] - P_gen0[a])

        # ── PID governor ──────────────────────────────────────
        dxi   = Ki_gov[i] * ω_err
        dxd   = (Kd_gov[i] * ω_err - xd[i]) / Tf_gov[i]
        y_dem = clamp(Kp_gov[i] * ω_err + xi[i] + xd[i] + P_gen0[a],
                      0.05, 1.0)   # absolute gate demand [p.u.]

        # ── Gate servo (1st-order lag) ────────────────────────
        dgate = (y_dem - gate[i]) / Tg[i]

        # ── Surge tank ────────────────────────────────────────
        # Reservoir flow proportional to √(available head)
        q_res = sqrt(max(H_s0[i] + h_st[i], 1.0) / H_s0[i])
        dh_st = (q_res - (1.0 + q[i])) * H_s0[i] / A_surge[i]

        # ── IEEEG3 penstock (inelastic water column) ──────────
        # Head deviation: Δh ≈ −2·q + h_st/H_s0
        Δh  = -2.0 * q[i] + h_st[i] / H_s0[i]
        dq  = (gate[i] - (1.0 + q[i]) + Δh) / Tw[i]

        # Mechanical power — non-minimum-phase zero of hydro turbine
        Pm_new = (gate[i] - Tw[i] * dq) * (1.0 + Δh)

        # ── Swing equation ────────────────────────────────────
        dΔω = (Pm[i] - P_elec[i] - D_gen[i] * Δω[i] / ω_s) / M

        # Rotor angle rate
        dδ  = Δω[i]

        # Mechanical power filter (stiff, τ = 0.01 s)
        dPm = (Pm_new - Pm[i]) / 0.01

        # ── Write derivatives ─────────────────────────────────
        du[gen_state(i, IDX_DELTA)] = dδ
        du[gen_state(i, IDX_OMEGA)] = dΔω
        du[gen_state(i, IDX_PM)]    = dPm
        du[gen_state(i, IDX_GATE)]  = dgate
        du[gen_state(i, IDX_Q)]     = dq
        du[gen_state(i, IDX_XI)]    = dxi
        du[gen_state(i, IDX_XD)]    = dxd
        du[gen_state(i, IDX_HST)]   = dh_st
    end

    # ================================================================
    #  Area ODEs
    # ================================================================
    for a in 1:N_AREAS
        du[area_state(a)] = ACE[a]         # secondary control integrator
        du[tie_state(a)]  = Δω_area[a]    # COI angle tracks area average speed
    end

    return nothing
end
