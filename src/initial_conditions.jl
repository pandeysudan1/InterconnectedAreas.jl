# ================================================================
#  Pre-Disturbance Steady-State Initial Conditions
# ================================================================

"""
    build_u0() → Vector{Float64}

Construct the initial state vector for the pre-disturbance steady state.

Rotor angles are slightly staggered across areas and within each area
to represent a realistic balanced multi-machine dispatch. All speed
deviations, flow deviations, and surge-tank deviations start at zero.
The governor integrator is pre-loaded to the scheduled output so the
turbine is immediately at its rated setpoint.
"""
function build_u0()
    u0 = zeros(N_STATES)

    for a in 1:N_AREAS
        δ_area_offset = (a - 1) * 0.05   # inter-area angle spread [rad]

        for k in 1:N_PER_AREA
            i  = gen_idx(a, k)
            δ0 = δ_area_offset + (k - 1) * 0.01   # intra-area spread [rad]

            u0[gen_state(i, IDX_DELTA)] = δ0
            u0[gen_state(i, IDX_OMEGA)] = 0.0        # Δω = 0 at steady state
            u0[gen_state(i, IDX_PM)]    = P_gen0[a]  # rated dispatch
            u0[gen_state(i, IDX_GATE)]  = P_gen0[a]  # gate matches scheduled load
            u0[gen_state(i, IDX_Q)]     = 0.0        # zero penstock flow deviation
            u0[gen_state(i, IDX_XI)]    = P_gen0[a]  # integrator pre-loaded to setpoint
            u0[gen_state(i, IDX_XD)]    = 0.0
            u0[gen_state(i, IDX_HST)]   = 0.0        # surge tank at nominal level
        end
    end

    for a in 1:N_AREAS
        u0[area_state(a)] = 0.0             # ACE integrators zero at steady state
        u0[tie_state(a)]  = (a - 1) * 0.03 # COI angles consistent with zero net flow
    end

    return u0
end
