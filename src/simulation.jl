# ================================================================
#  Steady-State Finder and Dynamic Simulation Driver
# ================================================================

"""
    find_steady_state(; abstol, reltol, maxiters, verbose) → (u_ss, ss_sol)

Find the pre-disturbance steady state using `DynamicSS(Rodas5P())`.

Returns `(u_ss, ss_sol)` where `u_ss` is the converged state vector
and `ss_sol` is the raw `SteadyStateSolution`.
If convergence fails, `u_ss` falls back to `build_u0()` with a warning.

# Keyword arguments
| Name       | Default   | Description                          |
|:-----------|:----------|:-------------------------------------|
| abstol     | 1e-8      | ODE absolute tolerance               |
| reltol     | 1e-8      | ODE relative tolerance               |
| maxiters   | 200_000   | outer solver iteration limit         |
| verbose    | true      | print convergence summary            |
"""
function find_steady_state(;
        abstol   = 1e-8,
        reltol   = 1e-8,
        maxiters = 200_000,
        verbose  = true)

    u0_guess = build_u0()
    p0       = [0.0]

    ss_prob = SteadyStateProblem(hydro_4area!, u0_guess, p0)

    verbose && println("[SS] DynamicSS(Rodas5P()) — searching for steady state ...")

    ss_sol = solve(ss_prob,
                   DynamicSS(Rodas5P(); tspan = (0.0, 1e6));
                   abstol, reltol, maxiters)

    if ss_sol.retcode == ReturnCode.Success
        verbose && @printf("  ✓ converged   |residual| = %.3e\n",
                            norm(ss_sol.resid))
    else
        @warn "Steady-state solver: $(ss_sol.retcode) — using build_u0() as fallback"
    end

    u_ss = ss_sol.retcode == ReturnCode.Success ? ss_sol.u : u0_guess
    return u_ss, ss_sol
end

# ─────────────────────────────────────────────────────────────────

"""
    run_dynamic_sim(u0; tspan, ΔP_step, t_step, saveat,
                    abstol, reltol, dtmax, maxiters, verbose) → ODESolution

Run the dynamic simulation starting from `u0`.

A `PresetTimeCallback` applies a load step of magnitude `ΔP_step` [p.u.]
in Area 1 at time `t_step`. Pass `ΔP_step = 0.0` for a free (unforced)
simulation.

# Keyword arguments
| Name      | Default                   | Description                        |
|:----------|:--------------------------|:-----------------------------------|
| tspan     | (0.0, 120.0)              | simulation interval [s]            |
| ΔP_step   | `P_load0[1] * 0.15`       | load step magnitude in Area 1 [p.u.] |
| t_step    | 10.0                      | time of load step [s]              |
| saveat    | 0.02                      | output sample interval [s]         |
| abstol    | 1e-7                      | ODE absolute tolerance             |
| reltol    | 1e-7                      | ODE relative tolerance             |
| dtmax     | 0.02                      | maximum internal step size [s]     |
| maxiters  | 5_000_000                 | solver iteration limit             |
| verbose   | true                      | print step info and retcode        |
"""
function run_dynamic_sim(u0;
        tspan    = (0.0, 120.0),
        ΔP_step  = P_load0[1] * 0.15,
        t_step   = 10.0,
        saveat   = 0.02,
        abstol   = 1e-7,
        reltol   = 1e-7,
        dtmax    = 0.02,
        maxiters = 5_000_000,
        verbose  = true)

    p0 = [0.0]

    load_cb = PresetTimeCallback(
        [t_step],
        integrator -> begin
            integrator.p[1] = ΔP_step
            verbose && @printf("  [t = %.1f s]  Area-1 load step:  ΔP = %+.4f p.u.\n",
                               integrator.t, ΔP_step)
        end
    )

    prob = ODEProblem(hydro_4area!, u0, tspan, p0)

    verbose && @printf("[Dyn] Simulating t = %.0f … %.0f s\n", tspan[1], tspan[2])

    sol = solve(prob, Rodas5P();
                callback      = load_cb,
                initializealg = NoInit(),
                abstol, reltol, dtmax, maxiters,
                saveat)

    if verbose
        println("  retcode : ", sol.retcode)
        println("  nsteps  : ", length(sol.t))
    end

    return sol
end
