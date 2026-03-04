# ================================================================
#  System Parameters — Four-Area Hydropower Model
# ================================================================

const N_AREAS    = 4
const N_PER_AREA = 5
const N_GEN      = N_AREAS * N_PER_AREA   # 20 generators total

# ── Base quantities ───────────────────────────────────────────────
const f0     = 50.0          # nominal frequency [Hz]
const ω_s    = 2π * f0       # synchronous angular speed [rad/s]
const S_base = 100e6         # system MVA base

# ── Generator inertia H [s] and damping D [p.u.] ─────────────────
# Area 1: large hydro (high H),  Area 4: small hydro (low H)
const H_gen = [
    6.5, 6.0, 5.5, 6.2, 5.8,   # Area 1
    5.0, 4.8, 5.2, 4.6, 5.4,   # Area 2
    4.5, 4.2, 4.8, 4.3, 4.7,   # Area 3
    3.5, 3.8, 3.2, 3.6, 3.4,   # Area 4
]

const D_gen = [
    2.0, 2.1, 1.9, 2.0, 2.2,   # Area 1
    1.8, 1.9, 1.7, 1.8, 2.0,   # Area 2
    1.6, 1.7, 1.5, 1.6, 1.8,   # Area 3
    1.4, 1.5, 1.3, 1.4, 1.6,   # Area 4
]

# ── IEEEG3 Hydro Turbine Parameters ──────────────────────────────
# Tw: water starting time [s]  |  Tg: gate servo lag [s]  |  Rg: droop
const Tw = [
    1.5, 1.8, 1.6, 1.7, 1.4,   # Area 1 (longer penstock)
    1.2, 1.3, 1.1, 1.4, 1.2,   # Area 2
    1.0, 1.1, 0.9, 1.0, 1.1,   # Area 3
    0.8, 0.9, 0.7, 0.8, 0.9,   # Area 4
]

const Tg = fill(0.20, N_GEN)    # gate servo time constant [s]
const Rg = fill(0.05, N_GEN)    # governor droop (5%)

# ── Governor PID Gains ────────────────────────────────────────────
const Kp_gov = fill(5.0,  N_GEN)
const Ki_gov = fill(1.5,  N_GEN)
const Kd_gov = fill(0.30, N_GEN)
const Tf_gov = fill(0.01, N_GEN)   # derivative filter time constant [s]

# ── Area Load and Generation [p.u.] ──────────────────────────────
const P_load0 = [3.5, 3.0, 2.8, 2.2]          # initial load per area
const P_gen0  = P_load0 ./ N_PER_AREA          # per-generator dispatch (4-elem, indexed by area)

# ── Tie-Line Synchronising Coefficients [p.u./rad] ───────────────
# Ring topology: 1↔2, 2↔3, 3↔4, 4↔1
const T_sync = let
    T = zeros(N_AREAS, N_AREAS)
    T[1,2] = T[2,1] = 0.20
    T[2,3] = T[3,2] = 0.15
    T[3,4] = T[4,3] = 0.18
    T[1,4] = T[4,1] = 0.10
    T
end

# ── ACE Secondary Frequency Control ──────────────────────────────
const Ki_ace = fill(0.10, N_AREAS)   # ACE integral gain
const B_freq = fill(20.0, N_AREAS)   # frequency bias coefficient [p.u. MW/Hz]

# ── Surge Tank Parameters ─────────────────────────────────────────
const A_surge = fill(50.0,  N_GEN)   # cross-sectional area [m²]
const H_s0    = fill(200.0, N_GEN)   # nominal surge head [m]

# ── Inter-Machine Electrical Coupling ────────────────────────────
const X_int = 0.30   # transient reactance between machines in same area [p.u.]
const X_ext = 0.80   # transient reactance between machines across areas [p.u.]
