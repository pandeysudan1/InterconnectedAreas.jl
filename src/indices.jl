# ================================================================
#  State Vector Layout and Index Helpers
#
#  Per-generator block  (NS_GEN = 8 states, generators 1..N_GEN):
#    offset 1: δ     — rotor angle [rad]
#    offset 2: Δω    — speed deviation [rad/s]
#    offset 3: Pm    — mechanical power [p.u.]
#    offset 4: gate  — gate position [p.u.]
#    offset 5: q     — penstock flow deviation [p.u.]
#    offset 6: xi    — governor integrator state
#    offset 7: xd    — governor derivative filter state
#    offset 8: h_st  — surge tank head deviation [m]
#
#  Area block  (1 state per area, areas 1..N_AREAS):
#    ACE integrator ∫ACEₐ
#
#  Tie-line block  (1 state per area):
#    Equivalent COI angle δ_tie_a  [rad]
#
#  Total states: N_GEN×8 + N_AREAS + N_AREAS = 20×8 + 4 + 4 = 168
# ================================================================

const NS_GEN = 8   # states per generator

# Offsets within each generator's 8-state block
const IDX_DELTA = 1
const IDX_OMEGA = 2
const IDX_PM    = 3
const IDX_GATE  = 4
const IDX_Q     = 5
const IDX_XI    = 6
const IDX_XD    = 7
const IDX_HST   = 8

const N_STATES = N_GEN * NS_GEN + N_AREAS + N_AREAS

"""
    gen_idx(area, unit) → Int

Global generator index (1-based) from `area ∈ 1..N_AREAS`
and `unit ∈ 1..N_PER_AREA`.
"""
@inline gen_idx(area::Int, unit::Int) = (area - 1) * N_PER_AREA + unit

"""
    gen_state(i, offset) → Int

Absolute state-vector index for generator `i` at intra-block `offset`.
"""
@inline gen_state(i::Int, offset::Int) = (i - 1) * NS_GEN + offset

"""
    area_state(a) → Int

Absolute index of the ACE integrator for area `a`.
"""
@inline area_state(a::Int) = N_GEN * NS_GEN + a

"""
    tie_state(a) → Int

Absolute index of the tie-line COI angle for area `a`.
"""
@inline tie_state(a::Int) = N_GEN * NS_GEN + N_AREAS + a
