# ================================================================
#  Run all TSO interconnection examples
# ================================================================
#
#  Executes all 5 TSO examples in sequence and generates all plots
#  into the plots/ subdirectory.
#
#  Usage (from repo root):
#    julia examples_tso_interconection/run_tso_examples.jl
#
#  Or from within the folder:
#    julia run_tso_examples.jl
# ================================================================

const SCRIPT_DIR = @__DIR__

println("=" ^ 60)
println("  TSO Interconnection Studies — Full Run")
println("=" ^ 60)

examples = [
    ("01_nordic_hvdc.jl",           "Nordic Synchronous Area + HVDC"),
    ("02_continental_europe.jl",    "Continental Europe (CE) — N-1 Trip"),
    ("03_great_britain_hvdc.jl",    "Great Britain + HVDC Neighbours"),
    ("04_baltic_area.jl",           "Baltic Area + Nordic HVDC Links"),
    ("05_north_american_eastern.jl","North American Eastern Interconnection"),
]

for (i, (fname, title)) in enumerate(examples)
    println("\n" * "─"^60)
    println("  Example $i: $title")
    println("─"^60)
    include(joinpath(SCRIPT_DIR, fname))
end

println("\n" * "="^60)
println("  All TSO examples complete.")
println("  Plots saved to: $(joinpath(SCRIPT_DIR, "plots"))")
println("="^60)
