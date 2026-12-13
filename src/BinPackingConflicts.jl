"""
    BinPackingConflicts

Branch-cut-and-price for the bin packing problem with conflicts (BPPC): pack
items of given weights into the minimum number of bins of capacity `W`, so that
no two items in conflict share a bin.

The package does not depend on a particular solver: the LP master problems are
built with the `optimizer` given to [`solve_bpc`](@ref), e.g. `CPLEX.Optimizer`,
`Gurobi.Optimizer` or `HiGHS.Optimizer`.
"""
module BinPackingConflicts

using JuMP
using Printf
using Random: Xoshiro

export Instance, read_instance, write_instance, verify_solution
export solve_bpc, BPCResult, RootStatistics, is_optimal, heuristic_solution

include("instance.jl")
include("options.jl")
include("bounds.jl")
include("heuristics.jl")
include("node.jl")
include("pricing.jl")
include("cuts.jl")
include("master.jl")
include("branching.jl")
include("solve.jl")
include("diving.jl")

end # module
