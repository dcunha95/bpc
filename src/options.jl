# Settings, statistics and results of a solve.

# Settings of a solve, from the keyword arguments of `solve_bpc`.
struct Options
    optimizer::Any
    io::IO
    verbose::Int
    epsilon::Float64
    max_iter::Int
    run_ffd::Bool
    pricing::Symbol
    cut_rounds::Int
    cuts_per_round::Int
    start::Float64     # `time()` when the solve started
    deadline::Float64  # `time()` when the time limit is reached
end

elapsed(opt::Options) = time() - opt.start
time_is_up(opt::Options) = time() >= opt.deadline

"Writes `line` to the log if the log level is at least `level`."
function log_line(opt::Options, level::Int, line::AbstractString)
    opt.verbose >= level && println(opt.io, line)
    return nothing
end

"""
    RootStatistics

Statistics of the root node of a [`solve_bpc`](@ref) run:

- `lp_bound_no_cuts`, `time_no_cuts`, `columns_no_cuts`, `iterations_no_cuts`:
  value of the LP relaxation when column generation first converges at the
  root, before any cut, and the time, columns generated and column generation
  iterations up to that point;
- `lp_bound`, `lower_bound`, `time`: value of the LP relaxation after the last
  round of cuts, lower bound and time when the root is done;
- `cuts`, `cut_rounds`: subset-row cuts added at the root and their rounds.

Values that are not reached, for instance when the heuristic solution already
matches the lower bound, are `NaN` or 0.
"""
Base.@kwdef mutable struct RootStatistics
    lp_bound_no_cuts::Float64 = NaN
    time_no_cuts::Float64 = NaN
    columns_no_cuts::Int = 0
    iterations_no_cuts::Int = 0
    lp_bound::Float64 = NaN
    lower_bound::Int = 0
    time::Float64 = NaN
    cuts::Int = 0
    cut_rounds::Int = 0
end

# Counters of a solve.
Base.@kwdef mutable struct Statistics
    nodes::Int = 0
    columns::Int = 0
    cuts::Int = 0
    iterations::Int = 0
    root::RootStatistics = RootStatistics()
end

"""
    BPCResult

Result of [`solve_bpc`](@ref):

- `bins`: best solution found, as lists of items;
- `number_of_bins`: its number of bins, an upper bound on the optimum;
- `lower_bound`: lower bound on the optimum;
- `status`: `:optimal`, `:time_limit` if the time limit stopped the search, or
  `:incomplete` if a node could not be branched on (see the log);
- `time`: solving time in seconds;
- `nodes`: nodes processed;
- `columns`, `cuts`, `cg_iterations`: columns found by the pricing, subset-row
  cuts added and column generation iterations, over all nodes;
- `root`: [`RootStatistics`](@ref).
"""
struct BPCResult
    bins::Vector{Vector{Int}}
    number_of_bins::Int
    lower_bound::Int
    status::Symbol
    time::Float64
    nodes::Int
    columns::Int
    cuts::Int
    cg_iterations::Int
    root::RootStatistics
end

"""
    is_optimal(result::BPCResult)

Whether the solution of `result` is proven optimal.
"""
is_optimal(result::BPCResult) = result.status == :optimal

function Base.show(io::IO, result::BPCResult)
    print(io, "BPCResult(:", result.status, ", ", result.number_of_bins, " bins, lower bound ",
        result.lower_bound, ", ", result.nodes, " nodes, ", round(result.time; digits=2), " s)")
end
