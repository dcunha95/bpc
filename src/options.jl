# Settings, statistics and results of a solve.

# Settings of a solve: the keyword arguments of `solve_bpc` (documented there),
# with the same defaults.
Base.@kwdef struct Options
    optimizer::Any = nothing
    io::IO = stdout
    verbose::Int = 1
    epsilon::Float64 = 1e-4
    max_iter::Int = 10_000
    max_columns::Int = 0           # 0: the number of items of the node
    inherited_reduced_cost::Float64 = 0.05
    heuristic_pricing::Int = 30    # labels per bucket of the heuristic pricing; 0: off
    run_ffd::Bool = true
    root_heuristic::Bool = true
    heuristic_restarts::Int = 200
    rounding::Bool = true
    diving::Bool = true
    dive_discrepancies::Int = 0
    dive_depth::Int = 0
    root_mip_time::Float64 = 0.0
    node_limit::Float64 = Inf
    pricing::Symbol = :labeling
    cuts::Symbol = :adaptive
    cut_rounds::Int = 10
    cuts_per_round::Int = 10
    start::Float64 = time()        # `time()` when the solve started
    deadline::Float64 = Inf        # `time()` when the time limit is reached
end

"Keyword arguments of `solve_bpc` stored in `Options`"
const SOLVE_KEYWORDS = setdiff(fieldnames(Options), (:optimizer, :io, :start, :deadline))

function check_options(opt::Options)
    opt.pricing in (:labeling, :mip) || throw(ArgumentError("pricing must be :labeling or :mip, not :$(opt.pricing)"))
    opt.cuts in (:adaptive, :on, :off) || throw(ArgumentError("cuts must be :adaptive, :on or :off, not :$(opt.cuts)"))
    opt.epsilon > 0 || throw(ArgumentError("epsilon must be positive"))
    opt.max_iter >= 1 || throw(ArgumentError("max_iter must be positive"))
    opt.node_limit >= 1 || throw(ArgumentError("node_limit must be positive"))
    for name in (:max_columns, :heuristic_pricing, :heuristic_restarts, :root_mip_time, :cut_rounds, :cuts_per_round,
                 :dive_discrepancies, :dive_depth)
        getfield(opt, name) >= 0 || throw(ArgumentError("$(name) must be nonnegative"))
    end
    return opt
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
- `lp_bound`, `lower_bound`, `upper_bound`, `time`: value of the LP relaxation
  after the last round of cuts, lower bound, bins of the best solution and
  time when the root is done;
- `heuristic_bins`: bins of the best solution found by the heuristics before
  column generation at the root;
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
    upper_bound::Int = 0
    heuristic_bins::Int = 0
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
- `status`: `:optimal`, `:time_limit` or `:node_limit` if a limit stopped the
  search, or `:incomplete` if a node could not be branched on or its master LP
  failed (see the log);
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
