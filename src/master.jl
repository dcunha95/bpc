# Restricted master problem of a node and column generation:
#
#     min  Σ_q λ_q
#     s.t. Σ_{q ∋ i} λ_q ≥ 1          for each item i   (duals π ≥ 0)
#          Σ_q ⌊|C ∩ q| / 2⌋ λ_q ≤ 1   for each cut C    (duals σ ≤ 0)
#          λ ≥ 0
#
# The columns q are bins, as sorted lists of the items of the node. The initial
# columns include a solution, so the LP is always feasible.

mutable struct Master
    model::Model
    columns::Vector{Vector{Int}}
    known::Set{Vector{Int}}  # the columns, to detect repeated ones
    λ::Vector{VariableRef}
    cover::Vector{ConstraintRef}
    cuts::Vector{Vector{Int}}
    cut_refs::Vector{ConstraintRef}
end

"Master problem of `n` items with the given columns and cuts"
function Master(n::Int, columns, cuts, opt::Options)
    model = Model(opt.optimizer)
    set_silent(model)
    columns = unique(columns)
    λ = @variable(model, [eachindex(columns)], lower_bound = 0)
    covering = [AffExpr(0.0) for _ in 1:n]
    for (q, column) in enumerate(columns), i in column
        add_to_expression!(covering[i], λ[q])
    end
    any(isempty(lhs.terms) for lhs in covering) && error("the initial columns do not cover every item")
    cover = ConstraintRef[@constraint(model, covering[i] >= 1) for i in 1:n]
    @objective(model, Min, sum(λ))
    master = Master(model, columns, Set(columns), collect(λ), cover, Vector{Int}[], ConstraintRef[])
    foreach(cut -> add_cut!(master, cut), cuts)
    return master
end

"Adds a column (sorted items) to the master, unless it is already there"
function add_column!(master::Master, column::Vector{Int})
    column in master.known && return false
    push!(master.known, column)
    push!(master.columns, column)
    λ = @variable(master.model, lower_bound = 0)
    set_objective_coefficient(master.model, λ, 1.0)
    for i in column
        set_normalized_coefficient(master.cover[i], λ, 1.0)
    end
    for (c, cut) in enumerate(master.cuts)
        cut_coefficient(cut, column) > 0 && set_normalized_coefficient(master.cut_refs[c], λ, 1.0)
    end
    push!(master.λ, λ)
    return true
end

"Adds the subset-row cut on `cut` (sorted items) to the master"
function add_cut!(master::Master, cut::Vector{Int})
    lhs = AffExpr(0.0)
    for (q, column) in enumerate(master.columns)
        cut_coefficient(cut, column) > 0 && add_to_expression!(lhs, master.λ[q])
    end
    push!(master.cuts, cut)
    push!(master.cut_refs, @constraint(master.model, lhs <= 1))
    return master
end

"""
Solves the LP of the master. Returns `:optimal`, `:time_limit`, or `:failed`
for any other termination status (see `termination_status(master.model)`).
"""
function solve_master!(master::Master, opt::Options)
    remaining = opt.deadline - time()
    remaining > 0 || return :time_limit
    isfinite(remaining) && set_time_limit_sec(master.model, remaining)
    optimize!(master.model)
    status = termination_status(master.model)
    status == OPTIMAL && return :optimal
    status == TIME_LIMIT && return :time_limit
    log_line(opt, 2, "  the master LP ended with status $(status)")
    return :failed
end

"Duals of the constraints of `refs`"
duals(refs) = isempty(refs) ? Float64[] : Float64[dual(ref) for ref in refs]

"Cuts with a dual below this value are passed to the pricing"
const ACTIVE_DUAL = -1e-9

"""
    column_generation!(master, graph, opt, stats, upper_bound; max_iter) -> (status, z, farley, iterations)

Column generation on `master`: solve the LP, find columns of negative reduced
cost, add them, repeat. Each iteration first tries the heuristic pricing
(`opt.heuristic_pricing` labels per bucket), and runs the exact pricing only
when it finds no new column. Each exact pricing gives Farley's bound
z / (1 - c̄), where z is the LP value and c̄ ≤ 0 the minimum reduced cost.
Unlike z, it bounds the node before convergence too; `farley` is the best one.

`status` is `:converged` (no column has a negative reduced cost, so z is the
value of the LP relaxation), `:pruned` (Farley's bound reached
`upper_bound`), `:iteration_limit` (after `max_iter` iterations), `:stalled` (the
pricing found only columns already in the master), `:time_limit`, or
`:failed` (the LP solver failed). After `:converged`, `:pruned`,
`:iteration_limit` and `:stalled`, the master holds an optimal solution of its
LP.
"""
function column_generation!(master::Master, graph::NodeGraph, opt::Options, stats::Statistics, upper_bound::Int;
                            max_iter::Int)
    farley = -Inf
    iterations = 0
    while true
        lp = solve_master!(master, opt)
        lp == :optimal || return (status=lp, z=NaN, farley=farley, iterations=iterations)
        z = objective_value(master.model)
        iterations >= max_iter && return (status=:iteration_limit, z=z, farley=farley, iterations=iterations)

        π = duals(master.cover)
        σ = duals(master.cut_refs)
        active = findall(<(ACTIVE_DUAL), σ)
        problem = PricingProblem(graph.weights, graph.capacity, graph.bits, graph.pairs, π, master.cuts[active], σ[active])
        if opt.heuristic_pricing > 0
            _, columns, complete = price_labeling(problem, opt; max_labels=opt.heuristic_pricing)
            complete || return (status=:time_limit, z=z, farley=farley, iterations=iterations)
            added = count(column -> add_column!(master, column), columns)
            if added > 0
                log_line(opt, 3, @sprintf("      iteration %d: LP %.6f, heuristic pricing, %d columns",
                    iterations + 1, z, added))
                stats.columns += added
                iterations += 1
                stats.iterations += 1
                continue
            end
        end
        min_cost, columns, complete = opt.pricing == :mip ? price_mip(problem, opt) : price_labeling(problem, opt)
        complete || return (status=:time_limit, z=z, farley=farley, iterations=iterations)

        reduced = min(min_cost, 0.0)
        farley = max(farley, z / (1 - reduced))
        log_line(opt, 3, @sprintf("      iteration %d: LP %.6f, minimum reduced cost %.6f, Farley bound %.6f, %d columns",
            iterations + 1, z, reduced, farley, length(columns)))
        ceil(Int, farley - opt.epsilon) >= upper_bound &&
            return (status=:pruned, z=z, farley=farley, iterations=iterations)
        min_cost >= -opt.epsilon && return (status=:converged, z=z, farley=farley, iterations=iterations)

        added = count(column -> add_column!(master, column), columns)
        stats.columns += added
        added == 0 && return (status=:stalled, z=z, farley=farley, iterations=iterations)
        iterations += 1
        stats.iterations += 1
    end
end

"Lower bound of a node given by a column generation run"
function node_bound(cg, opt::Options)
    bound = isfinite(cg.farley) ? ceil(Int, cg.farley - opt.epsilon) : 0
    cg.status == :converged && (bound = max(bound, ceil(Int, cg.z - opt.epsilon)))
    return bound
end
