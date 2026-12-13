# Diving heuristic.

"""
    residual_problem(node, graph, left, pool, opt) -> (rest, graph, master)

The items of `node` still to pack (`left`), renumbered `1:m` in the order of
`rest`, with their conflict graph and a master problem whose initial columns
are those of `pool` (columns of node items) restricted to these items.
"""
function residual_problem(node::Node, graph::NodeGraph, left::BitVector, pool, opt::Options)
    rest = findall(left)
    index = zeros(Int, num_items(node))
    index[rest] = eachindex(rest)
    pairs = [(index[i], index[j]) for (i, j) in graph.pairs if left[i] && left[j]]
    sub = NodeGraph(node.weights[rest], graph.capacity, conflict_bits(length(rest), pairs), pairs)
    columns = Vector{Int}[]
    for column in pool
        projected = [index[i] for i in column if left[i]]
        isempty(projected) || push!(columns, projected)
    end
    return rest, sub, Master(length(rest), columns, Vector{Int}[], opt)
end

# What the steps of a dive share
mutable struct Dive
    tree::Tree
    node::Node
    graph::NodeGraph
    pool::Vector{Vector{Int}}  # columns known, as node items
    known::Set{Vector{Int}}
    stats::Statistics          # the dive is not counted in the statistics of the search
    improved::Bool
end

"""
    dive!(tree, node, master, graph) -> Bool

Diving heuristic with column generation (after Sadykov et al., 2019), from the
LP solution of `master`, the master of `node`. Each step fixes the column of
largest λ_q, with the other columns of λ_q ≥ 1 - ε that are disjoint from it,
removes their items, and solves the LP of the items left by column generation,
from the columns known so far restricted to these items; the LP solution of
each step is also rounded into a solution. A dive ends with a solution when no
item is left, or earlier when the bound of the items left shows that it cannot
improve on the best solution, or at the time limit.

With `opt.dive_discrepancies = d > 0`, the dive is a limited discrepancy
search: in its first `opt.dive_depth` steps, the columns of the 2nd to
(d + 1)-th largest λ_q are fixed too, in other dives, with at most d such
discrepancies per dive. The columns already tried at a step are tabu in the
dives that follow, so that they differ. Returns whether the best solution
improved.
"""
function dive!(tree::Tree, node::Node, master::Master, graph::NodeGraph)
    dive = Dive(tree, node, graph, copy(master.columns), Set(master.columns), Statistics(), false)
    dive_step!(dive, trues(num_items(node)), Vector{Int}[], master.columns, value.(master.λ), 0,
        tree.opt.dive_discrepancies, Set{Vector{Int}}())
    return dive.improved
end

"""
One step of a dive: `left` marks the items left, `fixed` holds the bins fixed so
far, and `columns` (node items) and `λ` are the LP solution of the items left.
"""
function dive_step!(dive::Dive, left, fixed, columns, λ, depth, discrepancies, tabu)
    tree, node = dive.tree, dive.node
    opt = tree.opt
    ε, W = opt.epsilon, dive.graph.capacity
    order = sort!([q for q in eachindex(columns) if λ[q] > ε && !(columns[q] in tabu)]; by=q -> (-λ[q], q))
    tried = copy(tabu)
    for (k, q) in enumerate(order)
        k == 1 || (depth < opt.dive_depth && k - 1 <= discrepancies) || break
        (time_is_up(opt) || node.lower_bound >= tree.upper_bound) && return
        left_now, fixed_now = copy(left), copy(fixed)
        push!(fixed_now, columns[q])
        left_now[columns[q]] .= false
        if k == 1 # with the other integral columns that are disjoint from it
            for r in order
                λ[r] >= 1 - ε || break
                if all(i -> left_now[i], columns[r])
                    push!(fixed_now, columns[r])
                    left_now[columns[r]] .= false
                end
            end
        end
        push!(tried, columns[q])
        if !any(left_now)
            dive.improved |= improve!(tree, node, fixed_now, "diving")
            continue
        end
        length(fixed_now) + l2_lower_bound(node.weights[left_now], W) >= tree.upper_bound && continue

        # LP of the items left
        rest, sub, sub_master = residual_problem(node, dive.graph, left_now, dive.pool, opt)
        initial = length(sub_master.columns)
        cg = column_generation!(sub_master, sub, opt, dive.stats, tree.upper_bound - length(fixed_now);
            max_iter=opt.max_iter)
        cg.status in (:converged, :stalled, :iteration_limit) || continue
        # z bounds the items left only after convergence (Farley's bound is checked by the column generation)
        cg.status == :converged && ceil(Int, cg.z - ε) + length(fixed_now) >= tree.upper_bound && continue
        for column in @view sub_master.columns[initial+1:end]
            column = rest[column]
            column in dive.known || (push!(dive.pool, column); push!(dive.known, column))
        end
        λ_next = value.(sub_master.λ)
        if opt.rounding
            bins = round_lp(sub_master.columns, λ_next, sub.weights, W, sub.bits, ε)
            dive.improved |= improve!(tree, node, vcat(fixed_now, [rest[bin] for bin in bins]), "diving, LP rounding")
        end
        columns_next = [rest[column] for column in sub_master.columns]
        sub_master = nothing # the solver model can be freed during the next steps
        dive_step!(dive, left_now, fixed_now, columns_next, λ_next, depth + 1, discrepancies - (k - 1), tried)
    end
end
