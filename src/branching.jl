# Ryan-Foster branching on a pair of items {i, j}: in one child they share a
# bin, and are merged into one item; in the other they are in different bins,
# by a new conflict between them. Both children keep the structure of the
# pricing problem.

"""
    branching_pair(columns, λ, weights, epsilon) -> (i, j) or nothing

Ryan-Foster branching pair: items i < j whose together value
x_ij = Σ_{q ∋ i, j} λ_q is fractional, so that both children cut off the LP
solution. The columns are scanned from the most fractional λ_q (closest to
1/2); in the first one that holds fractional pairs, the heaviest pair is
chosen. Returns `nothing` if no pair is fractional.
"""
function branching_pair(columns, λ, weights, epsilon)
    together = Dict{Tuple{Int,Int},Float64}()
    for q in eachindex(columns)
        λ[q] > epsilon || continue
        column = columns[q]
        for a in eachindex(column), b in a+1:lastindex(column)
            key = (column[a], column[b])
            together[key] = get(together, key, 0.0) + λ[q]
        end
    end
    fractional(x) = epsilon < x - floor(x) < 1 - epsilon
    heaviest(pairs) = argmax(pair -> (weights[pair[1]] + weights[pair[2]], -pair[1], -pair[2]), pairs)

    order = [q for q in eachindex(columns) if fractional(λ[q]) && length(columns[q]) >= 2]
    sort!(order; by=q -> (abs(λ[q] - floor(λ[q]) - 0.5), q))
    for q in order
        column = columns[q]
        pairs = [(column[a], column[b]) for a in eachindex(column) for b in a+1:lastindex(column)]
        filter!(pair -> fractional(together[pair]), pairs)
        isempty(pairs) || return heaviest(pairs)
    end
    pairs = sort!([pair for (pair, x) in together if fractional(x)])
    return isempty(pairs) ? nothing : heaviest(pairs)
end

"""
    same_bin_child(node, i, j, columns, cuts, id, capacity) -> Node

Child of `node` where its items i < j share a bin: they become one item, `i`.
The given columns and cuts of the parent are renumbered for the child; columns
that no longer fit or hold conflicting items are dropped, and so are the cuts
on both i and j.
"""
function same_bin_child(node::Node, i::Int, j::Int, columns, cuts, id::Int, capacity::Int)
    renumber(k) = k == j ? i : (k > j ? k - 1 : k)
    weights = deleteat!(copy(node.weights), j)
    weights[i] += node.weights[j]
    a, b = findfirst(==(i), node.address), findfirst(==(j), node.address)
    child = Node(id, node.depth + 1, num_items(node) + length(node.conflicts) - 1,
        map(renumber, node.address), weights, copy(node.conflicts), Vector{Int}[], Vector{Int}[],
        node.lower_bound, "$(a) and $(b) in one bin")
    bits = conflict_bits(length(weights), node_conflicts(child))
    for column in columns
        renumbered = sort!(unique!(map(renumber, column)))
        if feasible_column(renumbered, weights, capacity, bits) && !(renumbered in child.columns)
            push!(child.columns, renumbered)
        end
    end
    for cut in cuts
        (i in cut && j in cut) || push!(child.cuts, sort!(map(renumber, cut)))
    end
    unique!(child.cuts)
    return child
end

"""
    different_bins_child(node, i, j, columns, cuts, id) -> Node

Child of `node` where its items i and j are in different bins: a conflict
between them is added, and the given columns that hold both are dropped.
"""
function different_bins_child(node::Node, i::Int, j::Int, columns, cuts, id::Int)
    a, b = findfirst(==(i), node.address), findfirst(==(j), node.address)
    kept = [copy(column) for column in columns if !(insorted(i, column) && insorted(j, column))]
    return Node(id, node.depth + 1, num_items(node) + length(node.conflicts) + 1,
        copy(node.address), copy(node.weights), push!(copy(node.conflicts), minmax(a, b)),
        kept, [copy(cut) for cut in cuts], node.lower_bound, "$(a) and $(b) in different bins")
end
