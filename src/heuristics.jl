# Primal heuristic.

"""
    first_fit_decreasing(w, W, neighbors) -> bins

First-fit decreasing heuristic that respects the conflicts: the items, in
decreasing order of weight (ties by index), go to the first bin with enough
room and no item in conflict. `neighbors[i]` lists the items in conflict with
item `i`. Returns the bins as sorted lists of items.
"""
function first_fit_decreasing(w, W, neighbors)
    n = length(w)
    bins = Vector{Int}[]
    loads = Int[]
    blocked = BitVector[] # blocked[b][i]: item i conflicts with an item of bin b
    for i in sort(1:n; by=i -> (-w[i], i))
        b = findfirst(k -> loads[k] + w[i] <= W && !blocked[k][i], eachindex(bins))
        if b === nothing
            push!(bins, Int[])
            push!(loads, 0)
            push!(blocked, falses(n))
            b = length(bins)
        end
        push!(bins[b], i)
        loads[b] += w[i]
        blocked[b][neighbors[i]] .= true
    end
    return sort!.(bins)
end
