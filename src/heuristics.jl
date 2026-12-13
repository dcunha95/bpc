# Primal heuristics: constructive heuristics with a local search, the rounding
# of LP solutions and the restricted master MIP.

"""
    pack(order, w, W, neighbors; best_fit=false) -> bins

Packs the items in the given order, each into the first bin (with `best_fit`,
the fullest bin) that has room for it and holds no item in conflict with it,
opening a new bin when none does. `neighbors[i]` lists the items in conflict
with item `i`.
"""
function pack(order, w, W, neighbors; best_fit::Bool=false)
    n = length(w)
    bins = Vector{Int}[]
    loads = Int[]
    blocked = BitVector[] # blocked[b][i]: item i conflicts with an item of bin b
    for i in order
        b = 0
        for k in eachindex(bins)
            (loads[k] + w[i] <= W && !blocked[k][i]) || continue
            if !best_fit
                b = k
                break
            end
            (b == 0 || loads[k] > loads[b]) && (b = k)
        end
        if b == 0
            push!(bins, Int[])
            push!(loads, 0)
            push!(blocked, falses(n))
            b = length(bins)
        end
        push!(bins[b], i)
        loads[b] += w[i]
        blocked[b][neighbors[i]] .= true
    end
    return bins
end

"""
    first_fit_decreasing(w, W, neighbors) -> bins

First-fit decreasing heuristic that respects the conflicts: the items, in
decreasing order of weight (ties by index), go to the first bin with enough
room and no item in conflict. `neighbors[i]` lists the items in conflict with
item `i`. Returns the bins as sorted lists of items.
"""
first_fit_decreasing(w, W, neighbors) = sort!.(pack(sort(1:length(w); by=i -> (-w[i], i)), w, W, neighbors))

"""
    dsatur(w, W, neighbors) -> bins

DSatur-like rule (after Brélaz, 1979): the next item is the one that fits in
the fewest open bins (ties: the heaviest, then the smallest index), and it goes
to the fullest of them.
"""
function dsatur(w, W, neighbors)
    n = length(w)
    bins = Vector{Int}[]
    loads = Int[]
    blocked = BitVector[]
    left = trues(n)
    options = zeros(Int, n) # open bins where each item fits
    fits(k, i) = loads[k] + w[i] <= W && !blocked[k][i]
    fitted = falses(n)
    for _ in 1:n
        i = 0
        for j in 1:n
            left[j] || continue
            if i == 0 || (options[j], -w[j]) < (options[i], -w[i])
                i = j
            end
        end
        left[i] = false
        b = 0
        for k in eachindex(bins)
            fits(k, i) && (b == 0 || loads[k] > loads[b]) && (b = k)
        end
        if b == 0
            push!(bins, Int[])
            push!(loads, 0)
            push!(blocked, falses(n))
            b = length(bins)
            fitted .= false
        else
            for j in 1:n
                fitted[j] = left[j] && fits(b, j)
            end
        end
        push!(bins[b], i)
        loads[b] += w[i]
        blocked[b][neighbors[i]] .= true
        for j in 1:n # update the options of the other items for bin b
            left[j] || continue
            options[j] += fits(b, j) - fitted[j]
        end
    end
    return bins
end

"Moves item `i` from bin `from` to bin `to`"
function move!(bins, loads, w, i, from, to)
    deleteat!(bins[from], findfirst(==(i), bins[from]))
    push!(bins[to], i)
    loads[from] -= w[i]
    loads[to] += w[i]
    return nothing
end

"Whether item `i` conflicts with no item of `bin` other than `except`"
compatible(bits, i, bin, except=0) = all(j -> j == except || !bits[i][j], bin)

"""
A swap for item `i` of bin `t`: a lighter item `j` of a bin `k` ≠ t that `i`
can replace, and a bin `k2` ∉ {t, k} with room for `j`, as `(j, k, k2)`, or
`nothing`.
"""
function find_swap(bins, loads, t, i, w, W, bits)
    for k in eachindex(bins)
        k == t && continue
        for j in bins[k]
            (w[j] < w[i] && loads[k] - w[j] + w[i] <= W && compatible(bits, i, bins[k], j)) || continue
            for k2 in eachindex(bins)
                if k2 != t && k2 != k && loads[k2] + w[j] <= W && compatible(bits, j, bins[k2])
                    return (j, k, k2)
                end
            end
        end
    end
    return nothing
end

"""
Tries to empty bin `t` by moving its items, heaviest first, to other bins: first
fit, or else in place of a lighter item of another bin, which moves to a third
bin (`find_swap`). Undoes the moves and returns false if an item cannot be
placed.
"""
function try_empty!(bins, loads, t, w, W, bits)
    moves = Tuple{Int,Int,Int}[] # (item, from, to)
    for i in sort(bins[t]; by=i -> (-w[i], i))
        k = findfirst(k -> k != t && loads[k] + w[i] <= W && compatible(bits, i, bins[k]), eachindex(bins))
        if k !== nothing
            move!(bins, loads, w, i, t, k)
            push!(moves, (i, t, k))
            continue
        end
        swap = find_swap(bins, loads, t, i, w, W, bits)
        if swap !== nothing
            j, k, k2 = swap
            move!(bins, loads, w, j, k, k2)
            move!(bins, loads, w, i, t, k)
            push!(moves, (j, k, k2), (i, t, k))
            continue
        end
        for (item, from, to) in Iterators.reverse(moves)
            move!(bins, loads, w, item, to, from)
        end
        return false
    end
    return true
end

"""
    empty_bins!(bins, w, W, bits; deadline=Inf) -> bins

Local search: tries to empty a bin, from the least loaded one, with
`try_empty!`; when a bin is emptied, it is removed and the search starts again.
`bits[i][j]` is true when items i and j conflict.
"""
function empty_bins!(bins, w, W, bits; deadline::Float64=Inf)
    loads = [sum(w[i] for i in bin; init=0) for bin in bins]
    improved = true
    while improved && time() < deadline
        improved = false
        for t in sortperm(loads)
            if try_empty!(bins, loads, t, w, W, bits)
                deleteat!(bins, t)
                deleteat!(loads, t)
                improved = true
                break
            end
        end
    end
    return bins
end

"""
    constructive_heuristic(w, W, pairs; restarts=200, seed=1, deadline=Inf) -> bins

Best of several packings, improved by the local search `empty_bins!`: first
fit in decreasing order of the surrogate weights w_i/W + α d_i/(n - 1), where
d_i is the number of items in conflict with i, for α = 0 (first-fit decreasing),
1/4, 1/2, 1 and 2; the DSatur-like rule; and `restarts` best-fit runs in
decreasing order of randomly perturbed weights (w_i times a factor uniform in
[0.7, 1.3], from a generator seeded with `seed`). `pairs` lists the conflicting
pairs, each once. Returns sorted bins, ordered by their first item.
"""
function constructive_heuristic(w, W, pairs; restarts::Integer=200, seed::Integer=1, deadline::Float64=Inf)
    n = length(w)
    n == 0 && return Vector{Int}[]
    neighbors = conflict_lists(n, pairs)
    bits = conflict_bits(n, pairs)
    degree = length.(neighbors)
    best = pack(sort(1:n; by=i -> (-w[i], i)), w, W, neighbors)
    for α in (0.25, 0.5, 1.0, 2.0)
        order = sort(1:n; by=i -> (-(w[i] / W + α * degree[i] / max(1, n - 1)), i))
        bins = pack(order, w, W, neighbors)
        length(bins) < length(best) && (best = bins)
    end
    bins = dsatur(w, W, neighbors)
    length(bins) < length(best) && (best = bins)
    rng = Xoshiro(seed)
    key = zeros(n)
    for _ in 1:restarts
        time() >= deadline && break
        for i in 1:n
            key[i] = w[i] * (0.7 + 0.6 * rand(rng))
        end
        bins = pack(sortperm(key; rev=true), w, W, neighbors; best_fit=true)
        length(bins) < length(best) && (best = bins)
    end
    empty_bins!(best, w, W, bits; deadline=deadline)
    return sort!(sort!.(best); by=first)
end

"""
    heuristic_solution(instance::Instance; restarts=200, seed=1, time_limit=Inf) -> bins

A solution of `instance` in milliseconds, without an LP solver: the best of
first-fit decreasing, first fit in decreasing order of surrogate weights that
add the number of conflicts of each item, a DSatur-like rule and `restarts`
best-fit runs in randomly perturbed order, improved by a local search that
empties bins. The result depends only on `seed`. The bins are sorted lists of
items, as in [`BPCResult`](@ref); [`solve_bpc`](@ref) runs this heuristic at
the root.
"""
function heuristic_solution(inst::Instance; restarts::Integer=200, seed::Integer=1, time_limit::Real=Inf)
    check_instance(inst)
    restarts >= 0 || throw(ArgumentError("restarts must be nonnegative"))
    time_limit >= 0 || throw(ArgumentError("time_limit must be nonnegative"))
    pairs = sort!(unique!([minmax(pair[1], pair[2]) for pair in inst.conflicts]))
    return constructive_heuristic(inst.weights, inst.capacity, pairs; restarts=restarts, seed=seed,
        deadline=time() + time_limit)
end

"""
    round_lp(columns, λ, w, W, bits, epsilon) -> bins

Rounding of an LP solution: the columns with λ_q > `epsilon`, by decreasing
λ_q, keep their items not already packed (a subset of a feasible bin is
feasible); the items left out are then packed first fit, by decreasing weight,
into these bins or new ones.
"""
function round_lp(columns, λ, w, W, bits, epsilon)
    n = length(w)
    packed = falses(n)
    bins = Vector{Int}[]
    for q in sort!([q for q in eachindex(columns) if λ[q] > epsilon]; by=q -> (-λ[q], q))
        bin = [i for i in columns[q] if !packed[i]]
        isempty(bin) && continue
        packed[bin] .= true
        push!(bins, bin)
    end
    loads = [sum(w[i] for i in bin) for bin in bins]
    for i in sort!(findall(!, packed); by=i -> (-w[i], i))
        b = findfirst(k -> loads[k] + w[i] <= W && compatible(bits, i, bins[k]), eachindex(bins))
        if b === nothing
            push!(bins, [i])
            push!(loads, w[i])
        else
            push!(bins[b], i)
            loads[b] += w[i]
        end
    end
    return bins
end

"""
    restricted_master_mip(columns, n, lower, upper, time_limit, opt) -> bins or nothing

Restricted master heuristic: the set covering problem of the `n` items over
`columns`, as a MIP with between `lower` and `upper` bins, solved by
`opt.optimizer` within `time_limit` seconds. Returns the columns of the best
solution found, or `nothing` (no solution, or an optimizer without MIPs).
"""
function restricted_master_mip(columns, n, lower, upper, time_limit, opt::Options)
    (upper >= lower && time_limit > 0) || return nothing
    try
        model = Model(opt.optimizer)
        set_silent(model)
        set_time_limit_sec(model, time_limit)
        @variable(model, x[eachindex(columns)], Bin)
        cover = [AffExpr(0.0) for _ in 1:n]
        for (q, column) in enumerate(columns), i in column
            add_to_expression!(cover[i], x[q])
        end
        @constraint(model, [i in 1:n], cover[i] >= 1)
        @constraint(model, lower <= sum(x) <= upper)
        @objective(model, Min, sum(x))
        optimize!(model)
        primal_status(model) == FEASIBLE_POINT || return nothing
        return [columns[q] for q in eachindex(columns) if value(x[q]) > 0.5]
    catch err
        err isa MOI.UnsupportedError || rethrow()
        log_line(opt, 1, "the optimizer does not solve MIPs: no restricted master heuristic")
        return nothing
    end
end
