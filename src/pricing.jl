# Pricing: find bins (columns) with negative reduced cost
#
#     c̄(q) = 1 - Σ_{i ∈ q} π_i - Σ_C σ_C ⌊|C ∩ q| / 2⌋,
#
# where π ≥ 0 are the duals of the covering constraints and σ ≤ 0 those of the
# subset-row cuts. A bin is feasible if it fits and holds no conflicting items.
# Adding an item with π_i ≤ 0 never lowers the reduced cost, so only the items
# with a positive dual are considered.

"A pricing problem: the graph of a node and the duals of its master"
struct PricingProblem
    weights::Vector{Int}
    capacity::Int
    conflict_bits::Vector{BitVector}
    conflict_pairs::Vector{Tuple{Int,Int}}
    π::Vector{Float64}
    cuts::Vector{Vector{Int}}  # cuts with a negative dual
    σ::Vector{Float64}         # their duals
end

"Reduced cost of a column (sorted items)"
function reduced_cost(p::PricingProblem, column)
    cost = 1.0
    for i in column
        cost -= p.π[i]
    end
    for (c, cut) in enumerate(p.cuts)
        cost -= p.σ[c] * (count(i -> insorted(i, column), cut) ÷ 2)
    end
    return cost
end

# ---------------------------------------------------------------------------
# Labelling algorithm
# ---------------------------------------------------------------------------

# The items with a positive dual are renumbered 1:m by decreasing π_i / w_i. A
# label is a partial bin whose last item is `last`. Labels are only extended
# with items after `last`, so each bin is built once, in increasing item order.
struct Label
    cost::Float64                 # reduced cost, with the penalties of the cuts
    weight::Int
    last::Int
    parent::Union{Label,Nothing}  # the label extended by `last`
    conflicts::BitVector          # items after `last` in conflict with the bin
    parity::BitVector             # parity of |C ∩ bin| for each cut C
end

"Items of the bin of `label`"
function label_items(label::Label)
    items = Int[]
    l = label
    while l !== nothing
        push!(items, l.last)
        l = l.parent
    end
    return reverse!(items)
end

# The functions below work on the 64-bit chunks of the BitVectors.

"Sets the bits 1:k of `bits` to false"
function clear_through!(bits::BitVector, k::Int)
    chunks = bits.chunks
    full, rest = divrem(k, 64)
    for c in 1:min(full, length(chunks))
        chunks[c] = zero(UInt64)
    end
    if rest > 0 && full < length(chunks)
        chunks[full+1] &= ~((one(UInt64) << rest) - one(UInt64))
    end
    return bits
end

"""
    dominates(a, b, σ)

Label `a` dominates label `b`, which ends at the same item, if every extension
of `b` is also possible for `a`, at a reduced cost not larger: `a` weighs no
more, has no conflict that `b` has not, and costs no more. With subset-row
cuts, `a` may still pay |σ_C| more than `b` for each cut C where its parity is
odd and that of `b` even (Jepsen et al., 2008).
"""
function dominates(a::Label, b::Label, σ)
    (a.weight <= b.weight && a.cost <= b.cost) || return false
    for (x, y) in zip(a.conflicts.chunks, b.conflicts.chunks)
        x & ~y == 0 || return false
    end
    cost = a.cost
    for (c, (x, y)) in enumerate(zip(a.parity.chunks, b.parity.chunks))
        odd_even = x & ~y
        while odd_even != 0
            cost -= σ[64 * (c - 1) + trailing_zeros(odd_even) + 1]
            odd_even &= odd_even - one(UInt64)
        end
    end
    return cost <= b.cost
end

"""
Labels that end at the same item. Their costs and weights are also stored in
contiguous arrays, which settle most dominance checks without reading the
labels.
"""
struct Bucket
    labels::Vector{Label}
    costs::Vector{Float64}
    weights::Vector{Int}
end

Bucket() = Bucket(Label[], Float64[], Int[])
Base.length(bucket::Bucket) = length(bucket.labels)
Base.isempty(bucket::Bucket) = isempty(bucket.labels)

"Adds `label` to `bucket` unless a label there dominates it; removes the labels it dominates"
function insert_label!(bucket::Bucket, label::Label, σ)
    cost, weight = label.cost, label.weight
    labels, costs, weights = bucket.labels, bucket.costs, bucket.weights
    @inbounds for t in eachindex(labels)
        weights[t] <= weight && costs[t] <= cost && dominates(labels[t], label, σ) && return false
    end
    kept = 0
    @inbounds for t in eachindex(labels)
        weight <= weights[t] && cost <= costs[t] && dominates(label, labels[t], σ) && continue
        kept += 1
        if kept != t
            labels[kept], costs[kept], weights[kept] = labels[t], costs[t], weights[t]
        end
    end
    resize!(labels, kept)
    resize!(costs, kept)
    resize!(weights, kept)
    push!(labels, label)
    push!(costs, cost)
    push!(weights, weight)
    return true
end

"Removes the label of largest cost from `bucket`"
function drop_costliest!(bucket::Bucket)
    t = argmax(bucket.costs)
    labels, costs, weights = bucket.labels, bucket.costs, bucket.weights
    labels[t], costs[t], weights[t] = labels[end], costs[end], weights[end]
    pop!(labels)
    pop!(costs)
    pop!(weights)
    return bucket
end

"""
    Completion(w, π)

Prefix sums of the weights and duals of the items, numbered by decreasing
π_i / w_i, for the completion bounds of the labels.
"""
struct Completion
    w::Vector{Int}
    π::Vector{Float64}
    w_sums::Vector{Int}      # w_sums[t + 1] = w_1 + ... + w_t
    π_sums::Vector{Float64}  # π_sums[t + 1] = π_1 + ... + π_t
end

Completion(w, π) = Completion(w, π, pushfirst!(cumsum(w), 0), pushfirst!(cumsum(π), 0.0))

"""
    completion_bound(c::Completion, t, r)

Value of the fractional knapsack over the items after `t` with capacity `r`.
No extension of a label that ends at `t` and has `r` free capacity lowers its
reduced cost by more: the items are in decreasing order of π_i / w_i, so the
greedy solution takes a prefix of them and a fraction of the next one, and the
cuts only raise the cost.
"""
@inline function completion_bound(c::Completion, t::Int, r::Int)
    r > 0 || return 0.0
    base = c.w_sums[t+1]
    s = searchsortedlast(c.w_sums, base + r) - 1 # the items t+1:s fit
    value = c.π_sums[s+1] - c.π_sums[t+1]
    s < length(c.w) && (value += (base + r - c.w_sums[s+1]) * c.π[s+1] / c.w[s+1])
    return value
end

"""
    conflict_bound(c::Completion, t, r, a, b)

Like [`completion_bound`](@ref), but over the items after `t` that are in
neither of the conflict sets `a` and `b` and that weigh at most `r`: the items
that can still join the bin. Tighter; it reads the conflict sets 64 items at a
time.
"""
function conflict_bound(c::Completion, t::Int, r::Int, a::BitVector, b::BitVector)
    m = length(c.w)
    t < m || return 0.0
    value = 0.0
    free = r
    ca, cb = a.chunks, b.chunks
    last_mask = m & 63 == 0 ? ~zero(UInt64) : (one(UInt64) << (m & 63)) - one(UInt64)
    first_word = (t >> 6) + 1 # the word of item t + 1
    @inbounds for word in first_word:length(ca)
        open = ~(ca[word] | cb[word]) # items in conflict with neither
        word == first_word && (open &= ~((one(UInt64) << (t & 63)) - one(UInt64))) # items after t
        word == length(ca) && (open &= last_mask)
        while open != 0
            s = 64 * (word - 1) + trailing_zeros(open) + 1
            open &= open - one(UInt64)
            w = c.w[s]
            w > r && continue
            w <= free || return value + free * c.π[s] / w
            free -= w
            value += c.π[s]
        end
    end
    return value
end

"""
The `k` smallest values offered, in a max-heap: [`threshold`](@ref) gives the
k-th smallest, which a column must beat to be among the `k` best.
"""
struct SmallestK
    k::Int
    heap::Vector{Float64}
end

SmallestK(k::Int) = SmallestK(k, Float64[])

"The k-th smallest value offered to `s`, or `default` if it is smaller or fewer than k were offered"
threshold(s::SmallestK, default) = length(s.heap) < s.k ? default : min(default, s.heap[1])

function offer!(s::SmallestK, x::Float64)
    heap = s.heap
    if length(heap) < s.k
        push!(heap, x)
        i = length(heap)
        while i > 1 && heap[i>>1] < heap[i]
            heap[i>>1], heap[i] = heap[i], heap[i>>1]
            i >>= 1
        end
    elseif x < heap[1]
        heap[1] = x
        i = 1
        while true
            largest = i
            for child in (2i, 2i + 1)
                child <= length(heap) && heap[child] > heap[largest] && (largest = child)
            end
            largest == i && break
            heap[i], heap[largest] = heap[largest], heap[i]
            i = largest
        end
    end
    return s
end

"A pricing problem on the items with a positive dual, renumbered by decreasing π_i / w_i"
struct SortedProblem
    items::Vector{Int}            # original number of each item
    w::Vector{Int}
    π::Vector{Float64}
    capacity::Int
    bits::Vector{BitVector}       # bits[t][s]: items t and s conflict
    cuts_of::Vector{Vector{Int}}  # the cuts on each item
    σ::Vector{Float64}
    completion::Completion
end

function SortedProblem(p::PricingProblem)
    items = sort!(findall(>(0), p.π); by=i -> (-p.π[i] / p.weights[i], i))
    position = zeros(Int, length(p.weights))
    position[items] = eachindex(items)
    cuts_of = [Int[] for _ in items]
    for (c, cut) in enumerate(p.cuts), i in cut
        position[i] > 0 && push!(cuts_of[position[i]], c)
    end
    w, π = p.weights[items], p.π[items]
    bits = [p.conflict_bits[i][items] for i in items]
    return SortedProblem(items, w, π, p.capacity, bits, cuts_of, p.σ, Completion(w, π))
end

"Labels whose completions cannot beat the threshold by this much are not extended"
const BOUND_TOLERANCE = 1e-9

"Label extensions between two checks of the time limit"
const CHECK_EVERY = 256

"""
Extends the labels of `source`, which end before item `k`, with `k` into
`bucket`, the labels ending at `k`, and appends the costs of the labels
inserted to `inserted`. A new label is kept only if one of its completions may
cost less than `θ`. With `max_labels > 0`, the bucket keeps only its
`max_labels` cheapest labels. Sets `stop` when the time limit is reached.
"""
function extend_into!(bucket, inserted, source, k, sp::SortedProblem, θ, max_labels, stop, opt)
    w_k, W = sp.w[k], sp.capacity
    limit = θ + BOUND_TOLERANCE
    for (t, label) in enumerate(source)
        if t % CHECK_EVERY == 0 && (stop[] || time_is_up(opt))
            stop[] = true
            return
        end
        (label.conflicts[k] || label.weight + w_k > W) && continue
        free = W - label.weight - w_k
        cost = label.cost - sp.π[k]
        for c in sp.cuts_of[k]
            label.parity[c] && (cost -= sp.σ[c]) # |C ∩ bin| becomes even: ⌊|C ∩ bin| / 2⌋ grows by one
        end
        cost - conflict_bound(sp.completion, k, free, label.conflicts, sp.bits[k]) < limit || continue
        parity = copy(label.parity)
        for c in sp.cuts_of[k]
            parity[c] = !parity[c]
        end
        conflicts = clear_through!(label.conflicts .| sp.bits[k], k)
        new = Label(cost, label.weight + w_k, k, label, conflicts, parity)
        if max_labels > 0 && length(bucket) >= max_labels
            cost < maximum(bucket.costs) || continue
            insert_label!(bucket, new, sp.σ) || continue
            while length(bucket) > max_labels
                drop_costliest!(bucket)
            end
        else
            insert_label!(bucket, new, sp.σ) || continue
        end
        push!(inserted, cost)
    end
end

"Label extensions of a bucket below which it is extended without threads"
const PARALLEL_WORK = 2_000

"""
    price_labeling(p::PricingProblem, opt; max_labels=0) -> (min_cost, columns, complete)

Labelling algorithm for the pricing problem. The items with a positive dual
are taken by decreasing π_i / w_i, and there is one bucket of labels per last
item. The buckets are extended in this order: when bucket `i` is extended,
every label ending at `i` is known and the dominated ones are gone.

At most K columns are returned, those of smallest reduced cost, where K is
`opt.max_columns`, or the number of items if it is 0. So a label is extended
only if a completion may cost less than θ, the K-th smallest cost found so far
(or -ε if it is larger): the completion bound is a fractional knapsack over the
items that can still join the bin.

With `max_labels > 0`, each bucket keeps only its `max_labels` cheapest labels.
This is a heuristic: it returns columns of negative reduced cost, if it finds
some, but its `min_cost` is not a bound.

The extensions of a bucket into the buckets of different items run in parallel
threads. Each bucket is filled by one task, in a fixed order, and θ changes
only between buckets, so the result does not depend on the number of threads.

Returns a lower bound on the minimum reduced cost of the feasible bins: the
minimum itself if it is below -ε, otherwise -ε (`Inf` if no item has a
positive dual); the bins of negative reduced cost to add to the master, by
increasing cost; and `complete = false` if the time limit stopped the search.
"""
function price_labeling(p::PricingProblem, opt::Options; max_labels::Int=0)
    sp = SortedProblem(p)
    m = length(sp.items)
    m == 0 && return Inf, Vector{Int}[], true
    epsilon, W = opt.epsilon, sp.capacity
    best = SmallestK(opt.max_columns > 0 ? opt.max_columns : length(p.weights))

    buckets = [Bucket() for _ in 1:m]
    for i in 1:m
        cost = 1.0 - sp.π[i]
        cost - completion_bound(sp.completion, i, W - sp.w[i]) < -epsilon + BOUND_TOLERANCE || continue
        parity = falses(length(sp.σ))
        parity[sp.cuts_of[i]] .= true
        insert_label!(buckets[i], Label(cost, sp.w[i], i, nothing, clear_through!(copy(sp.bits[i]), i), parity), sp.σ)
        cost < -epsilon && offer!(best, cost)
    end

    stop = Threads.Atomic{Bool}(false)
    inserted = [Float64[] for _ in 1:m] # costs of the labels inserted into each bucket
    for i in 1:m
        source = buckets[i]
        isempty(source) && continue
        if time_is_up(opt)
            stop[] = true
            break
        end
        θ = threshold(best, -epsilon)
        live = [label for label in source.labels
                if label.cost - completion_bound(sp.completion, i, W - label.weight) < θ + BOUND_TOLERANCE]
        isempty(live) && continue
        if Threads.nthreads() > 1 && length(live) * (m - i) >= PARALLEL_WORK
            Threads.@threads for k in i+1:m
                extend_into!(buckets[k], inserted[k], live, k, sp, θ, max_labels, stop, opt)
            end
        else
            for k in i+1:m
                extend_into!(buckets[k], inserted[k], live, k, sp, θ, max_labels, stop, opt)
            end
        end
        stop[] && break
        for k in i+1:m
            for cost in inserted[k]
                cost < -epsilon && offer!(best, cost)
            end
            empty!(inserted[k])
        end
    end

    min_cost = threshold(best, -epsilon) # the labels not extended cost at least this much
    negative = Label[]
    for bucket in buckets, label in bucket.labels
        min_cost = min(min_cost, label.cost)
        label.cost < -epsilon && push!(negative, label)
    end
    if length(negative) > best.k
        partialsort!(negative, 1:best.k; by=label -> label.cost)
        resize!(negative, best.k)
    end
    sort!(negative; by=label -> label.cost, alg=MergeSort)
    return min_cost, [sort!(sp.items[label_items(label)]) for label in negative], !stop[]
end

# ---------------------------------------------------------------------------
# MIP pricing
# ---------------------------------------------------------------------------

"""
    price_mip(p::PricingProblem, opt) -> (min_cost, columns, complete)

Solves the pricing problem as a MIP with `opt.optimizer`, as a check of the
labelling algorithm. `min_cost` is the bound of the MIP solver; at most one
bin is returned.
"""
function price_mip(p::PricingProblem, opt::Options)
    items = findall(>(0), p.π)
    isempty(items) && return Inf, Vector{Int}[], true
    remaining = opt.deadline - time()
    remaining > 0 || return Inf, Vector{Int}[], false
    index = zeros(Int, length(p.weights))
    index[items] = eachindex(items)

    model = Model(opt.optimizer)
    set_silent(model)
    isfinite(remaining) && set_time_limit_sec(model, remaining)
    @variable(model, x[eachindex(items)], Bin)
    @constraint(model, sum(p.weights[items[k]] * x[k] for k in eachindex(items)) <= p.capacity)
    for (i, j) in p.conflict_pairs
        index[i] > 0 && index[j] > 0 && @constraint(model, x[index[i]] + x[index[j]] <= 1)
    end
    # y[c] = 1 if the bin holds two items of cut c: ⌊|C ∩ q| / 2⌋ = y[c] for cuts of up to 3 items
    @variable(model, y[eachindex(p.cuts)], Bin)
    for (c, cut) in enumerate(p.cuts), a in eachindex(cut), b in a+1:lastindex(cut)
        i, j = index[cut[a]], index[cut[b]]
        i > 0 && j > 0 && @constraint(model, y[c] >= x[i] + x[j] - 1)
    end
    objective = AffExpr(1.0)
    for (k, i) in enumerate(items)
        add_to_expression!(objective, -p.π[i], x[k])
    end
    for c in eachindex(p.cuts)
        add_to_expression!(objective, -p.σ[c], y[c])
    end
    @objective(model, Min, objective)
    optimize!(model)
    termination_status(model) == OPTIMAL || return Inf, Vector{Int}[], false

    column = [i for (k, i) in enumerate(items) if value(x[k]) > 0.5]
    cost = reduced_cost(p, column)
    columns = cost < -opt.epsilon ? [column] : Vector{Int}[]
    return min(cost, objective_bound(model)), columns, true
end
