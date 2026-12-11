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

# A label is a partial bin whose last item is `last`. Labels are only extended
# with items after `last`, so each bin is built once, in increasing item order.
struct Label
    cost::Float64                 # reduced cost, with the penalties of the cuts
    weight::Int
    last::Int
    parent::Union{Label,Nothing}  # the label extended by `last`
    conflicts::BitVector          # items after `last`, with π > 0, in conflict with the bin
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

"Adds `label` to `bucket` unless a label there dominates it; removes the labels it dominates"
function insert_label!(bucket::Vector{Label}, label::Label, σ)
    for other in bucket
        dominates(other, label, σ) && return false
    end
    filter!(other -> !dominates(label, other, σ), bucket)
    push!(bucket, label)
    return true
end

"Extends `label` with item `k`"
function extend(label::Label, k::Int, p::PricingProblem, masked_bits, cuts_of)
    conflicts = clear_through!(label.conflicts .| masked_bits[k], k)
    parity = copy(label.parity)
    cost = label.cost - p.π[k]
    for c in cuts_of[k]
        parity[c] && (cost -= p.σ[c]) # |C ∩ bin| becomes even: ⌊|C ∩ bin| / 2⌋ grows by one
        parity[c] = !parity[c]
    end
    return Label(cost, label.weight + p.weights[k], k, label, conflicts, parity)
end

"Extends the labels of `source` with item `k` into `bucket`, the labels ending at `k`"
function extend_into!(bucket, source, k, p, masked_bits, cuts_of)
    weight = p.weights[k]
    for label in source
        (label.conflicts[k] || label.weight + weight > p.capacity) && continue
        insert_label!(bucket, extend(label, k, p, masked_bits, cuts_of), p.σ)
    end
end

"Label extensions of a bucket below which it is extended without threads"
const PARALLEL_WORK = 2_000

"""
    price_labeling(p::PricingProblem, opt) -> (min_cost, columns, complete)

Labelling algorithm for the pricing problem. There is one bucket of labels per
last item, and the buckets are extended in item order: when bucket `i` is
extended, every label ending at `i` is known and the dominated ones are gone.
The extensions of a bucket into the buckets of different items run in parallel
threads. Each bucket is filled by one task, in a fixed order, so the result
does not depend on the number of threads.

Returns the minimum reduced cost over all feasible bins (`Inf` if no item has
a positive dual), the bins with negative reduced cost to add to the master (if
there are more than n/3 of them, those not above their average), and
`complete = false` if the time limit stopped the search.
"""
function price_labeling(p::PricingProblem, opt::Options)
    n = length(p.weights)
    positive = BitVector(x > 0 for x in p.π)
    masked_bits = [bits .& positive for bits in p.conflict_bits]
    cuts_of = [Int[] for _ in 1:n]
    for (c, cut) in enumerate(p.cuts), i in cut
        push!(cuts_of[i], c)
    end

    buckets = [Label[] for _ in 1:n]
    for i in 1:n
        positive[i] || continue
        parity = falses(length(p.cuts))
        parity[cuts_of[i]] .= true
        conflicts = clear_through!(copy(masked_bits[i]), i)
        push!(buckets[i], Label(1.0 - p.π[i], p.weights[i], i, nothing, conflicts, parity))
    end

    complete = true
    for i in 1:n
        source = buckets[i]
        isempty(source) && continue
        if time_is_up(opt)
            complete = false
            break
        end
        targets = [k for k in i+1:n if positive[k]]
        if Threads.nthreads() > 1 && length(source) * length(targets) >= PARALLEL_WORK
            Threads.@threads for k in targets
                extend_into!(buckets[k], source, k, p, masked_bits, cuts_of)
            end
        else
            for k in targets
                extend_into!(buckets[k], source, k, p, masked_bits, cuts_of)
            end
        end
    end

    min_cost = Inf
    negative = Label[]
    for bucket in buckets, label in bucket
        min_cost = min(min_cost, label.cost)
        label.cost < -opt.epsilon && push!(negative, label)
    end
    if length(negative) > n / 3
        average = sum(label.cost for label in negative) / length(negative)
        filter!(label -> label.cost <= average, negative)
    end
    sort!(negative; by=label -> label.cost, alg=MergeSort)
    return min_cost, [label_items(label) for label in negative], complete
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
