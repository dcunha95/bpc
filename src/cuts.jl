# Subset-row cuts (Jepsen et al., 2008) on triplets of items C:
#
#     Σ_q ⌊|C ∩ q| / 2⌋ λ_q ≤ 1,
#
# so a bin holding two or three items of C has coefficient 1.

"Coefficient ⌊|C ∩ q| / 2⌋ of the column `column` (sorted items) in the cut on `cut`"
cut_coefficient(cut, column) = count(i -> insorted(i, column), cut) ÷ 2

"""
    separate_cuts(columns, λ, n, existing, max_cuts, epsilon) -> cuts

Subset-row cuts on triplets of the `n` items violated by the LP solution `λ`
over `columns`: at most `max_cuts`, by decreasing violation, skipping those in
`existing`. Cuts are sorted triplets.

The left-hand side of the cut on C = {i, j, k} is x_ij + x_ik + x_jk - 2 x_ijk,
where x_S is the sum of λ_q over the columns q that hold S. Unless a pair is
over-covered (x_ij > 1, then every triplet with this pair is violated; these
cuts are skipped), it can exceed 1 only if two pairs of C are held by columns
with λ_q > 0. So the candidates are the paths of two edges in the graph of
these pairs, and no other violated cut is missed.
"""
function separate_cuts(columns, λ, n, existing, max_cuts, epsilon)
    max_cuts > 0 || return Vector{Int}[]
    together = Dict{Tuple{Int,Int},Float64}() # x_ij for the pairs held by some column
    columns_of = [Int[] for _ in 1:n]
    for q in eachindex(columns)
        λ[q] > epsilon || continue
        column = columns[q]
        for a in eachindex(column)
            push!(columns_of[column[a]], q)
            for b in a+1:lastindex(column)
                key = (column[a], column[b])
                together[key] = get(together, key, 0.0) + λ[q]
            end
        end
    end
    neighbors = [Int[] for _ in 1:n]
    for ((i, j), x) in together
        if x > epsilon
            push!(neighbors[i], j)
            push!(neighbors[j], i)
        end
    end
    foreach(sort!, neighbors)

    violated = Tuple{Float64,Vector{Int}}[]
    seen = Set{Vector{Int}}()
    for middle in 1:n, (u, a) in enumerate(neighbors[middle]), b in @view neighbors[middle][u+1:end]
        cut = sort!([a, middle, b])
        (cut in seen || cut in existing) && continue
        push!(seen, cut)
        i, j, k = cut
        all_three = 0.0
        for q in columns_of[i]
            if insorted(j, columns[q]) && insorted(k, columns[q])
                all_three += λ[q]
            end
        end
        lhs = get(together, (i, j), 0.0) + get(together, (i, k), 0.0) + get(together, (j, k), 0.0) - 2 * all_three
        lhs > 1 + epsilon && push!(violated, (lhs - 1, cut))
    end
    sort!(violated; by=v -> (-v[1], v[2]))
    return [cut for (_, cut) in first(violated, max_cuts)]
end
