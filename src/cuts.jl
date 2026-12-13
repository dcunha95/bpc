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
`existing` (sorted triplets). Cuts are sorted triplets.

The left-hand side of the cut on C = {i, j, k} is x_ij + x_ik + x_jk - 2 x_ijk,
where x_S is the sum of λ_q over the columns q that hold S. Unless a pair is
over-covered (x_ij > 1, then every triplet with this pair is violated; these
cuts are skipped), it can exceed 1 only if two pairs of C are held by columns
with λ_q > 0. So the candidates are the paths of two edges in the graph of
these pairs, and no other violated cut is missed. Each candidate is taken once:
from its middle item if one of its pairs is not in the graph, and otherwise
from its smallest item. The term x_ijk is computed only when the pairs alone
exceed 1.
"""
function separate_cuts(columns, λ, n, existing, max_cuts, epsilon)
    max_cuts > 0 || return Vector{Int}[]
    together = Dict{Tuple{Int,Int},Float64}() # x_ij for the pairs held by some column, i < j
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
    neighbors = [Tuple{Int,Float64}[] for _ in 1:n] # (j, x_ij) for the pairs of the graph, by increasing j
    for ((i, j), x) in together
        if x > epsilon
            push!(neighbors[i], (j, x))
            push!(neighbors[j], (i, x))
        end
    end
    foreach(list -> sort!(list; by=first), neighbors)
    known = Set{NTuple{3,Int}}((cut[1], cut[2], cut[3]) for cut in existing)

    violated = Tuple{Float64,NTuple{3,Int}}[]
    for middle in 1:n
        list = neighbors[middle]
        for u in eachindex(list), v in u+1:lastindex(list)
            (a, x_a), (b, x_b) = list[u], list[v] # a < b
            x_ab = get(together, (a, b), 0.0)
            x_ab > epsilon && middle > a && continue # three pairs in the graph: taken from the smallest item
            x_a + x_b + x_ab > 1 + epsilon - 1e-9 || continue # x_ijk ≥ 0 only lowers the left-hand side
            i, j, k = middle < a ? (middle, a, b) : middle < b ? (a, middle, b) : (a, b, middle)
            (i, j, k) in known && continue
            all_three = 0.0
            for q in columns_of[i]
                if insorted(j, columns[q]) && insorted(k, columns[q])
                    all_three += λ[q]
                end
            end
            lhs = get(together, (i, j), 0.0) + get(together, (i, k), 0.0) + get(together, (j, k), 0.0) - 2 * all_three
            lhs > 1 + epsilon && push!(violated, (lhs - 1, (i, j, k)))
        end
    end
    sort!(violated; by=v -> (-v[1], v[2]))
    return [collect(cut) for (_, cut) in first(violated, max_cuts)]
end
