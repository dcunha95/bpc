# Combinatorial lower bounds. They ignore the conflicts, so they are valid for
# the bin packing problem with conflicts.

"Lower bound ⌈Σ w / W⌉"
simple_lower_bound(w, W) = cld(sum(w; init=0), W)

"""
    l2_lower_bound(w, W)

Lower bound L2 of Martello and Toth (1990): the maximum over α ∈ [0, W/2] of

    |N1| + |N2| + max(0, ⌈(Σ_{N3} w - (|N2| W - Σ_{N2} w)) / W⌉),

with N1 = {j : w_j > W - α}, N2 = {j : W - α ≥ w_j > W/2} and
N3 = {j : W/2 ≥ w_j ≥ α}. It suffices to try α = 0 and the weights up to W/2.
"""
function l2_lower_bound(w, W)
    best = 0
    for α in unique!(push!([x for x in w if 2x <= W], 0))
        n1 = n2 = s2 = s3 = 0
        for x in w
            if x > W - α
                n1 += 1
            elseif 2x > W
                n2 += 1
                s2 += x
            elseif x >= α
                s3 += x
            end
        end
        best = max(best, n1 + n2 + max(0, cld(s3 - (n2 * W - s2), W)))
    end
    return best
end
