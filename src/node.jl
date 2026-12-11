# Nodes of the branch-and-price tree.
#
# A Ryan-Foster "same bin" branch merges two items into one, so each node has
# its own items: `address[j]` is the node item that holds original item `j`.
# The conflicts of a node are kept in terms of original items: the conflicts of
# the instance plus those added by "different bins" branches.

mutable struct Node
    id::Int
    depth::Int
    priority::Int                      # nodes of smaller priority are processed first
    address::Vector{Int}               # node item of each original item
    weights::Vector{Int}               # weight of each node item
    conflicts::Vector{Tuple{Int,Int}}  # conflicting original items
    columns::Vector{Vector{Int}}       # columns from the parent, as sorted node items
    cuts::Vector{Vector{Int}}          # subset-row cuts from the parent
    lower_bound::Int
    branch::String                     # the branch that created the node
end

num_items(node::Node) = length(node.weights)

"Original items held by each item of `node`"
function members(node::Node)
    held = [Int[] for _ in 1:num_items(node)]
    for (j, a) in enumerate(node.address)
        push!(held[a], j)
    end
    return held
end

"Conflicting pairs of items of `node`, as sorted pairs (i, j) with i < j"
function node_conflicts(node::Node)
    pairs = Set{Tuple{Int,Int}}()
    for (a, b) in node.conflicts
        i, j = node.address[a], node.address[b]
        i == j || push!(pairs, minmax(i, j))
    end
    return sort!(collect(pairs))
end

"Conflicts of `n` items as bit vectors: `bits[i][j]` is true when i and j conflict"
function conflict_bits(n, pairs)
    bits = [falses(n) for _ in 1:n]
    for (i, j) in pairs
        bits[i][j] = true
        bits[j][i] = true
    end
    return bits
end

"Items in conflict with each of `n` items"
function conflict_lists(n, pairs)
    lists = [Int[] for _ in 1:n]
    for (i, j) in pairs
        push!(lists[i], j)
        push!(lists[j], i)
    end
    return lists
end

"Items, capacity and conflicts of a node, as used by the pricing"
struct NodeGraph
    weights::Vector{Int}
    capacity::Int
    bits::Vector{BitVector}         # bits[i][j]: items i and j conflict
    pairs::Vector{Tuple{Int,Int}}   # conflicting pairs (i, j), i < j
end

function NodeGraph(node::Node, capacity::Int)
    pairs = node_conflicts(node)
    return NodeGraph(node.weights, capacity, conflict_bits(num_items(node), pairs), pairs)
end

"Whether a column (sorted items) fits in a bin and holds no conflicting items"
function feasible_column(column, weights, capacity, bits)
    sum(weights[i] for i in column; init=0) <= capacity || return false
    for a in eachindex(column), b in a+1:lastindex(column)
        bits[column[a]][column[b]] && return false
    end
    return true
end
