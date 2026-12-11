# The branch-cut-and-price search.

"""
    solve_bpc(instance::Instance; optimizer, kwargs...) -> BPCResult

Solve a bin packing problem with conflicts by branch-cut-and-price; see
[`BPCResult`](@ref) for the result.

# Keyword arguments
- `optimizer`: JuMP optimizer for the LP master problems (and for the pricing
  MIPs with `pricing = :mip`), such as `CPLEX.Optimizer`, `Gurobi.Optimizer`,
  `HiGHS.Optimizer`, a closure such as `() -> CPLEX.Optimizer(env)` that shares
  one solver environment, or an `optimizer_with_attributes(...)`.
- `log_io::IO = stdout`: where the log is written.
- `verbose::Integer = 1`: log level. 0 writes nothing; 1 a line per node and a
  summary; 2 adds the bounds, column generation rounds and cuts of each node;
  3 adds every column generation iteration.
- `time_limit::Real = Inf`: time limit in seconds.
- `epsilon::Real = 1e-4`: tolerance for reduced costs, fractional values, cut
  violations and the rounding of bounds.
- `max_iter::Integer = 10_000`: column generation iterations after which a
  node is branched on with its current LP solution and Farley's bound.
- `run_ffd::Bool = true`: start each node from the first-fit-decreasing
  heuristic, rather than from one bin per item.
- `pricing::Symbol = :labeling`: pricing algorithm, `:labeling` or `:mip`
  (a MIP solved by `optimizer`, to check the labelling).
- `cut_rounds::Integer = 10`, `cuts_per_round::Integer = 10`: rounds of
  subset-row cuts per node and cuts per round; 0 disables the cuts.
"""
function solve_bpc(instance::Instance; optimizer, log_io::IO=stdout, verbose::Integer=1,
                   time_limit::Real=Inf, epsilon::Real=1e-4, max_iter::Integer=10_000,
                   run_ffd::Bool=true, pricing::Symbol=:labeling, cut_rounds::Integer=10,
                   cuts_per_round::Integer=10)
    check_instance(instance)
    pricing in (:labeling, :mip) || throw(ArgumentError("pricing must be :labeling or :mip, not :$(pricing)"))
    time_limit >= 0 || throw(ArgumentError("time_limit must be nonnegative"))
    max_iter >= 1 || throw(ArgumentError("max_iter must be positive"))
    cut_rounds >= 0 && cuts_per_round >= 0 || throw(ArgumentError("cut_rounds and cuts_per_round must be nonnegative"))
    start = time()
    opt = Options(optimizer, log_io, verbose, epsilon, max_iter, run_ffd, pricing, cut_rounds, cuts_per_round,
        start, start + time_limit)
    return search(instance, opt)
end

function check_instance(inst::Instance)
    n = length(inst.weights)
    inst.capacity > 0 || throw(ArgumentError("the capacity must be positive"))
    for (j, w) in enumerate(inst.weights)
        0 < w <= inst.capacity || throw(ArgumentError("item $(j) has weight $(w), not in 1:$(inst.capacity)"))
    end
    for pair in inst.conflicts
        length(pair) == 2 && 1 <= pair[1] <= n && 1 <= pair[2] <= n && pair[1] != pair[2] ||
            throw(ArgumentError("invalid conflict $(pair)"))
    end
end

mutable struct Tree
    instance::Instance
    opt::Options
    stats::Statistics
    open::Vector{Node}
    incumbent::Vector{Vector{Int}}  # best solution, as bins of original items
    upper_bound::Int
    unresolved::Int                 # smallest lower bound of the nodes that could not be branched on
    next_id::Int
end

"Global lower bound: the smallest lower bound of the open nodes and `current`, at most the upper bound"
function global_lower_bound(tree::Tree, current=nothing)
    bound = min(tree.upper_bound, tree.unresolved)
    for node in tree.open
        bound = min(bound, node.lower_bound)
    end
    current === nothing || (bound = min(bound, current.lower_bound))
    return bound
end

function search(inst::Instance, opt::Options)
    n = length(inst.weights)
    stats = Statistics()
    conflicts = sort!(unique!([minmax(pair[1], pair[2]) for pair in inst.conflicts]))
    root = Node(1, 0, 0, collect(1:n), copy(inst.weights), conflicts, Vector{Int}[], Vector{Int}[], 0, "root")
    tree = Tree(inst, opt, stats, n == 0 ? Node[] : [root], [[j] for j in 1:n], n, typemax(Int), 1)
    log_line(opt, 1, "Branch-cut-and-price for $(inst), $(opt.pricing) pricing, $(Threads.nthreads()) thread(s)")
    log_line(opt, 1, "   node  depth  items  node LB | global LB     UB |  columns   cuts      time  result")

    status = :optimal
    while !isempty(tree.open)
        if time_is_up(opt)
            status = :time_limit
            break
        end
        _, position = findmin(node -> node.priority, tree.open)
        node = popat!(tree.open, position)
        node.lower_bound >= tree.upper_bound && continue
        stats.nodes += 1
        if process_node!(tree, node) == :time_limit
            push!(tree.open, node) # its bound still counts
            status = :time_limit
            break
        end
    end
    status == :optimal && tree.unresolved < tree.upper_bound && (status = :incomplete)

    lower_bound = status == :optimal ? tree.upper_bound : global_lower_bound(tree)
    bins = sort!([sort(bin) for bin in tree.incumbent]; by=first)
    result = BPCResult(bins, tree.upper_bound, lower_bound, status, elapsed(opt), stats.nodes,
        stats.columns, stats.cuts, stats.iterations, stats.root)
    summary = status == :optimal ? "optimal" : status == :time_limit ? "time limit reached" : "search incomplete"
    log_line(opt, 1, @sprintf("%s: %d bins, lower bound %d, %d nodes, %.2f s", summary,
        result.number_of_bins, result.lower_bound, result.nodes, result.time))
    return result
end

"""
Processes a node: combinatorial bounds and heuristic, then column generation
with rounds of cuts, after which the node is closed or branched on. Returns
`:closed`, `:pruned`, `:integer`, `:branched`, `:unresolved` or `:time_limit`.
"""
function process_node!(tree::Tree, node::Node)
    opt, stats = tree.opt, tree.stats
    n = num_items(node)
    graph = NodeGraph(node, tree.instance.capacity)
    W = graph.capacity

    l1, l2 = simple_lower_bound(node.weights, W), l2_lower_bound(node.weights, W)
    node.lower_bound = max(node.lower_bound, l1, l2)
    start = opt.run_ffd ? first_fit_decreasing(node.weights, W, conflict_lists(n, graph.pairs)) : [[i] for i in 1:n]
    log_line(opt, 2, "node $(node.id), $(node.branch): $(n) items, L1 $(l1), L2 $(l2), " *
        "$(opt.run_ffd ? "first fit decreasing" : "one item per bin"): $(length(start)) bins")
    improve!(tree, node, start)
    if node.lower_bound >= tree.upper_bound
        finish_node!(tree, node, nothing, NaN, "closed by bounds")
        return :closed
    end

    master = Master(n, vcat(node.columns, start), node.cuts, opt)
    max_iter = opt.max_iter
    rounds = 0
    while true
        # column generation, then rounds of cuts while they are violated
        local cg
        while true
            cg = column_generation!(master, graph, tree; max_iter=max_iter)
            if cg.status == :time_limit
                finish_node!(tree, node, master, NaN, "time limit")
                return :time_limit
            end
            node.lower_bound = max(node.lower_bound, node_bound(cg, opt))
            log_line(opt, 2, @sprintf("  column generation: %d iterations, %s, LP %.4f, lower bound %d",
                cg.iterations, cg.status, cg.z, node.lower_bound))
            if node.id == 1 && rounds == 0 && cg.status == :converged && isnan(stats.root.lp_bound_no_cuts)
                stats.root.lp_bound_no_cuts = cg.z
                stats.root.time_no_cuts = elapsed(opt)
                stats.root.columns_no_cuts = stats.columns
                stats.root.iterations_no_cuts = stats.iterations
            end
            if cg.status == :pruned || node.lower_bound >= tree.upper_bound
                finish_node!(tree, node, master, cg.z, "pruned by bound")
                return :pruned
            end
            (cg.status == :converged && rounds < opt.cut_rounds && length(master.cuts) < 10n) || break
            cuts = separate_cuts(master.columns, value.(master.λ), n, Set(master.cuts), opt.cuts_per_round, opt.epsilon)
            isempty(cuts) && break
            foreach(cut -> add_cut!(master, cut), cuts)
            rounds += 1
            stats.cuts += length(cuts)
            if node.id == 1
                stats.root.cuts += length(cuts)
                stats.root.cut_rounds = rounds
            end
            log_line(opt, 2, "  round $(rounds) of cuts: $(length(cuts)) subset-row cuts")
        end

        λ = value.(master.λ)
        if all(x -> x < opt.epsilon || x > 1 - opt.epsilon, λ)
            improve!(tree, node, integer_solution(master.columns, λ, node.weights, 0.5))
            if cg.status == :converged # the LP bound equals the value of this solution
                finish_node!(tree, node, master, cg.z, "integer")
                return :integer
            end
        else
            pair = branching_pair(master.columns, λ, node.weights, opt.epsilon)
            if pair !== nothing
                branch!(tree, node, master, λ, pair, cg.z)
                return :branched
            end
        end
        if cg.status == :iteration_limit # the LP is not optimal yet: finish the column generation
            max_iter = typemax(Int)
            continue
        end
        # no fractional pair to branch on: keep a rounded solution, and report the gap
        improve!(tree, node, integer_solution(master.columns, λ, node.weights, opt.epsilon))
        tree.unresolved = min(tree.unresolved, node.lower_bound)
        finish_node!(tree, node, master, cg.z, "no fractional pair to branch on")
        return :unresolved
    end
end

"""
Bins of the columns with λ_q > `threshold` (an integral LP solution, or a
rounding). An item held by several of them stays in the lightest one only.
"""
function integer_solution(columns, λ, weights, threshold)
    bins = [copy(columns[q]) for q in eachindex(columns) if λ[q] > threshold]
    loads = [sum(weights[bin]) for bin in bins]
    keeper = zeros(Int, length(weights))
    for (b, bin) in enumerate(bins), i in bin
        if keeper[i] == 0 || loads[b] < loads[keeper[i]]
            keeper[i] = b
        end
    end
    return filter!(!isempty, [[i for i in bin if keeper[i] == b] for (b, bin) in enumerate(bins)])
end

"Makes `bins`, a solution of `node`, the incumbent if it has fewer bins"
function improve!(tree::Tree, node::Node, bins)
    length(bins) < tree.upper_bound || return false
    held = members(node)
    solution = [sort!(reduce(vcat, (held[a] for a in bin); init=Int[])) for bin in bins]
    problems = verify_solution(tree.instance, solution)
    isempty(problems) || error("infeasible solution at node $(node.id): $(join(problems, "; "))")
    tree.incumbent = solution
    tree.upper_bound = length(bins)
    log_line(tree.opt, 2, "  solution with $(length(bins)) bins")
    return true
end

"Creates the two children of `node` for the branching pair"
function branch!(tree::Tree, node::Node, master::Master, λ, pair, z)
    i, j = pair
    epsilon = tree.opt.epsilon
    in_use = [master.columns[q] for q in eachindex(λ) if λ[q] > epsilon]
    σ = duals(master.cut_refs)
    cuts_in_use = [master.cuts[c] for c in eachindex(σ) if σ[c] < -epsilon]
    same = same_bin_child(node, i, j, in_use, cuts_in_use, tree.next_id + 1, tree.instance.capacity)
    different = different_bins_child(node, i, j, in_use, cuts_in_use, tree.next_id + 2)
    tree.next_id += 2
    push!(tree.open, same, different)
    a, b = findfirst(==(i), node.address), findfirst(==(j), node.address)
    finish_node!(tree, node, master, z, "branch on items $(a) and $(b)")
end

"Writes the line of a finished node and records the statistics of the root"
function finish_node!(tree::Tree, node::Node, master, z, result)
    opt = tree.opt
    if node.id == 1
        root = tree.stats.root
        root.lp_bound = z
        root.lower_bound = node.lower_bound
        root.time = elapsed(opt)
    end
    if opt.verbose >= 1
        columns, cuts = master === nothing ? (0, 0) : (length(master.columns), length(master.cuts))
        @printf(opt.io, "%7d %6d %6d %8d | %9d %6d | %8d %6d %9.2f  %s\n", node.id, node.depth, num_items(node),
            node.lower_bound, global_lower_bound(tree, node), tree.upper_bound, columns, cuts, elapsed(opt), result)
    end
end
