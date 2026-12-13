# The branch-cut-and-price search.

"""
    solve_bpc(instance::Instance; optimizer, kwargs...) -> BPCResult

Solve a bin packing problem with conflicts by branch-cut-and-price; see
[`BPCResult`](@ref) for the result.

# Keyword arguments
- `optimizer`: JuMP optimizer for the LP master problems (and for the MIPs of
  the restricted master heuristic and of `pricing = :mip`), such as
  `CPLEX.Optimizer`, `Gurobi.Optimizer`, `HiGHS.Optimizer`, a closure such as
  `() -> CPLEX.Optimizer(env)` that shares one solver environment, or an
  `optimizer_with_attributes(...)`.
- `log_io::IO = stdout`: where the log is written.
- `verbose::Integer = 1`: log level. 0 writes nothing; 1 a line per node and a
  summary; 2 adds the bounds, column generation rounds, cuts and solutions of
  each node; 3 adds every column generation iteration.
- `time_limit::Real = Inf`: time limit in seconds.
- `node_limit::Real = Inf`: nodes processed after which the search stops; with
  `node_limit = 1`, the result is the solution and lower bound of the root.
- `epsilon::Real = 1e-4`: tolerance for reduced costs, fractional values, cut
  violations and the rounding of bounds.
- `max_iter::Integer = 10_000`: column generation iterations after which a
  node is branched on with its current LP solution and Farley's bound.
- `max_columns::Integer = 0`: columns added to the master per pricing, the
  cheapest; 0 means the number of items of the node.
- `heuristic_pricing::Integer = 30`: labels kept per bucket by the heuristic
  pricing, which runs before the exact pricing; 0 turns it off.
- `pricing::Symbol = :labeling`: exact pricing algorithm, `:labeling` or `:mip`
  (a MIP solved by `optimizer`, to check the labelling).
- `cuts::Symbol = :adaptive`: subset-row cuts. `:on` separates up to
  `cut_rounds` rounds of up to `cuts_per_round` cuts at every node, and the
  children inherit the cuts in use; `:off` separates none. `:adaptive` stops
  the rounds of a node when, at the gain of the last round, the rounds left
  could not take the LP value past the next integer, and separates in the rest
  of the tree only if the cuts raised the lower bound of the root: they rarely
  do when bins hold many items, and then they slow the pricing down.
- `cut_rounds::Integer = 10`, `cuts_per_round::Integer = 10`: the most rounds
  of subset-row cuts per node and cuts per round; 0 disables the cuts.
- `run_ffd::Bool = true`: start each node from the first-fit-decreasing
  heuristic, rather than from one bin per item.
- `root_heuristic::Bool = true`: run [`heuristic_solution`](@ref) at the root,
  with `heuristic_restarts::Integer = 200` random restarts.
- `inherited_reduced_cost::Real = 0.05`: the children of a node inherit its
  columns of positive value and those of reduced cost at most this value (a
  negative value keeps only the former).
- `rounding::Bool = true`: round the LP solution of each node into a solution.
- `diving::Bool = true`: run the diving heuristic after the LP of the root:
  fix the column of largest value, solve the LP of the items left by column
  generation, and repeat until every item is packed.
- `dive_discrepancies::Integer = 0`, `dive_depth::Integer = 0`: with
  `dive_discrepancies = d > 0`, the diving is a limited discrepancy search,
  which also fixes the columns of the 2nd to (d + 1)-th largest value in the
  first `dive_depth` steps, in up to d steps of each dive.
- `root_mip_time::Real = 0`: time limit in seconds of the restricted master
  heuristic at the root: the master over its columns, solved as a MIP by
  `optimizer` for a solution better than the best known; 0 turns it off. It
  improves the solution of a root-only solve (`node_limit = 1`), but rarely
  pays when the search goes on, since the rounding at each node finds good
  solutions too.
"""
function solve_bpc(instance::Instance; optimizer, log_io::IO=stdout, time_limit::Real=Inf, kwargs...)
    check_instance(instance)
    time_limit >= 0 || throw(ArgumentError("time_limit must be nonnegative"))
    for name in keys(kwargs)
        name in SOLVE_KEYWORDS || throw(ArgumentError("unknown keyword argument $(name)"))
    end
    start = time()
    opt = Options(; optimizer=optimizer, io=log_io, start=start, deadline=start + time_limit, kwargs...)
    return search(instance, check_options(opt))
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
    separating::Bool                # whether the nodes separate subset-row cuts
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
    separating = opt.cuts != :off && opt.cut_rounds > 0 && opt.cuts_per_round > 0
    tree = Tree(inst, opt, stats, n == 0 ? Node[] : [root], [[j] for j in 1:n], n, typemax(Int), 1, separating)
    log_line(opt, 1, "Branch-cut-and-price for $(inst), $(opt.pricing) pricing, $(Threads.nthreads()) thread(s)")
    log_line(opt, 1, "   node  depth  items  node LB | global LB     UB |  columns   cuts      time  result")

    status = :optimal
    while !isempty(tree.open)
        if time_is_up(opt)
            status = :time_limit
            break
        end
        if stats.nodes >= opt.node_limit
            status = :node_limit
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
    summary = Dict(:optimal => "optimal", :time_limit => "time limit reached", :node_limit => "node limit reached",
        :incomplete => "search incomplete")[status]
    log_line(opt, 1, @sprintf("%s: %d bins, lower bound %d, %d nodes, %.2f s", summary,
        result.number_of_bins, result.lower_bound, result.nodes, result.time))
    return result
end

"""
Processes a node: combinatorial bounds and heuristics, then column generation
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
    improve!(tree, node, start, opt.run_ffd ? "first fit decreasing" : "one item per bin")
    if node.id == 1
        if opt.root_heuristic && node.lower_bound < tree.upper_bound
            seconds = @elapsed bins = constructive_heuristic(node.weights, W, graph.pairs;
                restarts=opt.heuristic_restarts, deadline=opt.deadline)
            log_line(opt, 2, @sprintf("  heuristic: %d bins, %.2f s", length(bins), seconds))
            improve!(tree, node, bins, "heuristic")
            append!(start, bins) # initial columns too
        end
        stats.root.heuristic_bins = tree.upper_bound
    end
    if node.lower_bound >= tree.upper_bound
        finish_node!(tree, node, nothing, NaN, "closed by bounds")
        return :closed
    end

    master = Master(n, vcat(node.columns, start), node.cuts, opt)
    max_iter = opt.max_iter
    rounds = 0
    z_before_round = NaN     # LP value before the last round of cuts
    bound_before_cuts = 0    # lower bound of the node before the first round of cuts
    root_mip = node.id == 1 && opt.root_mip_time > 0 # the restricted master heuristic is still to run
    dive = node.id == 1 && opt.diving                 # the diving heuristic is still to run
    while true
        # column generation, then rounds of cuts while they are violated
        local cg
        while true
            cg = column_generation!(master, graph, opt, stats, tree.upper_bound; max_iter=max_iter)
            if cg.status == :time_limit
                finish_node!(tree, node, master, NaN, "time limit")
                return :time_limit
            elseif cg.status == :failed
                tree.unresolved = min(tree.unresolved, node.lower_bound)
                finish_node!(tree, node, master, NaN, "master LP failed: $(termination_status(master.model))")
                return :unresolved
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
            cg.status == :converged || break
            rounds == 0 && (bound_before_cuts = node.lower_bound)
            rounds_left = opt.cut_rounds - rounds
            if rounds > 0 && opt.cuts == :adaptive && !cuts_may_pay(cg.z, z_before_round, rounds_left, opt.epsilon)
                log_line(opt, 2, "  no more rounds of cuts: they gain too little")
                break
            end
            (tree.separating && rounds < opt.cut_rounds && length(master.cuts) < 10n) || break
            z_before_round = cg.z
            cuts = separate_cuts(master.columns, value.(master.λ), n, master.cuts, opt.cuts_per_round, opt.epsilon)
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
        cuts_failed = node.id == 1 && opt.cuts == :adaptive && rounds > 0 && node.lower_bound <= bound_before_cuts
        if cuts_failed && tree.separating
            tree.separating = false
            log_line(opt, 2, "  the cuts did not raise the lower bound of the root: no cuts in the rest of the search")
        end

        λ = value.(master.λ)
        if opt.rounding
            improve!(tree, node, round_lp(master.columns, λ, node.weights, W, graph.bits, opt.epsilon), "LP rounding")
        end
        if root_mip && node.lower_bound < tree.upper_bound
            root_mip = false
            limit = min(opt.root_mip_time, opt.deadline - time())
            seconds = @elapsed bins = restricted_master_mip(master.columns, n, node.lower_bound, tree.upper_bound - 1,
                limit, opt)
            log_line(opt, 2, @sprintf("  restricted master MIP: %s, %.2f s",
                bins === nothing ? "no better solution" : "$(length(bins)) bins", seconds))
            if bins !== nothing
                bins = integer_solution(bins, ones(length(bins)), node.weights, 0.5)
                improve!(tree, node, bins, "restricted master MIP")
            end
        end
        if dive && node.lower_bound < tree.upper_bound
            dive = false
            seconds = @elapsed improved = dive!(tree, node, master, graph)
            result = improved ? "$(tree.upper_bound) bins" : "no better solution"
            log_line(opt, 2, @sprintf("  diving: %s, %.2f s", result, seconds))
        end
        if node.lower_bound >= tree.upper_bound
            finish_node!(tree, node, master, cg.z, "pruned by bound")
            return :pruned
        end
        if all(x -> x < opt.epsilon || x > 1 - opt.epsilon, λ)
            improve!(tree, node, integer_solution(master.columns, λ, node.weights, 0.5), "integral LP solution")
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
        improve!(tree, node, integer_solution(master.columns, λ, node.weights, opt.epsilon), "rounded LP solution")
        tree.unresolved = min(tree.unresolved, node.lower_bound)
        finish_node!(tree, node, master, cg.z, "no fractional pair to branch on")
        return :unresolved
    end
end

"""
    cuts_may_pay(z, z_before, rounds_left, epsilon)

Whether more rounds of cuts may raise the lower bound ⌈z - ε⌉ of a node, whose
LP value went from `z_before` to `z` in the last round: at that gain, the
`rounds_left` rounds left must take z past ⌈z - ε⌉ + ε.
"""
function cuts_may_pay(z, z_before, rounds_left, epsilon)
    distance = ceil(z - epsilon) + epsilon - z
    return (z - z_before) * rounds_left > distance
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

"Makes `bins`, a solution of `node` found by `source`, the incumbent if it has fewer bins"
function improve!(tree::Tree, node::Node, bins, source::AbstractString)
    length(bins) < tree.upper_bound || return false
    held = members(node)
    solution = [sort!(reduce(vcat, (held[a] for a in bin); init=Int[])) for bin in bins]
    problems = verify_solution(tree.instance, solution)
    isempty(problems) || error("infeasible solution at node $(node.id): $(join(problems, "; "))")
    tree.incumbent = solution
    tree.upper_bound = length(bins)
    log_line(tree.opt, 2, "  solution with $(length(bins)) bins ($(source))")
    return true
end

"""
Creates the two children of `node` for the branching pair. They inherit the
columns of positive value and those of reduced cost at most
`opt.inherited_reduced_cost`, which are likely to be useful there too.
"""
function branch!(tree::Tree, node::Node, master::Master, λ, pair, z)
    i, j = pair
    epsilon, threshold = tree.opt.epsilon, tree.opt.inherited_reduced_cost
    rc = JuMP.reduced_cost.(master.λ) # not the `reduced_cost` of the pricing
    in_use = [master.columns[q] for q in eachindex(λ) if λ[q] > epsilon || rc[q] <= threshold]
    σ = duals(master.cut_refs)
    cuts_in_use = tree.separating ? [master.cuts[c] for c in eachindex(σ) if σ[c] < -epsilon] : Vector{Int}[]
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
        root.upper_bound = tree.upper_bound
        root.time = elapsed(opt)
    end
    if opt.verbose >= 1
        columns, cuts = master === nothing ? (0, 0) : (length(master.columns), length(master.cuts))
        @printf(opt.io, "%7d %6d %6d %8d | %9d %6d | %8d %6d %9.2f  %s\n", node.id, node.depth, num_items(node),
            node.lower_bound, global_lower_bound(tree, node), tree.upper_bound, columns, cuts, elapsed(opt), result)
    end
end
