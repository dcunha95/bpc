# Test suite. It uses HiGHS (open source), so it runs without a commercial
# solver license:
#
#     julia --project -e 'import Pkg; Pkg.test()'

using BinPackingConflicts
using HiGHS
using JuMP
using Random
using Test

const BPC = BinPackingConflicts
const TEST_INSTANCES = joinpath(dirname(@__DIR__), "instances", "test")
const OPTIMIZER = HiGHS.Optimizer

quiet_solve(inst; kwargs...) = solve_bpc(inst; optimizer=OPTIMIZER, verbose=0, kwargs...)

"Optimal number of bins, by a compact assignment model"
function compact_optimum(inst::Instance)
    w, W, n = inst.weights, inst.capacity, length(inst.weights)
    model = Model(OPTIMIZER)
    set_silent(model)
    @variable(model, x[1:n, 1:n], Bin)
    @variable(model, y[1:n], Bin)
    @constraint(model, [i in 1:n], sum(x[i, :]) == 1)
    @constraint(model, [b in 1:n], sum(w[i] * x[i, b] for i in 1:n) <= W * y[b])
    @constraint(model, [(i, j) in inst.conflicts, b in 1:n], x[i, b] + x[j, b] <= 1)
    @constraint(model, [b in 2:n], y[b] <= y[b-1])
    @objective(model, Min, sum(y))
    optimize!(model)
    return round(Int, objective_value(model))
end

function random_instance(rng, sizes, weights, densities)
    n = rand(rng, sizes)
    density = rand(rng, densities)
    conflicts = [[i, j] for i in 1:n for j in i+1:n if rand(rng) < density]
    return Instance("random", rand(rng, weights, n), 100, conflicts)
end

test_options() = BPC.Options(OPTIMIZER, devnull, 0, 1e-4, 10_000, true, :labeling, 10, 10, time(), Inf)

function random_pricing_problem(rng; degenerate=false)
    n = rand(rng, 6:11)
    pairs = [(i, j) for i in 1:n for j in i+1:n if rand(rng) < 0.2]
    π = degenerate ? rand(rng, [0.0, 0.5, 1.0], n) :
        [rand(rng) < 0.8 ? round(0.7 * rand(rng); digits=2) : 0.0 for _ in 1:n]
    cuts = [sort(randperm(rng, n)[1:3]) for _ in 1:rand(rng, 0:4)]
    σ = [-round(0.5 * rand(rng); digits=2) - 0.01 for _ in cuts]
    return BPC.PricingProblem(rand(rng, 10:60, n), 100, BPC.conflict_bits(n, pairs), pairs, π, cuts, σ)
end

"Minimum reduced cost over all feasible bins, by enumeration"
function brute_force_pricing(p::BPC.PricingProblem)
    n = length(p.weights)
    best = Inf
    for mask in 1:(2^n - 1)
        bin = [i for i in 1:n if (mask >> (i - 1)) & 1 == 1]
        BPC.feasible_column(bin, p.weights, p.capacity, p.conflict_bits) || continue
        best = min(best, BPC.reduced_cost(p, bin))
    end
    return best
end

"Violated subset-row cuts and their violations, by enumeration of all triplets"
function brute_force_cuts(columns, λ, n, epsilon)
    violated = Dict{Vector{Int},Float64}()
    for i in 1:n, j in i+1:n, k in j+1:n
        lhs = sum(λ[q] * BPC.cut_coefficient([i, j, k], columns[q]) for q in eachindex(columns))
        lhs > 1 + epsilon && (violated[[i, j, k]] = lhs - 1)
    end
    return violated
end

@testset "BinPackingConflicts" begin

    @testset "instance files" begin
        toy = read_instance(joinpath(TEST_INSTANCES, "toy.txt"))
        @test toy.name == "toy"
        @test toy.weights == [7, 9, 7, 5, 5, 5, 2, 1]
        @test toy.capacity == 10
        @test toy.conflicts == [[2, 8], [5, 6]]

        toy2 = read_instance(joinpath(TEST_INSTANCES, "toy2.txt")) # conflicts with items above 20 are ignored
        @test length(toy2.weights) == 20 && length(toy2.conflicts) == 118
        @test all(1 <= i < j <= 20 for (i, j) in toy2.conflicts)

        inst = read_instance(joinpath(TEST_INSTANCES, "BPWC_0_6_8.txt"))
        @test length(inst.weights) == 60 && inst.capacity == 10000 && length(inst.conflicts) == 1062
        @test count(pair -> 60 in pair, inst.conflicts) == 36
        @test sprint(show, inst) == "Instance(\"BPWC_0_6_8\": 60 items, capacity 10000, 1062 conflicts)"

        mktempdir() do dir
            path = joinpath(dir, "copy.txt")
            for original in (inst, Instance("small", [1, 1, 1], 2, [[3, 1]]))
                write_instance(path, original)
                reread = read_instance(path)
                @test reread.weights == original.weights && reread.capacity == original.capacity
                @test reread.conflicts == sort(sort.(original.conflicts))
            end
            for bad in ["3 10\n1 4\n2 4\n", "2 10\n1 4\n3 4\n", "2 10\n1 4 1\n2 4\n", "2 10\n1 4\n1 4\n", "2\n1 4\n2 4\n"]
                write(path, bad)
                @test_throws ErrorException read_instance(path)
            end
        end
    end

    @testset "verify_solution" begin
        inst = Instance("check", [4, 4, 4, 3], 8, [[1, 2]])
        @test isempty(verify_solution(inst, [[1, 3], [2, 4]]))
        @test verify_solution(inst, [[1, 2], [3, 4]]) == ["conflicting items 1 and 2 share bin 1"]
        @test verify_solution(inst, [[1, 3, 4], [2]]) == ["bin 1 is overloaded: 11 > 8"]
        @test verify_solution(inst, [[1, 3], [2]]) == ["item 4 is not packed"]
        @test verify_solution(inst, [[1, 3], [2, 4], [3]]) == ["item 3 is packed 2 times"]
        @test verify_solution(inst, [[1, 3], [2, 4, 5]]) == ["bin 2 holds unknown item 5"]
    end

    @testset "lower bounds" begin
        @test BPC.simple_lower_bound([7, 9, 7, 5, 5, 5, 2, 1], 10) == 5
        @test BPC.simple_lower_bound([6, 6, 6, 6, 1], 10) == 3
        @test BPC.l2_lower_bound([6, 6, 6, 6, 1], 10) == 4 # four items above W/2
        @test BPC.l2_lower_bound([7, 9, 7, 5, 5, 5, 2, 1], 10) == 5
        rng = MersenneTwister(1)
        for _ in 1:100
            w, W = rand(rng, 1:100, rand(rng, 1:30)), 100
            @test BPC.simple_lower_bound(w, W) <= BPC.l2_lower_bound(w, W) <= length(w)
        end
    end

    @testset "first fit decreasing" begin
        inst = read_instance(joinpath(TEST_INSTANCES, "BPWC_0_6_8.txt"))
        n = length(inst.weights)
        pairs = [(i, j) for (i, j) in inst.conflicts]
        bins = BPC.first_fit_decreasing(inst.weights, inst.capacity, BPC.conflict_lists(n, pairs))
        @test isempty(verify_solution(inst, bins))
        @test all(issorted, bins)
    end

    @testset "labelling pricing is exact" begin
        rng = MersenneTwister(2024)
        for degenerate in (false, true), _ in 1:300
            p = random_pricing_problem(rng; degenerate=degenerate)
            min_cost, columns, complete = BPC.price_labeling(p, test_options())
            reference = brute_force_pricing(p)
            @test complete
            @test min_cost ≈ reference || (isinf(min_cost) && reference >= 0)
            @test isempty(columns) == (reference >= -1e-4)
            for column in columns
                @test issorted(column) && BPC.feasible_column(column, p.weights, p.capacity, p.conflict_bits)
                @test BPC.reduced_cost(p, column) < -1e-4
            end
        end

        # ties of degenerate 0/1 duals once discarded every improving bin
        w = [43, 57, 32, 47, 34, 54, 49, 34]
        pairs = [(2, 3), (2, 4), (3, 8), (5, 8)]
        π = [1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 1.0]
        p = BPC.PricingProblem(w, 100, BPC.conflict_bits(8, pairs), pairs, π, Vector{Int}[], Float64[])
        min_cost, columns, _ = BPC.price_labeling(p, test_options())
        @test min_cost ≈ -1 && !isempty(columns)
    end

    @testset "MIP pricing" begin
        rng = MersenneTwister(7)
        for _ in 1:20
            p = random_pricing_problem(rng)
            min_cost, columns, complete = BPC.price_mip(p, test_options())
            reference = brute_force_pricing(p)
            @test complete
            if reference < -1e-4
                @test min_cost ≈ reference atol = 1e-6
                @test length(columns) == 1
                @test BPC.reduced_cost(p, only(columns)) ≈ reference atol = 1e-6
            else
                @test isempty(columns)
            end
        end
    end

    @testset "subset-row cut separation" begin
        rng = MersenneTwister(11)
        for _ in 1:200
            n = rand(rng, 5:10)
            columns = unique([sort(randperm(rng, n)[1:rand(rng, 2:4)]) for _ in 1:rand(rng, 3:10)])
            λ = [rand(rng) < 0.3 ? 0.0 : round(rand(rng); digits=2) for _ in columns]
            # no over-covered pair (x_ij > 1), as in the master LP
            most = maximum((sum(λ[q] for q in eachindex(columns) if i in columns[q] && j in columns[q]; init=0.0)
                            for i in 1:n for j in i+1:n); init=0.0)
            most > 1 && (λ ./= most)
            reference = brute_force_cuts(columns, λ, n, 1e-4)
            cuts = BPC.separate_cuts(columns, λ, n, Set{Vector{Int}}(), 1000, 1e-4)
            @test Set(cuts) == Set(keys(reference))
            @test all(reference[cuts[k]] >= reference[cuts[k+1]] - 1e-9 for k in 1:length(cuts)-1)
            @test length(BPC.separate_cuts(columns, λ, n, Set{Vector{Int}}(), 2, 1e-4)) == min(2, length(reference))
            if !isempty(cuts)
                @test !(cuts[1] in BPC.separate_cuts(columns, λ, n, Set([cuts[1]]), 1000, 1e-4))
            end
        end
    end

    @testset "Ryan-Foster branching" begin
        # x_12 = 1/2: items 1 and 2 share a bin in half of the solution
        columns = [[1, 2], [3, 4], [1, 3], [2, 4], [5]]
        λ = [0.5, 0.5, 0.5, 0.5, 1.0]
        weights = fill(4, 5)
        @test BPC.branching_pair(columns, λ, weights, 1e-4) == (1, 2)
        @test BPC.branching_pair([[1, 2], [3]], [1.0, 1.0], weights, 1e-4) === nothing

        node = BPC.Node(1, 0, 0, collect(1:5), weights, [(3, 5)], Vector{Int}[], Vector{Int}[], 7, "root")
        parent = deepcopy(node)
        same = BPC.same_bin_child(node, 1, 2, columns, [[1, 3, 5], [1, 2, 3]], 2, 10)
        different = BPC.different_bins_child(node, 1, 2, columns, [[1, 3, 5]], 3)
        @test node.weights == parent.weights && node.address == parent.address && node.conflicts == parent.conflicts

        @test same.weights == [8, 4, 4, 4] && same.address == [1, 1, 2, 3, 4]
        @test same.lower_bound == 7 && same.depth == 1
        # {1, 2} -> {1}; {1, 3} and {2, 4} now hold 8 + 4 > 10 or a conflict, and are dropped
        @test same.columns == [[1], [2, 3], [4]]
        @test same.cuts == [[1, 2, 4]] # the cut on both 1 and 2 is dropped
        @test all(BPC.feasible_column(c, same.weights, 10, BPC.conflict_bits(4, BPC.node_conflicts(same))) for c in same.columns)

        @test (1, 2) in different.conflicts
        @test !any(c -> 1 in c && 2 in c, different.columns)
        @test length(different.columns) == length(columns) - 1
    end

    @testset "solve" begin
        toy = Instance("toy", [7, 9, 7, 5, 5, 5, 2, 1], 10, [[2, 8], [5, 6]])
        result = quiet_solve(toy)
        @test is_optimal(result) && result.status == :optimal
        @test result.number_of_bins == result.lower_bound == length(result.bins) == 5
        @test isempty(verify_solution(toy, result.bins))
        @test result.nodes >= 1 && result.time >= 0

        # the test instances, with their optimal values
        for (name, optimum) in ["toy" => 5, "toy2" => 7, "BPWC_0_6_8" => 13]
            inst = read_instance(joinpath(TEST_INSTANCES, name * ".txt"))
            result = quiet_solve(inst)
            @test is_optimal(result) && result.number_of_bins == result.lower_bound == optimum
            @test isempty(verify_solution(inst, result.bins))
        end
        inst = read_instance(joinpath(TEST_INSTANCES, "BPWC_0_6_8.txt"))
        root = quiet_solve(inst).root
        @test root.lp_bound_no_cuts <= root.lp_bound + 1e-6 && 12 <= root.lower_bound <= 13
        @test root.cuts > 0 && root.columns_no_cuts > 0 && root.time_no_cuts <= root.time

        # instances whose optimum was missed by the pricing of earlier versions
        for (weights, conflicts, optimum) in [
                ([36, 49, 26, 36, 51, 18, 27, 31], [[2, 4], [4, 5], [6, 8]], 3),
                ([57, 37, 49, 48, 28, 19, 15, 19], [[2, 4], [3, 6], [5, 6], [5, 7]], 3),
                ([36, 46, 16, 41, 55, 23, 17, 57], [[1, 4], [1, 5], [2, 3], [2, 5], [3, 4], [5, 8], [6, 8]], 3),
                ([43, 57, 32, 47, 34, 54, 49, 34], [[2, 3], [2, 4], [3, 8], [5, 8]], 4)]
            result = quiet_solve(Instance("small", weights, 100, conflicts))
            @test is_optimal(result) && result.number_of_bins == optimum
        end

        # random instances against the compact model, with several settings
        rng = MersenneTwister(3)
        settings = [(;), (max_iter=1,), (cut_rounds=0,), (run_ffd=false,), (pricing=:mip,)]
        for k in 1:40
            inst = random_instance(rng, 8:16, 20:45, [0.0, 0.1, 0.3, 0.5])
            result = quiet_solve(inst; settings[mod1(k, length(settings))]...)
            @test is_optimal(result) && result.number_of_bins == compact_optimum(inst)
            @test isempty(verify_solution(inst, result.bins))
        end

        # same result twice
        a, b = quiet_solve(inst), quiet_solve(inst)
        @test a.bins == b.bins && a.nodes == b.nodes && a.columns == b.columns

        # time limit
        result = quiet_solve(inst; time_limit=0)
        @test result.status == :time_limit && !is_optimal(result)
        @test result.lower_bound <= result.number_of_bins
        @test isempty(verify_solution(inst, result.bins))

        # log
        log = IOBuffer()
        solve_bpc(toy; optimizer=OPTIMIZER, log_io=log)
        text = String(take!(log))
        @test occursin("Branch-cut-and-price", text) && occursin("optimal: 5 bins", text)
        solve_bpc(toy; optimizer=OPTIMIZER, log_io=log, verbose=0)
        @test isempty(take!(log))

        # invalid input
        @test_throws ArgumentError quiet_solve(Instance("x", [11], 10, Vector{Int}[]))
        @test_throws ArgumentError quiet_solve(Instance("x", [1, 2], 10, [[1, 1]]))
        @test_throws ArgumentError quiet_solve(toy; pricing=:other)
        @test quiet_solve(Instance("empty", Int[], 10, Vector{Int}[])).number_of_bins == 0
    end
end
