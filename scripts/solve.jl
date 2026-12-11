# Solve one instance and print the solution.
#
#     julia --project=scripts -t auto scripts/solve.jl INSTANCE [options]
#
# Run `julia --project=scripts scripts/solve.jl --help` for the options.

include(joinpath(@__DIR__, "common.jl"))

const USAGE = """
usage: julia --project=scripts [-t auto] scripts/solve.jl INSTANCE [options]

Solve a bin packing with conflicts instance by branch-cut-and-price.

options:
  --solver NAME         LP solver: cplex (default), gurobi or highs
  --time-limit SEC      time limit in seconds (default 600)
  --verbose LEVEL       log level, 0 to 3 (default 1)
  --log FILE            write the log to FILE instead of the terminal
  --pricing METHOD      pricing by labeling (default) or mip
  --cut-rounds N        rounds of subset-row cuts per node (default 10; 0 for none)
  --cuts-per-round N    cuts added per round (default 10)
  --max-iter N          column generation iterations of a node before branching (default 10000)
"""

args, options = parse_args(ARGS, Dict{String,Any}(
    "solver" => "cplex", "time-limit" => 600.0, "verbose" => 1, "log" => "", "pricing" => "labeling",
    "cut-rounds" => 10, "cuts-per-round" => 10, "max-iter" => 10_000))
if options["help"] || length(args) != 1
    print(USAGE)
    exit(options["help"] ? 0 : 1)
end
options["pricing"] in ("labeling", "mip") || abort("--pricing must be labeling or mip")

optimizer = load_optimizer(options["solver"])
instance = read_instance(args[1])
println("$(instance), solver: $(options["solver"]), threads: $(Threads.nthreads())")

log_io = isempty(options["log"]) ? stdout : open(options["log"], "w")
result = solve_bpc(instance; optimizer=optimizer, log_io=log_io, time_limit=options["time-limit"],
    verbose=options["verbose"], pricing=Symbol(options["pricing"]), cut_rounds=options["cut-rounds"],
    cuts_per_round=options["cuts-per-round"], max_iter=options["max-iter"])
log_io === stdout || close(log_io)

println()
println("bins: $(result.number_of_bins), lower bound: $(result.lower_bound), status: $(result.status), " *
        "nodes: $(result.nodes), time: $(round(result.time; digits=2)) s")
for (b, bin) in enumerate(result.bins)
    println("  bin $(b): $(bin)")
end

problems = verify_solution(instance, result.bins)
if isempty(problems)
    println("solution verified: feasible")
else
    println("INVALID SOLUTION:")
    foreach(p -> println("  ", p), problems)
    exit(2)
end
