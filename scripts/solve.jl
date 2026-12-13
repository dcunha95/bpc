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
  --solver NAME           LP solver: cplex (default), gurobi or highs
  --verbose LEVEL         log level, 0 to 3 (default 1)
  --log FILE              write the log to FILE instead of the terminal
""" * SOLVE_USAGE

args, options = parse_args(ARGS, merge(Dict{String,Any}("solver" => "cplex", "verbose" => 1, "log" => ""),
    SOLVE_DEFAULTS))
if options["help"] || length(args) != 1
    print(USAGE)
    exit(options["help"] ? 0 : 1)
end
settings = solve_keywords(options)

optimizer = load_optimizer(options["solver"])
instance = read_instance(args[1])
println("$(instance), solver: $(options["solver"]), threads: $(Threads.nthreads())")

log_io = isempty(options["log"]) ? stdout : open(options["log"], "w")
result = solve_bpc(instance; optimizer=optimizer, log_io=log_io, verbose=options["verbose"], settings...)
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
