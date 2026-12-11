# Solve every instance in a folder, writing one log per instance and a CSV summary.
#
#     julia --project=scripts -t auto scripts/benchmark.jl FOLDER [options]
#
# Run `julia --project=scripts scripts/benchmark.jl --help` for the options.

include(joinpath(@__DIR__, "common.jl"))

const REPO = dirname(@__DIR__)

const USAGE = """
usage: julia --project=scripts [-t auto] scripts/benchmark.jl FOLDER [options]

Solve every instance (*.txt) in FOLDER. Each instance gets a log in OUT/logs/
and a line in OUT/results.csv (see results/README.md for the columns).
Instances that already have a log are skipped, so an interrupted run resumes.

options:
  --solver NAME         LP solver: cplex (default), gurobi or highs
  --time-limit SEC      time limit per instance in seconds (default 600)
  --verbose LEVEL       log level of the instance logs, 0 to 3 (default 1)
  --pricing METHOD      pricing by labeling (default) or mip
  --cut-rounds N        rounds of subset-row cuts per node (default 10; 0 for none)
  --cuts-per-round N    cuts added per round (default 10)
  --max-iter N          column generation iterations of a node before branching (default 10000)
  --out DIR             output folder (default results/<FOLDER name>_<solver>)
  --warmup FILE         instance solved first, without timing, to compile the code
                        (default instances/test/BPWC_0_6_8.txt; "none" to skip)
"""

const COLUMNS = ["instance", "items", "conflicts", "bins", "lower_bound", "status", "time", "nodes",
    "columns", "cuts", "cg_iterations", "root_lp_no_cuts", "root_time_no_cuts", "root_columns_no_cuts",
    "root_iterations_no_cuts", "root_lp", "root_lower_bound", "root_time", "root_cuts", "root_cut_rounds",
    "feasible", "solver", "threads"]

args, options = parse_args(ARGS, Dict{String,Any}(
    "solver" => "cplex", "time-limit" => 600.0, "verbose" => 1, "pricing" => "labeling",
    "cut-rounds" => 10, "cuts-per-round" => 10, "max-iter" => 10_000, "out" => "",
    "warmup" => joinpath(REPO, "instances", "test", "BPWC_0_6_8.txt")))
if options["help"] || length(args) != 1
    print(USAGE)
    exit(options["help"] ? 0 : 1)
end
options["pricing"] in ("labeling", "mip") || abort("--pricing must be labeling or mip")

folder = rstrip(args[1], ['/', '\\'])
isdir(folder) || abort("$(folder) is not a folder")
solver = lowercase(options["solver"])
out = isempty(options["out"]) ? joinpath(REPO, "results", "$(basename(folder))_$(solver)") : options["out"]
logs = joinpath(out, "logs")
mkpath(logs)
csv_path = joinpath(out, "results.csv")
header = join(COLUMNS, ",")
if isfile(csv_path) && filesize(csv_path) > 0
    first(eachline(csv_path)) == header || abort("$(csv_path) has other columns; choose another folder with --out")
else
    write(csv_path, header * "\n")
end

optimizer = load_optimizer(solver)
settings = (optimizer=optimizer, time_limit=options["time-limit"], pricing=Symbol(options["pricing"]),
    cut_rounds=options["cut-rounds"], cuts_per_round=options["cuts-per-round"], max_iter=options["max-iter"])
println("benchmark of $(folder) with $(solver), $(Threads.nthreads()) thread(s), results in $(out)")

if options["warmup"] != "none"
    println("warm-up run on $(options["warmup"]) (not timed)")
    solve_bpc(read_instance(options["warmup"]); settings..., verbose=0)
end

open(csv_path, "a") do csv
    for file in sort(filter(f -> endswith(f, ".txt"), readdir(folder)))
        name = splitext(file)[1]
        log_path = joinpath(logs, file)
        if isfile(log_path)
            println("$(name): already done, skipping")
            continue
        end

        instance = read_instance(joinpath(folder, file))
        partial_log_path = log_path * ".partial" # renamed when the instance is done
        result, problems = open(partial_log_path, "w") do log_io
            result = solve_bpc(instance; settings..., log_io=log_io, verbose=options["verbose"])
            problems = verify_solution(instance, result.bins)
            println(log_io, "\nsolution: ", result.bins)
            println(log_io, isempty(problems) ? "solution verified: feasible" : "INVALID SOLUTION: " * join(problems, "; "))
            result, problems
        end
        mv(partial_log_path, log_path; force=true)

        root = result.root
        row = (name, length(instance.weights), length(instance.conflicts), result.number_of_bins,
            result.lower_bound, result.status, result.time, result.nodes, result.columns, result.cuts,
            result.cg_iterations, root.lp_bound_no_cuts, root.time_no_cuts, root.columns_no_cuts,
            root.iterations_no_cuts, root.lp_bound, root.lower_bound, root.time, root.cuts, root.cut_rounds,
            isempty(problems), solver, Threads.nthreads())
        println(csv, join(row, ","))
        flush(csv)
        println("$(name): $(result.number_of_bins) bins, lower bound $(result.lower_bound), $(result.status), " *
                "$(round(result.time; digits=2)) s$(isempty(problems) ? "" : ", INVALID SOLUTION")")
    end
end
