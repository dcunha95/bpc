# Helpers shared by the command-line scripts: option parsing and solver loading.

using BinPackingConflicts

"Print an error message for the user and exit with status 1."
function abort(message)
    println(stderr, "error: ", message)
    exit(1)
end

"""
    parse_args(args, defaults) -> (positional, options)

Parse `--name value` and `--name=value` options. `defaults` maps every accepted
option to its default value, and each value given on the command line is
converted to the type of its default. `-h`/`--help` sets `options["help"]`.
"""
function parse_args(args, defaults::Dict{String,Any})
    positional = String[]
    options = merge(Dict{String,Any}("help" => false), defaults)
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg in ("-h", "--help")
            options["help"] = true
        elseif startswith(arg, "--")
            if occursin('=', arg)
                key, value = split(arg[3:end], '='; limit=2)
            else
                i < length(args) || abort("option $(arg) needs a value")
                key, value = arg[3:end], args[i += 1]
            end
            haskey(defaults, key) || abort("unknown option --$(key) (see --help)")
            default = defaults[key]
            if default isa AbstractString
                options[key] = String(value)
            else
                parsed = tryparse(typeof(default), value)
                parsed === nothing && abort("invalid value \"$(value)\" for --$(key)")
                options[key] = parsed
            end
        else
            push!(positional, arg)
        end
        i += 1
    end
    return positional, options
end

"Command-line options that set keyword arguments of `solve_bpc`, with their defaults"
const SOLVE_DEFAULTS = Dict{String,Any}(
    "time-limit" => 600.0, "node-limit" => Inf, "pricing" => "labeling", "max-iter" => 10_000,
    "max-columns" => 0, "heuristic-pricing" => 30, "inherited-reduced-cost" => 0.05, "cuts" => "adaptive",
    "cut-rounds" => 10, "cuts-per-round" => 10,
    "root-heuristic" => true, "restarts" => 200, "rounding" => true, "diving" => true,
    "dive-discrepancies" => 0, "dive-depth" => 0, "root-mip-time" => 0.0)

const SOLVE_USAGE = """
  --time-limit SEC        time limit in seconds (default 600)
  --node-limit N          nodes processed before stopping (default Inf; 1 solves the root only)
  --pricing METHOD        exact pricing by labeling (default) or mip
  --max-iter N            column generation iterations of a node before branching (default 10000)
  --max-columns N         columns added per pricing (default 0: the number of items)
  --heuristic-pricing N   labels per bucket of the heuristic pricing (default 30; 0 for none)
  --inherited-reduced-cost X
                          children inherit the columns of reduced cost up to X (default 0.05)
  --cuts MODE             subset-row cuts: adaptive (default), on or off
  --cut-rounds N          most rounds of subset-row cuts per node (default 10; 0 for none)
  --cuts-per-round N      cuts added per round (default 10)
  --root-heuristic BOOL   constructive heuristic at the root (default true)
  --restarts N            random restarts of the root heuristic (default 200)
  --rounding BOOL         rounding of the LP solution of each node (default true)
  --diving BOOL           diving heuristic at the root (default true)
  --dive-discrepancies N  discrepancies of the limited discrepancy search of the diving (default 0)
  --dive-depth N          steps of a dive where discrepancies are allowed (default 0)
  --root-mip-time SEC     time limit of the restricted master MIP at the root (default 0: none)
"""

"Keyword arguments of `solve_bpc` for the options of `SOLVE_DEFAULTS`"
function solve_keywords(options)
    options["pricing"] in ("labeling", "mip") || abort("--pricing must be labeling or mip")
    options["cuts"] in ("adaptive", "on", "off") || abort("--cuts must be adaptive, on or off")
    return (time_limit=options["time-limit"], node_limit=options["node-limit"], pricing=Symbol(options["pricing"]),
        max_iter=options["max-iter"], max_columns=options["max-columns"],
        heuristic_pricing=options["heuristic-pricing"], inherited_reduced_cost=options["inherited-reduced-cost"],
        cuts=Symbol(options["cuts"]), cut_rounds=options["cut-rounds"],
        cuts_per_round=options["cuts-per-round"], root_heuristic=options["root-heuristic"],
        heuristic_restarts=options["restarts"], rounding=options["rounding"], diving=options["diving"],
        dive_discrepancies=options["dive-discrepancies"], dive_depth=options["dive-depth"],
        root_mip_time=options["root-mip-time"])
end

# The solver package is loaded only when it is selected, so an environment
# needs just the solvers it uses (scripts/Project.toml lists CPLEX and HiGHS;
# for Gurobi, run `import Pkg; Pkg.add("Gurobi")` in that environment).
const SOLVER_PACKAGES = Dict("cplex" => :CPLEX, "gurobi" => :Gurobi, "highs" => :HiGHS)

"""
    load_optimizer(name) -> optimizer

Load the solver package for `name` ("cplex", "gurobi" or "highs") and return
an optimizer to pass to `solve_bpc`. CPLEX and Gurobi models share a single
solver environment, so the license is checked out only once.

Call this at top level: code that uses the returned optimizer must run in a
later top-level statement, which sees the methods of the newly loaded package.
"""
function load_optimizer(name::AbstractString)
    key = lowercase(name)
    haskey(SOLVER_PACKAGES, key) ||
        abort("unknown solver \"$(name)\"; choose one of: $(join(sort(collect(keys(SOLVER_PACKAGES))), ", "))")
    package = SOLVER_PACKAGES[key]
    solver = try
        Base.require(Main, package)
    catch err
        abort("could not load $(package).jl: $(sprint(showerror, err))\n" *
              "Install it in the active environment with `import Pkg; Pkg.add(\"$(package)\")`.")
    end
    return Base.invokelatest(optimizer_factory, Val(package), solver)
end

optimizer_factory(::Val{:CPLEX}, solver::Module) = (env = solver.Env(); () -> solver.Optimizer(env))
optimizer_factory(::Val{:Gurobi}, solver::Module) = (env = solver.Env(); () -> solver.Optimizer(env))
optimizer_factory(::Val{:HiGHS}, solver::Module) = solver.Optimizer
