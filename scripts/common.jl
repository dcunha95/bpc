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
