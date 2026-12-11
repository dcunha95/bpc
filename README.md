# Branch-cut-and-price for bin packing with conflicts

[![CI](https://github.com/dcunha95/bpc/actions/workflows/CI.yml/badge.svg)](https://github.com/dcunha95/bpc/actions/workflows/CI.yml)

A branch-cut-and-price algorithm for the **bin packing problem with conflicts**
(BPPC), written in Julia with [JuMP](https://jump.dev). Items of given weights
must be packed into the minimum number of bins of capacity `W`, so that no two
items in conflict share a bin.

## Algorithm

- **Master problem**: set covering over the feasible bins, solved by column
  generation with any LP solver supported by JuMP (CPLEX, Gurobi, HiGHS, ...).
- **Pricing**: a labelling algorithm for the knapsack problem with conflicts.
  Labels are extended in item order, one bucket per last item, with a dominance
  rule that accounts for the subset-row cuts. The extensions run in parallel
  threads and give the same result for any number of threads. The pricing can
  also be solved as a MIP, to check the labelling (`pricing = :mip`).
- **Cuts**: subset-row inequalities on triplets of items (Jepsen et al., 2008),
  separated from the pairs of items that share columns in the LP solution.
- **Bounds**: ⌈Σw/W⌉, the L2 bound of Martello and Toth (1990), the LP bound
  when column generation converges, and Farley's (1990) bound before that,
  which can prune a node early.
- **Branching**: Ryan and Foster (1981) branching on two items whose
  "together" value is fractional. The "same bin" child merges the two items,
  and the "different bins" child adds a conflict between them, so the pricing
  problem keeps its structure in every node.
- **Heuristic**: first-fit decreasing, respecting the conflicts, at each node.

## Installation

Julia 1.10 or newer is required. The command-line scripts have their own
environment, in `scripts/`, which holds the package and the LP solvers:

```sh
git clone https://github.com/dcunha95/bpc.git
cd bpc
julia --project=scripts -e 'import Pkg; Pkg.instantiate()'
```

On Julia 1.10, which ignores the `[sources]` entry of `scripts/Project.toml`,
run `Pkg.develop(path=".")` before `Pkg.instantiate()`.

### Solvers

The scripts use CPLEX by default; select another solver with `--solver`.

- **CPLEX** (`--solver cplex`): needs a local installation of IBM CPLEX
  Optimization Studio. Before instantiating, set `CPLEX_STUDIO_BINARIES` to the
  folder of the CPLEX library, e.g.
  `/opt/ibm/ILOG/CPLEX_Studio2211/cplex/bin/x86-64_linux/`
  (see [CPLEX.jl](https://github.com/jump-dev/CPLEX.jl)). The free Community
  Edition is limited to 1000 variables and constraints, which most master
  problems exceed.
- **HiGHS** (`--solver highs`): open source, installed with the environment.
- **Gurobi** (`--solver gurobi`): add it with
  `julia --project=scripts -e 'import Pkg; Pkg.add("Gurobi")'`; it needs a
  Gurobi license.

Without CPLEX, remove it from the environment
(`julia --project=scripts -e 'import Pkg; Pkg.rm("CPLEX")'`) and use another
solver.

## Usage

### Command line

```sh
# solve one instance
julia --project=scripts -t auto scripts/solve.jl instances/test/BPWC_0_6_8.txt
julia --project=scripts -t auto scripts/solve.jl instances/test/toy2.txt --solver highs --time-limit 60

# solve every instance of a folder: logs and a CSV of results in results/<folder>_<solver>/
julia --project=scripts -t auto scripts/benchmark.jl instances/Elhedhli --time-limit 600
```

`--help` lists the options of each script.

### Julia

```julia
using BinPackingConflicts, CPLEX

instance = read_instance("instances/test/BPWC_0_6_8.txt")
result = solve_bpc(instance; optimizer=CPLEX.Optimizer, time_limit=600)
result.number_of_bins, result.lower_bound, result.status  # (13, 13, :optimal)
verify_solution(instance, result.bins)                   # violations; empty if feasible
```

`solve_bpc` returns a `BPCResult` with the bins, the lower bound, the status
(`:optimal`, `:time_limit` or `:incomplete`), the number of nodes, columns and
cuts, and statistics of the root node. Its keyword arguments set the log
(`log_io`, `verbose`), the time limit, the pricing method and the cuts; see
`?solve_bpc`. `optimizer` accepts anything that JuMP's `Model` accepts; to use
one solver environment for all the LPs, pass a closure:
`env = CPLEX.Env(); solve_bpc(instance; optimizer=() -> CPLEX.Optimizer(env))`.
An instance can also be built directly, as
`Instance(name, weights, capacity, conflicts)` with conflicts such as `[[1, 2], [2, 5]]`.

The log has a line per node (`verbose = 2` and `3` add the bounds, column
generation rounds and cuts of each node):

```
Branch-cut-and-price for Instance("BPWC_0_6_8": 60 items, capacity 10000, 1062 conflicts), labeling pricing, 1 thread(s)
   node  depth  items  node LB | global LB     UB |  columns   cuts      time  result
      1      0     60       12 |        12     19 |      623     36      0.09  branch on items 45 and 55
      2      1     59       12 |        12     18 |      190     32      0.41  branch on items 20 and 42
      4      2     58       12 |        12     18 |      226     36      0.44  branch on items 8 and 17
...
     53      3     60       13 |        12     13 |      185     20      1.09  pruned by bound
     55      5     59       13 |        13     13 |      200     30      1.11  pruned by bound
optimal: 13 bins, lower bound 13, 39 nodes, 1.11 s
```

## Repository layout

```
src/        the BinPackingConflicts package
scripts/    command-line scripts and their environment
test/       test suite (runs with HiGHS)
instances/  instance format and test instances
results/    benchmark results and their analysis
```

## Tests

```sh
julia --project -e 'import Pkg; Pkg.test()'
```

## License and citation

MIT License, see [LICENSE](LICENSE). To cite this software, see
[CITATION.cff](CITATION.cff).

## References

- Elhedhli, S., Li, L., Gzara, M., Naoum-Sawaya, J. (2011). A branch-and-price
  algorithm for the bin packing problem with conflicts. *INFORMS Journal on
  Computing*, 23(3), 404–415.
- Farley, A. A. (1990). A note on bounding a class of linear programming
  problems, including cutting stock problems. *Operations Research*, 38(5),
  922–923.
- Gendreau, M., Laporte, G., Semet, F. (2004). Heuristics and lower bounds for
  the bin packing problem with conflicts. *Computers & Operations Research*,
  31(3), 347–358.
- Jepsen, M., Petersen, B., Spoorendonk, S., Pisinger, D. (2008). Subset-row
  inequalities applied to the vehicle-routing problem with time windows.
  *Operations Research*, 56(2), 497–511.
- Martello, S., Toth, P. (1990). Lower bounds and reduction procedures for the
  bin packing problem. *Discrete Applied Mathematics*, 28(1), 59–70.
- Muritiba, A. E. F., Iori, M., Malaguti, E., Toth, P. (2010). Algorithms for
  the bin packing problem with conflicts. *INFORMS Journal on Computing*,
  22(3), 401–415.
- Ryan, D. M., Foster, B. A. (1981). An integer programming approach to
  scheduling. In A. Wren (Ed.), *Computer Scheduling of Public Transport*,
  269–280. North-Holland.
- Sadykov, R., Vanderbeck, F. (2013). Bin packing with conflicts: a generic
  branch-and-price algorithm. *INFORMS Journal on Computing*, 25(2), 244–255.
