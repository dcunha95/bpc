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
  Labels are extended in decreasing order of π/w, one bucket per last item,
  with a dominance rule that accounts for the subset-row cuts. Each pricing
  returns at most `max_columns` columns (by default, the number of items), the
  cheapest, so a label is extended only if a completion bound (a fractional
  knapsack over the items that can still join the bin) shows that it may lead
  to one of them; the minimum reduced cost stays exact. A heuristic pricing,
  which keeps only the 30 cheapest labels per bucket, runs first; the exact
  pricing runs when it finds no new column. The extensions run in parallel
  threads and give the same result for any number of threads. The pricing can
  also be solved as a MIP, to check the labelling (`pricing = :mip`).
- **Cuts**: subset-row inequalities on triplets of items (Jepsen et al., 2008),
  separated from the pairs of items that share columns in the LP solution.
  They make the pricing harder, all the more when bins hold many items, so by
  default (`cuts = :adaptive`) a node stops separating them when they cannot
  raise its bound, and the tree keeps them only if they raised the bound of
  the root; `cuts = :on` always separates them, and `cuts = :off` never.
- **Bounds**: ⌈Σw/W⌉, the L2 bound of Martello and Toth (1990), the LP bound
  when column generation converges, and Farley's (1990) bound before that,
  which can prune a node early.
- **Branching**: Ryan and Foster (1981) branching on two items whose
  "together" value is fractional. The "same bin" child merges the two items,
  and the "different bins" child adds a conflict between them, so the pricing
  problem keeps its structure in every node. The children inherit the
  columns of the parent with a positive value or a small reduced cost.
- **Heuristics**: at the root, a constructive heuristic
  (`heuristic_solution`): the best of first-fit decreasing, first fit by
  surrogate weights that add the number of conflicts of each item, a
  DSatur-like rule (Brélaz, 1979) and randomized best-fit restarts, improved
  by a local search that empties bins. After the root LP, a diving heuristic
  (Sadykov et al., 2019) fixes the column of largest value, solves the LP of
  the items left by column generation, and repeats until every item is packed.
  At each node: first-fit decreasing, and the rounding of the LP solution.
  Optionally (`root_mip_time`), the restricted master heuristic (Joncour et
  al., 2010) solves the master of the root over its columns as a MIP, for a
  solution better than the best known.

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
(`:optimal`, `:time_limit`, `:node_limit` or `:incomplete`), the number of
nodes, columns and cuts, and statistics of the root node. Its keyword
arguments set the log (`log_io`, `verbose`), the time and node limits, the
pricing, the cuts and the heuristics; see `?solve_bpc`. `optimizer` accepts anything that JuMP's `Model` accepts; to use
one solver environment for all the LPs, pass a closure:
`env = CPLEX.Env(); solve_bpc(instance; optimizer=() -> CPLEX.Optimizer(env))`.
An instance can also be built directly, as
`Instance(name, weights, capacity, conflicts)` with conflicts such as `[[1, 2], [2, 5]]`.

For a good solution fast:

```julia
bins = heuristic_solution(instance)   # milliseconds, no LP solver
result = solve_bpc(instance; optimizer=CPLEX.Optimizer, node_limit=1, root_mip_time=10)
result.number_of_bins, result.lower_bound  # solution and lower bound of the root
```

The log has a line per node (`verbose = 2` and `3` add the bounds, column
generation rounds and cuts of each node):

```
Branch-cut-and-price for Instance("BPWC_0_6_8": 60 items, capacity 10000, 1062 conflicts), labeling pricing, 1 thread(s)
   node  depth  items  node LB | global LB     UB |  columns   cuts      time  result
      1      0     60       12 |        12     13 |      590     20      0.06  branch on items 45 and 55
      2      1     59       12 |        12     13 |      163      0      0.30  branch on items 27 and 37
      4      2     58       12 |        12     13 |      162      0      0.31  branch on items 12 and 34
...
     70      7     59       13 |        12     13 |      169      0      0.59  pruned by bound
     71      7     60       13 |        13     13 |      178      0      0.59  pruned by bound
optimal: 13 bins, lower bound 13, 71 nodes, 0.59 s
```

## Repository layout

```
src/        the BinPackingConflicts package
scripts/    command-line scripts and their environment
test/       test suite (runs with HiGHS)
instances/  instance format, test and synthetic instances
results/    benchmark results and their analysis
```

## Tests

```sh
julia --project -e 'import Pkg; Pkg.test()'
```

## License and citation

MIT License, see [LICENSE](LICENSE). To cite this software, see
[CITATION.cff](CITATION.cff).

## Techniques from the literature

The published techniques that the code uses, where they are, and their
sources (see [References](#references)):

- **Set-covering master and column generation** (Gilmore and Gomory, 1961),
  in the branch-and-price scheme for the BPPC of Elhedhli et al. (2011) and
  Sadykov and Vanderbeck (2013): the master selects bins that cover every
  item, and the pricing, a knapsack problem with conflicts, generates the
  bins. `src/master.jl`
- **Farley's bound** (Farley, 1990): z / (1 - c̄) bounds a node during column
  generation, so that it can be pruned before the LP converges.
  `src/master.jl`
- **Fractional knapsack bound** (Dantzig, 1957): the labelling pricing extends
  a partial bin only if the LP relaxation of the knapsack over the items that
  can still join it shows that it may lead to one of the cheapest columns.
  `src/pricing.jl`
- **Subset-row cuts** (Jepsen et al., 2008): cuts on triplets of items; the
  dominance rule of the labelling accounts for their duals. `src/cuts.jl`,
  `src/pricing.jl`
- **Ryan-Foster branching** (Ryan and Foster, 1981): on a pair of items, which
  are merged in one child and in conflict in the other, so the pricing
  problem keeps its structure. `src/branching.jl`
- **Lower bounds L1 and L2** (Martello and Toth, 1990). `src/bounds.jl`
- **First-fit decreasing with conflicts** (Johnson, 1974; Gendreau et al.,
  2004): an item never joins a bin that holds an item in conflict with it.
  `src/heuristics.jl`
- **Orderings by weight and number of conflicts** (after Muritiba et al.,
  2010): first fit in decreasing order of w_i/W + α d_i/(n - 1), for several
  α, where d_i is the number of conflicts of item i. `src/heuristics.jl`
- **DSatur rule** (Brélaz, 1979), from graph coloring: the next item is the
  one that fits in the fewest open bins. `src/heuristics.jl`
- **Restricted master heuristic** (Joncour et al., 2010): the master of the
  root over its columns, solved as a MIP (off by default). `src/heuristics.jl`
- **Diving with column generation and limited discrepancy search** (Joncour
  et al., 2010; Sadykov et al., 2019): fix the column of largest value,
  re-solve the LP of the items left by column generation, and repeat; with
  discrepancies, other columns are tried in the first steps. `src/diving.jl`

The other components are standard techniques without a single source: the
labelling with one bucket per last item and its dominance rule, the heuristic
pricing with few labels per bucket, the selection of the cheapest columns,
the randomized best-fit restarts, the local search that empties bins, the
rounding of LP solutions, the columns of small reduced cost passed to the
children of a node, and the rule that stops separating cuts when they cannot
raise the bound.

## References

- Brélaz, D. (1979). New methods to color the vertices of a graph.
  *Communications of the ACM*, 22(4), 251–256.
- Dantzig, G. B. (1957). Discrete-variable extremum problems. *Operations
  Research*, 5(2), 266–288.
- Elhedhli, S., Li, L., Gzara, M., Naoum-Sawaya, J. (2011). A branch-and-price
  algorithm for the bin packing problem with conflicts. *INFORMS Journal on
  Computing*, 23(3), 404–415.
- Farley, A. A. (1990). A note on bounding a class of linear programming
  problems, including cutting stock problems. *Operations Research*, 38(5),
  922–923.
- Gendreau, M., Laporte, G., Semet, F. (2004). Heuristics and lower bounds for
  the bin packing problem with conflicts. *Computers & Operations Research*,
  31(3), 347–358.
- Gilmore, P. C., Gomory, R. E. (1961). A linear programming approach to the
  cutting-stock problem. *Operations Research*, 9(6), 849–859.
- Jepsen, M., Petersen, B., Spoorendonk, S., Pisinger, D. (2008). Subset-row
  inequalities applied to the vehicle-routing problem with time windows.
  *Operations Research*, 56(2), 497–511.
- Johnson, D. S. (1974). Fast algorithms for bin packing. *Journal of
  Computer and System Sciences*, 8(3), 272–314.
- Joncour, C., Michel, S., Sadykov, R., Sverdlov, D., Vanderbeck, F. (2010).
  Column generation based primal heuristics. *Electronic Notes in Discrete
  Mathematics*, 36, 695–702.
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
- Sadykov, R., Vanderbeck, F., Pessoa, A., Tahiri, I., Uchoa, E. (2019).
  Primal heuristics for branch and price: the assets of diving methods.
  *INFORMS Journal on Computing*, 31(2), 251–267.
