# Results

> **To do: re-run the benchmarks.** `Elhedhli_gurobi/` was produced in
> July 2024, before the fixes of December 2026: the instance reader dropped
> every conflict of the last item, and the pricing could stop column generation
> before convergence, so some instances were solved on fewer conflicts or with
> an invalid lower bound. Replace it with a new run, for instance:
>
> ```sh
> julia --project=scripts -t auto scripts/benchmark.jl instances/Elhedhli --time-limit 600
> uv run results/algorithm_statistics.py results/Elhedhli_cplex/results.csv
> ```

## Output of `scripts/benchmark.jl`

A run writes to `results/<instance folder>_<solver>/` (or to `--out`):

- `logs/<instance>.txt`: the log of the algorithm, the solution and its verification;
- `results.csv`: one line per instance, with the columns

| column | meaning |
|---|---|
| `instance`, `items`, `conflicts` | instance name and size |
| `bins`, `lower_bound` | number of bins of the best solution, and lower bound |
| `status` | `optimal`, `time_limit`, `node_limit`, `incomplete`, or `error` if the solve threw an error (see its log) |
| `time`, `nodes` | solving time (s) and nodes processed |
| `columns`, `cuts`, `cg_iterations` | columns generated, subset-row cuts added and column generation iterations, over all nodes |
| `root_lp_no_cuts`, `root_time_no_cuts`, `root_columns_no_cuts`, `root_iterations_no_cuts` | at the root, when column generation first converges, before cuts: LP value, time, columns and iterations |
| `root_lp`, `root_lower_bound`, `root_upper_bound`, `root_time`, `root_cuts`, `root_cut_rounds` | at the end of the root: LP value, lower bound, bins of the best solution, time, cuts and rounds of cuts |
| `root_heuristic_bins` | bins of the best solution found by the heuristics before column generation at the root |
| `feasible` | whether the solution passed `verify_solution` |
| `solver`, `threads` | LP solver and number of Julia threads |

Logs are large, so `logs/` folders are git-ignored; archive them (e.g. as
`logs.zip`) to keep them with the results.

## Contents

- `Elhedhli_gurobi/`: run of July 2024 on the Elhedhli instances (sets u120
  and u250) with Gurobi, 600 s per instance, by the code of that time (see the
  note above). `times.csv` has the older format `instance, optimal (1/0), time (s)`;
  `logs.zip` holds the instance logs.
- `algorithm_statistics.py`: statistics of a `results.csv` (or of the older
  `times.csv`) by instance set and conflict density.
