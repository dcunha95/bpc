# Instances

## File format

```
n W
1 w_1 c c c ...
2 w_2 c c c ...
...
n w_n
```

The first line holds the number of items `n` and the bin capacity `W`. Then
comes one line per item `j = 1, ..., n`: the item number, its weight `w_j`,
and the items in conflict with `j`. Each conflict is listed once, on the line
of its smaller item, so the line of item `n` holds no conflicts.
`read_instance` and `write_instance` read and write this format.
`read_instance` checks the file, and ignores conflicts with items above `n`,
so that a file can be cut to its first items (as `toy2.txt`).

## Test instances (`test/`)

| file             | items | capacity | conflicts | notes                                         |
|------------------|------:|---------:|----------:|-----------------------------------------------|
| `toy.txt`        |     8 |       10 |         2 | small example                                 |
| `toy2.txt`       |    20 |   10 000 |       118 | first 20 items of `BPWC_0_6_8.txt`; conflicts with items above 20 are ignored |
| `BPWC_0_6_8.txt` |    60 |   10 000 |     1 062 |                                               |
| `BPWC_2_7_2.txt` |   250 |   10 000 |    24 727 |                                               |

## Synthetic instances (`synthetic/`)

Random instances used to measure the code. The families differ in how many
items a bin holds; `R` is shaped like the test instances above.

| family | capacity | weights                                     | items per bin |
|--------|---------:|---------------------------------------------|--------------:|
| `T`    |    1 000 | `n`/3 triplets that each fill a bin exactly |             3 |
| `R`    |   10 000 | uniform in 500..2 500                       |       about 7 |
| `B10`  |   10 000 | uniform in 200..1 800                       |      about 10 |
| `B20`  |   10 000 | uniform in 100..900                         |      about 20 |

In `F_n_d.txt`, `F` is the family, `n` the number of items, and each pair of
items conflicts with probability `d`×10%, independently of the others. The
`R` family has three instances for each `n` and `d`, `R_n_d_1.txt` to
`R_n_d_3.txt`. A triplet of the `T` family is `a` in 380..490, `b` in
250..750−`a` and `c` = 1000−`a`−`b`, so every weight lies in 250..490, and
without conflicts a `T` instance fits in exactly `n`/3 full bins.

The tables give the optimum of each instance, or its bounds when the gap
stays open: results of `scripts/benchmark.jl` with CPLEX, one thread and 60 s
per instance, at commit `cbdad77`.

| `n` | `d` | `R_n_d_1` | `R_n_d_2` | `R_n_d_3` |
|----:|----:|----------:|----------:|----------:|
|  60 |   0 |        10 |        10 |         9 |
|  60 |   1 |        10 |        10 |        10 |
|  60 |   2 |        10 |         9 |        10 |
|  60 |   3 |         9 |         9 |        10 |
|  60 |   4 |        10 |        10 |         9 |
|  60 |   6 |        12 |        13 |        12 |
| 120 |   0 |        18 |        18 |        19 |
| 120 |   1 |        18 |        19 |        18 |
| 120 |   2 |        19 |        18 |        19 |
| 120 |   3 |        19 |        18 |        20 |
| 120 |   4 |        19 |        19 |        18 |
| 120 |   6 |     21–22 |     19–21 |        21 |
| 250 |   0 |        38 |        39 |        38 |
| 250 |   1 |        37 |        38 |        37 |
| 250 |   2 |        38 |        39 |        40 |
| 250 |   3 |        37 |        36 |        38 |
| 250 |   4 |        37 |        38 |        37 |
| 250 |   6 |     38–39 |     37–38 |     38–39 |

In the `R` family, 45 instances are solved at the root and four after
branching (`R_60_6_1`, `R_120_4_2`, `R_120_4_3` and `R_120_6_3`, the last in
53 s). The five ranges, all at 60% density, are the instances still open
after 60 s.

In the other families, every instance not marked open is solved at the root,
in under a second except `B10_120_1`.

| file            | items | conflicts | optimum | notes                                              |
|-----------------|------:|----------:|--------:|----------------------------------------------------|
| `T_60_0.txt`    |    60 |         0 |      20 |                                                    |
| `T_60_1.txt`    |    60 |       168 |      21 |                                                    |
| `T_60_3.txt`    |    60 |       513 |      21 |                                                    |
| `T_120_0.txt`   |   120 |         0 |      40 |                                                    |
| `T_120_1.txt`   |   120 |       732 |      40 |                                                    |
| `T_120_3.txt`   |   120 |     2 126 |      41 |                                                    |
| `B10_120_0.txt` |   120 |         0 |      12 |                                                    |
| `B10_120_1.txt` |   120 |       700 |      12 | 3.6 s; with `cuts=:on`, not solved in 60 s         |
| `B10_120_3.txt` |   120 |     2 154 |   13–15 | open: the root LP is not solved in 60 s            |
| `B20_120_0.txt` |   120 |         0 |       6 |                                                    |
| `B20_120_1.txt` |   120 |       670 |       6 |                                                    |
| `B20_120_3.txt` |   120 |     2 174 |    7–14 | open: the root LP is not solved in 60 s            |
| `B20_250_0.txt` |   250 |         0 |      13 |                                                    |
| `B20_250_1.txt` |   250 |     3 187 |   13–14 | open: the root LP takes 19 s                       |
| `B20_250_3.txt` |   250 |     9 319 |   13–24 | open: the root LP is not solved in 60 s            |

## Benchmark sets

The benchmark sets of the literature are not included. Put each set in its own
folder, e.g. `instances/Elhedhli/`, and solve it with `scripts/benchmark.jl`.
The folders `biginterval`, `Elhedhli`, `Malaguti`, `sadykov1` and `sadykov2`
are git-ignored.

In the Elhedhli set, `BPWC_c_d_i.txt` is instance `i` of class `c`
(1: u120, 2: u250, 3: u500, 5: t60, 6: t120, 7: t249) with a conflict graph
of density `d`×10%.
