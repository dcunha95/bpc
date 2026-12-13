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

Instances made to see how the code behaves as bins hold more items. In
`F_n_d.txt`, `F` is the family, `n` the number of items, and each pair of
items conflicts with probability `d`×10%, independently of the others.

| family | capacity | weights                                     | items per bin |
|--------|---------:|---------------------------------------------|--------------:|
| `T`    |    1 000 | `n`/3 triplets that each fill a bin exactly |             3 |
| `B10`  |   10 000 | uniform in 200..1 800                       |      about 10 |
| `B20`  |   10 000 | uniform in 100..900                         |      about 20 |

A triplet is `a` in 380..490, `b` in 250..750−`a` and `c` = 1000−`a`−`b`, so
every weight lies in 250..490. Without conflicts, a `T` instance fits in
exactly `n`/3 full bins.

The optimum of each instance, or its bounds when the gap stays open. Results
of `scripts/benchmark.jl` with CPLEX, one thread and 60 s per instance, at
commit `cbdad77`. Every instance not marked open is solved at the root, in
under a second except `B10_120_1`.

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
