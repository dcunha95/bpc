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

## Benchmark sets

The benchmark sets of the literature are not included. Put each set in its own
folder, e.g. `instances/Elhedhli/`, and solve it with `scripts/benchmark.jl`.
The folders `biginterval`, `Elhedhli`, `Malaguti`, `sadykov1` and `sadykov2`
are git-ignored.

In the Elhedhli set, `BPWC_c_d_i.txt` is instance `i` of class `c`
(1: u120, 2: u250, 3: u500, 5: t60, 6: t120, 7: t249) with a conflict graph
of density `d`×10%.
