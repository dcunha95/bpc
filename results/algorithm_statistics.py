# /// script
# requires-python = ">=3.10"
# dependencies = ["pandas", "plotly"]
# ///
"""Statistics of a benchmark run on the Elhedhli instances.

    uv run results/algorithm_statistics.py [CSV]

CSV is a `results.csv` written by `scripts/benchmark.jl`, or a `times.csv` in
the older format (default: `results/Elhedhli_gurobi/times.csv`). The tables are
printed; run the `# %%` cells in an interactive window to see the plot too.
"""

# %%

import sys
from pathlib import Path

import pandas as pd
import plotly.express as px

try:
    HERE = Path(__file__).resolve().parent
except NameError:  # interactive window
    HERE = Path.cwd()

# interactive windows pass their own arguments, so only look for a CSV file
arguments = [a for a in sys.argv[1:] if a.endswith(".csv")]
CSV_FILE = Path(arguments[0]) if arguments else HERE / "Elhedhli_gurobi" / "times.csv"

# instance names are BPWC_<class>_<density>_<number>
SETS = {1: "u120", 2: "u250", 3: "u500", 5: "t60", 6: "t120", 7: "t249"}


def read_results(path):
    """Results of a run, in either CSV format, with the instance set and density."""
    with open(path) as file:
        header = file.readline()
    if header.startswith("instance,"):
        df = pd.read_csv(path)
        df["optimal"] = df["status"] == "optimal"
    else:  # older format: instance, optimal (1/0), time
        df = pd.read_csv(path, header=None, names=["instance", "optimal", "time"], skipinitialspace=True)
        df["optimal"] = df["optimal"] == 1
    parts = df["instance"].str.extract(r"^BPWC_(\d+)_(\d+)_\d+$").astype(float)
    df["set"] = parts[0].map(SETS)
    df["density"] = parts[1] * 10
    return df


df = read_results(CSV_FILE)
print(f"{CSV_FILE}: {len(df)} instances\n")

# %% instances solved to optimality and mean time, by set and density

summary = df.groupby(["set", "density"]).agg(
    instances=("instance", "count"), optimal=("optimal", "sum"), mean_time=("time", "mean"))
print(summary.to_string(float_format=lambda x: f"{x:.1f}"), "\n")

# %% gaps and root statistics (results.csv only)

if "lower_bound" in df:
    df["gap"] = (df["bins"] - df["lower_bound"]) / df["bins"]
    df["root_gap"] = (df["bins"] - df["root_lower_bound"]) / df["bins"]
    statistics = df.groupby(["set", "density"]).agg(
        gap=("gap", "mean"), root_gap=("root_gap", "mean"), nodes=("nodes", "mean"),
        root_time=("root_time", "mean"), root_cuts=("root_cuts", "mean"))
    print(statistics.to_string(float_format=lambda x: f"{x:.3f}"), "\n")

# %% time of the u120 instances solved to optimality

figure = px.histogram(df[df["optimal"] & (df["set"] == "u120")], x="time", nbins=40,
                      title="u120 instances solved to optimality")
figure
