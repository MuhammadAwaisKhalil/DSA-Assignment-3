#!/usr/bin/env python3
"""Task 4 - plot measured runtimes against theoretical Big-O bounds.

Usage (from the project root):
    python3 report/plot_benchmarks.py [data/benchmark_results.csv] [report/plots]

Produces in the output directory:
    runtime_vs_bigO.png     one panel per algorithm: measured vs theoretical curve
    bound_tightness.png     measured time / bound, normalised at V = 1,000
    all_algorithms.png      every algorithm's measured runtime on shared axes
    scaling_exponents.csv   empirical log-log slope vs the bound's slope

How the theoretical curve is drawn
    f(V, E) is the algorithm's Big-O expression evaluated with the *actual* V and E of
    each run, multiplied by one constant c (Big-O hides constants).
      * Tight bounds (BFS, Dijkstra, Kruskal, Kosaraju): c is the least-squares fit in
        log space, so the curve shows how well the *shape* matches the data.
      * Worst-case bounds that are loose on random graphs (Bellman-Ford O(VE),
        Edmonds-Karp O(VE^2)): c is anchored to the measurement at V = 1,000, so the
        curve shows how fast the worst case WOULD grow versus what was observed.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CSV = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data/benchmark_results.csv")
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("report/plots")
OUT.mkdir(parents=True, exist_ok=True)

# name -> (label, bound f(V, E), fit mode)
ALGOS = {
    "BFS":         ("BFS + bipartite check  O(V+E)",       lambda V, E: V + E,                 "fit"),
    "Dijkstra":    ("Dijkstra  O((V+E) log V)",            lambda V, E: (V + E) * np.log2(V),  "fit"),
    "BellmanFord": ("Bellman-Ford  O(VE) worst case",      lambda V, E: V * E,                 "anchor"),
    "Kruskal":     ("Kruskal MST  O(E log E)",             lambda V, E: E * np.log2(E),        "fit"),
    "EdmondsKarp": ("Edmonds-Karp  O(VE^2) worst case",    lambda V, E: V * E ** 2,            "anchor"),
    "Kosaraju":    ("Kosaraju SCC  O(V+E)",                lambda V, E: V + E,                 "fit"),
}
TOPO = {"sparse": ("tab:blue", "sparse (E = 3V)"), "dense": ("tab:red", "dense (E = 20V)")}

df = pd.read_csv(CSV)
missing = set(ALGOS) - set(df["algorithm"])
if missing:
    sys.exit(f"CSV is missing algorithms: {sorted(missing)}")


def series(algo, topo):
    d = df[(df.algorithm == algo) & (df.topology == topo)].sort_values("V")
    return d


def scaled_bound(d, f, mode):
    raw = f(d.V.to_numpy(float), d.E_actual.to_numpy(float))
    t = d.median_ms.to_numpy(float)
    if mode == "fit":
        c = np.exp(np.mean(np.log(t) - np.log(raw)))
    else:
        c = t[0] / raw[0]
    return c * raw


# ---------------------------------------------------------------- Figure 1: per algorithm
fig, axes = plt.subplots(2, 3, figsize=(16, 9))
for ax, (algo, (label, f, mode)) in zip(axes.ravel(), ALGOS.items()):
    for topo, (color, tlabel) in TOPO.items():
        d = series(algo, topo)
        ax.errorbar(d.V, d.median_ms,
                    yerr=[d.median_ms - d.min_ms, d.max_ms - d.median_ms],
                    fmt="o-", color=color, capsize=3, label=f"measured, {tlabel}")
        ax.plot(d.V, scaled_bound(d, f, mode), "--", color=color, alpha=0.85,
                label=(f"bound, {topo} (fitted)" if mode == "fit"
                       else f"bound, {topo} (anchored at V=1,000)"))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_title(label)
    ax.set_xlabel("V (vertices)")
    ax.set_ylabel("runtime (ms, median of trials)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper left")
fig.suptitle("Task 4: measured runtime vs theoretical Big-O bound "
             "(solid = measured with min-max bars, dashed = bound)", fontsize=13)
fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig(OUT / "runtime_vs_bigO.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------- Figure 2: tightness
fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
for ax, topo in zip(axes, TOPO):
    for algo, (label, f, _) in ALGOS.items():
        d = series(algo, topo)
        ratio = d.median_ms.to_numpy(float) / f(d.V.to_numpy(float), d.E_actual.to_numpy(float))
        ax.plot(d.V, ratio / ratio[0], "o-", label=label.split("  ")[0] + "  " + label.split("  ")[1])
    ax.axhline(1.0, color="k", lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_title(f"{TOPO[topo][1]}")
    ax.set_xlabel("V (vertices)")
    ax.grid(True, which="both", alpha=0.3)
axes[0].set_ylabel("(measured / bound), normalised to V = 1,000")
axes[1].legend(fontsize=8, loc="lower left")
fig.suptitle("Bound tightness: a flat line at 1 means the bound predicts the growth exactly; "
             "falling = growth is slower than the bound", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(OUT / "bound_tightness.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------- Figure 3: all algorithms
fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
for ax, topo in zip(axes, TOPO):
    for algo, (label, _, _) in ALGOS.items():
        d = series(algo, topo)
        ax.plot(d.V, d.median_ms, "o-", label=label.split("  ")[0])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_title(TOPO[topo][1])
    ax.set_xlabel("V (vertices)")
    ax.grid(True, which="both", alpha=0.3)
axes[0].set_ylabel("runtime (ms, median of trials)")
axes[0].legend(fontsize=8)
fig.suptitle("Measured runtime of every algorithm", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(OUT / "all_algorithms.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------- exponents table
rows = []
for algo, (label, f, _) in ALGOS.items():
    for topo in TOPO:
        d = series(algo, topo)
        lv = np.log(d.V.to_numpy(float))
        emp = np.polyfit(lv, np.log(d.median_ms.to_numpy(float)), 1)[0]
        thy = np.polyfit(lv, np.log(f(d.V.to_numpy(float), d.E_actual.to_numpy(float))), 1)[0]
        rows.append({"algorithm": algo, "topology": topo,
                     "complexity": d.complexity.iloc[0],
                     "empirical_exponent": round(emp, 3),
                     "bound_exponent": round(thy, 3)})
pd.DataFrame(rows).to_csv(OUT / "scaling_exponents.csv", index=False)
print(pd.DataFrame(rows).to_string(index=False))
print(f"\nPlots written to {OUT}/")
