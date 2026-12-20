# Group01 Graph Capstone: Graph Analytics & Network Optimization Engine

**CS 250: Data Structures and Algorithms (3+1) | Assignment 3**
National University of Sciences & Technology (NUST), SEECS, Department of Computing
BSCS-15BC | Fall 2026 | Instructor: Dr. Qaiser Riaz

A header-only **C++17** graph analytics engine for a "Smart City" transit and utility network. It implements the core graph algorithms (traversal, shortest paths, minimum spanning tree, maximum flow, strongly connected components), benchmarks them empirically on random graphs from 1,000 to 100,000 vertices, and compares the measured runtimes against their theoretical Big-O bounds.

---

## Table of Contents

1. [Features](#features)
2. [Project Structure](#project-structure)
3. [Architecture](#architecture)
4. [Algorithm Inventory](#algorithm-inventory)
5. [Requirements](#requirements)
6. [Build and Run](#build-and-run)
7. [Input File Format](#input-file-format)
8. [API Quick Reference](#api-quick-reference)
9. [Benchmarking (Task 4)](#benchmarking-task-4)
10. [Unit Tests](#unit-tests)
11. [Datasets](#datasets)
12. [Technical Report](#technical-report)
13. [Known Limitations](#known-limitations)
14. [Team](#team)

---

## Features

- **Graph core** with adjacency-list storage, directed/undirected support, edge weights *and* capacities on a single `Edge` record, vertex validation, file loading, and an adjacency-matrix export for dense graphs.
- **BFS** shortest hop distance with a full-graph **bipartite check**.
- **Dijkstra** (binary min-heap, lazy deletion) and **Bellman-Ford** (early exit, negative-cycle detection), both with path reconstruction.
- **A\*** search with a Euclidean heuristic using vertex coordinates (Task 3).
- **Kruskal MST** with a Disjoint Set Union (path compression + union by rank).
- **Edmonds-Karp max flow** with **min-cut** extraction (Task 1).
- **Kosaraju SCC** (iterative, no recursion) that also reports dead-end stations and trap components (Task 2).
- **Benchmark harness** that runs every algorithm across 5 scales and 2 densities, exports a CSV, and cross-checks Dijkstra against Bellman-Ford.
- **Plotting script** that overlays measured runtimes on theoretical Big-O curves.
- STL containers only, with no raw `new`/`delete`.

---

## Project Structure

```
Group01_GraphCapstone/
├── Makefile                      # build, test, benchmark, plots, clean
├── README.md
├── include/
│   ├── Graph.hpp                 # Module A: core graph, BFS, bipartite check, file loader
│   ├── ShortestPath.hpp          # Module B: Dijkstra, Bellman-Ford, A*
│   ├── NetworkOpt.hpp            # Module C: DSU, Kruskal MST, Edmonds-Karp max flow / min cut
│   └── DagAnalytics.hpp          # Module D: Kosaraju SCC, dead ends, trap components
├── src/
│   ├── main.cpp                  # demo + benchmark CLI
│   ├── unit_tests.cpp            # Edmonds-Karp unit tests
│   └── plot_benchmarks.py        # matplotlib plots vs. theoretical Big-O
├── data/
│   ├── city_transit.txt          # 50-vertex, 63-edge sample network (edge list)
│   ├── city_transit_coords.txt   # (x, y) km coordinates for each vertex (for A*)
│   └── benchmark_results.csv     # 60 benchmark measurements
└── report/
    └── Group01_Technical_Report.pdf
```

---

## Architecture

Everything depends on one small core, `Graph.hpp`. The three algorithm headers are independent of each other, so each can be tested and benchmarked in isolation.

```
                    ┌──────────────┐
                    │  Graph.hpp   │  Module A
                    └──────┬───────┘
        ┌──────────────────┼───────────────────┐
        ▼                  ▼                   ▼
┌────────────────┐ ┌────────────────┐ ┌─────────────────┐
│ShortestPath.hpp│ │ NetworkOpt.hpp │ │ DagAnalytics.hpp│
│   Module B     │ │   Module C     │ │    Module D     │
└────────────────┘ └────────────────┘ └─────────────────┘
        └──────────────────┬───────────────────┘
                           ▼
              main.cpp  /  unit_tests.cpp
```

**Design decisions**

| Decision | Reason |
|---|---|
| Adjacency list by default | O(V + E) space makes the 100,000-vertex / ~2M-edge dense benchmark feasible. A matrix would need 10¹⁰ cells. |
| Single `Edge` struct (`to`, `weight`, `capacity`) | The same graph instance feeds every algorithm without conversion. |
| Static algorithm functions returning plain result structs | No hidden state, so benchmarks are repeatable and tests are simple. |
| Seeded `std::mt19937` (seed 42) | Every benchmark graph can be regenerated exactly. |
| Iterative DFS in Kosaraju | Avoids stack overflow on large graphs. |
| `isDense()` helper | Returns true when `E * 4 > V²`, so callers can switch to `toAdjacencyMatrix()`. |

---

## Algorithm Inventory

| Algorithm | Module | Core data structure | Time | Space |
|---|---|---|---|---|
| BFS + bipartite check | A | FIFO queue, colour array | O(V + E) | O(V) |
| Dijkstra (lazy deletion) | B | Binary min-heap | O((V + E) log V) | O(V + E) |
| Bellman-Ford | B | Distance array, early exit | O(VE) worst case | O(V) |
| A\* (Task 3) | B | Min-heap keyed on g + h | O((V + E) log V) worst case | O(V + E) |
| Kruskal MST | C | Sorted edge list + DSU | O(E log E) | O(V + E) |
| Edmonds-Karp (Task 1) | C | Residual graph + BFS | O(VE²) worst case | O(V + E) |
| Kosaraju SCC (Task 2) | D | Two DFS passes + transpose | O(V + E) | O(V + E) |

**Notes on each algorithm**

- **Dijkstra** throws `std::logic_error` on negative weights. Stale heap entries are skipped on pop instead of using decrease-key. `PathResult::poppedStates` counts heap pops for comparison with A\*.
- **Bellman-Ford** relaxes up to V − 1 rounds, exits early when nothing changes, then runs one extra round to flag a reachable negative cycle (`hasNegativeCycle`).
- **A\*** uses Euclidean distance from vertex coordinates (`Graph::setCoords`) as an admissible heuristic and stops as soon as the target is closed.
- **Kruskal** requires an undirected graph (throws otherwise) and reports `isConnected`, so a disconnected graph yields a spanning forest with `isConnected == false`.
- **Edmonds-Karp** builds a residual graph from edge `capacity`, skips zero-capacity edges and self-loops, and returns the max flow plus the min-cut edges (those leaving the set still reachable from the source in the final residual graph).
- **Kosaraju** requires a directed graph. Besides component IDs and sizes, it flags *dead-end stations* (out-degree 0) and *trap components* (an SCC with no outgoing edge, when more than one SCC exists).

---

## Requirements

- A C++17 compiler (`g++` is the default in the Makefile; Clang also works)
- `make`
- *Optional, for plots only:* Python 3 with `matplotlib`, `numpy`, `pandas`

```bash
pip install matplotlib numpy pandas
```

---

## Build and Run

All commands are run from the `Group01_GraphCapstone/` directory.

```bash
make              # builds ./main and ./unit_tests
make test         # builds and runs the unit tests
make benchmark    # runs the full benchmark suite -> data/benchmark_results.csv
make clean        # removes the compiled binaries
```

Compiler flags: `-std=c++17 -O2 -Wall -Wextra -Iinclude`

### Demo mode

```bash
./main
```

Runs a hand-built 6-station verification network and a 50,000-vertex / 250,000-edge synthetic graph. Sample output:

```
=== Smart City Graph Analytics Engine (C++17) ===

[Dijkstra] Shortest distance 0 -> 5: 14 km | Path: 0 -> 2 -> 1 -> 3 -> 4 -> 5
[Kruskal MST] Total Fiber Backbone Cost: $14M | Connected: Yes

Generating synthetic benchmark graph (V=50000, E=250000)...
[Benchmark] Dijkstra Execution Time : 23.66 ms
[Benchmark] Kruskal MST Execution Time: 26.68 ms
[Edmonds-Karp] Max Passenger Throughput (0 -> 5): 90
[Min-Cut Bottleneck Edges]:
  0 -> 1 (capacity: 50)
  0 -> 2 (capacity: 40)
```

(Timings vary by machine.)

### Benchmark mode

```bash
./main --benchmark [--out FILE] [--trials N] [--max-v N]
```

| Option | Default | Meaning |
|---|---|---|
| `--out FILE` | `data/benchmark_results.csv` | CSV output path |
| `--trials N` | `5` | Trials per configuration (median is reported) |
| `--max-v N` | `100000` | Skip scales larger than N (useful for a quick run) |

Quick sanity run:

```bash
./main --benchmark --max-v 10000 --trials 3 --out /tmp/quick.csv
```

---

## Input File Format

Graphs are loaded with `Graph::loadFromFile(path)`.

```
<V> <E> <isDirected: 0|1>
<u> <v> <weight> <capacity>      # repeated E times
```

Example (`data/city_transit.txt`, first lines):

```
50 63 0
0 1 7.61 24
0 11 14.00 61
1 11 12.14 78
```

This means 50 vertices, 63 edges, undirected; edge 0–1 has weight 7.61 and capacity 24. The loader throws `std::runtime_error` on a missing file, a malformed header, or a malformed edge line.

Vertex coordinates (for A\*) are stored separately in `data/city_transit_coords.txt` as `id x_km y_km` per line (lines starting with `#` are comments). Apply them with `g.setCoords(id, x, y)`.

---

## API Quick Reference

```cpp
#include "Graph.hpp"
#include "ShortestPath.hpp"
#include "NetworkOpt.hpp"
#include "DagAnalytics.hpp"

Graph g = Graph::loadFromFile("data/city_transit.txt");
// or build manually:
Graph h(6, /*isDirected=*/false);
h.addEdge(0, 1, /*weight=*/4.5, /*capacity=*/50);

// BFS hop distances + bipartite check
auto [hops, isBipartite] = g.bfsAndBipartiteCheck(0);

// Shortest paths
PathResult dj = ShortestPathEngine::dijkstra(g, 0);
PathResult bf = ShortestPathEngine::bellmanFord(g, 0);
PathResult as = ShortestPathEngine::aStar(g, 0, 49);   // needs setCoords() on every vertex
std::vector<int> path = dj.reconstructPath(49);        // empty if unreachable

// Minimum spanning tree (undirected only)
MSTResult mst = NetworkOptimizer::computeKruskalMST(g);
// mst.totalCost, mst.mstEdges, mst.isConnected

// Max flow + min cut
MaxFlowResult flow = NetworkOptimizer::computeEdmondsKarp(g, /*source=*/0, /*sink=*/5);
// flow.maxFlow, flow.minCutEdges, flow.reachableInResidual

// Strongly connected components (directed only)
SCCResult scc = DagAnalytics::kosarajuSCC(directedGraph);
// scc.numSCCs, scc.largestSize, scc.componentId, scc.deadEndStations, scc.trapComponents
```

**Error handling**

| Condition | Exception |
|---|---|
| Vertex index out of range | `std::out_of_range` |
| Non-positive vertex count | `std::invalid_argument` |
| Negative weight in Dijkstra / A\* | `std::logic_error` |
| Kruskal on a directed graph, Kosaraju on an undirected graph | `std::logic_error` |
| Edmonds-Karp with source == sink or negative capacity | `std::invalid_argument` |

---

## Benchmarking (Task 4)

**Methodology**

- **Scales:** V = 1,000; 5,000; 10,000; 50,000; 100,000
- **Topologies:** sparse (E = 3V) and dense (E = 20V)
- **Graphs:** random, seeded (`mt19937`, seed 42), weights in [1, 100], capacities in [10, 100]; self-loops are skipped, so the realised edge count is marginally below target
- **Trials:** 5 per configuration, timed with `std::chrono::steady_clock`; median reported
- **Algorithms:** BFS, Dijkstra, Bellman-Ford, Kruskal, Edmonds-Karp (undirected graph, sink = vertex farthest from the source), Kosaraju (directed graph)
- **Correctness check:** Dijkstra and Bellman-Ford distance sums are compared on every configuration, and a `[WARN]` is printed on disagreement

That gives 6 algorithms × 5 scales × 2 topologies = **60 measurements**.

**CSV columns** (`data/benchmark_results.csv`)

```
algorithm, complexity, topology, V, E_target, E_actual, trials,
mean_ms, median_ms, min_ms, max_ms, stddev_ms, result
```

`result` is a deterministic scalar (for example the number of reached vertices, a distance sum, the MST cost, or the max flow) that serves as a sanity check and keeps the timed work observable.

**Plotting**

```bash
python3 src/plot_benchmarks.py data/benchmark_results.csv report/plots
```

Outputs in `report/plots/`:

| File | Content |
|---|---|
| `runtime_vs_bigO.png` | One panel per algorithm: measured runtime vs. theoretical curve |
| `bound_tightness.png` | Measured time ÷ bound, normalised at V = 1,000 |
| `all_algorithms.png` | All algorithms on shared axes |
| `scaling_exponents.csv` | Empirical log-log slope vs. the bound's slope |

For tight bounds (BFS, Dijkstra, Kruskal, Kosaraju) the constant factor is least-squares fitted in log space. For loose worst-case bounds (Bellman-Ford, Edmonds-Karp) it is anchored at V = 1,000, to show how fast the worst case *would* grow compared with what was observed.

**Key findings** (from the technical report)

- Kruskal tracks its bound most closely (fitted exponent ≈ 1.11 against a bound exponent of 1.08–1.10).
- BFS and Kosaraju are not perfectly linear in practice (exponents ≈ 1.20–1.34), which the report attributes to cache and memory-hierarchy effects. Hardware counters were not profiled to confirm this.
- Bellman-Ford and Edmonds-Karp run far below their worst-case bounds on random graphs, because O(VE) and O(VE²) describe adversarial inputs.
- Cost ranking at V = 100,000, dense: BFS (~51 ms) < Dijkstra (~76 ms) < Kruskal (~185 ms) < Bellman-Ford (~220 ms) ≈ Kosaraju (~224 ms) ≪ Edmonds-Karp (~3,979 ms).
- Dijkstra and Bellman-Ford produced identical distance checksums in all 10 configurations.

---

## Unit Tests

```bash
make test
```

`src/unit_tests.cpp` currently covers **Edmonds-Karp** (including a CLRS-style flow network with expected max flow 23). Expected output:

```
Running Edmonds-Karp Unit Tests...
[PASS] All Edmonds-Karp unit tests passed!
```

---

## Datasets

| File | Description |
|---|---|
| `data/city_transit.txt` | 50-vertex, 63-edge undirected city transit network with weights and capacities |
| `data/city_transit_coords.txt` | Planar (x, y) coordinates in km for the 50 vertices, used as the A\* heuristic input |
| `data/benchmark_results.csv` | Output of the 60-case benchmark suite |

---

## Technical Report

The full write-up is in [`report/Group01_Technical_Report.pdf`](report/Group01_Technical_Report.pdf). It covers:

1. Executive summary
2. System architecture (module and type diagrams)
3. Algorithm inventory and theoretical complexity
4. Empirical methodology
5. Results
6. Analysis per algorithm
7. Limitations and conclusions

---

## Known Limitations

- `DagAnalytics.hpp` has a stale comment mentioning Kahn's topological sort, but only Kosaraju SCC is implemented in code.
- `main.cpp` does not currently load `data/city_transit.txt` or demonstrate A\* and Kosaraju. These are exercised through the API and the benchmark harness only (A\* is not part of the benchmark).
- Unit tests cover Edmonds-Karp only. There are no automated tests yet for BFS, Dijkstra, Bellman-Ford, A\*, Kruskal or Kosaraju.
- The Makefile `plots` target and the comment block in `main.cpp` point at `report/plot_benchmarks.py`, but the script lives at `src/plot_benchmarks.py`. Run it with the path shown above, or update the Makefile.
- Random graph generation can produce parallel edges and disconnected graphs, so "reached vertices" may be below V.

---

## Team

**Group 01**, BSCS-15BC, SEECS, NUST

Muhammad Awais Khalil 
Waleed Ahmed 
Abdul Rahman
Abdur Rahman

Repository: <https://github.com/MuhammadAwaisKhalil/DSA-Assignment-3>
