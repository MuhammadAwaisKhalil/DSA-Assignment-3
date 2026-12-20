#include <iostream>
#include <chrono>
#include <random>
#include <iomanip>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include "Graph.hpp"
#include "ShortestPath.hpp"
#include "NetworkOpt.hpp"
#include "DagAnalytics.hpp"

Graph generateRandomGraph(int V, int E, bool directed, double maxWeight, unsigned int seed = 42) {
    Graph g(V, directed);
    std::mt19937 rng(seed);
    std::uniform_int_distribution<int> vertDist(0, V - 1);
    std::uniform_real_distribution<double> weightDist(1.0, maxWeight);
    std::uniform_int_distribution<int> capDist(10, 100);

    for (int i = 0; i < E; ++i) {
        int u = vertDist(rng);
        int v = vertDist(rng);
        if (u != v) {
            g.addEdge(u, v, weightDist(rng), capDist(rng));
        }
    }
    return g;
}

// =====================================================================================
// Task 4: Empirical Scaling & Complexity Analysis
// -------------------------------------------------------------------------------------
// Runs every algorithm on deterministic random graphs (std::mt19937, fixed seed) at
//   V = {1,000; 5,000; 10,000; 50,000; 100,000}
//   sparse: E = 3V   |   dense: E = 20V
// Each (algorithm, topology, V) case is timed over several trials with a monotonic
// clock; summary statistics are exported to a CSV that report/plot_benchmarks.py plots
// against the theoretical Big-O bounds.
// =====================================================================================
namespace bench {

struct Stats {
    double mean = 0.0, median = 0.0, min = 0.0, max = 0.0, stddev = 0.0;
};

Stats summarize(std::vector<double> ms) {
    std::sort(ms.begin(), ms.end());
    const std::size_t n = ms.size();
    Stats s;
    s.min = ms.front();
    s.max = ms.back();
    s.median = (n % 2 == 1) ? ms[n / 2] : 0.5 * (ms[n / 2 - 1] + ms[n / 2]);
    s.mean = std::accumulate(ms.begin(), ms.end(), 0.0) / static_cast<double>(n);
    double sq = 0.0;
    for (double x : ms) sq += (x - s.mean) * (x - s.mean);
    s.stddev = (n > 1) ? std::sqrt(sq / static_cast<double>(n - 1)) : 0.0;
    return s;
}

class Recorder {
public:
    explicit Recorder(const std::string& path) : out_(path) {
        if (!out_.is_open()) {
            throw std::runtime_error("Cannot open benchmark output file: " + path);
        }
        out_ << "algorithm,complexity,topology,V,E_target,E_actual,trials,"
                "mean_ms,median_ms,min_ms,max_ms,stddev_ms,result\n";
    }

    // work()   : the timed region (writes its output into captured variables)
    // metric() : evaluated once, after timing, on that output (a deterministic scalar
    //            that doubles as a sanity check and keeps the work observable)
    template <typename Work, typename Metric>
    double run(const std::string& algo, const std::string& bigO, const std::string& topo,
               int V, int eTarget, int eActual, int trials, Work work, Metric metric) {
        std::vector<double> ms;
        ms.reserve(static_cast<std::size_t>(trials));
        for (int t = 0; t < trials; ++t) {
            const auto t0 = std::chrono::steady_clock::now();
            work();
            const auto t1 = std::chrono::steady_clock::now();
            ms.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
        }
        const Stats s = summarize(ms);
        const double result = metric();

        out_ << algo << ',' << bigO << ',' << topo << ',' << V << ',' << eTarget << ','
             << eActual << ',' << trials << std::fixed << std::setprecision(4) << ','
             << s.mean << ',' << s.median << ',' << s.min << ',' << s.max << ','
             << s.stddev << ',' << std::defaultfloat << std::setprecision(12) << result
             << '\n';
        out_.flush();

        std::cout << std::left << std::setw(14) << algo << std::setw(8) << topo
                  << std::right << std::setw(8) << V << std::setw(10) << eActual
                  << std::fixed << std::setprecision(3) << std::setw(12) << s.median
                  << " ms (min " << s.min << ", sd " << s.stddev << ")\n";
        std::cout.unsetf(std::ios::floatfield);
        return result;
    }

private:
    std::ofstream out_;
};

void runScalingBenchmarks(const std::string& csvPath, int trials, int maxV) {
    const int scales[] = {1000, 5000, 10000, 50000, 100000};
    struct Topology { const char* name; int edgesPerVertex; };
    const Topology topologies[] = {{"sparse", 3}, {"dense", 20}};
    const unsigned int seed = 42;

    Recorder rec(csvPath);
    std::cout << "=== Task 4: Empirical Scaling Benchmarks (" << trials
              << " trials per case, median reported) ===\n";
    std::cout << std::left << std::setw(14) << "algorithm" << std::setw(8) << "topo"
              << std::right << std::setw(8) << "V" << std::setw(10) << "E"
              << std::setw(15) << "median" << "\n";

    for (const auto& topo : topologies) {
        for (int V : scales) {
            if (V > maxV) continue;
            const int E = topo.edgesPerVertex * V;

            // ---------- Undirected weighted graph (BFS, Dijkstra, Bellman-Ford, MST, flow)
            {
                Graph g = generateRandomGraph(V, E, false, 100.0, seed);
                const int Eact = g.getNumEdges();

                std::pair<std::vector<int>, bool> bfs;
                rec.run("BFS", "O(V+E)", topo.name, V, E, Eact, trials,
                        [&] { bfs = g.bfsAndBipartiteCheck(0); },
                        [&] {
                            return static_cast<double>(std::count_if(
                                bfs.first.begin(), bfs.first.end(),
                                [](int d) { return d >= 0; }));
                        });

                // Flow sink = vertex farthest (in hops) from the source, so that the
                // max-flow query is always non-trivial (source 0 can reach it).
                int sink = 0;
                for (int v = 0; v < V; ++v) {
                    if (bfs.first[v] > bfs.first[sink]) sink = v;
                }

                auto finiteSum = [](const PathResult& r) {
                    double sum = 0.0;
                    for (double d : r.distances) {
                        if (std::isfinite(d)) sum += d;
                    }
                    return sum;
                };

                PathResult dj;
                const double djSum = rec.run(
                    "Dijkstra", "O((V+E) log V)", topo.name, V, E, Eact, trials,
                    [&] { dj = ShortestPathEngine::dijkstra(g, 0); },
                    [&] { return finiteSum(dj); });

                PathResult bf;
                const double bfSum = rec.run(
                    "BellmanFord", "O(VE)", topo.name, V, E, Eact, trials,
                    [&] { bf = ShortestPathEngine::bellmanFord(g, 0); },
                    [&] { return finiteSum(bf); });

                // Correctness cross-check: both algorithms must agree on all distances.
                if (bf.hasNegativeCycle ||
                    std::fabs(djSum - bfSum) > 1e-6 * std::max(1.0, std::fabs(djSum))) {
                    std::cerr << "[WARN] Dijkstra/Bellman-Ford disagree at V=" << V << " ("
                              << topo.name << "): " << djSum << " vs " << bfSum << "\n";
                }

                MSTResult mst;
                rec.run("Kruskal", "O(E log E)", topo.name, V, E, Eact, trials,
                        [&] { mst = NetworkOptimizer::computeKruskalMST(g); },
                        [&] { return mst.totalCost; });

                MaxFlowResult flow;
                rec.run("EdmondsKarp", "O(VE^2)", topo.name, V, E, Eact, trials,
                        [&] { flow = NetworkOptimizer::computeEdmondsKarp(g, 0, sink); },
                        [&] { return static_cast<double>(flow.maxFlow); });
            }

            // ---------- Directed graph (Kosaraju SCC)
            {
                Graph gd = generateRandomGraph(V, E, true, 100.0, seed);
                const int Eact = gd.getNumEdges();
                SCCResult scc;
                rec.run("Kosaraju", "O(V+E)", topo.name, V, E, Eact, trials,
                        [&] { scc = DagAnalytics::kosarajuSCC(gd); },
                        [&] { return static_cast<double>(scc.numSCCs); });
            }
        }
    }
    std::cout << "\nResults written to " << csvPath << "\n";
}

int runBenchmarkCli(int argc, char** argv) {
    std::string out = "data/benchmark_results.csv";
    int trials = 5;
    int maxV = 100000;

    for (int i = 2; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--out" && i + 1 < argc) {
            out = argv[++i];
        } else if (arg == "--trials" && i + 1 < argc) {
            trials = std::atoi(argv[++i]);
        } else if (arg == "--max-v" && i + 1 < argc) {
            maxV = std::atoi(argv[++i]);
        } else {
            std::cerr << "Unknown or incomplete option: " << arg << "\n";
            return 1;
        }
    }
    if (trials < 1 || maxV < 1) {
        std::cerr << "--trials and --max-v must be positive integers.\n";
        return 1;
    }
    try {
        runScalingBenchmarks(out, trials, maxV);
    } catch (const std::exception& ex) {
        std::cerr << "Benchmark failed: " << ex.what() << "\n";
        return 1;
    }
    return 0;
}

}  // namespace bench

int main(int argc, char** argv) {
    // Usage:  ./main                                  -> demo + verification network
    //         ./main --benchmark [--out FILE] [--trials N] [--max-v N]   -> Task 4
    if (argc > 1) {
        if (std::string(argv[1]) == "--benchmark") {
            return bench::runBenchmarkCli(argc, argv);
        }
        std::cerr << "Usage: " << argv[0]
                  << " [--benchmark [--out FILE] [--trials N] [--max-v N]]\n";
        return 1;
    }
    std::cout << "=== Smart City Graph Analytics Engine (C++17) ===\n\n";

    // 1. Small Verification Network (6 Transit Hubs)
    Graph cityNet(6, false);
    cityNet.addEdge(0, 1, 4.5, 50);
    cityNet.addEdge(0, 2, 2.0, 40);
    cityNet.addEdge(1, 2, 1.5, 30);
    cityNet.addEdge(1, 3, 5.0, 45);
    cityNet.addEdge(2, 3, 8.0, 60);
    cityNet.addEdge(2, 4, 10.0, 35);
    cityNet.addEdge(3, 4, 2.5, 50);
    cityNet.addEdge(3, 5, 6.0, 40);
    cityNet.addEdge(4, 5, 3.0, 55);

    auto sp = ShortestPathEngine::dijkstra(cityNet, 0);
    auto path = sp.reconstructPath(5);
    std::cout << "[Dijkstra] Shortest distance 0 -> 5: " << sp.distances[5] << " km | Path: ";
    for (size_t i = 0; i < path.size(); ++i) {
        std::cout << path[i] << (i + 1 < path.size() ? " -> " : "\n");
    }

    auto mst = NetworkOptimizer::computeKruskalMST(cityNet);
    std::cout << "[Kruskal MST] Total Fiber Backbone Cost: $" << mst.totalCost
              << "M | Connected: " << (mst.isConnected ? "Yes" : "No") << "\n\n";

    // 2. Large-Scale Performance Benchmark (V = 50,000, E = 250,000)
    const int V_LARGE = 50000;
    const int E_LARGE = 250000;
    std::cout << "Generating synthetic benchmark graph (V=" << V_LARGE << ", E=" << E_LARGE << ")...\n";
    Graph largeGraph = generateRandomGraph(V_LARGE, E_LARGE, false, 100.0);

    auto t1 = std::chrono::high_resolution_clock::now();
    auto largeSP = ShortestPathEngine::dijkstra(largeGraph, 0);
    auto t2 = std::chrono::high_resolution_clock::now();
    double dijkstraMs = std::chrono::duration<double, std::milli>(t2 - t1).count();

    auto t3 = std::chrono::high_resolution_clock::now();
    auto largeMST = NetworkOptimizer::computeKruskalMST(largeGraph);
    auto t4 = std::chrono::high_resolution_clock::now();
    double kruskalMs = std::chrono::duration<double, std::milli>(t4 - t3).count();

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "[Benchmark] Dijkstra Execution Time : " << dijkstraMs << " ms\n";
    std::cout << "[Benchmark] Kruskal MST Execution Time: " << kruskalMs << " ms\n";

    // Task 1: Edmonds-Karp Maximum Flow (Station 0 -> Station 5)
    auto flowRes = NetworkOptimizer::computeEdmondsKarp(cityNet, 0, 5);
    std::cout << "[Edmonds-Karp] Max Passenger Throughput (0 -> 5): "
              << flowRes.maxFlow << "\n";
    std::cout << "[Min-Cut Bottleneck Edges]:\n";
    for (const auto& e : flowRes.minCutEdges) {
        std::cout << "  " << e.u << " -> " << e.v
                  << " (capacity: " << e.capacity << ")\n";
    }
    std::cout << "\n";

    return 0;
}