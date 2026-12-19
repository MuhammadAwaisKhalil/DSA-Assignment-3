#include <iostream>
#include <chrono>
#include <random>
#include <iomanip>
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

int main() {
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
