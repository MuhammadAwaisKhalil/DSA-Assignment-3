#include <cassert>
#include <iostream>
#include <stdexcept>

#include "Graph.hpp"
#include "NetworkOpt.hpp"

void testEdmondsKarp() {
  std::cout << "Running Edmonds-Karp Unit Tests...\n";

  // 1. Standard directed flow network (CLRS-style)

  // Expected max flow from 0 -> 5 is 23

  {
    Graph g(6, true);

    g.addEdge(0, 1, 1.0, 16);

    g.addEdge(0, 2, 1.0, 13);

    g.addEdge(1, 2, 1.0, 10);

    g.addEdge(1, 3, 1.0, 12);

    g.addEdge(2, 1, 1.0, 4);

    g.addEdge(2, 4, 1.0, 14);

    g.addEdge(3, 2, 1.0, 9);

    g.addEdge(3, 5, 1.0, 20);

    g.addEdge(4, 3, 1.0, 7);

    g.addEdge(4, 5, 1.0, 4);

    auto res = NetworkOptimizer::computeEdmondsKarp(g, 0, 5);

    assert(res.maxFlow == 23);

    // Verify Max-Flow Min-Cut Theorem: sum of min-cut capacities == maxFlow

    int cutSum = 0;

    for (const auto& e : res.minCutEdges) {
      assert(res.reachableInResidual[e.u] && !res.reachableInResidual[e.v]);

      cutSum += e.capacity;
    }

    assert(cutSum == res.maxFlow);
  }

  // 2. Undirected transit network (same as cityNet in main.cpp)

  {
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

    auto res = NetworkOptimizer::computeEdmondsKarp(cityNet, 0, 5);

    assert(res.maxFlow == 90);

    int cutSum = 0;

    for (const auto& e : res.minCutEdges) {
      cutSum += e.capacity;
    }

    assert(cutSum == 90);
  }

  // 3. Disconnected source and sink -> max flow must be 0

  {
    Graph g(4, true);

    g.addEdge(0, 1, 1.0, 10);

    g.addEdge(2, 3, 1.0, 10);

    auto res = NetworkOptimizer::computeEdmondsKarp(g, 0, 3);

    assert(res.maxFlow == 0);

    assert(res.minCutEdges.empty());
  }

  // 4. Parallel edges between the same pair of vertices

  {
    Graph g(2, true);

    g.addEdge(0, 1, 1.0, 15);

    g.addEdge(0, 1, 1.0, 25);

    auto res = NetworkOptimizer::computeEdmondsKarp(g, 0, 1);

    assert(res.maxFlow == 40);
  }

  // 5. Zero-capacity edges block flow

  {
    Graph g(3, true);

    g.addEdge(0, 1, 1.0, 20);

    g.addEdge(1, 2, 1.0, 0);

    auto res = NetworkOptimizer::computeEdmondsKarp(g, 0, 2);

    assert(res.maxFlow == 0);
  }

  // 6. Exception: source == sink

  {
    Graph g(3, true);

    bool caught = false;

    try {
      NetworkOptimizer::computeEdmondsKarp(g, 1, 1);

    } catch (const std::invalid_argument&) {
      caught = true;
    }

    assert(caught);
  }

  // 7. Exception: negative capacity

  {
    Graph g(2, true);

    g.addEdge(0, 1, 1.0, -5);

    bool caught = false;

    try {
      NetworkOptimizer::computeEdmondsKarp(g, 0, 1);

    } catch (const std::invalid_argument&) {
      caught = true;
    }

    assert(caught);
  }

  std::cout << "[PASS] All Edmonds-Karp unit tests passed!\n";
}

int main() {
  testEdmondsKarp();

  return 0;
}