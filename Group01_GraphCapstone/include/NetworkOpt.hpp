#ifndef NETWORK_OPT_HPP
#define NETWORK_OPT_HPP

#include <algorithm>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>

#include "Graph.hpp"

class DisjointSetUnion {
 private:
  std::vector<int> parent;
  std::vector<int> rank;
  int components;

 public:
  explicit DisjointSetUnion(int n) : parent(n), rank(n, 0), components(n) {
    std::iota(parent.begin(), parent.end(), 0);
  }

  int find(int x) {
    if (parent[x] != x) {
      parent[x] = find(parent[x]);  // Path compression
    }
    return parent[x];
  }

  bool unite(int x, int y) {
    int rootX = find(x);
    int rootY = find(y);
    if (rootX == rootY) return false;

    // Union by rank
    if (rank[rootX] < rank[rootY]) {
      parent[rootX] = rootY;
    } else if (rank[rootX] > rank[rootY]) {
      parent[rootY] = rootX;
    } else {
      parent[rootY] = rootX;
      rank[rootX]++;
    }
    components--;
    return true;
  }

  int getComponentCount() const { return components; }
};

struct WeightedEdge {
  int u, v;
  double weight;
  bool operator<(const WeightedEdge& other) const {
    return weight < other.weight;
  }
};

struct MSTResult {
  double totalCost = 0.0;
  std::vector<WeightedEdge> mstEdges;
  bool isConnected = false;
};

struct FlowEdge {
  int u;
  int v;
  int capacity;
};

struct MaxFlowResult {
  int maxFlow = 0;
  std::vector<FlowEdge> minCutEdges;
  std::vector<bool> reachableInResidual;
};
class NetworkOptimizer {
 public:
  // Kruskal's Algorithm: O(E log E)
  static MSTResult computeKruskalMST(const Graph& g) {
    if (g.isDirected()) {
      throw std::logic_error("Kruskal's MST requires an undirected graph.");
    }
    int V = g.getNumVertices();
    std::vector<WeightedEdge> allEdges;

    for (int u = 0; u < V; ++u) {
      for (const auto& edge : g.getNeighbors(u)) {
        if (u < edge.to) {  // Avoid duplicate undirected edges
          allEdges.push_back({u, edge.to, edge.weight});
        }
      }
    }

    std::sort(allEdges.begin(), allEdges.end());
    DisjointSetUnion dsu(V);
    MSTResult result;

    for (const auto& edge : allEdges) {
      if (dsu.unite(edge.u, edge.v)) {
        result.mstEdges.push_back(edge);
        result.totalCost += edge.weight;
        if (static_cast<int>(result.mstEdges.size()) == V - 1) break;
      }
    }

    result.isConnected = (dsu.getComponentCount() == 1);
    return result;
  }

 private:
  struct ResidualEdge {
    int to;
    int rev;
    int capacity;
    int originalCap;
    bool isOriginal;
  };

 public:
  static MaxFlowResult computeEdmondsKarp(const Graph& g, int source,
                                          int sink) {
    g.validateVertex(source);
    g.validateVertex(sink);

    if (source == sink) {
      throw std::invalid_argument("Source and sink vertices must be distinct.");
    }

    int V = g.getNumVertices();
    std::vector<std::vector<ResidualEdge>> residual(V);

    auto addResidualEdge = [&](int u, int v, int cap) {
      ResidualEdge forward{v, static_cast<int>(residual[v].size()), cap, cap,
                           true};
      ResidualEdge backward{u, static_cast<int>(residual[u].size()), 0, 0,
                            false};
      residual[u].push_back(forward);
      residual[v].push_back(backward);
    };

    for (int u = 0; u < V; ++u) {
      for (const auto& edge : g.getNeighbors(u)) {
        if (edge.capacity < 0) {
          throw std::invalid_argument("Edge capacity cannot be negative.");
        }
        if (edge.capacity > 0 && u != edge.to) {
          addResidualEdge(u, edge.to, edge.capacity);
        }
      }
    }

    MaxFlowResult result;
    std::vector<int> parentNode(V);
    std::vector<int> parentEdgeIdx(V);

    while (true) {
      std::fill(parentNode.begin(), parentNode.end(), -1);
      std::fill(parentEdgeIdx.begin(), parentEdgeIdx.end(), -1);

      std::queue<int> q;
      q.push(source);
      parentNode[source] = source;

      while (!q.empty() && parentNode[sink] == -1) {
        int u = q.front();
        q.pop();

        for (std::size_t i = 0; i < residual[u].size(); ++i) {
          const auto& re = residual[u][i];
          if (parentNode[re.to] == -1 && re.capacity > 0) {
            parentNode[re.to] = u;
            parentEdgeIdx[re.to] = static_cast<int>(i);
            q.push(re.to);
            if (re.to == sink) break;
          }
        }
      }

      if (parentNode[sink] == -1) {
        break;
      }

      int pathFlow = std::numeric_limits<int>::max();
      for (int v = sink; v != source; v = parentNode[v]) {
        int u = parentNode[v];
        int idx = parentEdgeIdx[v];
        pathFlow = std::min(pathFlow, residual[u][idx].capacity);
      }

      for (int v = sink; v != source; v = parentNode[v]) {
        int u = parentNode[v];
        int idx = parentEdgeIdx[v];
        int revIdx = residual[u][idx].rev;

        residual[u][idx].capacity -= pathFlow;
        residual[v][revIdx].capacity += pathFlow;
      }

      result.maxFlow += pathFlow;
    }

    result.reachableInResidual.assign(V, false);
    std::queue<int> q;
    q.push(source);
    result.reachableInResidual[source] = true;

    while (!q.empty()) {
      int u = q.front();
      q.pop();

      for (const auto& re : residual[u]) {
        if (!result.reachableInResidual[re.to] && re.capacity > 0) {
          result.reachableInResidual[re.to] = true;
          q.push(re.to);
        }
      }
    }

    for (int u = 0; u < V; ++u) {
      if (!result.reachableInResidual[u]) continue;
      for (const auto& re : residual[u]) {
        if (re.isOriginal && !result.reachableInResidual[re.to]) {
          result.minCutEdges.push_back({u, re.to, re.originalCap});
        }
      }
    }

    return result;
  }
};

#endif  // NETWORK_OPT_HPP
