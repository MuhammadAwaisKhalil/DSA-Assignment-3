#ifndef NETWORK_OPT_HPP
#define NETWORK_OPT_HPP

#include "Graph.hpp"
#include <algorithm>
#include <numeric>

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
            parent[x] = find(parent[x]); // Path compression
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
                if (u < edge.to) { // Avoid duplicate undirected edges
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
};

#endif // NETWORK_OPT_HPP
