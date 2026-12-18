// DagAnalytics.hpp (Excerpt: Kahn's Topological Sort & Kosaraju's SCC)
#ifndef DAG_ANALYTICS_HPP
#define DAG_ANALYTICS_HPP

#include "Graph.hpp"
#include <algorithm>

class DagAnalytics {
public:
    // Kahn's Algorithm: O(V + E). Returns empty vector if a cycle exists.
    static std::vector<int> topologicalSort(const Graph& g) {
        if (!g.isDirected()) {
            throw std::logic_error("Topological sort requires a directed graph.");
        }
        int V = g.getNumVertices();
        std::vector<int> inDegree(V, 0);

        for (int u = 0; u < V; ++u) {
            for (const auto& edge : g.getNeighbors(u)) {
                inDegree[edge.to]++;
            }
        }

        std::queue<int> q;
        for (int i = 0; i < V; ++i) {
            if (inDegree[i] == 0) q.push(i);
        }

        std::vector<int> topoOrder;
        topoOrder.reserve(V);

        while (!q.empty()) {
            int u = q.front();
            q.pop();
            topoOrder.push_back(u);

            for (const auto& edge : g.getNeighbors(u)) {
                if (--inDegree[edge.to] == 0) {
                    q.push(edge.to);
                }
            }
        }

        if (static_cast<int>(topoOrder.size()) != V) {
            return {}; // Cycle detected: no valid topological ordering
        }
        return topoOrder;
    }
};

#endif // DAG_ANALYTICS_HPP
