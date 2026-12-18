#ifndef SHORTEST_PATH_HPP
#define SHORTEST_PATH_HPP

#include "Graph.hpp"
#include <algorithm>
#include <cmath>
#include<string>

using namespace std;

struct PathResult {
    std::vector<double> distances;
    std::vector<int> parent;
    bool hasNegativeCycle = false;
    int poppedStates = 0;

    std::vector<int> reconstructPath(int target) const {
        if(target < 0 || target >= static_cast<int>(distances.size()))
        {
            throw out_of_range("Target vertex out of bounds. Must be between 0 and " + to_string(static_cast<int>(distances.size()) - 1));
        }
        std::vector<int> path;
        if (hasNegativeCycle || distances[target] == std::numeric_limits<double>::infinity()) {
            return path; // Empty path indicates unreachable or invalid
        }
        for (int curr = target; curr != -1; curr = parent[curr]) {
            path.push_back(curr);
        }
        std::reverse(path.begin(), path.end());
        return path;
    }
};

class ShortestPathEngine {
public:
    // Dijkstra's Algorithm: O((V + E) log V) using Min-Heap
    // For task 3 adding A* algorithm
    static PathResult dijkstra(const Graph& g, int source) {
        g.validateVertex(source);
        int V = g.getNumVertices();
        const double INF = std::numeric_limits<double>::infinity();

        PathResult res;
        res.distances.assign(V, INF);
        res.parent.assign(V, -1);
        res.distances[source] = 0.0;

        using State = std::pair<double, int>; // {distance, vertex}
        std::priority_queue<State, std::vector<State>, std::greater<State>> pq;
        pq.emplace(0.0, source);

        while (!pq.empty()) {
            auto [d, u] = pq.top();
            pq.pop();
            res.poppedStates++;

            // Lazy deletion check: skip stale priority queue entries
            if (d > res.distances[u]) continue;

            for (const auto& edge : g.getNeighbors(u)) {
                if (edge.weight < 0.0) {
                    throw std::logic_error("Dijkstra cannot handle negative edge weights.");
                }
                int v = edge.to;
                if (res.distances[u] + edge.weight < res.distances[v]) {
                    res.distances[v] = res.distances[u] + edge.weight;
                    res.parent[v] = u;
                    pq.emplace(res.distances[v], v);
                }
            }
        }
        return res;
    }

    // Bellman-Ford Algorithm: O(V * E) with Negative Cycle Detection
    static PathResult bellmanFord(const Graph& g, int source) {
        g.validateVertex(source);
        int V = g.getNumVertices();
        const double INF = std::numeric_limits<double>::infinity();

        PathResult res;
        res.distances.assign(V, INF);
        res.parent.assign(V, -1);
        res.distances[source] = 0.0;

        // Relax all edges V - 1 times
        for (int iter = 0; iter < V - 1; ++iter) {
            bool updated = false;
            for (int u = 0; u < V; ++u) {
                if (res.distances[u] == INF) continue;
                for (const auto& edge : g.getNeighbors(u)) {
                    int v = edge.to;
                    if (res.distances[u] + edge.weight < res.distances[v]) {
                        res.distances[v] = res.distances[u] + edge.weight;
                        res.parent[v] = u;
                        updated = true;
                    }
                }
            }
            if (!updated) break; // Early termination optimization
        }

        // V-th iteration to detect reachable negative-weight cycles
        for (int u = 0; u < V; ++u) {
            if (res.distances[u] == INF) continue;
            for (const auto& edge : g.getNeighbors(u)) {
                if (res.distances[u] + edge.weight < res.distances[edge.to]) {
                    res.hasNegativeCycle = true;
                    return res;
                }
            }
        }
        return res;
    }

    static PathResult aStar(const Graph& g, int source, int target)
    {
        g.validateVertex(source);
        g.validateVertex(target);

        int V = g.getNumVertices();

        const double INF = std::numeric_limits<double>::infinity();

        auto heuristic = [&](int u){
            Point a = g.getCoords(u);
            Point b = g.getCoords(target);

            return hypot(a.x-b.x, a.y-b.y);
        };

        PathResult res;
        res.distances.assign(V, INF);
        res.parent.assign(V, -1);

        vector<bool> closed(V, false);

        res.distances[source] = 0.0;

        using State = std::pair<double, int>; // {f-score, vertex}
        std::priority_queue<State, std::vector<State>, std::greater<State>> pq;
        pq.emplace(heuristic(source), source);

        while(!pq.empty())
        {
            auto [f, u] = pq.top();
            pq.pop();
            res.poppedStates++;

            if(closed[u]) continue;
            closed[u] = true;

            if(u == target) break;

            for(const Edge& e:g.getNeighbors(u))
            {
                if(e.weight<0.0) throw logic_error("A* cannot handle negative edges");

                int v = e.to;

                double pathCost = res.distances[u] + e.weight;

                if(pathCost < res.distances[v])
                {
                    res.distances[v] = pathCost;
                    res.parent[v] = u;
                    pq.emplace(pathCost+heuristic(v), v);
                }
            }

        }
        return res;
    }
};

#endif // SHORTEST_PATH_HPP
