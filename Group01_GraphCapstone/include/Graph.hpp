#ifndef GRAPH_HPP
#define GRAPH_HPP

#include <iostream>
#include <vector>
#include <queue>
#include <stack>
#include <limits>
#include <stdexcept>
#include <fstream>
#include <string>

using namespace std;

struct Edge {
    int to;
    double weight;
    int capacity; // Used in Module C (Max Flow)

    Edge(int t, double w = 1.0, int cap = 0) : to(t), weight(w), capacity(cap) {}
};

// for Task 3
struct Point{
    double x;
    double y;

    Point(double X = 0.0, double Y = 0.0) : x(X), y(Y) {}
};

class Graph {
private:
    int numEdges = 0;
    int numVertices;
    bool directed;
    std::vector<std::vector<Edge>> adjList;

    vector<Point> coords;

public:
    explicit Graph(int vertices, bool isDirected = false)
        : numVertices(vertices), directed(isDirected), adjList(vertices), coords(vertices) {
        if (vertices <= 0) {
            throw std::invalid_argument("Number of vertices must be positive.");
        }
    }

    void setCoords(int v, double x, double y)
    {
        validateVertex(v);
        coords[v] = {x, y};
    }

    Point getCoords(int v) const
    {
        validateVertex(v);
        return coords[v];
    }


    // Module A requirements
    int getNumEdges() const { return numEdges; }

    bool isDense() const {
        long long v = numVertices;
        return static_cast<long long>(numEdges) * 4 > v * v;
    }
    // toAdjacency matrix is called from outside in main, whenever loaded graph isDense then we represent it as a Adjacecy matrix
    vector<vector<double>> toAdjacencyMatrix() const {
        const double INF = std::numeric_limits<double>::infinity();
        vector<vector<double>> matrix(
            numVertices, vector<double>(numVertices, INF)
        );

        for (int i = 0; i < numVertices; ++i) {
            matrix[i][i] = 0.0;
        }

        for (int u = 0; u < numVertices; ++u) {
            for (const auto& edge : adjList[u]) {
                // Keep the minimum weight if parallel edges exist
                if (edge.weight < matrix[u][edge.to]) {
                    matrix[u][edge.to] = edge.weight;
                }
            }
        }

        return matrix;
    }


    int getNumVertices() const { return numVertices; }
    bool isDirected() const { return directed; }
    const std::vector<Edge>& getNeighbors(int u) const {
        validateVertex(u);
        return adjList[u];
    }

    void validateVertex(int v) const {
        if (v < 0 || v >= numVertices) {
            throw std::out_of_range("Vertex index out of bounds: " + std::to_string(v));
        }
    }

    void addEdge(int u, int v, double weight = 1.0, int capacity = 0) {
        validateVertex(u);
        validateVertex(v);
        adjList[u].emplace_back(v, weight, capacity);
        numEdges++;
        if (!directed && u != v) {
            adjList[v].emplace_back(u, weight, capacity);
        }
    }

    // Load graph from standardized edge-list file:
    // Format: First line: <V> <E> <isDirected (0/1)>
    // Subsequent E lines: <u> <v> <weight> <capacity>
// Load graph from standardized edge-list file:
    // Format: First line: <V> <E> <isDirected (0/1)>
    // Subsequent E lines: <u> <v> <weight> <capacity>
    static Graph loadFromFile(const std::string& filename) {
        std::ifstream infile(filename);
        if (!infile.is_open()) {
            throw std::runtime_error("Failed to open graph file: " + filename);
        }

        int V, E, dirFlag;
        if (!(infile >> V >> E >> dirFlag)) {
            throw std::runtime_error("Malformed or missing header in graph file: " + filename);
        }
        if (E < 0 || (dirFlag != 0 && dirFlag != 1)) {
            throw std::runtime_error("Invalid header values (E must be >= 0, isDirected must be 0 or 1).");
        }

        Graph g(V, dirFlag == 1);
        int u, v, cap;
        double w;
        for (int i = 0; i < E; ++i) {
            if (!(infile >> u >> v >> w >> cap)) {
                throw std::runtime_error("Malformed edge entry at line " + std::to_string(i + 2));
            }
            g.addEdge(u, v, w, cap);
        }
        return g;
    }

    // BFS Shortest Hop Distance (from startNode) & Full-Graph Bipartite Verification
    std::pair<std::vector<int>, bool> bfsAndBipartiteCheck(int startNode) const {
        validateVertex(startNode);
        std::vector<int> dist(numVertices, -1);
        std::vector<int> color(numVertices, -1);
        bool isBipartite = true;

        auto runComponentBFS = [&](int root, bool recordDist) {
            std::queue<int> q;
            color[root] = 0;
            if (recordDist) {
                dist[root] = 0;
            }
            q.push(root);

            while (!q.empty()) {
                int u = q.front();
                q.pop();

                for (const auto& edge : adjList[u]) {
                    int v = edge.to;
                    if (color[v] == -1) {
                        color[v] = 1 - color[u];
                        if (recordDist) {
                            dist[v] = dist[u] + 1;
                        }
                        q.push(v);
                    } else if (color[v] == color[u]) {
                        isBipartite = false;
                    }
                }
            }
        };

        // 1. Traverse startNode's component and record shortest hop distances
        runComponentBFS(startNode, true);

        // 2. Check any remaining disconnected components for bipartiteness
        for (int i = 0; i < numVertices; ++i) {
            if (color[i] == -1) {
                runComponentBFS(i, false);
            }
        }

        return {dist, isBipartite};
    }

};
#endif // GRAPH_HPP