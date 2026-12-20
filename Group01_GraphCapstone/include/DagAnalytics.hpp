// DagAnalytics.hpp (Excerpt: Kahn's Topological Sort & Kosaraju's SCC)
#ifndef DAG_ANALYTICS_HPP
#define DAG_ANALYTICS_HPP

#include "Graph.hpp"
#include <algorithm>

struct SCCResult {
    int numSCCs = 0;
    int largestSize = 0;
    std::vector<int> componentId;   // componentId[v] is the SCC index of vertex v
    std::vector<int> componentSize;  // componentSize[c] are number of vertices in SCC c
    std::vector<int> deadEndStations;   // vertices with out-degree 0
    std::vector<int> trapComponents;  // SCCs with no edge leaving them (only when numSCCs > 1)
    bool hasTrap = false;       // true if some SCC can be entered but never left
};
class DagAnalytics {
public:
    // Kahn's Algorithm: O(V + E). Returns empty vector if a cycle exists.
        static SCCResult kosarajuSCC(const Graph& g) 
        {
        if (!g.isDirected()) 
        {
            throw std::logic_error("Kosaraju's SCC requires a directed graph.");
        }
        int V = g.getNumVertices();
        SCCResult res;

        //step 1 to DFS on original graph to get finishing order
        std::vector<bool> visited(V, false);
        std::vector<size_t> nextIdx(V, 0);   // tells which neighbor to look at next, per vertex
        std::vector<int> order;    // vertices in order of finishing
        std::stack<int> st;

        for (int start = 0; start < V; ++start) 
        {
            if (visited[start]) continue;
            visited[start] = true;
            st.push(start);

            while (!st.empty()) 
            {
                int u = st.top();
                const auto& nbrs = g.getNeighbors(u);

                if (nextIdx[u] < nbrs.size()) 
                {
                    int v = nbrs[nextIdx[u]].to;
                    nextIdx[u]++;
                    if (!visited[v]) 
                    {   // going deeper
                        visited[v] = true;
                        st.push(v);
                    }
                } 
                else 
                {   //no neighbors left so u is finished
                    order.push_back(u);
                    st.pop();
                }
            }
        }

        // 2 reversing  every edge
        std::vector<std::vector<int>> rev(V);
        for (int u = 0; u < V; ++u) 
        {
            for (const auto& edge : g.getNeighbors(u)) 
            {
                rev[edge.to].push_back(u);
            }
        }

        //step 3 is applying DFS on reversed graph, last finished first
        res.componentId.assign(V, -1);

        for (int i = V - 1; i >= 0; --i) 
        {
            int start = order[i];
            if (res.componentId[start] != -1) 
            continue;

            int comp = res.numSCCs;   // new SCC number
            int size = 0;
            res.componentId[start] = comp;
            st.push(start);

            while (!st.empty()) 
            {
                int u = st.top();
                st.pop();
                size++;
                for (int v : rev[u]) 
                {
                    if (res.componentId[v] == -1) 
                    {
                        res.componentId[v] = comp;
                        st.push(v);
                    }
                }
            }

            res.componentSize.push_back(size);
            res.largestSize = std::max(res.largestSize, size);
            res.numSCCs++;
        }

        //step 4 for dead ends and traps
        std::vector<bool> canLeave(res.numSCCs, false);
        for (int u = 0; u < V; ++u) 
        {
            const auto& nbrs = g.getNeighbors(u);
            if (nbrs.empty()) res.deadEndStations.push_back(u);   //deadend station
            for (const auto& edge : nbrs) {
                if (res.componentId[u] != res.componentId[edge.to]) {
                    canLeave[res.componentId[u]] = true;    //this SCC has an exit
                }
            }
        }
        if (res.numSCCs > 1) 
        {
            for (int c = 0; c < res.numSCCs; ++c) 
            {
                if (!canLeave[c]) res.trapComponents.push_back(c);
            }
            res.hasTrap = !res.trapComponents.empty();
        }
        return res;
    }
};

#endif 
