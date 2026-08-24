//
// Created by xinjianzhang on 13/03/2026.
//

#ifndef SKBCSV3_BIPARTITEGRAPH_H
#define SKBCSV3_BIPARTITEGRAPH_H


#include <vector>
#include <bits/stdc++.h>

class BipartiteGraph {
public:
    using Node = int;
    using AdjEntry = std::pair<int, int>;

    BipartiteGraph(int n, int m);
    ~BipartiteGraph();

    int numberOfNodes;
    int numberOfEdges;
    std::vector<Node> nodeToType;
    std::vector<std::vector<AdjEntry>> adjList;
    std::vector<Node> leftNodes;
    std::vector<Node> rightNodes;

    void addEdge(int u, int v);

    bool removeActiveEdgeByIndex(int u, int idxInU, std::vector<int>& activeDegree);
    int removeActiveNode(int u, std::vector<int>& activeDegree);

    std::vector<int> buildActiveDegree() const;
    int degree(int u) const;
    int neighborAt(int u, int idx) const;
    int reverseIndexAt(int u, int idx) const;
    void rebuildEdgeCount();

private:
    bool isNodeInRange(int u) const;
    bool isIndexInRange(int idx, int size) const;
};

#endif //SKBCSV3_BIPARTITEGRAPH_H