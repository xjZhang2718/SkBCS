//
// Created by xinjianzhang on 13/03/2026.
//

#include "BipartiteGraph.h"

using namespace std;

BipartiteGraph::BipartiteGraph(int n, int m) {
    numberOfNodes = n;
    numberOfEdges = m;
    nodeToType.resize(n + 1);
    adjList.resize(n + 1);
}

BipartiteGraph::~BipartiteGraph() {
    nodeToType.clear();
    nodeToType.shrink_to_fit();

    for (auto& neighbors : adjList) {
        neighbors.clear();
        neighbors.shrink_to_fit();
    }
    adjList.clear();
    adjList.shrink_to_fit();

    leftNodes.clear();
    leftNodes.shrink_to_fit();

    rightNodes.clear();
    rightNodes.shrink_to_fit();
}

void BipartiteGraph::addEdge(int u, int v) {
    if (!isNodeInRange(u) || !isNodeInRange(v) || u == v) {
        return;
    }

    const int idxInU = static_cast<int>(adjList[u].size());
    const int idxInV = static_cast<int>(adjList[v].size());

    adjList[u].emplace_back(v, idxInV);
    adjList[v].emplace_back(u, idxInU);
}

bool BipartiteGraph::removeActiveEdgeByIndex(int u, int idxInU, std::vector<int>& activeDegree) {
    if (!isNodeInRange(u) || static_cast<int>(activeDegree.size()) <= u) {
        return false;
    }
    auto& nu = adjList[u];
    if (!isIndexInRange(idxInU, activeDegree[u])) {
        return false;
    }

    const AdjEntry uv = nu[idxInU];
    const int v = uv.first;
    const int idxInV = uv.second;
    if (!isNodeInRange(v) || static_cast<int>(activeDegree.size()) <= v) {
        return false;
    }

    auto& nv = adjList[v];
    if (!isIndexInRange(idxInV, activeDegree[v])) {
        return false;
    }

    const int lastActiveU = activeDegree[u] - 1;
    const int lastActiveV = activeDegree[v] - 1;

    // Keep active edges in the prefix [0, activeDegree), while preserving the
    // removed edge in the suffix so recursion can restore a state by only
    // rolling activeDegree back.
    if (idxInU != lastActiveU) {
        std::swap(nu[idxInU], nu[lastActiveU]);
    }
    if (idxInV != lastActiveV) {
        std::swap(nv[idxInV], nv[lastActiveV]);
    }

    // The removed edge now lives at the inactive tail on both endpoints.
    nu[lastActiveU].second = lastActiveV;
    nv[lastActiveV].second = lastActiveU;

    // Any edge swapped into the active prefix must point back to its new slot.
    if (idxInU != lastActiveU) {
        const AdjEntry& moved = nu[idxInU];
        adjList[moved.first][moved.second].second = idxInU;
    }
    if (idxInV != lastActiveV) {
        const AdjEntry& moved = nv[idxInV];
        adjList[moved.first][moved.second].second = idxInV;
    }

    --activeDegree[u];
    --activeDegree[v];
    return true;
}
int BipartiteGraph::removeActiveNode(int u, std::vector<int>& activeDegree) {
    if (!isNodeInRange(u) || static_cast<int>(activeDegree.size()) <= u) {
        return -1;
    }

    int removed = 0;
    while (activeDegree[u] > 0) {
        const int idx = activeDegree[u] - 1;
        if (!removeActiveEdgeByIndex(u, idx, activeDegree)) {
            return -1;
        }
        ++removed;
    }
    return removed;
}

int BipartiteGraph::degree(int u) const {
    if (!isNodeInRange(u)) {
        return 0;
    }
    return static_cast<int>(adjList[u].size());
}

std::vector<int> BipartiteGraph::buildActiveDegree() const {
    std::vector<int> activeDegree(numberOfNodes + 1, 0);
    for (int u = 1; u <= numberOfNodes; ++u) {
        activeDegree[u] = static_cast<int>(adjList[u].size());
    }
    return activeDegree;
}

int BipartiteGraph::neighborAt(int u, int idx) const {
    return adjList[u][idx].first;
}

int BipartiteGraph::reverseIndexAt(int u, int idx) const {
    return adjList[u][idx].second;
}

void BipartiteGraph::rebuildEdgeCount() {
    long long sumDeg = 0;
    for (int u = 1; u <= numberOfNodes; ++u) {
        sumDeg += static_cast<long long>(adjList[u].size());
    }
    numberOfEdges = static_cast<int>(sumDeg / 2);
}

bool BipartiteGraph::isNodeInRange(int u) const {
    return u >= 1 && u <= numberOfNodes;
}

bool BipartiteGraph::isIndexInRange(int idx, int size) const {
    return idx >= 0 && idx < size;
}
