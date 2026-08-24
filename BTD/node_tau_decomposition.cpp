#include "node_tau_decomposition.h"

#include "BipartiteGraph.h"

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <utility>

using namespace std;

namespace {

inline bool isActiveNodeAt(const vector<uint8_t>& activeNode, int node) {
    return node > 0 && node < static_cast<int>(activeNode.size()) && activeNode[node] != 0;
}

void collectLayerEdges(const NodeTauBuildInput& in,
                       NodeTauBuildScratch& scratch,
                       int& maxLayer) {
    vector<NodeTauLayerEdge>& layerEdges = scratch.layerEdges;
    layerEdges.clear();
    maxLayer = 0;

    const int nodeCount = in.graph.numberOfNodes;
    const int edgeCount = static_cast<int>(min({in.edgeEndpoints.size(), in.activeEdge.size(), in.edgeTau.size()}));
    layerEdges.reserve(edgeCount);

    for (int edgeIndex = 0; edgeIndex < edgeCount; ++edgeIndex) {
        if (in.activeEdge[edgeIndex] == 0) {
            continue;
        }
        const auto [u, v] = in.edgeEndpoints[edgeIndex];
        if (u <= 0 || u > nodeCount || v <= 0 || v > nodeCount) {
            continue;
        }
        if (!isActiveNodeAt(in.activeNode, u) || !isActiveNodeAt(in.activeNode, v)) {
            continue;
        }
        const int layer = in.edgeTau[edgeIndex];
        if (layer <= 0) {
            continue;
        }
        layerEdges.push_back({layer, u, v});
        maxLayer = max(maxLayer, layer);
    }
}

struct DsuState {
    vector<int>& parent;
    vector<int>& size;
    vector<int>& uCount;
    vector<int>& lCount;
    vector<int>& pendingHead;
    vector<int>& pendingTail;
    vector<int>& pendingNext;

    DsuState(NodeTauBuildScratch& scratch, int n)
        : parent(scratch.parent),
          size(scratch.size),
          uCount(scratch.uCount),
          lCount(scratch.lCount),
          pendingHead(scratch.pendingHead),
          pendingTail(scratch.pendingTail),
          pendingNext(scratch.pendingNext) {
        parent.resize(n + 1);
        size.assign(n + 1, 1);
        uCount.assign(n + 1, 0);
        lCount.assign(n + 1, 0);
        pendingHead.resize(n + 1);
        pendingTail.resize(n + 1);
        pendingNext.assign(n + 1, -1);
        for (int i = 1; i <= n; ++i) {
            parent[i] = i;
            pendingHead[i] = i;
            pendingTail[i] = i;
        }
    }

    int find(int x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }

    int unite(int a, int b) {
        a = find(a);
        b = find(b);
        if (a == b) {
            return a;
        }
        if (size[a] < size[b]) {
            swap(a, b);
        }
        parent[b] = a;
        size[a] += size[b];
        uCount[a] += uCount[b];
        lCount[a] += lCount[b];
        if (pendingHead[b] != -1) {
            if (pendingHead[a] == -1) {
                pendingHead[a] = pendingHead[b];
                pendingTail[a] = pendingTail[b];
            } else {
                pendingNext[pendingTail[a]] = pendingHead[b];
                pendingTail[a] = pendingTail[b];
            }
            pendingHead[b] = -1;
            pendingTail[b] = -1;
        }
        return a;
    }

    void assignRootMembers(int root, NodeTauDecompositionResult& result, int layer) {
        int node = pendingHead[root];
        if (node == -1) {
            return;
        }
        while (node != -1) {
            result.nodeTau[node] = layer;
            int next = pendingNext[node];
            pendingNext[node] = -1;
            node = next;
        }
        pendingHead[root] = -1;
        pendingTail[root] = -1;
    }
};

}  // namespace

NodeTauBuildResult BuildExactNodeTau(const NodeTauBuildInput& in,
                                     NodeTauBuildScratch& scratch) {
    NodeTauBuildResult result;
    if (in.edgeEndpoints.size() != in.activeEdge.size() ||
        in.edgeEndpoints.size() != in.edgeTau.size()) {
        throw invalid_argument("BuildExactNodeTau: inconsistent edge input sizes");
    }
    result.nodeTau.assign(in.graph.numberOfNodes + 1, 0);

    collectLayerEdges(in, scratch, result.maxLayer);
    vector<NodeTauLayerEdge>& layerEdges = scratch.layerEdges;
    if (result.maxLayer == 0 || layerEdges.empty()) {
        return result;
    }

    sort(layerEdges.begin(), layerEdges.end(), [](const NodeTauLayerEdge& a, const NodeTauLayerEdge& b) {
        if (a.layer != b.layer) {
            return a.layer > b.layer;
        }
        if (a.u != b.u) {
            return a.u < b.u;
        }
        return a.v < b.v;
    });

    DsuState dsu(scratch, in.graph.numberOfNodes);
    for (int node = 1; node <= in.graph.numberOfNodes; ++node) {
        if (!isActiveNodeAt(in.activeNode, node)) {
            continue;
        }
        if (in.graph.nodeToType[node] == 0) {
            dsu.uCount[node] = 1;
        } else if (in.graph.nodeToType[node] == 1) {
            dsu.lCount[node] = 1;
        }
    }

    size_t idx = 0;
    while (idx < layerEdges.size()) {
        const int layer = layerEdges[idx].layer;
        size_t end = idx;
        while (end < layerEdges.size() && layerEdges[end].layer == layer) {
            ++end;
        }

        for (size_t i = idx; i < end; ++i) {
            int root = dsu.unite(layerEdges[i].u, layerEdges[i].v);
            if (dsu.uCount[root] >= in.Su && dsu.lCount[root] >= in.Sl) {
                dsu.assignRootMembers(root, result, layer);
            }
        }
        idx = end;
    }

    return result;
}

NodeTauBuildResult BuildExactNodeTau(const NodeTauBuildInput& in) {
    NodeTauBuildScratch scratch;
    return BuildExactNodeTau(in, scratch);
}
