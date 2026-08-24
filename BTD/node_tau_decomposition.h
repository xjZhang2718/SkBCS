#pragma once

#include <cstdint>
#include <utility>
#include <vector>

class BipartiteGraph;

struct NodeTauBuildInput {
    const BipartiteGraph& graph;
    // Caller-provided canonical edge order. The builder never reconstructs
    // edge ordering from graph adjacency.
    const std::vector<std::pair<int, int>>& edgeEndpoints;
    const std::vector<uint8_t>& activeNode;
    const std::vector<uint8_t>& activeEdge;
    const std::vector<int>& edgeTau;
    int Su{0};
    int Sl{0};
};

struct NodeTauBuildResult {
    std::vector<int> nodeTau;
    int maxLayer{0};
};

struct NodeTauLayerEdge {
    int layer{0};
    int u{0};
    int v{0};
};

struct NodeTauBuildScratch {
    std::vector<NodeTauLayerEdge> layerEdges;
    std::vector<int> parent;
    std::vector<int> size;
    std::vector<int> uCount;
    std::vector<int> lCount;
    std::vector<int> pendingHead;
    std::vector<int> pendingTail;
    std::vector<int> pendingNext;
};

using NodeTauDecompositionResult = NodeTauBuildResult;

NodeTauBuildResult BuildExactNodeTau(const NodeTauBuildInput& in);
NodeTauBuildResult BuildExactNodeTau(const NodeTauBuildInput& in,
                                     NodeTauBuildScratch& scratch);
