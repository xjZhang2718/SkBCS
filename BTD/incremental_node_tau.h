#pragma once

#include <cstddef>
#include <utility>
#include <vector>

#include "incremental_bitruss.h"
#include "node_tau_decomposition.h"

class BipartiteGraph;

class IncrementalNodeTauIndex {
public:
    struct Snapshot {
        std::size_t nodeTauTrailSize{0};
    };

    IncrementalNodeTauIndex(const BipartiteGraph& g,
                            const IncrementalBitrussIndex& incBit,
                            int Su,
                            int Sl);

    Snapshot checkpoint() const;
    void rollback(const Snapshot& snapshot);

    void applyDeleteSummary(const IncrementalBitrussIndex& incBit,
                            const IncrementalBitrussIndex::DeleteUpdateSummary& summary);

    int nodeTau(int node) const;

private:
    struct NodeTauChange {
        int node{0};
        int oldValue{0};
    };

    std::vector<int> rebuildExact(const IncrementalBitrussIndex& incBit);
    void setNodeTau(int node, int newValue);

    const BipartiteGraph& graph;
    int minU{0};
    int minL{0};
    std::vector<std::pair<int, int>> edgeEndpoints;
    std::vector<int> nodeTauValues;
    std::vector<NodeTauChange> nodeTauTrail;
    NodeTauBuildScratch rebuildScratch;
};
