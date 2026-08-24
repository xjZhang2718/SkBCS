#include "incremental_node_tau.h"

#include "BipartiteGraph.h"
#include "incremental_bitruss.h"
#include "node_tau_decomposition.h"

#include <algorithm>
#include <utility>
#include <vector>

using namespace std;

namespace {

vector<pair<int, int>> buildEdgeEndpoints(const IncrementalBitrussIndex& incBit) {
    const auto& idx = incBit.staticIndex();
    vector<pair<int, int>> edgeEndpoints;
    edgeEndpoints.reserve(idx.edges.size());
    for (const auto& edge : idx.edges) {
        edgeEndpoints.emplace_back(edge.u, edge.v);
    }
    return edgeEndpoints;
}

}  // namespace

IncrementalNodeTauIndex::IncrementalNodeTauIndex(const BipartiteGraph& g,
                                                 const IncrementalBitrussIndex& incBit,
                                                 int Su,
                                                 int Sl)
    : graph(g), minU(Su), minL(Sl), edgeEndpoints(buildEdgeEndpoints(incBit)) {
    nodeTauValues = rebuildExact(incBit);
}

IncrementalNodeTauIndex::Snapshot IncrementalNodeTauIndex::checkpoint() const {
    return {nodeTauTrail.size()};
}

void IncrementalNodeTauIndex::rollback(const Snapshot& snapshot) {
    while (nodeTauTrail.size() > snapshot.nodeTauTrailSize) {
        const NodeTauChange& change = nodeTauTrail.back();
        nodeTauValues[change.node] = change.oldValue;
        nodeTauTrail.pop_back();
    }
}

void IncrementalNodeTauIndex::applyDeleteSummary(
    const IncrementalBitrussIndex& incBit,
    const IncrementalBitrussIndex::DeleteUpdateSummary& summary) {
    if (summary.deletedNodes.empty() &&
        summary.deletedEdges.empty() &&
        summary.tauChangedEdges.empty() &&
        summary.touchedNodes.empty()) {
        return;
    }

    vector<int> rebuilt = rebuildExact(incBit);
    const int limit = static_cast<int>(min(nodeTauValues.size(), rebuilt.size()));
    for (int node = 1; node < limit; ++node) {
        setNodeTau(node, rebuilt[node]);
    }
}

int IncrementalNodeTauIndex::nodeTau(int node) const {
    if (node <= 0 || node >= static_cast<int>(nodeTauValues.size())) {
        return 0;
    }
    return nodeTauValues[node];
}

vector<int> IncrementalNodeTauIndex::rebuildExact(const IncrementalBitrussIndex& incBit) {
    const auto& st = incBit.currentState();

    NodeTauBuildInput in{
        graph,
        edgeEndpoints,
        st.activeNode,
        st.activeEdge,
        st.tau,
        minU,
        minL
    };
    return BuildExactNodeTau(in, rebuildScratch).nodeTau;
}

void IncrementalNodeTauIndex::setNodeTau(int node, int newValue) {
    if (nodeTauValues[node] == newValue) {
        return;
    }
    nodeTauTrail.push_back({node, nodeTauValues[node]});
    nodeTauValues[node] = newValue;
}
