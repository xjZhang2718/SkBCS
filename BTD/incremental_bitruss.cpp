#include "incremental_bitruss.h"

#include <algorithm>
#include <map>
#include <unordered_set>
#include <utility>

#include "BipartiteGraph.h"
#include "graph.h"

using namespace std;

namespace {

long long makeEdgeKey(int u, int v) {
    if (u > v) {
        std::swap(u, v);
    }
    return (static_cast<long long>(u) << 32) | static_cast<unsigned int>(v);
}

uint32_t nextScratchEpoch(vector<uint32_t>& marks, uint32_t& epoch, size_t targetSize) {
    if (marks.size() != targetSize) {
        marks.assign(targetSize, 0);
        epoch = 0;
    }
    if (epoch == UINT32_MAX) {
        std::fill(marks.begin(), marks.end(), 0);
        epoch = 0;
    }
    return ++epoch;
}

uint32_t prepareSparseScratch(vector<uint32_t>& marks,
                              vector<int>& values,
                              uint32_t& epoch,
                              size_t targetSize) {
    const uint32_t nextEpoch = nextScratchEpoch(marks, epoch, targetSize);
    if (values.size() != targetSize) {
        values.resize(targetSize);
    }
    return nextEpoch;
}

class InspectableGraph : public Graph {
public:
    InspectableGraph(const BipartiteGraph& g,
                     const vector<bool>& activeNodes,
                     const vector<int>& activeDegree)
        : Graph(g, activeNodes, activeDegree) {}

    IncrementalBitrussIndex::StaticScopeIndex exportStaticScopeIndex(int totalNodes) const {
        IncrementalBitrussIndex::StaticScopeIndex idx;
        idx.edges.resize(m);
        idx.nodeIncidentEdges.resize(totalNodes + 1);
        idx.edgeToPairs.resize(m);
        idx.bloomToPairs.resize(bloomCount);

        for (int eId = 0; eId < m; ++eId) {
            auto endpoints = indexToEdge.at(eId);
            idx.edges[eId] = {endpoints.first, endpoints.second};
            idx.endpointToEdgeId.emplace(makeEdgeKey(endpoints.first, endpoints.second), eId);
            idx.nodeIncidentEdges[endpoints.first].push_back(eId);
            idx.nodeIncidentEdges[endpoints.second].push_back(eId);
        }

        for (int eId = 0; eId < m; ++eId) {
            const Edge& cur = edge[eId];
            for (ui i = 0; i < cur.hostBloom.size(); ++i) {
                int bloomId = cur.hostBloom[i];
                int twinEdge = static_cast<int>(cur.twinEdge[i]);
                if (eId < twinEdge) {
                    int pairId = static_cast<int>(idx.pairs.size());
                    idx.pairs.push_back({bloomId, eId, twinEdge});
                    idx.bloomToPairs[bloomId].push_back(pairId);
                    idx.edgeToPairs[eId].push_back(pairId);
                    idx.edgeToPairs[twinEdge].push_back(pairId);
                }
            }
        }
        return idx;
    }

    vector<int> exportTau() const {
        vector<int> tau(m, 0);
        for (int eId = 0; eId < m; ++eId) {
            tau[eId] = bitrussNumber[eId];
        }
        return tau;
    }
};

} // namespace

IncrementalBitrussIndex::IncrementalBitrussIndex(const BipartiteGraph& g,
                                                  const vector<bool>& activeNodes,
                                                  const vector<int>& activeDegree) {
    idx = buildStaticIndexAndInitialState(g, activeNodes, activeDegree, st);
    deleteSeenEdgeMarks.assign(idx.edges.size(), 0);
    deleteVisitedEdgeMarks.assign(idx.edges.size(), 0);
    deleteVisitedBloomMarks.assign(idx.bloomToPairs.size(), 0);
    deleteProcessedPairMarks.assign(idx.pairs.size(), 0);
    deleteDeletedEdgeMarks.assign(idx.edges.size(), 0);
    deleteBloomDeltaMarks.assign(idx.bloomToPairs.size(), 0);
    deleteBloomDelta.assign(idx.bloomToPairs.size(), 0);
}

IncrementalBitrussIndex::Snapshot IncrementalBitrussIndex::checkpoint() const {
    return {
        nodeActiveTrail.size(),
        edgeActiveTrail.size(),
        tauTrail.size(),
        nodeMaxTrail.size(),
        bloomLivePairTrail.size()
    };
}

void IncrementalBitrussIndex::rollback(const Snapshot& snapshot) {
    while (nodeMaxTrail.size() > snapshot.nodeMaxTrailSize) {
        const NodeMaxChange& change = nodeMaxTrail.back();
        st.nodeMaxTau[change.node] = change.oldValue;
        nodeMaxTrail.pop_back();
    }
    while (tauTrail.size() > snapshot.tauTrailSize) {
        const EdgeTauChange& change = tauTrail.back();
        st.tau[change.edge] = change.oldTau;
        tauTrail.pop_back();
    }
    while (bloomLivePairTrail.size() > snapshot.bloomLivePairTrailSize) {
        const BloomLivePairCountChange& change = bloomLivePairTrail.back();
        st.bloomLivePairCount[change.bloom] = change.oldValue;
        bloomLivePairTrail.pop_back();
    }
    while (edgeActiveTrail.size() > snapshot.edgeActiveTrailSize) {
        const EdgeActiveChange& change = edgeActiveTrail.back();
        st.activeEdge[change.edge] = change.oldValue;
        edgeActiveTrail.pop_back();
    }
    while (nodeActiveTrail.size() > snapshot.nodeActiveTrailSize) {
        const NodeActiveChange& change = nodeActiveTrail.back();
        st.activeNode[change.node] = change.oldValue;
        nodeActiveTrail.pop_back();
    }
}

IncrementalBitrussIndex::DeleteUpdateSummary
IncrementalBitrussIndex::deleteNodes(const vector<int>& nodesToDelete) {
    DeleteUpdateSummary summary;
    if (nodesToDelete.empty()) {
        return summary;
    }

    summary.deletedNodes.reserve(nodesToDelete.size());
    vector<int> deletedEdges = collectDeletedEdges(nodesToDelete);
    summary.deletedEdges = deletedEdges;
    if (deletedEdges.empty()) {
        for (int node : nodesToDelete) {
            if (node > 0 && node < static_cast<int>(st.activeNode.size())) {
                summary.deletedNodes.push_back(node);
                setNodeActive(node, 0);
                setNodeMaxTau(node, 0);
            }
        }
        sort(summary.deletedNodes.begin(), summary.deletedNodes.end());
        summary.deletedNodes.erase(unique(summary.deletedNodes.begin(), summary.deletedNodes.end()),
                                   summary.deletedNodes.end());
        summary.touchedNodes = summary.deletedNodes;
        return summary;
    }

    vector<int> affected = findAffectedEdges(deletedEdges, st.bloomLivePairCount);
    summary.tauChangedEdges.reserve(deletedEdges.size() + affected.size());

    const uint32_t pairProcessedEpoch = nextScratchEpoch(deleteProcessedPairMarks,
                                                         deleteProcessedPairEpoch,
                                                         idx.pairs.size());
    const uint32_t bloomDeltaEpoch = nextScratchEpoch(deleteBloomDeltaMarks,
                                                      deleteBloomDeltaEpoch,
                                                      idx.bloomToPairs.size());
    if (deleteBloomDelta.size() != idx.bloomToPairs.size()) {
        deleteBloomDelta.assign(idx.bloomToPairs.size(), 0);
    }
    deleteBloomTouched.clear();
    for (int edgeId : deletedEdges) {
        if (!st.activeEdge[edgeId]) {
            continue;
        }
        for (int pairId : idx.edgeToPairs[edgeId]) {
            if (deleteProcessedPairMarks[pairId] == pairProcessedEpoch) {
                continue;
            }
            deleteProcessedPairMarks[pairId] = pairProcessedEpoch;
            const StaticPair& pair = idx.pairs[pairId];
            if (st.activeEdge[pair.e1] && st.activeEdge[pair.e2]) {
                const int bloomId = pair.bloomId;
                if (deleteBloomDeltaMarks[bloomId] != bloomDeltaEpoch) {
                    deleteBloomDeltaMarks[bloomId] = bloomDeltaEpoch;
                    deleteBloomDelta[bloomId] = 0;
                    deleteBloomTouched.push_back(bloomId);
                }
                ++deleteBloomDelta[bloomId];
            }
        }
    }
    for (int bloomId : deleteBloomTouched) {
        setBloomLivePairCount(bloomId, st.bloomLivePairCount[bloomId] - deleteBloomDelta[bloomId]);
    }

    const uint32_t deletedEdgeEpoch = nextScratchEpoch(deleteDeletedEdgeMarks,
                                                       deleteDeletedEdgeEpoch,
                                                       idx.edges.size());
    for (int edgeId : deletedEdges) {
        deleteDeletedEdgeMarks[edgeId] = deletedEdgeEpoch;
        const int oldTau = st.tau[edgeId];
        setEdgeActive(edgeId, 0);
        setTau(edgeId, 0);
        if (oldTau != 0) {
            summary.tauChangedEdges.push_back({edgeId, oldTau, 0});
        }
    }
    for (int node : nodesToDelete) {
        if (node > 0 && node < static_cast<int>(st.activeNode.size())) {
            summary.deletedNodes.push_back(node);
            setNodeActive(node, 0);
        }
    }

    vector<int> affectedSurvivors;
    affectedSurvivors.reserve(affected.size());
    for (int edgeId : affected) {
        if (deleteDeletedEdgeMarks[edgeId] != deletedEdgeEpoch) {
            affectedSurvivors.push_back(edgeId);
        }
    }

    vector<vector<int>> components = splitAffectedComponents(affectedSurvivors, idx, st);
    vector<int> changedEdges = deletedEdges;
    changedEdges.reserve(deletedEdges.size() + affectedSurvivors.size());

    for (const auto& component : components) {
        if (component.empty()) {
            continue;
        }
        LocalWorkspace ws = buildLocalWorkspace(component, idx, st);
        vector<int> newTau = runLocalDecomposition(std::move(ws));
        for (int i = 0; i < static_cast<int>(component.size()); ++i) {
            const int edgeId = component[i];
            const int oldTau = st.tau[edgeId];
            setTau(component[i], newTau[i]);
            if (oldTau != newTau[i]) {
                summary.tauChangedEdges.push_back({edgeId, oldTau, newTau[i]});
            }
            changedEdges.push_back(component[i]);
        }
    }

    unordered_set<int> touchedNodes;
    touchedNodes.reserve(changedEdges.size() * 2 + nodesToDelete.size());
    for (int edgeId : changedEdges) {
        touchedNodes.insert(idx.edges[edgeId].u);
        touchedNodes.insert(idx.edges[edgeId].v);
    }
    for (int node : nodesToDelete) {
        if (node > 0 && node < static_cast<int>(st.nodeMaxTau.size())) {
            touchedNodes.insert(node);
        }
    }

    summary.touchedNodes.reserve(touchedNodes.size());
    for (int node : touchedNodes) {
        summary.touchedNodes.push_back(node);
        setNodeMaxTau(node, recomputeNodeMaxTau(node));
    }

    sort(summary.touchedNodes.begin(), summary.touchedNodes.end());
    summary.touchedNodes.erase(unique(summary.touchedNodes.begin(), summary.touchedNodes.end()),
                               summary.touchedNodes.end());
    sort(summary.deletedNodes.begin(), summary.deletedNodes.end());
    summary.deletedNodes.erase(unique(summary.deletedNodes.begin(), summary.deletedNodes.end()),
                               summary.deletedNodes.end());
    return summary;
}

int IncrementalBitrussIndex::nodeMaxTau(int node) const {
    if (node <= 0 || node >= static_cast<int>(st.nodeMaxTau.size())) {
        return 0;
    }
    return st.nodeMaxTau[node];
}

const IncrementalBitrussIndex::StaticScopeIndex& IncrementalBitrussIndex::staticIndex() const noexcept {
    return idx;
}

const IncrementalBitrussIndex::DynamicState& IncrementalBitrussIndex::currentState() const noexcept {
    return st;
}

long long IncrementalBitrussIndex::edgeKey(int u, int v) {
    if (u > v) {
        std::swap(u, v);
    }
    return (static_cast<long long>(u) << 32) | static_cast<unsigned int>(v);
}

IncrementalBitrussIndex::StaticScopeIndex IncrementalBitrussIndex::buildStaticIndexAndInitialState(
    const BipartiteGraph& g,
    const vector<bool>& activeNodes,
    const vector<int>& activeDegree,
    DynamicState& st) {
    InspectableGraph graph(g, activeNodes, activeDegree);
    graph.construct_index();
    StaticScopeIndex idx = graph.exportStaticScopeIndex(g.numberOfNodes);
    graph.bitruss_decomposition();

    st.activeNode.assign(g.numberOfNodes + 1, 0);
    for (int node = 1; node <= g.numberOfNodes; ++node) {
        st.activeNode[node] = (activeNodes[node] && activeDegree[node] > 0) ? 1 : 0;
    }
    st.activeEdge.assign(idx.edges.size(), 1);
    st.tau = graph.exportTau();
    st.bloomLivePairCount = buildBloomLivePairCount(idx, st);
    st.nodeMaxTau.assign(g.numberOfNodes + 1, 0);
    for (int edgeId = 0; edgeId < static_cast<int>(idx.edges.size()); ++edgeId) {
        const auto& edge = idx.edges[edgeId];
        st.nodeMaxTau[edge.u] = max(st.nodeMaxTau[edge.u], st.tau[edgeId]);
        st.nodeMaxTau[edge.v] = max(st.nodeMaxTau[edge.v], st.tau[edgeId]);
    }
    return idx;
}

vector<int> IncrementalBitrussIndex::collectDeletedEdges(const vector<int>& nodesToDelete) {
    vector<int> deletedEdges;
    const uint32_t seenEpoch = nextScratchEpoch(deleteSeenEdgeMarks,
                                                deleteSeenEdgeEpoch,
                                                idx.edges.size());
    for (int node : nodesToDelete) {
        if (node <= 0 || node >= static_cast<int>(idx.nodeIncidentEdges.size())) {
            continue;
        }
        if (!st.activeNode[node]) {
            continue;
        }
        for (int edgeId : idx.nodeIncidentEdges[node]) {
            if (!st.activeEdge[edgeId] || deleteSeenEdgeMarks[edgeId] == seenEpoch) {
                continue;
            }
            deleteSeenEdgeMarks[edgeId] = seenEpoch;
            deletedEdges.push_back(edgeId);
        }
    }
    return deletedEdges;
}

vector<int> IncrementalBitrussIndex::buildBloomLivePairCount(const StaticScopeIndex& idx,
                                                             const DynamicState& st) {
    vector<int> livePairCount(idx.bloomToPairs.size(), 0);
    for (const StaticPair& pair : idx.pairs) {
        if (st.activeEdge[pair.e1] && st.activeEdge[pair.e2]) {
            ++livePairCount[pair.bloomId];
        }
    }
    return livePairCount;
}

vector<int> IncrementalBitrussIndex::findAffectedEdges(const vector<int>& deletedEdges,
                                                       const vector<int>& livePairCount) {
    map<int, vector<int>, greater<>> buckets;
    for (int edgeId : deletedEdges) {
        if (!st.activeEdge[edgeId]) {
            continue;
        }
        buckets[st.tau[edgeId]].push_back(edgeId);
    }

    vector<int> affected;
    const uint32_t edgeVisitedEpoch = nextScratchEpoch(deleteVisitedEdgeMarks,
                                                       deleteVisitedEdgeEpoch,
                                                       idx.edges.size());
    const uint32_t bloomVisitedEpoch = nextScratchEpoch(deleteVisitedBloomMarks,
                                                        deleteVisitedBloomEpoch,
                                                        idx.bloomToPairs.size());
    vector<int> queue;
    queue.reserve(idx.edges.size());
    size_t head = 0;

    for (const auto& [threshold, seeds] : buckets) {
        for (int edgeId : seeds) {
            if (!st.activeEdge[edgeId] || deleteVisitedEdgeMarks[edgeId] == edgeVisitedEpoch) {
                continue;
            }
            deleteVisitedEdgeMarks[edgeId] = edgeVisitedEpoch;
            queue.push_back(edgeId);
            affected.push_back(edgeId);
        }

        while (head < queue.size()) {
            int edgeId = queue[head++];
            for (int pairId : idx.edgeToPairs[edgeId]) {
                int bloomId = idx.pairs[pairId].bloomId;
                if (livePairCount[bloomId] < 2 || deleteVisitedBloomMarks[bloomId] == bloomVisitedEpoch) {
                    continue;
                }
                deleteVisitedBloomMarks[bloomId] = bloomVisitedEpoch;
                for (int nextPairId : idx.bloomToPairs[bloomId]) {
                    const StaticPair& pair = idx.pairs[nextPairId];
                    if (!(st.activeEdge[pair.e1] && st.activeEdge[pair.e2])) {
                        continue;
                    }
                    if (st.tau[pair.e1] <= threshold && deleteVisitedEdgeMarks[pair.e1] != edgeVisitedEpoch) {
                        deleteVisitedEdgeMarks[pair.e1] = edgeVisitedEpoch;
                        queue.push_back(pair.e1);
                        affected.push_back(pair.e1);
                    }
                    if (st.tau[pair.e2] <= threshold && deleteVisitedEdgeMarks[pair.e2] != edgeVisitedEpoch) {
                        deleteVisitedEdgeMarks[pair.e2] = edgeVisitedEpoch;
                        queue.push_back(pair.e2);
                        affected.push_back(pair.e2);
                    }
                }
            }
        }
    }

    return affected;
}

vector<vector<int>> IncrementalBitrussIndex::splitAffectedComponents(const vector<int>& affectedEdges,
                                                                     const StaticScopeIndex& idx,
                                                                     const DynamicState& st) {
    uint32_t affectedEpoch = nextScratchEpoch(componentAffectedMarks,
                                              componentAffectedEpoch,
                                              idx.edges.size());
    uint32_t visitedEpoch = nextScratchEpoch(componentVisitedMarks,
                                             componentVisitedEpoch,
                                             idx.edges.size());
    for (int edgeId : affectedEdges) {
        componentAffectedMarks[edgeId] = affectedEpoch;
    }

    vector<vector<int>> components;
    componentQueueScratch.clear();
    componentQueueScratch.reserve(affectedEdges.size());

    for (int seed : affectedEdges) {
        if (componentVisitedMarks[seed] == visitedEpoch) {
            continue;
        }

        uint32_t bloomEpoch = nextScratchEpoch(componentBloomMarks,
                                               componentBloomEpoch,
                                               idx.bloomToPairs.size());
        components.emplace_back();
        componentQueueScratch.clear();
        componentQueueScratch.push_back(seed);
        componentVisitedMarks[seed] = visitedEpoch;
        size_t head = 0;

        while (head < componentQueueScratch.size()) {
            int edgeId = componentQueueScratch[head++];
            components.back().push_back(edgeId);
            for (int pairId : idx.edgeToPairs[edgeId]) {
                const StaticPair& pair = idx.pairs[pairId];
                if (!(st.activeEdge[pair.e1] && st.activeEdge[pair.e2])) {
                    continue;
                }
                int bloomId = pair.bloomId;
                if (componentBloomMarks[bloomId] == bloomEpoch) {
                    continue;
                }
                componentBloomMarks[bloomId] = bloomEpoch;

                for (int nextPairId : idx.bloomToPairs[bloomId]) {
                    const StaticPair& nextPair = idx.pairs[nextPairId];
                    if (!(st.activeEdge[nextPair.e1] && st.activeEdge[nextPair.e2])) {
                        continue;
                    }
                    if (componentAffectedMarks[nextPair.e1] == affectedEpoch &&
                        componentVisitedMarks[nextPair.e1] != visitedEpoch) {
                        componentVisitedMarks[nextPair.e1] = visitedEpoch;
                        componentQueueScratch.push_back(nextPair.e1);
                    }
                    if (componentAffectedMarks[nextPair.e2] == affectedEpoch &&
                        componentVisitedMarks[nextPair.e2] != visitedEpoch) {
                        componentVisitedMarks[nextPair.e2] = visitedEpoch;
                        componentQueueScratch.push_back(nextPair.e2);
                    }
                }
            }
        }
    }

    return components;
}

IncrementalBitrussIndex::LocalWorkspace IncrementalBitrussIndex::buildLocalWorkspace(const vector<int>& componentEdges,
                                                                                      const StaticScopeIndex& idx,
                                                                                      const DynamicState& st) {
    LocalWorkspace ws;
    ws.globalEdges = componentEdges;
    ws.edges.resize(componentEdges.size());
    ws.blooms.reserve(componentEdges.size());
    ws.newTau.assign(componentEdges.size(), 0);

    const uint32_t edgeLocalEpoch = prepareSparseScratch(workspaceEdgeLocalMarks,
                                                         workspaceEdgeLocalValues,
                                                         workspaceEdgeLocalEpoch,
                                                         idx.edges.size());
    const uint32_t bloomLocalEpoch = prepareSparseScratch(workspaceBloomLocalMarks,
                                                          workspaceBloomLocalValues,
                                                          workspaceBloomLocalEpoch,
                                                          idx.bloomToPairs.size());
    workspaceEdgePairCountScratch.assign(componentEdges.size(), 0);
    workspaceBloomPairCountScratch.clear();
    workspaceBloomPairCountScratch.reserve(componentEdges.size());

    for (int localEdge = 0; localEdge < static_cast<int>(componentEdges.size()); ++localEdge) {
        const int globalEdge = componentEdges[localEdge];
        workspaceEdgeLocalMarks[globalEdge] = edgeLocalEpoch;
        workspaceEdgeLocalValues[globalEdge] = localEdge;
        ws.edges[localEdge].globalEdge = globalEdge;
        ws.edges[localEdge].support = 0;
        ws.edges[localEdge].alive = true;
        ws.edges[localEdge].pairIds.clear();
    }

    int localPairCount = 0;
    for (int globalEdge : componentEdges) {
        for (int pairId : idx.edgeToPairs[globalEdge]) {
            const StaticPair& pair = idx.pairs[pairId];
            if (!(st.activeEdge[pair.e1] && st.activeEdge[pair.e2])) {
                continue;
            }
            if (workspaceBloomLocalMarks[pair.bloomId] != bloomLocalEpoch) {
                workspaceBloomLocalMarks[pair.bloomId] = bloomLocalEpoch;
                workspaceBloomLocalValues[pair.bloomId] = static_cast<int>(ws.blooms.size());
                ws.blooms.push_back({pair.bloomId, 0, 0, {}});
                workspaceBloomPairCountScratch.push_back(0);
            }

            int localA = workspaceEdgeLocalMarks[pair.e1] == edgeLocalEpoch
                             ? workspaceEdgeLocalValues[pair.e1]
                             : -1;
            int localB = workspaceEdgeLocalMarks[pair.e2] == edgeLocalEpoch
                             ? workspaceEdgeLocalValues[pair.e2]
                             : -1;
            if (localA == -1 && localB == -1) {
                continue;
            }

            ++localPairCount;
            const int localBloom = workspaceBloomLocalValues[pair.bloomId];
            ++workspaceBloomPairCountScratch[localBloom];
            if (localA != -1) {
                ++workspaceEdgePairCountScratch[localA];
            }
            if (localB != -1 && localB != localA) {
                ++workspaceEdgePairCountScratch[localB];
            }
        }
    }

    ws.pairs.reserve(localPairCount);
    for (int localEdge = 0; localEdge < static_cast<int>(ws.edges.size()); ++localEdge) {
        ws.edges[localEdge].pairIds.reserve(workspaceEdgePairCountScratch[localEdge]);
    }
    for (int localBloom = 0; localBloom < static_cast<int>(ws.blooms.size()); ++localBloom) {
        ws.blooms[localBloom].pairIds.clear();
        ws.blooms[localBloom].pairIds.reserve(workspaceBloomPairCountScratch[localBloom]);
        ws.blooms[localBloom].livePairCount = 0;
        ws.blooms[localBloom].fixedPairCount = 0;
    }

    for (int localBloom = 0; localBloom < static_cast<int>(ws.blooms.size()); ++localBloom) {
        LocalBloom& bloom = ws.blooms[localBloom];
        for (int pairId : idx.bloomToPairs[bloom.globalBloom]) {
            const StaticPair& pair = idx.pairs[pairId];
            if (!(st.activeEdge[pair.e1] && st.activeEdge[pair.e2])) {
                continue;
            }

            int localA = workspaceEdgeLocalMarks[pair.e1] == edgeLocalEpoch
                             ? workspaceEdgeLocalValues[pair.e1]
                             : -1;
            int localB = workspaceEdgeLocalMarks[pair.e2] == edgeLocalEpoch
                             ? workspaceEdgeLocalValues[pair.e2]
                             : -1;
            if (localA == -1 && localB == -1) {
                ++bloom.fixedPairCount;
                ++bloom.livePairCount;
                continue;
            }

            int localPair = static_cast<int>(ws.pairs.size());
            ws.pairs.push_back({localBloom, localA, localB, true});
            bloom.pairIds.push_back(localPair);
            ++bloom.livePairCount;

            if (localA != -1) {
                ws.edges[localA].pairIds.push_back(localPair);
            }
            if (localB != -1 && localB != localA) {
                ws.edges[localB].pairIds.push_back(localPair);
            }
        }
    }

    for (int localEdge = 0; localEdge < static_cast<int>(ws.edges.size()); ++localEdge) {
        int support = 0;
        for (int pairId : ws.edges[localEdge].pairIds) {
            const LocalPair& pair = ws.pairs[pairId];
            if (!pair.alive) {
                continue;
            }
            support += ws.blooms[pair.bloomLocal].livePairCount - 1;
        }
        ws.edges[localEdge].support = support;
    }

    return ws;
}

vector<int> IncrementalBitrussIndex::runLocalDecomposition(LocalWorkspace ws) {
    int maxSupport = 0;
    for (int localEdge = 0; localEdge < static_cast<int>(ws.edges.size()); ++localEdge) {
        maxSupport = max(maxSupport, ws.edges[localEdge].support);
    }

    vector<int> initialBucketSizes(maxSupport + 1, 0);
    for (const LocalEdge& edge : ws.edges) {
        ++initialBucketSizes[edge.support];
    }
    vector<vector<int>> buckets(maxSupport + 1);
    for (int threshold = 0; threshold <= maxSupport; ++threshold) {
        buckets[threshold].reserve(initialBucketSizes[threshold]);
    }
    for (int localEdge = 0; localEdge < static_cast<int>(ws.edges.size()); ++localEdge) {
        buckets[ws.edges[localEdge].support].push_back(localEdge);
    }

    auto scheduleEdge = [&](int edgeId, int threshold) {
        if (edgeId == -1 || !ws.edges[edgeId].alive) {
            return;
        }
        int support = ws.edges[edgeId].support;
        if (support < 0) {
            support = 0;
            ws.edges[edgeId].support = 0;
        }
        if (support <= threshold) {
            buckets[threshold].push_back(edgeId);
        } else {
            buckets[support].push_back(edgeId);
        }
    };

    for (int threshold = 0; threshold <= maxSupport; ++threshold) {
        size_t head = 0;
        while (head < buckets[threshold].size()) {
            int localEdge = buckets[threshold][head++];
            if (!ws.edges[localEdge].alive) {
                continue;
            }
            if (ws.edges[localEdge].support > threshold) {
                continue;
            }

            ws.edges[localEdge].alive = false;
            ws.newTau[localEdge] = threshold;

            for (int pairId : ws.edges[localEdge].pairIds) {
                LocalPair& pair = ws.pairs[pairId];
                if (!pair.alive) {
                    continue;
                }

                LocalBloom& bloom = ws.blooms[pair.bloomLocal];
                int oldLive = bloom.livePairCount;
                pair.alive = false;
                --bloom.livePairCount;

                int otherEdge = (pair.edgeA == localEdge) ? pair.edgeB : pair.edgeA;
                if (otherEdge != -1 && ws.edges[otherEdge].alive) {
                    ws.edges[otherEdge].support -= (oldLive - 1);
                    if (ws.edges[otherEdge].support < 0) {
                        ws.edges[otherEdge].support = 0;
                    }
                    scheduleEdge(otherEdge, threshold);
                }

                for (int otherPairId : bloom.pairIds) {
                    if (otherPairId == pairId || !ws.pairs[otherPairId].alive) {
                        continue;
                    }

                    int edgeA = ws.pairs[otherPairId].edgeA;
                    int edgeB = ws.pairs[otherPairId].edgeB;

                    if (edgeA != -1 && ws.edges[edgeA].alive) {
                        --ws.edges[edgeA].support;
                        if (ws.edges[edgeA].support < 0) {
                            ws.edges[edgeA].support = 0;
                        }
                        scheduleEdge(edgeA, threshold);
                    }
                    if (edgeB != -1 && edgeB != edgeA && ws.edges[edgeB].alive) {
                        --ws.edges[edgeB].support;
                        if (ws.edges[edgeB].support < 0) {
                            ws.edges[edgeB].support = 0;
                        }
                        scheduleEdge(edgeB, threshold);
                    }
                }
            }
        }
    }

    for (int localEdge = 0; localEdge < static_cast<int>(ws.edges.size()); ++localEdge) {
        if (ws.edges[localEdge].alive) {
            ws.newTau[localEdge] = ws.edges[localEdge].support;
            ws.edges[localEdge].alive = false;
        }
    }
    return ws.newTau;
}

void IncrementalBitrussIndex::setNodeActive(int node, uint8_t newValue) {
    if (st.activeNode[node] == newValue) {
        return;
    }
    nodeActiveTrail.push_back({node, st.activeNode[node]});
    st.activeNode[node] = newValue;
}

void IncrementalBitrussIndex::setEdgeActive(int edge, uint8_t newValue) {
    if (st.activeEdge[edge] == newValue) {
        return;
    }
    edgeActiveTrail.push_back({edge, st.activeEdge[edge]});
    st.activeEdge[edge] = newValue;
}

void IncrementalBitrussIndex::setTau(int edge, int newValue) {
    if (st.tau[edge] == newValue) {
        return;
    }
    tauTrail.push_back({edge, st.tau[edge], newValue});
    st.tau[edge] = newValue;
}

void IncrementalBitrussIndex::setNodeMaxTau(int node, int newValue) {
    if (st.nodeMaxTau[node] == newValue) {
        return;
    }
    nodeMaxTrail.push_back({node, st.nodeMaxTau[node]});
    st.nodeMaxTau[node] = newValue;
}

void IncrementalBitrussIndex::setBloomLivePairCount(int bloom, int newValue) {
    if (st.bloomLivePairCount[bloom] == newValue) {
        return;
    }
    bloomLivePairTrail.push_back({bloom, st.bloomLivePairCount[bloom]});
    st.bloomLivePairCount[bloom] = newValue;
}

int IncrementalBitrussIndex::recomputeNodeMaxTau(int node) const {
    if (node <= 0 || node >= static_cast<int>(idx.nodeIncidentEdges.size())) {
        return 0;
    }
    if (!st.activeNode[node]) {
        return 0;
    }
    int best = 0;
    for (int edgeId : idx.nodeIncidentEdges[node]) {
        if (!st.activeEdge[edgeId]) {
            continue;
        }
        best = max(best, st.tau[edgeId]);
    }
    return best;
}
