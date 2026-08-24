#ifndef SKBCSV4_INCREMENTAL_BITRUSS_H
#define SKBCSV4_INCREMENTAL_BITRUSS_H

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

class BipartiteGraph;

class IncrementalBitrussIndex {
public:
    struct Snapshot {
        std::size_t nodeActiveTrailSize{0};
        std::size_t edgeActiveTrailSize{0};
        std::size_t tauTrailSize{0};
        std::size_t nodeMaxTrailSize{0};
        std::size_t bloomLivePairTrailSize{0};
    };

    // Internal data shapes used by the implementation. Kept public so the
    // export helper in the .cpp file can assemble them without widening Graph.
    struct EdgeEndpoints {
        int u{0};
        int v{0};
    };

    struct StaticPair {
        int bloomId{0};
        int e1{-1};
        int e2{-1};
    };

    struct StaticScopeIndex {
        std::vector<EdgeEndpoints> edges;
        std::vector<std::vector<int>> nodeIncidentEdges;
        std::vector<StaticPair> pairs;
        std::vector<std::vector<int>> bloomToPairs;
        std::vector<std::vector<int>> edgeToPairs;
        std::unordered_map<long long, int> endpointToEdgeId;
    };

    struct DynamicState {
        std::vector<uint8_t> activeNode;
        std::vector<uint8_t> activeEdge;
        std::vector<int> tau;
        std::vector<int> nodeMaxTau;
        std::vector<int> bloomLivePairCount;
    };

    struct LocalPair {
        int bloomLocal{-1};
        int edgeA{-1};
        int edgeB{-1};
        bool alive{true};
    };

    struct LocalBloom {
        int globalBloom{-1};
        int livePairCount{0};
        int fixedPairCount{0};
        std::vector<int> pairIds;
    };

    struct LocalEdge {
        int globalEdge{-1};
        int support{0};
        bool alive{true};
        std::vector<int> pairIds;
    };

    struct LocalWorkspace {
        std::vector<int> globalEdges;
        std::vector<LocalEdge> edges;
        std::vector<LocalPair> pairs;
        std::vector<LocalBloom> blooms;
        std::vector<int> newTau;
    };

    struct EdgeTauChange {
        int edge{0};
        int oldTau{0};
        int newTau{0};
    };

    struct DeleteUpdateSummary {
        std::vector<int> deletedNodes;
        std::vector<int> deletedEdges;
        std::vector<EdgeTauChange> tauChangedEdges;
        std::vector<int> touchedNodes;
    };

    struct NodeActiveChange {
        int node{0};
        uint8_t oldValue{0};
    };

    struct EdgeActiveChange {
        int edge{0};
        uint8_t oldValue{0};
    };

    struct NodeMaxChange {
        int node{0};
        int oldValue{0};
    };

    struct BloomLivePairCountChange {
        int bloom{0};
        int oldValue{0};
    };

    IncrementalBitrussIndex(const BipartiteGraph& g,
                            const std::vector<bool>& activeNodes,
                            const std::vector<int>& activeDegree);

    Snapshot checkpoint() const;
    void rollback(const Snapshot& snapshot);

    DeleteUpdateSummary deleteNodes(const std::vector<int>& nodesToDelete);

    const StaticScopeIndex& staticIndex() const noexcept;
    const DynamicState& currentState() const noexcept;

    // Returns the current active-graph maximum incident edge tau for `node`.
    // This is not the later search-level node-tau semantics.
    int nodeMaxTau(int node) const;

private:

    StaticScopeIndex idx;
    DynamicState st;

    std::vector<NodeActiveChange> nodeActiveTrail;
    std::vector<EdgeActiveChange> edgeActiveTrail;
    std::vector<EdgeTauChange> tauTrail;
    std::vector<NodeMaxChange> nodeMaxTrail;
    std::vector<BloomLivePairCountChange> bloomLivePairTrail;
    std::vector<uint32_t> componentAffectedMarks;
    std::vector<uint32_t> componentVisitedMarks;
    std::vector<uint32_t> componentBloomMarks;
    std::vector<int> componentQueueScratch;
    std::vector<uint32_t> workspaceEdgeLocalMarks;
    std::vector<int> workspaceEdgeLocalValues;
    std::vector<uint32_t> workspaceBloomLocalMarks;
    std::vector<int> workspaceBloomLocalValues;
    std::vector<int> workspaceEdgePairCountScratch;
    std::vector<int> workspaceBloomPairCountScratch;
    std::vector<uint32_t> deleteSeenEdgeMarks;
    std::vector<uint32_t> deleteVisitedEdgeMarks;
    std::vector<uint32_t> deleteVisitedBloomMarks;
    std::vector<uint32_t> deleteProcessedPairMarks;
    std::vector<uint32_t> deleteDeletedEdgeMarks;
    std::vector<uint32_t> deleteBloomDeltaMarks;
    std::vector<int> deleteBloomDelta;
    std::vector<int> deleteBloomTouched;
    uint32_t componentAffectedEpoch{0};
    uint32_t componentVisitedEpoch{0};
    uint32_t componentBloomEpoch{0};
    uint32_t workspaceEdgeLocalEpoch{0};
    uint32_t workspaceBloomLocalEpoch{0};
    uint32_t deleteSeenEdgeEpoch{0};
    uint32_t deleteVisitedEdgeEpoch{0};
    uint32_t deleteVisitedBloomEpoch{0};
    uint32_t deleteProcessedPairEpoch{0};
    uint32_t deleteDeletedEdgeEpoch{0};
    uint32_t deleteBloomDeltaEpoch{0};

    static long long edgeKey(int u, int v);

    static StaticScopeIndex buildStaticIndexAndInitialState(const BipartiteGraph& g,
                                                            const std::vector<bool>& activeNodes,
                                                            const std::vector<int>& activeDegree,
                                                            DynamicState& st);

    std::vector<int> collectDeletedEdges(const std::vector<int>& nodesToDelete);

    static std::vector<int> buildBloomLivePairCount(const StaticScopeIndex& idx,
                                                    const DynamicState& st);

    std::vector<int> findAffectedEdges(const std::vector<int>& deletedEdges,
                                       const std::vector<int>& livePairCount);

    std::vector<std::vector<int>> splitAffectedComponents(const std::vector<int>& affectedEdges,
                                                          const StaticScopeIndex& idx,
                                                          const DynamicState& st);

    LocalWorkspace buildLocalWorkspace(const std::vector<int>& componentEdges,
                                       const StaticScopeIndex& idx,
                                       const DynamicState& st);

    static std::vector<int> runLocalDecomposition(LocalWorkspace ws);

    void setNodeActive(int node, uint8_t newValue);
    void setEdgeActive(int edge, uint8_t newValue);
    void setTau(int edge, int newValue);
    void setNodeMaxTau(int node, int newValue);
    void setBloomLivePairCount(int bloom, int newValue);
    int recomputeNodeMaxTau(int node) const;
};

#endif // SKBCSV4_INCREMENTAL_BITRUSS_H
