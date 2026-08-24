#include "search_engine.h"

#include "search_common.h"
#include "search_heuristic.h"

#include "BipartiteGraph.h"
#include "graph.h"
#include "incremental_bitruss.h"
#include "incremental_node_tau.h"

#include <algorithm>
#include <bit>
#include <climits>
#include <cmath>
#include <cstdint>
#include <limits>
#include <iostream>
#include <chrono>
#include <memory>
#include <queue>
#include <stdexcept>
#include <tuple>

using namespace std;
namespace {

double ElapsedMs(const chrono::steady_clock::time_point& start) {
    return chrono::duration<double, milli>(chrono::steady_clock::now() - start).count();
}

bool ShouldDumpFirstUb5FeasibleState(const SearchConfig& cfg) {
    return cfg.verboseOutput && cfg.dataname == "dblp" && cfg.Su == 5 && cfg.Sl == 5 && cfg.q == 13;
}

void DumpFirstUb5FeasibleStateOnce(const unordered_set<int>& C,
                                   const vector<int>& R,
                                   const BipartiteGraph& g,
                                   const vector<char>& visited,
                                   const SearchConfig& cfg) {
    static bool dumped = false;
    if (dumped || !ShouldDumpFirstUb5FeasibleState(cfg)) return;
    if (C.size() < 3) return;
    dumped = true;

    vector<int> cNodes(C.begin(), C.end());
    sort(cNodes.begin(), cNodes.end());

    vector<int> rNodes = R;
    sort(rNodes.begin(), rNodes.end());

    vector<int> compUNodes;
    vector<int> compLNodes;
    for (int node = 1; node <= g.numberOfNodes; ++node) {
        if (node >= static_cast<int>(visited.size()) || !visited[node]) continue;
        if (g.nodeToType[node] == 1) compUNodes.push_back(node);
        else compLNodes.push_back(node);
    }

    cout << "[UB5-dump] C.size=" << cNodes.size()
         << " R.size=" << rNodes.size()
         << " compU.size=" << compUNodes.size()
         << " compL.size=" << compLNodes.size() << endl;

    cout << "[UB5-dump] C:";
    for (int node : cNodes) cout << " " << node;
    cout << endl;

    cout << "[UB5-dump] R:";
    for (int node : rNodes) cout << " " << node;
    cout << endl;

    cout << "[UB5-dump] compU:";
    for (int node : compUNodes) cout << " " << node;
    cout << endl;

    cout << "[UB5-dump] compL:";
    for (int node : compLNodes) cout << " " << node;
    cout << endl;
}

bool isAvailableNode(const vector<char>& inA, int node) {
    return node >= 0 && node < static_cast<int>(inA.size()) && inA[node] != 0;
}

bool HasActiveAdj(const BipartiteGraph& g, int u, int v, const vector<int>& activeDegree) {
    if (u < 0 || u >= static_cast<int>(g.adjList.size())) return false;
    const int limit = std::min<int>(activeDegree[u], g.adjList[u].size());
    for (int i = 0; i < limit; ++i) {
        if (g.adjList[u][i].first == v) return true;
    }
    return false;
}

struct WitnessScratch {
    explicit WitnessScratch(int numberOfNodes)
        : nodeEpoch(numberOfNodes + 1, 0), nodeIndex(numberOfNodes + 1, -1) {}

    int beginRound() {
        if (currentEpoch == std::numeric_limits<int>::max()) {
            std::fill(nodeEpoch.begin(), nodeEpoch.end(), 0);
            currentEpoch = 1;
        }
        return currentEpoch++;
    }

    vector<int> nodeEpoch;
    vector<int> nodeIndex;
    vector<int> sideNodes;
    vector<int> primaryDeg;
    vector<int> secondaryDeg;
    int currentEpoch{1};
};

struct EnumScratch {
    explicit EnumScratch(int numberOfNodes)
        : witness(numberOfNodes),
          available(numberOfNodes + 1, 0),
          reachable(numberOfNodes + 1, 0),
          ub5Visited(numberOfNodes + 1, 0),
          ckqVisited(numberOfNodes + 1, 0),
          dominationNeighbor(numberOfNodes + 1, 0),
          cUAdjacentCountForL(numberOfNodes + 1, 0),
          cLAdjacentCountForU(numberOfNodes + 1, 0),
          localDegree(numberOfNodes + 1, 0),
          pairInA(numberOfNodes + 1, 0),
          pairCandidateIndex(numberOfNodes + 1, -1),
          pairCIndex(numberOfNodes + 1, -1),
          pairCandidateIndexEpoch(numberOfNodes + 1, 0),
          pairCIndexEpoch(numberOfNodes + 1, 0),
          pairWitness(numberOfNodes),
          distanceDist(numberOfNodes + 1, -1),
          distanceMaxDist(numberOfNodes + 1, -1) {}

    WitnessScratch witness;
    vector<char> available;
    vector<int> availableTouched;
    vector<char> reachable;
    vector<int> reachableTouched;
    vector<int> reachableQueue;
    vector<char> ub5Visited;
    vector<int> ub5VisitedTouched;
    vector<int> ub5Queue;
    vector<char> ckqVisited;
    vector<int> ckqVisitedTouched;
    vector<int> ckqQueue;
    vector<char> dominationNeighbor;
    vector<int> dominationTouched;
    vector<int> cUAdjacentCountForL;
    vector<int> cUAdjacentTouchedForL;
    vector<int> cLAdjacentCountForU;
    vector<int> cLAdjacentTouchedForU;
    vector<int> localDegree;
    vector<int> localDegreeTouched;
    vector<char> pairInA;
    vector<int> pairInATouched;
    vector<int> pairCandidateIndex;
    vector<int> pairCIndex;
    vector<uint32_t> pairCandidateIndexEpoch;
    vector<uint32_t> pairCIndexEpoch;
    uint32_t pairEpoch{0};
    WitnessScratch pairWitness;
    vector<int> distanceDist;
    vector<int> distanceVisited;
    vector<int> distanceQueue;
    vector<int> distanceMaxDist;
    vector<int> distanceMaxVisited;
};

uint32_t BeginPairFilterEpoch(EnumScratch& scratch) {
    if (scratch.pairEpoch == UINT32_MAX) {
        fill(scratch.pairCandidateIndexEpoch.begin(), scratch.pairCandidateIndexEpoch.end(), 0);
        fill(scratch.pairCIndexEpoch.begin(), scratch.pairCIndexEpoch.end(), 0);
        scratch.pairEpoch = 0;
    }
    return ++scratch.pairEpoch;
}

struct EnumActiveState {
    EnumActiveState(vector<bool>&& nodes, vector<int>&& degree)
        : activeNodes(make_shared<vector<bool>>(std::move(nodes))),
          activeDegree(make_shared<vector<int>>(std::move(degree))) {}

    void ensureUnique() {
        if (activeNodes.unique() && activeDegree.unique()) return;
        activeNodes = make_shared<vector<bool>>(*activeNodes);
        activeDegree = make_shared<vector<int>>(*activeDegree);
    }

    vector<bool>& nodes() { return *activeNodes; }
    vector<int>& degree() { return *activeDegree; }
    const vector<bool>& nodes() const { return *activeNodes; }
    const vector<int>& degree() const { return *activeDegree; }

    shared_ptr<vector<bool>> activeNodes;
    shared_ptr<vector<int>> activeDegree;
};

struct PendingDeletedState {
    explicit PendingDeletedState(int numberOfNodes)
        : marked(numberOfNodes + 1, 0) {}

    void add(int node) {
        if (node < 0 || node >= static_cast<int>(marked.size())) return;
        if (marked[node]) return;
        marked[node] = 1;
        nodes.push_back(node);
    }

    bool empty() const {
        return nodes.empty();
    }

    void clearAfterFlush() {
        nodes.clear();
    }

    vector<int> nodes;
    vector<char> marked;
};

void MarkNode(vector<char>& marks, vector<int>& touched, int node) {
    if (!marks[node]) {
        marks[node] = 1;
        touched.push_back(node);
    }
}

void ClearMarkedNodes(vector<char>& marks, vector<int>& touched) {
    for (int node : touched) {
        marks[node] = 0;
    }
    touched.clear();
}

void IncrementCounter(vector<int>& counts, vector<int>& touched, int node) {
    if (counts[node] == 0) {
        touched.push_back(node);
    }
    ++counts[node];
}

void ClearCounters(vector<int>& counts, vector<int>& touched) {
    for (int node : touched) {
        counts[node] = 0;
    }
    touched.clear();
}

void DeleteNodesFromActiveGraphDeferred(const vector<int>& nodesToDelete,
                                        BipartiteGraph& g,
                                        vector<bool>& activeNodes,
                                        vector<int>& activeDegree,
                                        PendingDeletedState& pendingDeleted) {
    for (int node : nodesToDelete) {
        if (node < 0 || node >= static_cast<int>(activeNodes.size())) continue;
        if (!activeNodes[node]) continue;
        g.removeActiveNode(node, activeDegree);
        activeDegree[node] = 0;
        activeNodes[node] = false;
        pendingDeleted.add(node);
    }
}

void DeleteNodesFromActiveGraphDeferred(const vector<int>& nodesToDelete,
                                        BipartiteGraph& g,
                                        EnumActiveState& activeState,
                                        PendingDeletedState& pendingDeleted) {
    bool detached = false;
    for (int node : nodesToDelete) {
        const auto& readNodes = activeState.nodes();
        if (node < 0 || node >= static_cast<int>(readNodes.size())) continue;
        if (!readNodes[node]) continue;
        if (!detached) {
            activeState.ensureUnique();
            detached = true;
        }
        auto& nodes = activeState.nodes();
        auto& degree = activeState.degree();
        g.removeActiveNode(node, degree);
        degree[node] = 0;
        nodes[node] = false;
        pendingDeleted.add(node);
    }
}

void FlushPendingDeleted(PendingDeletedState& pendingDeleted,
                         IncrementalBitrussIndex& incBit,
                         IncrementalNodeTauIndex& incNodeTau) {
    if (pendingDeleted.empty()) return;
    auto summary = incBit.deleteNodes(pendingDeleted.nodes);
    incNodeTau.applyDeleteSummary(incBit, summary);
    pendingDeleted.clearAfterFlush();
}

void FilterCapacityBlockedCandidates(vector<int>& candidateR,
                                      int Cu,
                                      int Cl,
                                      BipartiteGraph& g,
                                      vector<bool>& activeNodes,
                                      vector<int>& activeDegree,
                                      const SearchConfig& cfg,
                                      PendingDeletedState& pendingDeleted) {
    if (candidateR.empty()) return;
    if (Cu < cfg.Su && Cl < cfg.Sl) return;

    vector<int> reducedR;
    vector<int> removed;
    reducedR.reserve(candidateR.size());
    removed.reserve(candidateR.size());

    for (int node : candidateR) {
        const bool blockedByUCapacity = Cu >= cfg.Su && isUSide(g, node);
        const bool blockedByLCapacity = Cl >= cfg.Sl && isLSide(g, node);
        if (blockedByUCapacity || blockedByLCapacity) {
            removed.push_back(node);
        } else {
            reducedR.push_back(node);
        }
    }

    if (!removed.empty()) {
        DeleteNodesFromActiveGraphDeferred(removed, g, activeNodes, activeDegree, pendingDeleted);
    }
    candidateR = std::move(reducedR);
}

void FilterCapacityBlockedCandidates(vector<int>& candidateR,
                                      int Cu,
                                      int Cl,
                                      BipartiteGraph& g,
                                      EnumActiveState& activeState,
                                      const SearchConfig& cfg,
                                      PendingDeletedState& pendingDeleted) {
    if (candidateR.empty()) return;
    if (Cu < cfg.Su && Cl < cfg.Sl) return;

    vector<int> reducedR;
    vector<int> removed;
    reducedR.reserve(candidateR.size());
    removed.reserve(candidateR.size());

    for (int node : candidateR) {
        const bool blockedByUCapacity = Cu >= cfg.Su && isUSide(g, node);
        const bool blockedByLCapacity = Cl >= cfg.Sl && isLSide(g, node);
        if (blockedByUCapacity || blockedByLCapacity) {
            removed.push_back(node);
        } else {
            reducedR.push_back(node);
        }
    }

    if (!removed.empty()) {
        DeleteNodesFromActiveGraphDeferred(removed, g, activeState, pendingDeleted);
    }
    candidateR = std::move(reducedR);
}

int sumTopK(vector<int>& values, int k) {
    if (k <= 0 || values.empty()) return 0;
    if (k > static_cast<int>(values.size())) k = static_cast<int>(values.size());
    if (k == static_cast<int>(values.size())) {
        int sum = 0;
        for (int value : values) sum += value;
        return sum;
    }
    std::nth_element(values.begin(), values.begin() + k, values.end(), std::greater<int>());
    int sum = 0;
    for (int i = 0; i < k; ++i) sum += values[i];
    return sum;
}

int WitnessEdgeUpperBoundU(const unordered_set<int>& C,
                           int x,
                           int y,
                           const BipartiteGraph& g,
                           const vector<int>& activeDegree,
                           const vector<char>& inA,
                           const SearchConfig& cfg,
                           WitnessScratch& scratch) {
    const int leEpoch = scratch.beginRound();
    scratch.sideNodes.clear();
    scratch.primaryDeg.clear();
    scratch.secondaryDeg.clear();
    scratch.sideNodes.reserve(activeDegree[x]);
    scratch.secondaryDeg.reserve(activeDegree[x]);
    for (int a = 0; a < activeDegree[x]; ++a) {
        int l2 = g.adjList[x][a].first;
        if (l2 == -1 || l2 == y || !isAvailableNode(inA, l2) || !isLSide(g, l2)) continue;
        scratch.nodeEpoch[l2] = leEpoch;
        scratch.nodeIndex[l2] = static_cast<int>(scratch.sideNodes.size());
        scratch.sideNodes.push_back(l2);
        scratch.secondaryDeg.push_back(0);
    }

    int m_e = 0;
    int ueSize = 0;
    scratch.primaryDeg.reserve(activeDegree[y]);
    for (int a = 0; a < activeDegree[y]; ++a) {
        int u2 = g.adjList[y][a].first;
        if (u2 == -1 || u2 == x || !isAvailableNode(inA, u2) || !isUSide(g, u2)) continue;

        ++ueSize;
        int deg = 0;
        for (int b = 0; b < activeDegree[u2]; ++b) {
            int l2 = g.adjList[u2][b].first;
            if (l2 == -1 || !isAvailableNode(inA, l2) || scratch.nodeEpoch[l2] != leEpoch) continue;
            ++deg;
            ++m_e;
            ++scratch.secondaryDeg[scratch.nodeIndex[l2]];
        }
        scratch.primaryDeg.push_back(deg);
    }

    int mandatoryNonContribU = 0;
    for (int node : C) {
        if (node == x || !isUSide(g, node)) continue;
        bool contributes = false;
        for (int a = 0; a < activeDegree[node]; ++a) {
            int neigh = g.adjList[node][a].first;
            if (neigh == y) {
                contributes = true;
                break;
            }
        }
        if (!contributes) ++mandatoryNonContribU;
    }

    int mandatoryNonContribL = 0;
    for (int node : C) {
        if (!isLSide(g, node) || node == y) continue;
        if (scratch.nodeEpoch[node] != leEpoch) ++mandatoryNonContribL;
    }

    int p_e = cfg.Su - 1 - mandatoryNonContribU;
    int q_e = cfg.Sl - 1 - mandatoryNonContribL;
    if (p_e <= 0 || q_e <= 0) return 0;
    p_e = min(p_e, ueSize);
    q_e = min(q_e, static_cast<int>(scratch.sideNodes.size()));
    if (p_e <= 0 || q_e <= 0) return 0;

    const int topLeft = sumTopK(scratch.primaryDeg, p_e);
    const int topRight = sumTopK(scratch.secondaryDeg, q_e);
    return min({m_e, p_e * q_e, topLeft, topRight});
}

int WitnessEdgeUpperBoundL(const unordered_set<int>& C,
                           int x,
                           int y,
                           const BipartiteGraph& g,
                           const vector<int>& activeDegree,
                           const vector<char>& inA,
                           const SearchConfig& cfg,
                           WitnessScratch& scratch) {
    const int ueEpoch = scratch.beginRound();
    scratch.sideNodes.clear();
    scratch.primaryDeg.clear();
    scratch.secondaryDeg.clear();
    scratch.sideNodes.reserve(activeDegree[x]);
    scratch.secondaryDeg.reserve(activeDegree[x]);
    for (int a = 0; a < activeDegree[x]; ++a) {
        int u2 = g.adjList[x][a].first;
        if (u2 == -1 || u2 == y || !isAvailableNode(inA, u2) || !isUSide(g, u2)) continue;
        scratch.nodeEpoch[u2] = ueEpoch;
        scratch.nodeIndex[u2] = static_cast<int>(scratch.sideNodes.size());
        scratch.sideNodes.push_back(u2);
        scratch.secondaryDeg.push_back(0);
    }

    int m_e = 0;
    int leSize = 0;
    scratch.primaryDeg.reserve(activeDegree[y]);
    for (int a = 0; a < activeDegree[y]; ++a) {
        int l2 = g.adjList[y][a].first;
        if (l2 == -1 || l2 == x || !isAvailableNode(inA, l2) || !isLSide(g, l2)) continue;

        ++leSize;
        int deg = 0;
        for (int b = 0; b < activeDegree[l2]; ++b) {
            int u2 = g.adjList[l2][b].first;
            if (u2 == -1 || !isAvailableNode(inA, u2) || scratch.nodeEpoch[u2] != ueEpoch) continue;
            ++deg;
            ++m_e;
            ++scratch.secondaryDeg[scratch.nodeIndex[u2]];
        }
        scratch.primaryDeg.push_back(deg);
    }

    int mandatoryNonContribL = 0;
    for (int node : C) {
        if (node == x || !isLSide(g, node)) continue;
        bool contributes = false;
        for (int a = 0; a < activeDegree[node]; ++a) {
            int neigh = g.adjList[node][a].first;
            if (neigh == y) {
                contributes = true;
                break;
            }
        }
        if (!contributes) ++mandatoryNonContribL;
    }

    int mandatoryNonContribU = 0;
    for (int node : C) {
        if (!isUSide(g, node) || node == y) continue;
        if (scratch.nodeEpoch[node] != ueEpoch) ++mandatoryNonContribU;
    }

    int q_e = cfg.Sl - 1 - mandatoryNonContribL;
    int p_e = cfg.Su - 1 - mandatoryNonContribU;
    if (p_e <= 0 || q_e <= 0) return 0;
    p_e = min(p_e, static_cast<int>(scratch.sideNodes.size()));
    q_e = min(q_e, leSize);
    if (p_e <= 0 || q_e <= 0) return 0;

    const int topLeft = sumTopK(scratch.primaryDeg, q_e);
    const int topRight = sumTopK(scratch.secondaryDeg, p_e);
    return min({m_e, p_e * q_e, topLeft, topRight});
}

int BranchWitnessUpperBound(const unordered_set<int>& C,
                            const vector<int>& R,
                            const BipartiteGraph& g,
                            const vector<int>& activeDegree,
                            const SearchConfig& cfg,
                            EnumScratch& scratch) {
    if (C.empty()) return INT_MAX;

    for (int node : C) MarkNode(scratch.available, scratch.availableTouched, node);
    for (int node : R) MarkNode(scratch.available, scratch.availableTouched, node);

    int branchUB = INT_MAX;
    for (int x : C) {
        int nodeUB = 0;
        for (int a = 0; a < activeDegree[x]; ++a) {
            int y = g.adjList[x][a].first;
            if (y == -1 || !isAvailableNode(scratch.available, y)) continue;

            int edgeUB = isUSide(g, x)
                             ? WitnessEdgeUpperBoundU(C, x, y, g, activeDegree, scratch.available, cfg, scratch.witness)
                             : WitnessEdgeUpperBoundL(C, x, y, g, activeDegree, scratch.available, cfg, scratch.witness);
            nodeUB = max(nodeUB, edgeUB);
        }
        branchUB = min(branchUB, nodeUB);
    }

    ClearMarkedNodes(scratch.available, scratch.availableTouched);
    return branchUB == INT_MAX ? 0 : branchUB;
}

int RequiredPairOppositeDegree(bool nodeOnU, const SearchConfig& cfg, int targetK) {
    if (targetK <= 0) return 1;
    const int sameSideBudget = nodeOnU ? (cfg.Su - 1) : (cfg.Sl - 1);
    if (sameSideBudget <= 0) return INT_MAX / 4;
    return 1 + (targetK + sameSideBudget - 1) / sameSideBudget;
}

int IterativeWitnessEdgeCapacity(const BipartiteGraph& g,
                                 int u,
                                 int v,
                                 int degU,
                                 int degV,
                                 const SearchConfig& cfg) {
    if (degU <= 0 || degV <= 0) return 0;
    if (isUSide(g, u)) {
        const int otherL = min(max(degU - 1, 0), cfg.Sl - 1);
        const int otherU = min(max(degV - 1, 0), cfg.Su - 1);
        return otherL * otherU;
    }
    const int otherU = min(max(degU - 1, 0), cfg.Su - 1);
    const int otherL = min(max(degV - 1, 0), cfg.Sl - 1);
    return otherU * otherL;
}

int IterativeWitnessEdgeCapacityWithC(const BipartiteGraph& g,
                                      int u,
                                      int v,
                                      int degU,
                                      int degV,
                                      int totalCU,
                                      int totalCL,
                                      const vector<int>& cUAdjacentCountForL,
                                      const vector<int>& cLAdjacentCountForU,
                                      const SearchConfig& cfg) {
    const bool uOnU = isUSide(g, u);
    const int uNode = uOnU ? u : v;
    const int lNode = uOnU ? v : u;
    const int degUNode = uOnU ? degU : degV;
    const int degLNode = uOnU ? degV : degU;

    const int nonContribU = max(totalCU - cUAdjacentCountForL[lNode], 0);
    const int nonContribL = max(totalCL - cLAdjacentCountForU[uNode], 0);

    const int maxOtherL = max(cfg.Sl - 1 - nonContribL, 0);
    const int maxOtherU = max(cfg.Su - 1 - nonContribU, 0);
    const int otherL = min(max(degUNode - 1, 0), maxOtherL);
    const int otherU = min(max(degLNode - 1, 0), maxOtherU);
    return otherL * otherU;
}

bool PrunIterativeWitnessPeel(const unordered_set<int>& C,
                              const vector<int>& R,
                              const BipartiteGraph& g,
                              const vector<bool>& activeNodes,
                              const vector<int>& activeDegree,
                              const IncrementalBitrussIndex& incBit,
                              const SearchConfig& cfg,
                              SearchState& st,
                              EnumScratch& scratch) {
    const int targetK = st.ck + 1;
    if (targetK <= 0) return true;

    // Keep this reduction for upper-tree states where the search space is still wide.
    if (!(C.size() <= 4 || R.size() >= 40)) {
        return true;
    }

    for (int node : C) MarkNode(scratch.available, scratch.availableTouched, node);
    for (int node : R) MarkNode(scratch.available, scratch.availableTouched, node);
    auto clearUb5Scratch = [&scratch]() {
        ClearMarkedNodes(scratch.available, scratch.availableTouched);
        ClearMarkedNodes(scratch.ub5Visited, scratch.ub5VisitedTouched);
        ClearCounters(scratch.cUAdjacentCountForL, scratch.cUAdjacentTouchedForL);
        ClearCounters(scratch.cLAdjacentCountForU, scratch.cLAdjacentTouchedForU);
        ClearCounters(scratch.localDegree, scratch.localDegreeTouched);
    };
    if (!isAvailableNode(scratch.available, cfg.q)) {
        clearUb5Scratch();
        return false;
    }

    int totalCU = 0;
    int totalCL = 0;
    for (int node : C) {
        if (isUSide(g, node)) ++totalCU;
        else ++totalCL;
    }

    if (cfg.verboseOutput) {
        cout << "[UB5-start] ck=" << st.ck
             << " targetK=" << targetK
             << " C.size=" << C.size()
             << " R.size=" << R.size() << endl;
    }

    const auto& idx = incBit.staticIndex();
    const auto& state = incBit.currentState();
    const int edgeCount = static_cast<int>(idx.edges.size());
    vector<char> localActiveEdge(edgeCount, 0);
    vector<int> keptEdgeIds;
    keptEdgeIds.reserve(edgeCount / 8 + 1);

    int aliveEdges = 0;
    int initialCandidateEdges = 0;
    int edgeUbKeptEdges = 0;
    for (int e = 0; e < edgeCount; ++e) {
        if (!state.activeEdge[e]) continue;
        const int u = idx.edges[e].u;
        const int v = idx.edges[e].v;
        if (!activeNodes[u] || !activeNodes[v]) continue;
        if (activeDegree[u] <= 0 || activeDegree[v] <= 0) continue;
        if (!isAvailableNode(scratch.available, u) || !isAvailableNode(scratch.available, v)) continue;
        ++initialCandidateEdges;

        const int edgeUB = isUSide(g, u)
                               ? WitnessEdgeUpperBoundU(C, u, v, g, activeDegree, scratch.available, cfg, scratch.witness)
                               : WitnessEdgeUpperBoundU(C, v, u, g, activeDegree, scratch.available, cfg, scratch.witness);
        if (edgeUB < targetK) continue;
        ++edgeUbKeptEdges;

        localActiveEdge[e] = 1;
        keptEdgeIds.push_back(e);
        IncrementCounter(scratch.localDegree, scratch.localDegreeTouched, u);
        IncrementCounter(scratch.localDegree, scratch.localDegreeTouched, v);
        ++aliveEdges;
    }

    for (int e : keptEdgeIds) {
        const int u = idx.edges[e].u;
        const int v = idx.edges[e].v;
        if (C.count(u)) {
            if (isUSide(g, u)) IncrementCounter(scratch.cUAdjacentCountForL, scratch.cUAdjacentTouchedForL, v);
            else IncrementCounter(scratch.cLAdjacentCountForU, scratch.cLAdjacentTouchedForU, v);
        }
        if (C.count(v)) {
            if (isUSide(g, v)) IncrementCounter(scratch.cUAdjacentCountForL, scratch.cUAdjacentTouchedForL, u);
            else IncrementCounter(scratch.cLAdjacentCountForU, scratch.cLAdjacentTouchedForU, u);
        }
    }

    if (cfg.verboseOutput) {
        cout << "[UB5-build] candidateEdges=" << initialCandidateEdges
             << " keptEdges=" << edgeUbKeptEdges
             << " qDegree=" << scratch.localDegree[cfg.q] << endl;
    }

    if (aliveEdges == 0 || scratch.localDegree[cfg.q] == 0) {
        if (cfg.verboseOutput) {
            cout << "UB5: 0" << endl;
        }
        clearUb5Scratch();
        return false;
    }

    queue<int> peelQ;
    vector<char> queued(edgeCount, 0);
    int initialQueued = 0;
    int removedEdges = 0;
    auto enqueueIfInvalid = [&](int e) {
        if (!localActiveEdge[e] || queued[e]) return;
        const int u = idx.edges[e].u;
        const int v = idx.edges[e].v;
        if (IterativeWitnessEdgeCapacityWithC(g,
                                              u,
                                              v,
                                              scratch.localDegree[u],
                                              scratch.localDegree[v],
                                              totalCU,
                                              totalCL,
                                              scratch.cUAdjacentCountForL,
                                              scratch.cLAdjacentCountForU,
                                              cfg) < targetK) {
            queued[e] = 1;
            peelQ.push(e);
            ++initialQueued;
        }
    };

    for (int e : keptEdgeIds) {
        enqueueIfInvalid(e);
    }

    while (!peelQ.empty()) {
        const int e = peelQ.front();
        peelQ.pop();
        queued[e] = 0;
        if (!localActiveEdge[e]) continue;

        const int u = idx.edges[e].u;
        const int v = idx.edges[e].v;
        if (IterativeWitnessEdgeCapacityWithC(g,
                                              u,
                                              v,
                                              scratch.localDegree[u],
                                              scratch.localDegree[v],
                                              totalCU,
                                              totalCL,
                                              scratch.cUAdjacentCountForL,
                                              scratch.cLAdjacentCountForU,
                                              cfg) >= targetK) {
            continue;
        }

        localActiveEdge[e] = 0;
        --scratch.localDegree[u];
        --scratch.localDegree[v];
        if (C.count(u)) {
            if (isUSide(g, u)) --scratch.cUAdjacentCountForL[v];
            else --scratch.cLAdjacentCountForU[v];
        }
        if (C.count(v)) {
            if (isUSide(g, v)) --scratch.cUAdjacentCountForL[u];
            else --scratch.cLAdjacentCountForU[u];
        }
        --aliveEdges;
        ++removedEdges;

        for (int ne : idx.nodeIncidentEdges[u]) enqueueIfInvalid(ne);
        for (int ne : idx.nodeIncidentEdges[v]) enqueueIfInvalid(ne);
    }

    if (cfg.verboseOutput) {
        cout << "[UB5-peel] queued=" << initialQueued
             << " removedEdges=" << removedEdges
             << " remainingEdges=" << aliveEdges
             << " qDegree=" << scratch.localDegree[cfg.q] << endl;
    }

    if (scratch.localDegree[cfg.q] == 0) {
        if (cfg.verboseOutput) {
            cout << "UB5: 0" << endl;
        }
        clearUb5Scratch();
        return false;
    }

    scratch.ub5Queue.clear();
    MarkNode(scratch.ub5Visited, scratch.ub5VisitedTouched, cfg.q);
    scratch.ub5Queue.push_back(cfg.q);
    int compU = 0;
    int compL = 0;
    size_t bfsHead = 0;
    while (bfsHead < scratch.ub5Queue.size()) {
        const int node = scratch.ub5Queue[bfsHead++];
        if (isUSide(g, node)) ++compU;
        else ++compL;

        for (int e : idx.nodeIncidentEdges[node]) {
            if (!localActiveEdge[e]) continue;
            const int a = idx.edges[e].u;
            const int b = idx.edges[e].v;
            const int nei = (a == node) ? b : a;
            if (!scratch.ub5Visited[nei]) {
                MarkNode(scratch.ub5Visited, scratch.ub5VisitedTouched, nei);
                scratch.ub5Queue.push_back(nei);
            }
        }
    }

    bool allCVisited = true;
    for (int node : C) {
        if (!scratch.ub5Visited[node]) {
            allCVisited = false;
            break;
        }
    }

    const bool feasible = allCVisited && compU >= cfg.Su && compL >= cfg.Sl;
    if (cfg.verboseOutput) {
        cout << "[UB5-bfs] compU=" << compU
             << " compL=" << compL
             << " needU=" << cfg.Su
             << " needL=" << cfg.Sl
             << " allCVisited=" << (allCVisited ? 1 : 0)
             << " feasible=" << (feasible ? 1 : 0) << endl;
        cout << "UB5: " << (feasible ? targetK : 0) << " "
             << "edges=" << aliveEdges << " U=" << compU << " L=" << compL << endl;
    }
    if (feasible) {
        DumpFirstUb5FeasibleStateOnce(C, R, g, scratch.ub5Visited, cfg);
    }
    clearUb5Scratch();
    return feasible;
}

vector<int> FilterCandidatesByPairFeasibilityImpl(const unordered_set<int>& C,
                                                  const vector<int>& R,
                                                  const BipartiteGraph& g,
                                                  const vector<bool>& activeNodes,
                                                  const vector<int>& activeDegree,
                                                  const SearchConfig& cfg,
                                                  int ck,
                                                  EnumScratch& scratch) {
    using clock = std::chrono::steady_clock;
    vector<int> reducedR;
    reducedR = R;
    const int targetK = ck + 1;
    if (targetK <= 0) return reducedR;
    if (!(C.size() <= 6 || R.size() >= 30)) return reducedR;
    const auto buildStart = clock::now();

    const int N = g.numberOfNodes + 1;
    const uint32_t pairEpoch = BeginPairFilterEpoch(scratch);
    ClearMarkedNodes(scratch.pairInA, scratch.pairInATouched);
    vector<int> candidates;
    candidates.reserve(R.size());
    for (int node : R) {
        if (!activeNodes[node] || activeDegree[node] <= 0) continue;
        scratch.pairCandidateIndex[node] = static_cast<int>(candidates.size());
        scratch.pairCandidateIndexEpoch[node] = pairEpoch;
        candidates.push_back(node);
    }
    if (candidates.empty()) {
        reducedR.clear();
        return reducedR;
    }

    const int candidateCount = static_cast<int>(candidates.size());
    vector<int> cNodes;
    cNodes.reserve(C.size());
    for (int node : C) {
        if (node < 0 || node >= N) continue;
        if (!activeNodes[node] || activeDegree[node] <= 0) continue;
        scratch.pairCIndex[node] = static_cast<int>(cNodes.size());
        scratch.pairCIndexEpoch[node] = pairEpoch;
        cNodes.push_back(node);
    }
    const int cCount = static_cast<int>(cNodes.size());
    vector<pair<int, int>> pairArcs;
    vector<pair<int, int>> candidateToCArcs;
    vector<pair<int, int>> cToCandidateArcs;
    vector<pair<int, int>> cAdjArcs;
    vector<int> partnerCount(candidateCount, 0);
    vector<int> supportToC(candidateCount, 0);
    vector<char> alive(candidateCount, 1);
    vector<int> requiredOppDegree(candidateCount, 0);
    int edgeUbCalls = 0;
    int edgeUbSkippedByPrecheck = 0;
    for (int node : cNodes) MarkNode(scratch.pairInA, scratch.pairInATouched, node);
    for (int node : candidates) MarkNode(scratch.pairInA, scratch.pairInATouched, node);

    auto candidateIndexOf = [&](int node) {
        if (node < 0 || node >= N) return -1;
        return scratch.pairCandidateIndexEpoch[node] == pairEpoch ? scratch.pairCandidateIndex[node] : -1;
    };
    auto cIndexOf = [&](int node) {
        if (node < 0 || node >= N) return -1;
        return scratch.pairCIndexEpoch[node] == pairEpoch ? scratch.pairCIndex[node] : -1;
    };

    for (int idxCand = 0; idxCand < candidateCount; ++idxCand) {
        const int node = candidates[idxCand];
        const int nodeDegree = activeDegree[node];
        const bool nodeIsU = (g.nodeToType[node] == 0);
        const int need = RequiredPairOppositeDegree(nodeIsU, cfg, targetK);
        requiredOppDegree[idxCand] = need;
        int coarseOppDegree = 0;
        for (int a = 0; a < nodeDegree; ++a) {
            const int neigh = g.adjList[node][a].first;
            if (neigh == -1 || !activeNodes[neigh] || activeDegree[neigh] <= 0) continue;
            if (!scratch.pairInA[neigh]) continue;
            ++coarseOppDegree;
        }
        if (coarseOppDegree < need) {
            alive[idxCand] = 0;
            continue;
        }
        for (int a = 0; a < nodeDegree; ++a) {
            const int neigh = g.adjList[node][a].first;
            if (neigh == -1 || !activeNodes[neigh] || activeDegree[neigh] <= 0) continue;
            if (!scratch.pairInA[neigh]) continue;
            const int neighCIdx = cIndexOf(neigh);
            const int neighIdx = candidateIndexOf(neigh);
            if (neighCIdx == -1 && neighIdx == -1) continue;
            if (neighIdx != -1 && idxCand >= neighIdx) continue;
            const int cheapUb =
                IterativeWitnessEdgeCapacity(g, node, neigh, nodeDegree, activeDegree[neigh], cfg);
            if (cheapUb < targetK) {
                ++edgeUbSkippedByPrecheck;
                continue;
            }
            ++edgeUbCalls;
            const int edgeUB = nodeIsU
                                   ? WitnessEdgeUpperBoundU(C, node, neigh, g, activeDegree, scratch.pairInA, cfg, scratch.pairWitness)
                                   : WitnessEdgeUpperBoundL(C, node, neigh, g, activeDegree, scratch.pairInA, cfg, scratch.pairWitness);
            if (edgeUB < targetK) continue;

            if (neighCIdx != -1) {
                ++supportToC[idxCand];
                candidateToCArcs.emplace_back(idxCand, neighCIdx);
                cToCandidateArcs.emplace_back(neighCIdx, idxCand);
                continue;
            }

            pairArcs.emplace_back(idxCand, neighIdx);
            pairArcs.emplace_back(neighIdx, idxCand);
        }
    }

    for (int idxC = 0; idxC < cCount; ++idxC) {
        const int node = cNodes[idxC];
        const int nodeDegree = activeDegree[node];
        const bool nodeIsU = (g.nodeToType[node] == 0);
        for (int a = 0; a < nodeDegree; ++a) {
            const int neigh = g.adjList[node][a].first;
            if (neigh == -1 || !activeNodes[neigh] || activeDegree[neigh] <= 0) continue;
            if (!scratch.pairInA[neigh]) continue;
            const int neighCIdx = cIndexOf(neigh);
            if (neighCIdx == -1 || neighCIdx <= idxC) continue;
            const int cheapUb =
                IterativeWitnessEdgeCapacity(g, node, neigh, nodeDegree, activeDegree[neigh], cfg);
            if (cheapUb < targetK) {
                ++edgeUbSkippedByPrecheck;
                continue;
            }
            ++edgeUbCalls;
            const int edgeUB = nodeIsU
                                   ? WitnessEdgeUpperBoundU(C, node, neigh, g, activeDegree, scratch.pairInA, cfg, scratch.pairWitness)
                                   : WitnessEdgeUpperBoundL(C, node, neigh, g, activeDegree, scratch.pairInA, cfg, scratch.pairWitness);
            if (edgeUB < targetK) continue;
            cAdjArcs.emplace_back(idxC, neighCIdx);
            cAdjArcs.emplace_back(neighCIdx, idxC);
        }
    }

    auto buildCsr = [](int count,
                       const vector<pair<int, int>>& arcs,
                       vector<int>& offsets,
                       vector<int>& neighbors) {
        offsets.assign(count + 1, 0);
        for (const auto& arc : arcs) {
            ++offsets[arc.first + 1];
        }
        for (int i = 1; i <= count; ++i) {
            offsets[i] += offsets[i - 1];
        }
        vector<int> cursor = offsets;
        neighbors.assign(arcs.size(), 0);
        for (const auto& arc : arcs) {
            neighbors[cursor[arc.first]++] = arc.second;
        }
    };

    vector<int> pairOffsets;
    vector<int> pairNeighbors;
    vector<int> candidateToCOffsets;
    vector<int> candidateToCNeighbors;
    vector<int> cToCandidateOffsets;
    vector<int> cToCandidateNeighbors;
    vector<int> cAdjOffsets;
    vector<int> cAdjNeighbors;
    buildCsr(candidateCount, pairArcs, pairOffsets, pairNeighbors);
    buildCsr(candidateCount, candidateToCArcs, candidateToCOffsets, candidateToCNeighbors);
    buildCsr(cCount, cToCandidateArcs, cToCandidateOffsets, cToCandidateNeighbors);
    buildCsr(cCount, cAdjArcs, cAdjOffsets, cAdjNeighbors);

    for (int idxCand = 0; idxCand < candidateCount; ++idxCand) {
        partnerCount[idxCand] = pairOffsets[idxCand + 1] - pairOffsets[idxCand];
    }
    const auto buildEnd = clock::now();

    auto shouldDelete = [&](int idxCand) {
        if (!alive[idxCand]) return false;
        const int feasibleOppDegree = supportToC[idxCand] + partnerCount[idxCand];
        const int need = requiredOppDegree[idxCand];
        return feasibleOppDegree < need;
    };

    vector<int> qDelete;
    qDelete.reserve(candidateCount);
    for (int idxCand = 0; idxCand < candidateCount; ++idxCand) {
        if (shouldDelete(idxCand)) {
            qDelete.push_back(idxCand);
        }
    }

    const auto peelStart = clock::now();
    size_t deleteHead = 0;
    while (deleteHead < qDelete.size()) {
        const int idxCand = qDelete[deleteHead++];
        if (!alive[idxCand]) continue;
        alive[idxCand] = 0;

        for (int pos = pairOffsets[idxCand]; pos < pairOffsets[idxCand + 1]; ++pos) {
            const int neighIdx = pairNeighbors[pos];
            if (!alive[neighIdx]) continue;
            --partnerCount[neighIdx];
            if (shouldDelete(neighIdx)) {
                qDelete.push_back(neighIdx);
            }
        }
    }
    const auto peelEnd = clock::now();

    int aliveAfterPeel = 0;
    for (char flag : alive) {
        if (flag) ++aliveAfterPeel;
    }

    vector<char> visitedCand(candidateCount, 0);
    vector<char> visitedC(cCount, 0);
    vector<pair<char, int>> qReach;
    const int qCIdx = cIndexOf(cfg.q);
    if (qCIdx != -1) {
        visitedC[qCIdx] = 1;
        qReach.push_back({1, qCIdx});
    }

    size_t reachHead = 0;
    while (reachHead < qReach.size()) {
        const auto [isCNode, idx] = qReach[reachHead++];
        if (isCNode) {
            for (int pos = cAdjOffsets[idx]; pos < cAdjOffsets[idx + 1]; ++pos) {
                const int nextC = cAdjNeighbors[pos];
                if (visitedC[nextC]) continue;
                visitedC[nextC] = 1;
                qReach.push_back({1, nextC});
            }
            for (int pos = cToCandidateOffsets[idx]; pos < cToCandidateOffsets[idx + 1]; ++pos) {
                const int candIdx = cToCandidateNeighbors[pos];
                if (!alive[candIdx] || visitedCand[candIdx]) continue;
                visitedCand[candIdx] = 1;
                qReach.push_back({0, candIdx});
            }
            continue;
        }

        for (int pos = pairOffsets[idx]; pos < pairOffsets[idx + 1]; ++pos) {
            const int nextCand = pairNeighbors[pos];
            if (!alive[nextCand] || visitedCand[nextCand]) continue;
            visitedCand[nextCand] = 1;
            qReach.push_back({0, nextCand});
        }
        for (int pos = candidateToCOffsets[idx]; pos < candidateToCOffsets[idx + 1]; ++pos) {
            const int nextC = candidateToCNeighbors[pos];
            if (visitedC[nextC]) continue;
            visitedC[nextC] = 1;
            qReach.push_back({1, nextC});
        }
    }

    int keptU = 0;
    int keptL = 0;
    reducedR.clear();
    reducedR.reserve(R.size());
    for (int node : R) {
        const int idxCand = candidateIndexOf(node);
        if (idxCand >= 0 && alive[idxCand] && visitedCand[idxCand]) {
            reducedR.push_back(node);
            if (isUSide(g, node)) ++keptU;
            else ++keptL;
        }
    }

    // if (cfg.verboseOutput) {
    //     cout << "RED_PAIR: before=" << R.size()
    //          << " after=" << reducedR.size()
    //          << " keepU=" << keptU
    //          << " keepL=" << keptL << endl;
    // }
    if (cfg.traceOrdering) {
        const double buildMs = std::chrono::duration<double, std::milli>(buildEnd - buildStart).count();
        const double peelMs = std::chrono::duration<double, std::milli>(peelEnd - peelStart).count();
        cout << "[pair-filter-timing] build_ms=" << buildMs
             << " peel_ms=" << peelMs
             << " edgeub_calls=" << edgeUbCalls
             << " edgeub_skipped=" << edgeUbSkippedByPrecheck << '\n';
        cout << "[pair-q-reach] before=" << aliveAfterPeel
             << " after=" << reducedR.size() << '\n';
    }
    ClearMarkedNodes(scratch.pairInA, scratch.pairInATouched);
    return reducedR;
}

vector<int> ApplyDistanceReductionImpl(const unordered_set<int>& C,
                                       const vector<int>& candidateR,
                                       BipartiteGraph& g,
                                       vector<bool>& fallbackNodes,
                                       vector<int>& fallbackDegree,
                                       const SearchConfig& cfg,
                                       SearchState& st,
                                       PendingDeletedState& pendingDeleted,
                                       EnumScratch& scratch,
                                       EnumActiveState* owner) {
    auto getNodes = [&]() -> vector<bool>& {
        return owner != nullptr ? owner->nodes() : fallbackNodes;
    };
    auto getDegree = [&]() -> vector<int>& {
        return owner != nullptr ? owner->degree() : fallbackDegree;
    };

    vector<int>& distBuf = scratch.distanceDist;
    vector<int>& visitedBuf = scratch.distanceVisited;
    vector<int>& bfsQ = scratch.distanceQueue;
    vector<int>& maxDist = scratch.distanceMaxDist;
    vector<int>& maxDistVisited = scratch.distanceMaxVisited;
    visitedBuf.clear();
    bfsQ.clear();
    maxDistVisited.clear();

    for (int cnode : C) {
        bfs_single(g, cnode, getDegree(), distBuf, visitedBuf, bfsQ);

        for (int v : visitedBuf) {
            if (maxDist[v] == -1) {
                maxDistVisited.push_back(v);
                maxDist[v] = distBuf[v];
            } else {
                maxDist[v] = max(maxDist[v], distBuf[v]);
            }
        }
        for (int v : visitedBuf) distBuf[v] = -1;
        visitedBuf.clear();
    }

    vector<int> reducedR;
    reducedR.reserve(candidateR.size());
    for (int dnode : candidateR) {
        if (dnode < 0 || dnode >= static_cast<int>(getNodes().size())) continue;
        if (!getNodes()[dnode] || getDegree()[dnode] <= 0) continue;

        int dist = maxDist[dnode];
        if (dist == 0 || C.count(dnode)) {
            reducedR.push_back(dnode);
            continue;
        }

        bool shouldDelete = (dist < 0);
        if (!shouldDelete && isUSide(g, dnode)) {
            double w = omega(dist, st.ck + 1, cfg.Su);
            if (w > cfg.Sl) shouldDelete = true;
        } else if (!shouldDelete) {
            double w = omega(dist, st.ck + 1, cfg.Sl);
            if (w > cfg.Su) shouldDelete = true;
        }

        if (shouldDelete) {
            if (owner != nullptr) {
                owner->ensureUnique();
            }
            auto& activeNodes = getNodes();
            auto& activeDegree = getDegree();
            g.removeActiveNode(dnode, activeDegree);
            activeDegree[dnode] = 0;
            activeNodes[dnode] = false;
            pendingDeleted.add(dnode);
        } else {
            reducedR.push_back(dnode);
        }
    }
    for (int v : maxDistVisited) maxDist[v] = -1;
    maxDistVisited.clear();
    return reducedR;
}

vector<int> ApplyDistanceReduction(const unordered_set<int>& C,
                                   const vector<int>& candidateR,
                                   BipartiteGraph& g,
                                   vector<bool>& activeNodes,
                                   vector<int>& activeDegree,
                                   const SearchConfig& cfg,
                                   SearchState& st,
                                   PendingDeletedState& pendingDeleted,
                                   EnumScratch& scratch) {
    return ApplyDistanceReductionImpl(C,
                                      candidateR,
                                      g,
                                      activeNodes,
                                      activeDegree,
                                      cfg,
                                      st,
                                      pendingDeleted,
                                      scratch,
                                      nullptr);
}

vector<int> ApplyDistanceReduction(const unordered_set<int>& C,
                                   const vector<int>& candidateR,
                                   BipartiteGraph& g,
                                   EnumActiveState& activeState,
                                   const SearchConfig& cfg,
                                   SearchState& st,
                                   PendingDeletedState& pendingDeleted,
                                   EnumScratch& scratch) {
    return ApplyDistanceReductionImpl(C,
                                      candidateR,
                                      g,
                                      activeState.nodes(),
                                      activeState.degree(),
                                      cfg,
                                      st,
                                      pendingDeleted,
                                      scratch,
                                      &activeState);
}

vector<int> ApplyTauReduction(const unordered_set<int>& C,
                              const vector<int>& candidateR,
                              BipartiteGraph& g,
                              vector<bool>& activeNodes,
                              vector<int>& activeDegree,
                              IncrementalNodeTauIndex& incNodeTau,
                              SearchState& st,
                              PendingDeletedState& pendingDeleted) {
    vector<int> newR;
    unordered_map<int, int> supportByNode;
    unordered_map<int, int> bottleneckGainByNode;
    unordered_map<int, int> tauByNode;

    for (int cnode : C) {
        for (int a = 0; a < activeDegree[cnode]; a++) {
            int neighbor = g.adjList[cnode][a].first;
            if (neighbor == -1) continue;
            if (C.count(neighbor)) continue;
            ++supportByNode[neighbor];
        }
    }

    for (int node : candidateR) {
        if (activeDegree[node] == 0) continue;
        int tauNode = incNodeTau.nodeTau(node);
        if (tauNode <= st.ck) {
            g.removeActiveNode(node, activeDegree);
            activeDegree[node] = 0;
            activeNodes[node] = false;
            pendingDeleted.add(node);
            continue;
        }
        tauByNode[node] = tauNode;
    }

    return SortCandidatesByBottleneckSupportTau(candidateR, bottleneckGainByNode, supportByNode, tauByNode);
}

void ApplyDominationReduction(int node,
                              int startIndex,
                              const vector<int>& orderedR,
                              unordered_set<int>& X,
                              BipartiteGraph& g,
                              vector<bool>& activeNodes,
                              vector<int>& activeDegree,
                              EnumScratch& scratch,
                              PendingDeletedState& pendingDeleted) {
    for (int a = 0; a < activeDegree[node]; a++) {
        int neigh = g.adjList[node][a].first;
        if (neigh != -1 && !scratch.dominationNeighbor[neigh]) {
            scratch.dominationNeighbor[neigh] = 1;
            scratch.dominationTouched.push_back(neigh);
        }
    }

    vector<int> dominatedDeleted;
    for (int j = startIndex + 1; j < static_cast<int>(orderedR.size()); j++) {
        int nodey = orderedR[j];
        if (activeDegree[nodey] > activeDegree[node]) {
            continue;
        }
        bool isSubset = true;
        for (int a = 0; a < activeDegree[nodey]; a++) {
            int neigh = g.adjList[nodey][a].first;
            if (!scratch.dominationNeighbor[neigh]) {
                isSubset = false;
                break;
            }
        }
        if (isSubset) {
            g.removeActiveNode(nodey, activeDegree);
            activeDegree[nodey] = 0;
            activeNodes[nodey] = false;
            pendingDeleted.add(nodey);
            dominatedDeleted.push_back(nodey);
            X.insert(nodey);
        }
    }

    ClearMarkedNodes(scratch.dominationNeighbor, scratch.dominationTouched);
}

void ApplyDominationReduction(int node,
                              int startIndex,
                              const vector<int>& orderedR,
                              unordered_set<int>& X,
                              BipartiteGraph& g,
                              EnumActiveState& activeState,
                              EnumScratch& scratch,
                              PendingDeletedState& pendingDeleted) {
    const auto& activeDegreeForNode = activeState.degree();
    for (int a = 0; a < activeDegreeForNode[node]; a++) {
        int neigh = g.adjList[node][a].first;
        if (neigh != -1 && !scratch.dominationNeighbor[neigh]) {
            scratch.dominationNeighbor[neigh] = 1;
            scratch.dominationTouched.push_back(neigh);
        }
    }

    bool detached = false;
    vector<int> dominatedDeleted;
    for (int j = startIndex + 1; j < static_cast<int>(orderedR.size()); j++) {
        int nodey = orderedR[j];
        const auto& readDegree = activeState.degree();
        if (readDegree[nodey] > readDegree[node]) {
            continue;
        }
        bool isSubset = true;
        for (int a = 0; a < readDegree[nodey]; a++) {
            int neigh = g.adjList[nodey][a].first;
            if (!scratch.dominationNeighbor[neigh]) {
                isSubset = false;
                break;
            }
        }
        if (isSubset) {
            if (!detached) {
                activeState.ensureUnique();
                detached = true;
            }
            auto& activeNodes = activeState.nodes();
            auto& activeDegree = activeState.degree();
            g.removeActiveNode(nodey, activeDegree);
            activeDegree[nodey] = 0;
            activeNodes[nodey] = false;
            pendingDeleted.add(nodey);
            dominatedDeleted.push_back(nodey);
            X.insert(nodey);
        }
    }

    ClearMarkedNodes(scratch.dominationNeighbor, scratch.dominationTouched);
}

struct CandidateOrderingSnapshot {
    vector<int> orderedR;
    unordered_map<int, int> bottleneckGainByNode;
    unordered_map<int, int> supportByNode;
    unordered_map<int, int> tauByNode;
};

CandidateOrderingSnapshot BuildCandidateOrdering(const unordered_set<int>& C,
                                                 const vector<int>& candidateR,
                                                 const ExactSubgraphResult& exact,
                                                 const BipartiteGraph& g,
                                                 const vector<bool>& activeNodes,
                                                 const vector<int>& activeDegree,
                                                 IncrementalNodeTauIndex& incNodeTau) {
    unordered_map<int, int> supportByNode;
    unordered_map<int, int> bottleneckGainByNode =
        ComputeCriticalVertexGainByNode(C, candidateR, exact, g, activeNodes, activeDegree);
    unordered_map<int, int> tauByNode;

    for (int cnode : C) {
        for (int a = 0; a < activeDegree[cnode]; ++a) {
            const int neighbor = g.adjList[cnode][a].first;
            if (neighbor == -1) continue;
            if (neighbor < 0 || neighbor >= static_cast<int>(activeNodes.size())) continue;
            if (!activeNodes[neighbor]) continue;
            if (C.count(neighbor)) continue;
            ++supportByNode[neighbor];
        }
    }

    for (int node : candidateR) {
        if (node < 0 || node >= static_cast<int>(activeNodes.size())) continue;
        if (!activeNodes[node] || activeDegree[node] <= 0) continue;
        tauByNode[node] = incNodeTau.nodeTau(node);
    }

    CandidateOrderingSnapshot snapshot;
    snapshot.bottleneckGainByNode = bottleneckGainByNode;
    snapshot.supportByNode = supportByNode;
    snapshot.tauByNode = tauByNode;
    snapshot.orderedR = SortCandidatesByBottleneckSupportTau(candidateR,
                                                             bottleneckGainByNode,
                                                             supportByNode,
                                                             tauByNode);
    return snapshot;
}

}  // namespace

int ComputeRule6MaxNewEdgeUpperBound(const unordered_set<int>& Nodes,
                                     const vector<int>& R,
                                     int needU,
                                     int needL,
                                     const BipartiteGraph& g,
                                     const vector<int>& activeDegree);

static vector<int> CollectQuotaForcedNodes(const vector<int>& candidateR,
                                           int needU,
                                           int needL,
                                           int Ru,
                                           int Rl,
                                           const BipartiteGraph& g);

static int ChooseQuotaAwarePrioritySide(int needU,
                                        int needL,
                                        int Ru,
                                        int Rl);

static void ApplyQuotaAwareOrdering(vector<int>& orderedR,
                                    int prioritySide,
                                    const BipartiteGraph& g);

static bool CollectTargetFeasibleClosureForcedNodes(const unordered_set<int>& C,
                                                    const vector<int>& candidateR,
                                                    const BipartiteGraph& g,
                                                    const vector<bool>& activeNodes,
                                                    const vector<int>& activeDegree,
                                                    const SearchConfig& cfg,
                                                    int targetK,
                                                    int needU,
                                                    int needL,
                                                    EnumScratch& scratch,
                                                    vector<int>& forcedNodes);

static vector<int> RemoveForcedNodesFromCandidates(const vector<int>& candidateR,
                                                   const vector<int>& forcedNodes,
                                                   int maxNodeId);

static vector<int> CollectQuotaForcedNodes(const vector<int>& candidateR,
                                           int needU,
                                           int needL,
                                           int Ru,
                                           int Rl,
                                           const BipartiteGraph& g) {
    vector<int> forced;
    if (needU > 0 && Ru == needU) {
        for (int node : candidateR) {
            if (isUSide(g, node)) forced.push_back(node);
        }
    }
    if (needL > 0 && Rl == needL) {
        for (int node : candidateR) {
            if (isLSide(g, node)) forced.push_back(node);
        }
    }
    return forced;
}

static int ChooseQuotaAwarePrioritySide(int needU,
                                        int needL,
                                        int Ru,
                                        int Rl) {
    const int slackU = Ru - needU;
    const int slackL = Rl - needL;
    const bool scarceU = needU > 0 && slackU >= 0 && slackU <= 3 * needU;
    const bool scarceL = needL > 0 && slackL >= 0 && slackL <= 3 * needL;
    if (scarceU && !scarceL) return 0;
    if (!scarceU && scarceL) return 1;
    if (!scarceU && !scarceL) return -1;

    const long long lhs = static_cast<long long>(slackU) * needL;
    const long long rhs = static_cast<long long>(slackL) * needU;
    if (lhs != rhs) return lhs < rhs ? 0 : 1;
    return needU >= needL ? 0 : 1;
}

static void ApplyQuotaAwareOrdering(vector<int>& orderedR,
                                    int prioritySide,
                                    const BipartiteGraph& g) {
    if (prioritySide != 0 && prioritySide != 1) return;
    stable_partition(orderedR.begin(), orderedR.end(), [&](int node) {
        return g.nodeToType[node] == prioritySide;
    });
}

static vector<int> RemoveForcedNodesFromCandidates(const vector<int>& candidateR,
                                                   const vector<int>& forcedNodes,
                                                   int maxNodeId) {
    vector<char> forced(maxNodeId + 1, 0);
    for (int node : forcedNodes) {
        if (node >= 0 && node <= maxNodeId) forced[node] = 1;
    }

    vector<int> reduced;
    reduced.reserve(candidateR.size());
    for (int node : candidateR) {
        if (node >= 0 && node <= maxNodeId && forced[node]) continue;
        reduced.push_back(node);
    }
    return reduced;
}

static bool CollectTargetFeasibleClosureForcedNodes(const unordered_set<int>& C,
                                                    const vector<int>& candidateR,
                                                    const BipartiteGraph& g,
                                                    const vector<bool>& activeNodes,
                                                    const vector<int>& activeDegree,
                                                    const SearchConfig& cfg,
                                                    int targetK,
                                                    int needU,
                                                    int needL,
                                                    EnumScratch& scratch,
                                                    vector<int>& forcedNodes) {
    forcedNodes.clear();
    if (!(C.size() >= 8 || candidateR.size() <= 3000)) return true;

    for (int node : C) MarkNode(scratch.available, scratch.availableTouched, node);
    for (int node : candidateR) MarkNode(scratch.available, scratch.availableTouched, node);

    vector<char> forcedMark(g.numberOfNodes + 1, 0);
    int forcedU = 0;
    int forcedL = 0;

    for (int node : C) {
        if (node < 0 || node >= static_cast<int>(activeNodes.size())) {
            ClearMarkedNodes(scratch.available, scratch.availableTouched);
            return false;
        }
        if (!activeNodes[node] || activeDegree[node] <= 0) {
            ClearMarkedNodes(scratch.available, scratch.availableTouched);
            return false;
        }

        const bool nodeIsU = isUSide(g, node);
        const int required = RequiredPairOppositeDegree(nodeIsU, cfg, targetK);
        vector<int> feasibleOpposite;
        feasibleOpposite.reserve(activeDegree[node]);

        for (int a = 0; a < activeDegree[node]; ++a) {
            const int neigh = g.adjList[node][a].first;
            if (neigh == -1) continue;
            if (neigh < 0 || neigh >= static_cast<int>(activeNodes.size())) continue;
            if (!activeNodes[neigh] || activeDegree[neigh] <= 0) continue;
            if (!isAvailableNode(scratch.available, neigh)) continue;

            const int cheapUb =
                IterativeWitnessEdgeCapacity(g, node, neigh, activeDegree[node], activeDegree[neigh], cfg);
            if (cheapUb < targetK) continue;

            const int edgeUB = nodeIsU
                                   ? WitnessEdgeUpperBoundU(C, node, neigh, g, activeDegree, scratch.available, cfg, scratch.witness)
                                   : WitnessEdgeUpperBoundL(C, node, neigh, g, activeDegree, scratch.available, cfg, scratch.witness);
            if (edgeUB < targetK) continue;
            feasibleOpposite.push_back(neigh);
        }

        if (static_cast<int>(feasibleOpposite.size()) < required) {
            ClearMarkedNodes(scratch.available, scratch.availableTouched);
            return false;
        }

        if (static_cast<int>(feasibleOpposite.size()) == required) {
            for (int forcedNode : feasibleOpposite) {
                if (C.count(forcedNode)) continue;
                if (forcedNode < 0 || forcedNode > g.numberOfNodes || forcedMark[forcedNode]) continue;
                forcedMark[forcedNode] = 1;
                forcedNodes.push_back(forcedNode);
                if (isUSide(g, forcedNode)) ++forcedU;
                else ++forcedL;
            }
        }
    }

    ClearMarkedNodes(scratch.available, scratch.availableTouched);
    if (forcedU > needU || forcedL > needL) return false;
    return true;
}

vector<int> FilterCandidatesByPairFeasibility(const unordered_set<int>& C,
                                              const vector<int>& candidateR,
                                              const BipartiteGraph& g,
                                              const vector<bool>& activeNodes,
                                              const vector<int>& activeDegree,
                                              const SearchConfig& cfg,
                                              int ck) {
    EnumScratch scratch(g.numberOfNodes);
    return FilterCandidatesByPairFeasibilityImpl(C, candidateR, g, activeNodes, activeDegree, cfg, ck, scratch);
}

unordered_map<int, int> ComputeCriticalVertexGainByNode(const unordered_set<int>& C,
                                                        const vector<int>& candidateR,
                                                        const ExactSubgraphResult& exact,
                                                        const BipartiteGraph& g,
                                                        const vector<bool>& activeNodes,
                                                        const vector<int>& activeDegree) {
    unordered_map<int, int> gainByNode;
    if (C.empty()) return gainByNode;

    unordered_map<int, int> nodeTauInC;
    int tauC = INT_MAX;
    for (int node : C) {
        int tauv = 0;
        const int compressedNode = exact.nodeToIndex.at(node);
        auto it = exact.bitrussness.find(compressedNode);
        if (it != exact.bitrussness.end()) {
            for (const auto& [innerKey, value] : it->second) {
                (void)innerKey;
                tauv = max(tauv, value);
            }
        }
        nodeTauInC[node] = tauv;
        tauC = min(tauC, tauv);
    }
    if (tauC == INT_MAX) tauC = 0;

    unordered_map<int, int> degAtK;
    int minDegAtK = INT_MAX;
    for (int node : C) {
        int deg = 0;
        const int compressedNode = exact.nodeToIndex.at(node);
        auto it = exact.bitrussness.find(compressedNode);
        if (it != exact.bitrussness.end()) {
            for (const auto& [innerKey, value] : it->second) {
                (void)innerKey;
                if (value >= tauC) {
                    ++deg;
                }
            }
        }
        degAtK[node] = deg;
        minDegAtK = min(minDegAtK, deg);
    }
    if (minDegAtK == INT_MAX) minDegAtK = 0;

    unordered_set<int> criticalVertices;
    for (int node : C) {
        if (degAtK[node] == minDegAtK) {
            criticalVertices.insert(node);
        }
    }

    for (int node : candidateR) {
        if (node < 0 || node >= static_cast<int>(activeNodes.size())) continue;
        if (!activeNodes[node]) continue;

        int gain = 0;
        for (int a = 0; a < activeDegree[node]; ++a) {
            const int neighbor = g.adjList[node][a].first;
            if (neighbor == -1) continue;
            if (criticalVertices.count(neighbor)) {
                ++gain;
            }
        }
        gainByNode[node] = gain;
    }
    return gainByNode;
}

vector<int> SortCandidatesByBottleneckSupportTau(const vector<int>& candidateR,
                                                 const unordered_map<int, int>& bottleneckGainByNode,
                                                 const unordered_map<int, int>& supportByNode,
                                                 const unordered_map<int, int>& tauByNode) {
    vector<int> ordered = candidateR;
    ordered.erase(remove_if(ordered.begin(),
                            ordered.end(),
                            [&tauByNode](int node) {
                                return tauByNode.find(node) == tauByNode.end();
                            }),
                  ordered.end());

    sort(ordered.begin(), ordered.end(),
         [&bottleneckGainByNode, &supportByNode, &tauByNode](int lhs, int rhs) {
             const int lhsBottleneck = bottleneckGainByNode.contains(lhs) ? bottleneckGainByNode.at(lhs) : 0;
             const int rhsBottleneck = bottleneckGainByNode.contains(rhs) ? bottleneckGainByNode.at(rhs) : 0;
             if (lhsBottleneck != rhsBottleneck) return lhsBottleneck > rhsBottleneck;

             const int lhsSupport = supportByNode.contains(lhs) ? supportByNode.at(lhs) : 0;
             const int rhsSupport = supportByNode.contains(rhs) ? supportByNode.at(rhs) : 0;
             if (lhsSupport != rhsSupport) return lhsSupport > rhsSupport;

             const int lhsTau = tauByNode.at(lhs);
             const int rhsTau = tauByNode.at(rhs);
             if (lhsTau != rhsTau) return lhsTau > rhsTau;

             return lhs < rhs;
         });
    return ordered;
}

bool PrunWitnessUpperBound(const unordered_set<int>& C,
                           const vector<int>& R,
                           const BipartiteGraph& g,
                           const vector<int>& activeDegree,
                           const SearchConfig& cfg,
                           SearchState& st,
                           EnumScratch& scratch) {
    int ub = BranchWitnessUpperBound(C, R, g, activeDegree, cfg, scratch);
    if (cfg.verboseOutput) {
        cout << "UB4: " << ub << endl;
    }
    return ub > st.ck;
}

bool ExploreCkqComponent(int start,
                         const unordered_set<int>& C,
                         const BipartiteGraph& g,
                         const IncrementalBitrussIndex& incBit,
                         const vector<bool>& activeNodes,
                         const SearchConfig& cfg,
                         int targetK,
                         EnumScratch& scratch) {
    const auto& idx = incBit.staticIndex();
    const auto& state = incBit.currentState();

    int compU = 0;
    int compL = 0;
    if (start <= 0 || start >= static_cast<int>(activeNodes.size()) || !activeNodes[start]) {
        return false;
    }
    scratch.ckqQueue.clear();
    MarkNode(scratch.ckqVisited, scratch.ckqVisitedTouched, start);
    scratch.ckqQueue.push_back(start);

    bool hasKLevelEdge = false;
    size_t head = 0;
    while (head < scratch.ckqQueue.size()) {
        const int cur = scratch.ckqQueue[head++];
        if (isUSide(g, cur)) ++compU;
        else ++compL;

        if (cur <= 0 || cur >= static_cast<int>(idx.nodeIncidentEdges.size())) continue;
        for (int edgeId : idx.nodeIncidentEdges[cur]) {
            if (edgeId < 0 || edgeId >= static_cast<int>(state.activeEdge.size())) continue;
            if (!state.activeEdge[edgeId] || state.tau[edgeId] < targetK) continue;
            const auto& edge = idx.edges[edgeId];
            const int next = (edge.u == cur) ? edge.v : edge.u;
            if (next <= 0 || next >= static_cast<int>(activeNodes.size()) || !activeNodes[next]) continue;
            if (next <= 0 || next >= static_cast<int>(state.activeNode.size())) continue;
            if (!state.activeNode[next] || scratch.ckqVisited[next]) continue;
            hasKLevelEdge = true;
            MarkNode(scratch.ckqVisited, scratch.ckqVisitedTouched, next);
            scratch.ckqQueue.push_back(next);
        }
    }

    for (int node : C) {
        if (node <= 0 || node >= static_cast<int>(scratch.ckqVisited.size()) || !scratch.ckqVisited[node]) {
            ClearMarkedNodes(scratch.ckqVisited, scratch.ckqVisitedTouched);
            return false;
        }
    }

    const bool quotaOk = hasKLevelEdge && compU >= cfg.Su && compL >= cfg.Sl;
    ClearMarkedNodes(scratch.ckqVisited, scratch.ckqVisitedTouched);
    return quotaOk;
}

bool PrunConnectedKLevelQuotaBound(const unordered_set<int>& C,
                                   const BipartiteGraph& g,
                                   const IncrementalBitrussIndex& incBit,
                                   const vector<bool>& activeNodes,
                                   const SearchConfig& cfg,
                                   const SearchState& st,
                                   EnumScratch& scratch) {
    const int targetK = st.ck + 1;
    if (targetK <= 0) return true;

    const auto& idx = incBit.staticIndex();
    const auto& state = incBit.currentState();
    if (!C.empty()) {
        const int start = *C.begin();
        if (start <= 0 || start >= static_cast<int>(activeNodes.size()) || !activeNodes[start]) {
            return false;
        }
        if (start <= 0 || start >= static_cast<int>(state.activeNode.size()) || !state.activeNode[start]) {
            return false;
        }
        return ExploreCkqComponent(start, C, g, incBit, activeNodes, cfg, targetK, scratch);
    }

    for (int edgeId = 0; edgeId < static_cast<int>(idx.edges.size()); ++edgeId) {
        if (!state.activeEdge[edgeId] || state.tau[edgeId] < targetK) continue;
        const int start = idx.edges[edgeId].u;
        if (start <= 0 || start >= static_cast<int>(activeNodes.size()) || !activeNodes[start]) continue;
        if (start <= 0 || start >= static_cast<int>(state.activeNode.size()) || !state.activeNode[start]) continue;
        if (ExploreCkqComponent(start, C, g, incBit, activeNodes, cfg, targetK, scratch)) {
            return true;
        }
    }
    return false;
}

bool BuildContainingCkqComponent(const unordered_set<int>& C,
                                 const BipartiteGraph& g,
                                 const IncrementalBitrussIndex& incBit,
                                 const vector<bool>& activeNodes,
                                 const SearchConfig& cfg,
                                 const SearchState& st,
                                 EnumScratch& scratch,
                                 int& compU,
                                 int& compL) {
    const int targetK = st.ck + 1;
    if (targetK <= 0 || C.empty()) return false;

    const auto& idx = incBit.staticIndex();
    const auto& state = incBit.currentState();
    const int start = *C.begin();
    if (start <= 0 || start >= static_cast<int>(activeNodes.size()) || !activeNodes[start]) {
        return false;
    }
    if (start <= 0 || start >= static_cast<int>(state.activeNode.size()) || !state.activeNode[start]) {
        return false;
    }

    compU = 0;
    compL = 0;
    bool hasKLevelEdge = false;
    scratch.ckqQueue.clear();
    MarkNode(scratch.ckqVisited, scratch.ckqVisitedTouched, start);
    scratch.ckqQueue.push_back(start);

    size_t head = 0;
    while (head < scratch.ckqQueue.size()) {
        const int cur = scratch.ckqQueue[head++];
        if (isUSide(g, cur)) ++compU;
        else ++compL;

        if (cur <= 0 || cur >= static_cast<int>(idx.nodeIncidentEdges.size())) continue;
        for (int edgeId : idx.nodeIncidentEdges[cur]) {
            if (edgeId < 0 || edgeId >= static_cast<int>(state.activeEdge.size())) continue;
            if (!state.activeEdge[edgeId] || state.tau[edgeId] < targetK) continue;
            const auto& edge = idx.edges[edgeId];
            const int next = (edge.u == cur) ? edge.v : edge.u;
            if (next <= 0 || next >= static_cast<int>(activeNodes.size()) || !activeNodes[next]) continue;
            if (next <= 0 || next >= static_cast<int>(state.activeNode.size())) continue;
            if (!state.activeNode[next] || scratch.ckqVisited[next]) continue;
            hasKLevelEdge = true;
            MarkNode(scratch.ckqVisited, scratch.ckqVisitedTouched, next);
            scratch.ckqQueue.push_back(next);
        }
    }

    if (!hasKLevelEdge) return false;
    for (int node : C) {
        if (node <= 0 || node >= static_cast<int>(scratch.ckqVisited.size()) || !scratch.ckqVisited[node]) {
            return false;
        }
    }
    return compU >= cfg.Su && compL >= cfg.Sl;
}

bool ApplyConnectedKLevelQuotaReduction(const unordered_set<int>& C,
                                        vector<int>& R,
                                        BipartiteGraph& g,
                                        vector<bool>& activeNodes,
                                        vector<int>& activeDegree,
                                        IncrementalBitrussIndex& incBit,
                                        IncrementalNodeTauIndex& incNodeTau,
                                        const SearchConfig& cfg,
                                        SearchState& st,
                                        EnumScratch& scratch,
                                        PendingDeletedState& pendingDeleted) {
    int compU = 0;
    int compL = 0;
    if (!BuildContainingCkqComponent(C, g, incBit, activeNodes, cfg, st, scratch, compU, compL)) {
        ClearMarkedNodes(scratch.ckqVisited, scratch.ckqVisitedTouched);
        return false;
    }

    vector<int> reducedR;
    vector<int> removed;
    reducedR.reserve(R.size());
    removed.reserve(R.size());
    for (int node : R) {
        if (node >= 0 && node < static_cast<int>(scratch.ckqVisited.size()) && scratch.ckqVisited[node]) {
            reducedR.push_back(node);
        } else {
            removed.push_back(node);
        }
    }

    ClearMarkedNodes(scratch.ckqVisited, scratch.ckqVisitedTouched);
    if (!removed.empty()) {
        st.ckqDeletedCandidates += static_cast<long long>(removed.size());
        (void)incNodeTau;
        DeleteNodesFromActiveGraphDeferred(removed, g, activeNodes, activeDegree, pendingDeleted);
    }
    R = std::move(reducedR);
    return true;
}

bool ApplyConnectedKLevelQuotaReduction(const unordered_set<int>& C,
                                        vector<int>& R,
                                        BipartiteGraph& g,
                                        EnumActiveState& activeState,
                                        IncrementalBitrussIndex& incBit,
                                        IncrementalNodeTauIndex& incNodeTau,
                                        const SearchConfig& cfg,
                                        SearchState& st,
                                        EnumScratch& scratch,
                                        PendingDeletedState& pendingDeleted) {
    int compU = 0;
    int compL = 0;
    if (!BuildContainingCkqComponent(C, g, incBit, activeState.nodes(), cfg, st, scratch, compU, compL)) {
        ClearMarkedNodes(scratch.ckqVisited, scratch.ckqVisitedTouched);
        return false;
    }

    vector<int> reducedR;
    vector<int> removed;
    reducedR.reserve(R.size());
    removed.reserve(R.size());
    for (int node : R) {
        if (node >= 0 && node < static_cast<int>(scratch.ckqVisited.size()) && scratch.ckqVisited[node]) {
            reducedR.push_back(node);
        } else {
            removed.push_back(node);
        }
    }

    ClearMarkedNodes(scratch.ckqVisited, scratch.ckqVisitedTouched);
    if (!removed.empty()) {
        st.ckqDeletedCandidates += static_cast<long long>(removed.size());
        (void)incNodeTau;
        DeleteNodesFromActiveGraphDeferred(removed, g, activeState, pendingDeleted);
    }
    R = std::move(reducedR);
    return true;
}

int ComputeSizeAwareBitrussnessCeiling(const unordered_set<int>& C,
                                       const vector<int>& R,
                                       const BipartiteGraph& g,
                                       const vector<bool>& activeNodes,
                                       const vector<int>& activeDegree,
                                       const SearchConfig& cfg) {
    if (cfg.Su <= 1 || cfg.Sl <= 1) return 0;
    if (C.empty()) return (cfg.Su - 1) * (cfg.Sl - 1);

    vector<char> available(g.numberOfNodes + 1, 0);
    for (int node : C) {
        if (node >= 1 && node <= g.numberOfNodes &&
            node < static_cast<int>(activeNodes.size()) && activeNodes[node]) {
            available[node] = 1;
        }
    }
    for (int node : R) {
        if (node >= 1 && node <= g.numberOfNodes &&
            node < static_cast<int>(activeNodes.size()) && activeNodes[node]) {
            available[node] = 1;
        }
    }

    auto oppositeSizeBound = [&g, &cfg](int node) {
        return isUSide(g, node) ? cfg.Sl : cfg.Su;
    };

    auto availableDegree = [&](int node) {
        if (node < 1 || node > g.numberOfNodes ||
            node >= static_cast<int>(activeDegree.size()) || !available[node]) {
            return 0;
        }
        int degree = 0;
        const int limit = min<int>(activeDegree[node], g.adjList[node].size());
        for (int i = 0; i < limit; ++i) {
            const int nbr = g.adjList[node][i].first;
            if (nbr >= 1 && nbr <= g.numberOfNodes && available[nbr]) {
                ++degree;
            }
        }
        return min(degree, oppositeSizeBound(node));
    };

    int ceiling = (cfg.Su - 1) * (cfg.Sl - 1);
    for (int node : C) {
        if (node < 1 || node > g.numberOfNodes || !available[node]) return 0;

        vector<int> neighborDegrees;
        const int limit = min<int>(activeDegree[node], g.adjList[node].size());
        neighborDegrees.reserve(limit);
        for (int i = 0; i < limit; ++i) {
            const int nbr = g.adjList[node][i].first;
            if (nbr >= 1 && nbr <= g.numberOfNodes && available[nbr]) {
                neighborDegrees.push_back(availableDegree(nbr));
            }
        }

        const int degree = min<int>(availableDegree(node), neighborDegrees.size());
        if (degree < 2) return 0;

        sort(neighborDegrees.begin(), neighborDegrees.end(), greater<int>());
        int kappa = 0;
        for (int d = 2; d <= degree; ++d) {
            kappa = max(kappa, (d - 1) * max(0, neighborDegrees[d - 1] - 1));
        }
        ceiling = min(ceiling, kappa);
    }
    return ceiling;
}

double omega(int D, int k, double gamma) {
    if (D < 0 || k < 0) {
        throw invalid_argument("omega requires non-negative D and k");
    }
    if (D % 2 == 0) {
        const double denom = gamma - (D / 2.0);
        if (denom <= 0.0) return numeric_limits<double>::infinity();
        return ceil((D + 2.0) / 4.0) * (ceil(k / denom) + 1.0);
    }
    const double denom = gamma - ((D - 1.0) / 2.0);
    if (denom <= 0.0) return numeric_limits<double>::infinity();
    return ceil((D + 1.0) / 4.0) * (ceil(k / denom) + 1.0);
}

void bfs_single(const BipartiteGraph& g,
                int source,
                const vector<int>& activeDegree,
                vector<int>& dist,
                vector<int>& visited,
                vector<int>& bfsQ) {
    dist[source] = 0;
    visited.push_back(source);
    bfsQ.clear();
    bfsQ.push_back(source);
    size_t head = 0;
    while (head < bfsQ.size()) {
        int cur = bfsQ[head++];
        for (int i = 0; i < activeDegree[cur]; i++) {
            int nei = g.adjList[cur][i].first;
            if (nei == -1) continue;
            if (dist[nei] == -1) {
                dist[nei] = dist[cur] + 1;
                visited.push_back(nei);
                bfsQ.push_back(nei);
            }
        }
    }
}

unordered_map<int, int> bfs_distance(const BipartiteGraph& g, const int& node, const vector<int>& activeDegree) {
    unordered_map<int, int> distance;
    queue<int> que;
    que.push(node);
    distance[node] = 0;
    while (!que.empty()) {
        int cur = que.front();
        que.pop();
        for (int i = 0; i < activeDegree[cur]; i++) {
            int nei = g.adjList[cur][i].first;
            if (nei == -1) continue;
            if (!distance.count(nei)) {
                distance[nei] = distance[cur] + 1;
                que.push(nei);
            }
        }
    }
    return distance;
}

static vector<int> FilterReachableFromQImpl(const vector<int>& candidateR,
                                            const BipartiteGraph& g,
                                            int q,
                                            const vector<bool>& activeNodes,
                                            const vector<int>& activeDegree,
                                            EnumScratch& scratch) {
    vector<int> reducedR;
    if (q < 0 || q >= static_cast<int>(activeNodes.size())) return reducedR;
    if (!activeNodes[q] || activeDegree[q] <= 0) return reducedR;

    scratch.reachableQueue.clear();
    MarkNode(scratch.reachable, scratch.reachableTouched, q);
    scratch.reachableQueue.push_back(q);
    size_t queueHead = 0;
    while (queueHead < scratch.reachableQueue.size()) {
        const int cur = scratch.reachableQueue[queueHead++];
        for (int a = 0; a < activeDegree[cur]; ++a) {
            const int nei = g.adjList[cur][a].first;
            if (nei == -1) continue;
            if (nei < 0 || nei >= static_cast<int>(activeNodes.size())) continue;
            if (!activeNodes[nei] || activeDegree[nei] <= 0) continue;
            if (scratch.reachable[nei]) continue;
            MarkNode(scratch.reachable, scratch.reachableTouched, nei);
            scratch.reachableQueue.push_back(nei);
        }
    }

    reducedR.reserve(candidateR.size());
    for (int node : candidateR) {
        if (node < 0 || node >= static_cast<int>(activeNodes.size())) continue;
        if (!activeNodes[node] || activeDegree[node] <= 0) continue;
        if (scratch.reachable[node]) {
            reducedR.push_back(node);
        }
    }
    ClearMarkedNodes(scratch.reachable, scratch.reachableTouched);
    return reducedR;
}

vector<int> FilterReachableFromQ(const vector<int>& candidateR,
                                 const BipartiteGraph& g,
                                 int q,
                                 const vector<bool>& activeNodes,
                                 const vector<int>& activeDegree) {
    EnumScratch scratch(g.numberOfNodes);
    return FilterReachableFromQImpl(candidateR, g, q, activeNodes, activeDegree, scratch);
}

vector<int> FilterCandidatesByNodeTau(const vector<int>& candidateR,
                                      const vector<bool>& activeNodes,
                                      const vector<int>& activeDegree,
                                      const IncrementalNodeTauIndex& incNodeTau,
                                      int ck) {
    vector<int> reducedR;
    reducedR.reserve(candidateR.size());
    for (int node : candidateR) {
        if (node < 0 || node >= static_cast<int>(activeNodes.size())) continue;
        if (!activeNodes[node] || activeDegree[node] <= 0) continue;
        if (incNodeTau.nodeTau(node) > ck) {
            reducedR.push_back(node);
        }
    }
    return reducedR;
}

int RunCkqSelfTest() {
    BipartiteGraph g(6, 0);
    g.nodeToType[1] = 0;
    g.nodeToType[2] = 0;
    g.nodeToType[3] = 0;
    g.nodeToType[4] = 1;
    g.nodeToType[5] = 1;
    g.nodeToType[6] = 1;
    g.leftNodes = {1, 2, 3};
    g.rightNodes = {4, 5, 6};

    g.addEdge(1, 4);
    g.addEdge(1, 5);
    g.addEdge(2, 4);
    g.addEdge(2, 5);
    g.addEdge(3, 6);
    g.rebuildEdgeCount();

    vector<bool> activeNodes(g.numberOfNodes + 1, true);
    vector<int> activeDegree = g.buildActiveDegree();
    IncrementalBitrussIndex incBit(g, activeNodes, activeDegree);
    EnumScratch scratch(g.numberOfNodes);

    SearchState st;
    st.ck = 0;

    SearchConfig cfg;
    cfg.Su = 2;
    cfg.Sl = 2;
    unordered_set<int> connectedC = {1};
    if (!PrunConnectedKLevelQuotaBound(connectedC, g, incBit, activeNodes, cfg, st, scratch)) {
        cerr << "CKQ self-test failed: expected connected 2x2 K-level component to pass\n";
        return 1;
    }

    unordered_set<int> disconnectedC = {1, 3};
    if (PrunConnectedKLevelQuotaBound(disconnectedC, g, incBit, activeNodes, cfg, st, scratch)) {
        cerr << "CKQ self-test failed: expected disconnected mandatory C to prune\n";
        return 1;
    }

    cfg.Su = 3;
    cfg.Sl = 2;
    if (PrunConnectedKLevelQuotaBound(connectedC, g, incBit, activeNodes, cfg, st, scratch)) {
        cerr << "CKQ self-test failed: expected insufficient U quota to prune\n";
        return 1;
    }

    cfg.Su = 1;
    cfg.Sl = 0;
    unordered_set<int> zeroTauC = {3};
    if (PrunConnectedKLevelQuotaBound(zeroTauC, g, incBit, activeNodes, cfg, st, scratch)) {
        cerr << "CKQ self-test failed: expected node outside H_K to prune\n";
        return 1;
    }

    cfg.Su = 2;
    cfg.Sl = 2;
    IncrementalNodeTauIndex incNodeTau(g, incBit, cfg.Su, cfg.Sl);
    PendingDeletedState pendingDeleted(g.numberOfNodes);
    vector<int> reducibleR = {2, 3, 4, 5, 6};
    if (!ApplyConnectedKLevelQuotaReduction(connectedC,
                                            reducibleR,
                                            g,
                                            activeNodes,
                                            activeDegree,
                                            incBit,
                                            incNodeTau,
                                            cfg,
                                            st,
                                            scratch,
                                            pendingDeleted)) {
        cerr << "CKQ self-test failed: expected reducible branch to pass\n";
        return 1;
    }
    if (find(reducibleR.begin(), reducibleR.end(), 3) != reducibleR.end() ||
        find(reducibleR.begin(), reducibleR.end(), 6) != reducibleR.end()) {
        cerr << "CKQ self-test failed: expected nodes outside containing component to be reduced\n";
        return 1;
    }

    cout << "CKQ self-test passed\n";
    return 0;
}

int RunRule6MaxnedgeSelfTest() {
    BipartiteGraph g(12, 0);
    g.nodeToType[1] = 0;
    g.nodeToType[2] = 0;
    g.nodeToType[3] = 1;
    g.nodeToType[4] = 1;
    g.nodeToType[5] = 0;
    g.nodeToType[6] = 0;
    g.nodeToType[7] = 0;
    g.nodeToType[8] = 1;
    g.nodeToType[9] = 1;
    g.nodeToType[10] = 1;
    g.nodeToType[11] = 1;
    g.nodeToType[12] = 1;

    auto add = [&g](int u, int v) {
        g.addEdge(u, v);
    };

    add(5, 3);
    add(5, 4);
    add(6, 3);
    add(7, 4);

    add(1, 8);
    add(2, 8);
    add(1, 9);
    add(1, 10);
    add(2, 11);
    add(2, 12);

    add(5, 8);
    add(6, 9);
    add(7, 10);

    unordered_set<int> C{1, 2, 3, 4};
    vector<int> R{5, 6, 7, 8, 9, 10, 11, 12};
    vector<int> activeDegree = g.buildActiveDegree();

    const int actual = ComputeRule6MaxNewEdgeUpperBound(C, R, 2, 3, g, activeDegree);
    const int expected = 9;
    if (actual != expected) {
        cerr << "Rule 6 maxnedge self-test failed: expected "
             << expected << " actual=" << actual << '\n';
        return 1;
    }

    cout << "Rule 6 maxnedge self-test passed\n";
    return 0;
}

int RunDeferredCkqLocalActiveSelfTest() {
    BipartiteGraph g(4, 0);
    g.nodeToType[1] = 0;
    g.nodeToType[2] = 0;
    g.nodeToType[3] = 1;
    g.nodeToType[4] = 1;
    g.leftNodes = {1, 2};
    g.rightNodes = {3, 4};
    g.addEdge(1, 3);
    g.addEdge(1, 4);
    g.addEdge(2, 3);
    g.addEdge(2, 4);
    g.rebuildEdgeCount();

    vector<bool> activeNodes(g.numberOfNodes + 1, true);
    vector<int> activeDegree = g.buildActiveDegree();
    IncrementalBitrussIndex incBit(g, activeNodes, activeDegree);

    // Simulate a state-local deletion that has not yet been flushed to incBit.
    g.removeActiveNode(2, activeDegree);
    activeDegree[2] = 0;
    activeNodes[2] = false;

    SearchConfig cfg;
    cfg.Su = 2;
    cfg.Sl = 2;

    SearchState st;
    st.ck = 0;

    IncrementalNodeTauIndex incNodeTau(g, incBit, cfg.Su, cfg.Sl);
    EnumScratch scratch(g.numberOfNodes);
    PendingDeletedState pendingDeleted(g.numberOfNodes);
    unordered_set<int> C = {1};
    vector<int> R = {2, 3, 4};

    if (ApplyConnectedKLevelQuotaReduction(C,
                                           R,
                                           g,
                                           activeNodes,
                                           activeDegree,
                                           incBit,
                                           incNodeTau,
                                           cfg,
                                           st,
                                           scratch,
                                           pendingDeleted)) {
        cerr << "deferred CKQ local-active self-test failed: expected local inactive node to prune quota\n";
        return 1;
    }

    cout << "deferred CKQ local-active self-test passed\n";
    return 0;
}

int RunCapacityFilteredCandidatesSelfTest() {
    BipartiteGraph g(5, 0);
    g.nodeToType[1] = 0;
    g.nodeToType[2] = 0;
    g.nodeToType[3] = 0;
    g.nodeToType[4] = 1;
    g.nodeToType[5] = 1;
    g.leftNodes = {1, 2, 3};
    g.rightNodes = {4, 5};
    g.addEdge(1, 4);
    g.addEdge(1, 5);
    g.addEdge(2, 4);
    g.addEdge(2, 5);
    g.addEdge(3, 4);
    g.addEdge(3, 5);
    g.rebuildEdgeCount();

    vector<bool> activeNodes(g.numberOfNodes + 1, true);
    vector<int> activeDegree = g.buildActiveDegree();
    IncrementalBitrussIndex incBit(g, activeNodes, activeDegree);

    SearchConfig cfg;
    cfg.Su = 2;
    cfg.Sl = 2;
    cfg.q = 1;

    SearchState st;
    st.ck = 0;

    IncrementalNodeTauIndex incNodeTau(g, incBit, cfg.Su, cfg.Sl);
    unordered_set<int> C = {1, 2, 4};
    unordered_set<int> X;
    vector<int> R = {3, 5};
    Enum(C, R, X, g, activeNodes, activeDegree, incBit, incNodeTau, cfg, st);

    if (st.enumCalls != 2) {
        cerr << "capacity-filtered candidates self-test failed: expected only root plus one valid L branch, actual enumCalls="
             << st.enumCalls << '\n';
        return 1;
    }

    cout << "capacity-filtered candidates self-test passed\n";
    return 0;
}

int RunSizeAwareCeilingSelfTest() {
    {
        BipartiteGraph g(6, 0);
        g.nodeToType[1] = 0;
        g.nodeToType[2] = 0;
        g.nodeToType[3] = 0;
        g.nodeToType[4] = 1;
        g.nodeToType[5] = 1;
        g.nodeToType[6] = 1;
        g.leftNodes = {1, 2, 3};
        g.rightNodes = {4, 5, 6};
        for (int u = 1; u <= 3; ++u) {
            for (int l = 4; l <= 6; ++l) {
                g.addEdge(u, l);
            }
        }
        g.rebuildEdgeCount();

        vector<bool> activeNodes(g.numberOfNodes + 1, true);
        vector<int> activeDegree = g.buildActiveDegree();
        SearchConfig cfg;
        cfg.Su = 3;
        cfg.Sl = 3;

        unordered_set<int> C = {1, 4};
        vector<int> R = {2, 3, 5, 6};
        const int ceiling = ComputeSizeAwareBitrussnessCeiling(C, R, g, activeNodes, activeDegree, cfg);
        if (ceiling != 4) {
            cerr << "size-aware ceiling self-test failed: expected K3,3 ceiling 4, actual "
                 << ceiling << '\n';
            return 1;
        }
    }

    {
        BipartiteGraph g(4, 0);
        g.nodeToType[1] = 0;
        g.nodeToType[2] = 0;
        g.nodeToType[3] = 1;
        g.nodeToType[4] = 1;
        g.leftNodes = {1, 2};
        g.rightNodes = {3, 4};
        g.addEdge(1, 3);
        g.addEdge(2, 3);
        g.addEdge(2, 4);
        g.rebuildEdgeCount();

        vector<bool> activeNodes(g.numberOfNodes + 1, true);
        vector<int> activeDegree = g.buildActiveDegree();
        SearchConfig cfg;
        cfg.Su = 2;
        cfg.Sl = 2;

        unordered_set<int> C = {1};
        vector<int> R = {2, 3, 4};
        const int ceiling = ComputeSizeAwareBitrussnessCeiling(C, R, g, activeNodes, activeDegree, cfg);
        if (ceiling != 0) {
            cerr << "size-aware ceiling self-test failed: expected starved committed vertex ceiling 0, actual "
                 << ceiling << '\n';
            return 1;
        }
    }

    {
        BipartiteGraph g(5, 0);
        g.nodeToType[1] = 0;
        g.nodeToType[2] = 0;
        g.nodeToType[3] = 1;
        g.nodeToType[4] = 1;
        g.nodeToType[5] = 1;
        g.leftNodes = {1, 2};
        g.rightNodes = {3, 4, 5};
        for (int u = 1; u <= 2; ++u) {
            for (int l = 3; l <= 5; ++l) {
                g.addEdge(u, l);
            }
        }
        g.rebuildEdgeCount();

        vector<bool> activeNodes(g.numberOfNodes + 1, true);
        vector<int> activeDegree = g.buildActiveDegree();
        SearchConfig cfg;
        cfg.Su = 2;
        cfg.Sl = 3;

        unordered_set<int> C = {1, 3};
        vector<int> R = {2, 4, 5};
        const int ceiling = ComputeSizeAwareBitrussnessCeiling(C, R, g, activeNodes, activeDegree, cfg);
        if (ceiling != 2) {
            cerr << "size-aware ceiling self-test failed: expected K2,3 ceiling 2, actual "
                 << ceiling << '\n';
            return 1;
        }
    }

    cout << "size-aware ceiling self-test passed\n";
    return 0;
}

int RunBatchOptimizationsSelfTest() {
    BipartiteGraph g(6, 0);
    g.nodeToType[1] = 0;
    g.nodeToType[2] = 0;
    g.nodeToType[3] = 0;
    g.nodeToType[4] = 1;
    g.nodeToType[5] = 1;
    g.nodeToType[6] = 1;
    g.leftNodes = {1, 2, 3};
    g.rightNodes = {4, 5, 6};

    vector<int> quotaR = {2, 3, 4, 5, 6};
    vector<int> forced = CollectQuotaForcedNodes(quotaR, 2, 2, 2, 3, g);
    sort(forced.begin(), forced.end());
    if (forced != vector<int>({2, 3})) {
        cerr << "batch optimization self-test failed: expected quota-forced U nodes 2 3\n";
        return 1;
    }

    const int prioritySide = ChooseQuotaAwarePrioritySide(2, 2, 5, 2);
    if (prioritySide != 1) {
        cerr << "batch optimization self-test failed: expected scarce L side priority\n";
        return 1;
    }

    vector<int> ordered = {2, 4, 3, 5, 6};
    ApplyQuotaAwareOrdering(ordered, prioritySide, g);
    if (ordered != vector<int>({4, 5, 6, 2, 3})) {
        cerr << "batch optimization self-test failed: quota-aware ordering deleted or reordered candidates incorrectly\n";
        return 1;
    }

    {
        BipartiteGraph closureG(5, 0);
        closureG.nodeToType[1] = 0;
        closureG.nodeToType[2] = 0;
        closureG.nodeToType[3] = 0;
        closureG.nodeToType[4] = 1;
        closureG.nodeToType[5] = 1;
        closureG.leftNodes = {1, 2, 3};
        closureG.rightNodes = {4, 5};
        for (int u = 1; u <= 3; ++u) {
            closureG.addEdge(u, 4);
            closureG.addEdge(u, 5);
        }
        closureG.rebuildEdgeCount();

        vector<bool> activeNodes(closureG.numberOfNodes + 1, true);
        vector<int> activeDegree = closureG.buildActiveDegree();
        SearchConfig closureCfg;
        closureCfg.Su = 3;
        closureCfg.Sl = 2;
        unordered_set<int> C = {1};
        vector<int> R = {2, 3, 4, 5};
        EnumScratch scratch(closureG.numberOfNodes);
        vector<int> closureForced;
        if (!CollectTargetFeasibleClosureForcedNodes(C,
                                                     R,
                                                     closureG,
                                                     activeNodes,
                                                     activeDegree,
                                                     closureCfg,
                                                     2,
                                                     2,
                                                     2,
                                                     scratch,
                                                     closureForced)) {
            cerr << "batch optimization self-test failed: expected target-feasible closure to pass\n";
            return 1;
        }
        sort(closureForced.begin(), closureForced.end());
        if (closureForced != vector<int>({4, 5})) {
            cerr << "batch optimization self-test failed: expected closure-forced L nodes 4 5\n";
            return 1;
        }
    }

    cout << "batch optimizations self-test passed\n";
    return 0;
}

namespace {

BipartiteGraph BuildTinyCompleteBipartiteGraph(int uCount, int lCount) {
    BipartiteGraph g(uCount + lCount, 0);
    for (int u = 1; u <= uCount; ++u) {
        g.nodeToType[u] = 0;
        g.leftNodes.push_back(u);
    }
    for (int l = 1; l <= lCount; ++l) {
        const int node = uCount + l;
        g.nodeToType[node] = 1;
        g.rightNodes.push_back(node);
    }
    for (int u = 1; u <= uCount; ++u) {
        for (int lnode : g.rightNodes) {
            g.addEdge(u, lnode);
        }
    }
    g.rebuildEdgeCount();
    return g;
}

bool EqualDeleteSummary(const IncrementalBitrussIndex::DeleteUpdateSummary& lhs,
                        const IncrementalBitrussIndex::DeleteUpdateSummary& rhs) {
    return lhs.deletedNodes == rhs.deletedNodes &&
           lhs.deletedEdges == rhs.deletedEdges &&
           lhs.touchedNodes == rhs.touchedNodes &&
           lhs.tauChangedEdges.size() == rhs.tauChangedEdges.size() &&
           equal(lhs.tauChangedEdges.begin(),
                 lhs.tauChangedEdges.end(),
                 rhs.tauChangedEdges.begin(),
                 [](const auto& a, const auto& b) {
                     return a.edge == b.edge && a.oldTau == b.oldTau && a.newTau == b.newTau;
                 });
}

bool EqualRecursiveStats(const SearchState& lhs, const SearchState& rhs) {
    return lhs.enumCalls == rhs.enumCalls &&
           lhs.leafCount == rhs.leafCount &&
           lhs.leafCkImprovements == rhs.leafCkImprovements &&
           lhs.prunedByRule1 == rhs.prunedByRule1 &&
           lhs.prunedByRule2 == rhs.prunedByRule2 &&
           lhs.prunedByRule3 == rhs.prunedByRule3 &&
           lhs.prunedByRule4 == rhs.prunedByRule4 &&
           lhs.prunedByRule5 == rhs.prunedByRule5 &&
           lhs.prunedByRule6 == rhs.prunedByRule6 &&
           lhs.prunedByCkq == rhs.prunedByCkq &&
           lhs.ck == rhs.ck;
}

}  // namespace

int RunIncrementalDeleteScratchSelfTest() {
    BipartiteGraph g = BuildTinyCompleteBipartiteGraph(3, 3);
    vector<bool> activeNodes(g.numberOfNodes + 1, true);
    vector<int> activeDegree = g.buildActiveDegree();
    IncrementalBitrussIndex incBit(g, activeNodes, activeDegree);

    const auto checkpoint = incBit.checkpoint();
    const auto first = incBit.deleteNodes({1});
    incBit.rollback(checkpoint);
    const auto second = incBit.deleteNodes({1});

    if (!EqualDeleteSummary(first, second)) {
        cerr << "incremental delete scratch self-test failed: delete summary changed after rollback/reuse\n";
        return 1;
    }

    const auto third = incBit.deleteNodes({2});
    if (third.deletedNodes.empty() || third.touchedNodes.empty()) {
        cerr << "incremental delete scratch self-test failed: second delete produced empty update\n";
        return 1;
    }

    cout << "incremental delete scratch self-test passed\n";
    return 0;
}

int RunDistanceReductionScratchSelfTest() {
    BipartiteGraph g(6, 0);
    g.nodeToType[1] = 0;
    g.nodeToType[2] = 0;
    g.nodeToType[3] = 0;
    g.nodeToType[4] = 1;
    g.nodeToType[5] = 1;
    g.nodeToType[6] = 1;
    g.leftNodes = {1, 2, 3};
    g.rightNodes = {4, 5, 6};
    g.addEdge(1, 4);
    g.addEdge(1, 5);
    g.addEdge(2, 4);
    g.addEdge(2, 5);
    g.addEdge(3, 6);
    g.rebuildEdgeCount();

    SearchConfig cfg;
    cfg.Su = 2;
    cfg.Sl = 2;
    cfg.q = 1;
    SearchState st;
    st.ck = 1;
    unordered_set<int> C = {1, 4};
    vector<int> R = {2, 3, 5, 6};

    EnumScratch scratch(g.numberOfNodes);
    auto runOnce = [&]() {
        BipartiteGraph local = g;
        vector<bool> activeNodes(local.numberOfNodes + 1, true);
        vector<int> activeDegree = local.buildActiveDegree();
        PendingDeletedState pending(local.numberOfNodes);
        SearchState localSt = st;
        return ApplyDistanceReduction(C, R, local, activeNodes, activeDegree, cfg, localSt, pending, scratch);
    };

    const vector<int> first = runOnce();
    const vector<int> second = runOnce();
    if (first != second ||
        find(first.begin(), first.end(), 3) != first.end() ||
        find(first.begin(), first.end(), 6) != first.end()) {
        cerr << "distance reduction scratch self-test failed: scratch reuse changed output or kept disconnected nodes\n";
        return 1;
    }

    cout << "distance reduction scratch self-test passed\n";
    return 0;
}

int RunRecursiveActiveStateSelfTest() {
    auto runOnce = []() {
        BipartiteGraph g = BuildTinyCompleteBipartiteGraph(3, 3);
        vector<bool> activeNodes(g.numberOfNodes + 1, true);
        vector<int> activeDegree = g.buildActiveDegree();
        IncrementalBitrussIndex incBit(g, activeNodes, activeDegree);
        SearchConfig cfg;
        cfg.Su = 2;
        cfg.Sl = 2;
        cfg.q = 1;
        IncrementalNodeTauIndex incNodeTau(g, incBit, cfg.Su, cfg.Sl);
        SearchState st;
        unordered_set<int> C = {1};
        vector<int> R = {2, 3, 4, 5, 6};
        unordered_set<int> X;
        Enum(C, R, X, g, std::move(activeNodes), std::move(activeDegree), incBit, incNodeTau, cfg, st);
        return st;
    };

    const SearchState first = runOnce();
    const SearchState second = runOnce();
    if (!EqualRecursiveStats(first, second)) {
        cerr << "recursive active state self-test failed: repeated runs produced different search stats\n";
        return 1;
    }

    cout << "recursive active state self-test passed\n";
    return 0;
}

vector<int> CollectRemovedNodes(const vector<int>& source,
                                const vector<int>& kept,
                                int maxNodeId) {
    vector<char> keep(maxNodeId + 1, 0);
    for (int node : kept) {
        if (node >= 0 && node <= maxNodeId) keep[node] = 1;
    }

    vector<int> removed;
    removed.reserve(source.size());
    for (int node : source) {
        if (node < 0 || node > maxNodeId) continue;
        if (!keep[node]) {
            removed.push_back(node);
        }
    }
    return removed;
}

bool Prun1(unordered_set<int>& Nodes,
           int Cu,
           int Cl,
           const BipartiteGraph& g,
           const unordered_map<int, unordered_map<int, int>>& bitrussness,
           unordered_map<int, int>& nodeToIndex,
           vector<int>& activeDegree,
           const vector<int>& R,
           const SearchConfig& cfg,
           SearchState& st) {
    unordered_map<int, unordered_map<int, int>> e2nW;
    for (int n1 : Nodes) {
        for (int a = 0; a < activeDegree[n1]; a++) {
            int n2 = g.adjList[n1][a].first;
            int nW = 0;
            if (!Nodes.count(n2)) continue;
            for (int b = 0; b < activeDegree[n2]; b++) {
                int n3 = g.adjList[n2][b].first;
                if (Nodes.count(n3) && n3 != n1) {
                    nW += 1;
                }
            }
            e2nW[n1][n2] = nW;
        }
    }
    int UB = INT_MAX;
    for (int n1 : Nodes) {
        int tauv = 0;
        if (g.nodeToType[n1] == 0) {
            for (int a = 0; a < activeDegree[n1]; a++) {
                int n2 = g.adjList[n1][a].first;
                if (!Nodes.count(n2)) continue;
                int c = bitrussness.at(nodeToIndex.at(n1)).at(nodeToIndex.at(n2));
                c += (cfg.Sl - Cl) * e2nW[n1][n2] + (cfg.Su - Cu) * e2nW[n2][n1];
                tauv = max(tauv, c);
            }
        } else {
            for (int a = 0; a < activeDegree[n1]; a++) {
                int n2 = g.adjList[n1][a].first;
                if (!Nodes.count(n2)) continue;
                int c = bitrussness.at(nodeToIndex.at(n1)).at(nodeToIndex.at(n2));
                c += (cfg.Su - Cu) * e2nW[n1][n2] + (cfg.Sl - Cl) * e2nW[n2][n1];
                tauv = max(tauv, c);
            }
        }
        UB = min(UB, tauv);
    }
    UB += (cfg.Su - Cu) * (cfg.Sl - Cl);

    // Candidate-aware tighter upper bound.
    {
        unordered_map<int, int> idxU;
        unordered_map<int, int> idxL;
        idxU.reserve(Nodes.size());
        idxL.reserve(Nodes.size());
        for (int n : Nodes) {
            if (g.nodeToType[n] == 0) {
                const int k = static_cast<int>(idxU.size());
                idxU[n] = k;
            } else {
                const int k = static_cast<int>(idxL.size());
                idxL[n] = k;
            }
        }

        unordered_map<int, uint32_t> mU;
        unordered_map<int, uint32_t> mL;
        unordered_map<int, vector<int>> cAdj;
        unordered_map<int, vector<int>> cCandAdj;

        auto buildMask = [&](int n) {
            uint32_t bu = 0;
            uint32_t bl = 0;
            vector<int>* adj = nullptr;
            auto it = cAdj.find(n);
            if (it != cAdj.end()) adj = &it->second;
            for (int a = 0; a < activeDegree[n]; ++a) {
                const int nb = g.adjList[n][a].first;
                if (!Nodes.count(nb)) continue;
                if (g.nodeToType[nb] == 0) {
                    bu |= (1u << idxU[nb]);
                } else {
                    bl |= (1u << idxL[nb]);
                }
                if (adj) adj->push_back(nb);
            }
            mU[n] = bu;
            mL[n] = bl;
        };

        for (int n : Nodes) {
            cAdj[n];
            buildMask(n);
        }
        for (int lp : R) {
            if (lp < 0 || lp > g.numberOfNodes) continue;
            if (Nodes.count(lp)) continue;
            uint32_t bu = 0;
            uint32_t bl = 0;
            for (int a = 0; a < activeDegree[lp]; ++a) {
                const int nb = g.adjList[lp][a].first;
                if (!Nodes.count(nb)) continue;
                if (g.nodeToType[nb] == 0) {
                    bu |= (1u << idxU[nb]);
                } else {
                    bl |= (1u << idxL[nb]);
                }
                cCandAdj[nb].push_back(lp);
            }
            mU[lp] = bu;
            mL[lp] = bl;
        }

        int UBc = INT_MAX;
        for (int n1 : Nodes) {
            const bool n1U = (g.nodeToType[n1] == 0);
            const int newA = n1U ? (cfg.Su - Cu) : (cfg.Sl - Cl);
            const int newB = n1U ? (cfg.Sl - Cl) : (cfg.Su - Cu);
            const unordered_map<int, uint32_t>& maskA = n1U ? mU : mL;
            const vector<int>& n1nbrs = cAdj[n1];
            for (int n2 : n1nbrs) {
                const uint32_t an2 = maskA.at(n2);
                long long sup = 0;
                for (int lp : n1nbrs) {
                    if (lp == n2) continue;
                    const int inner = std::popcount(maskA.at(lp) & an2) - 1;
                    sup += (inner > 0 ? inner : 0) + newA;
                }
                if (newB > 0) {
                    auto itc = cCandAdj.find(n1);
                    if (itc != cCandAdj.end()) {
                        vector<int> vals;
                        vals.reserve(itc->second.size());
                        for (int lp : itc->second) {
                            const int inner = std::popcount(maskA.at(lp) & an2) - 1;
                            vals.push_back((inner > 0 ? inner : 0) + newA);
                        }
                        const int take = std::min<int>(static_cast<int>(vals.size()), newB);
                        if (take > 0) {
                            std::partial_sort(vals.begin(),
                                              vals.begin() + take,
                                              vals.end(),
                                              std::greater<int>());
                            for (int i = 0; i < take; ++i) sup += vals[i];
                        }
                    }
                }
                if (sup < UBc) UBc = static_cast<int>(sup);
            }
        }
        if (UBc < UB) UB = UBc;
    }

    if (cfg.verboseOutput) {
        cout << "UB2: " << UB << endl;
    }
    return UB > st.ck;
}

int compute_expr(int S_U, int S_L, int k) {
    if (S_U <= 1 || S_L <= 1) {
        throw invalid_argument("S_U and S_L must be >= 2");
    }
    if (k <= 0) {
        throw invalid_argument("k must be >= 1");
    }

    if (static_cast<long long>(S_U - 1) * static_cast<long long>(S_L - 1) < k) {
        throw invalid_argument("No such k-bitruss exists for the given S_U, S_L, k");
    }

    auto ceil_div = [](long long a, long long b) -> long long {
        return (a + b - 1) / b;
    };

    const long long boundU =
        static_cast<long long>(S_U) * (ceil_div(k, static_cast<long long>(S_U) - 1) + 1);
    const long long boundL =
        static_cast<long long>(S_L) * (ceil_div(k, static_cast<long long>(S_L) - 1) + 1);

    const long long ans = max(boundU, boundL);
    if (ans > INT_MAX) {
        throw overflow_error("compute_expr result out of int range");
    }
    return static_cast<int>(ans);
}

int ComputeRule6MaxNewEdgeUpperBound(const unordered_set<int>& Nodes,
                                     const vector<int>& R,
                                     int needU,
                                     int needL,
                                     const BipartiteGraph& g,
                                     const vector<int>& activeDegree) {
    auto topKSum = [](vector<int> values, int k) {
        if (k <= 0) return 0;
        std::sort(values.begin(), values.end(), std::greater<int>());
        int sum = 0;
        for (int i = 0; i < k; ++i) sum += values[i];
        return sum;
    };

    vector<char> inRU(g.numberOfNodes + 1, 0);
    vector<char> inRL(g.numberOfNodes + 1, 0);
    for (int node : R) {
        if (node < 0 || node > g.numberOfNodes) continue;
        if (g.nodeToType[node] == 0) inRU[node] = 1;
        else inRL[node] = 1;
    }

    vector<int> uToC;
    vector<int> lToC;
    vector<int> uToRCap;
    vector<int> lToRCap;
    vector<int> uJointScore;
    vector<int> lJointScore;

    for (int node : R) {
        if (node < 0 || node > g.numberOfNodes) continue;

        int cDegree = 0;
        int rDegree = 0;
        for (int a = 0; a < activeDegree[node]; a++) {
            int neigh = g.adjList[node][a].first;
            if (neigh == -1) continue;
            if (Nodes.count(neigh)) ++cDegree;
            if (g.nodeToType[node] == 0) {
                if (inRL[neigh]) ++rDegree;
            } else if (inRU[neigh]) {
                ++rDegree;
            }
        }

        if (g.nodeToType[node] == 0) {
            const int cap = min(rDegree, needL);
            uToC.push_back(cDegree);
            uToRCap.push_back(cap);
            uJointScore.push_back(cDegree + cap);
        } else {
            const int cap = min(rDegree, needU);
            lToC.push_back(cDegree);
            lToRCap.push_back(cap);
            lJointScore.push_back(cDegree + cap);
        }
    }

    if (static_cast<int>(uToC.size()) < needU || static_cast<int>(lToC.size()) < needL) return -1;

    const int uToCUpper = topKSum(uToC, needU);
    const int lToCUpper = topKSum(lToC, needL);
    const int crossQuota = needU * needL;
    const int crossCap = min({crossQuota, topKSum(uToRCap, needU), topKSum(lToRCap, needL)});
    const int oldUpper = uToCUpper + lToCUpper + crossQuota;
    const int capOnlyUpper = uToCUpper + lToCUpper + crossCap;
    const int uJointUpper = topKSum(uJointScore, needU) + lToCUpper;
    const int lJointUpper = topKSum(lJointScore, needL) + uToCUpper;

    return min({oldUpper, capOnlyUpper, uJointUpper, lJointUpper});
}

struct Rule6CandidateUpperBounds {
    bool feasible{true};
    long long mRPlus{0};
    long long supportBudget{0};
};

long long TopKSum(vector<long long> values, int k) {
    if (k <= 0 || values.empty()) return 0;
    if (static_cast<int>(values.size()) > k) {
        std::partial_sort(values.begin(), values.begin() + k, values.end(), std::greater<long long>());
        values.resize(k);
    }
    long long sum = 0;
    for (long long value : values) sum += value;
    return sum;
}

long long EdgeKey(int u, int l, int stride) {
    return static_cast<long long>(u) * static_cast<long long>(stride) + l;
}

int ComputeCurrentTauFromExact(const unordered_set<int>& Nodes,
                               const ExactSubgraphResult& exact) {
    int tauC = INT_MAX;
    for (int node : Nodes) {
        int tauv = 0;
        auto idIt = exact.nodeToIndex.find(node);
        if (idIt != exact.nodeToIndex.end()) {
            auto adjIt = exact.bitrussness.find(idIt->second);
            if (adjIt != exact.bitrussness.end()) {
                for (const auto& [innerKey, value] : adjIt->second) {
                    (void)innerKey;
                    tauv = max(tauv, value);
                }
            }
        }
        tauC = min(tauC, tauv);
    }
    return tauC == INT_MAX ? 0 : tauC;
}

vector<int> ComputeExistingEdgeSupportsInC(const unordered_set<int>& Nodes,
                                           const BipartiteGraph& g,
                                           const vector<int>& activeDegree) {
    vector<int> cU;
    vector<int> cL;
    cU.reserve(Nodes.size());
    cL.reserve(Nodes.size());
    for (int node : Nodes) {
        if (g.nodeToType[node] == 0) cU.push_back(node);
        else cL.push_back(node);
    }

    vector<pair<int, int>> cEdges;
    cEdges.reserve(cU.size() * cL.size());
    for (int u : cU) {
        for (int l : cL) {
            if (HasActiveAdj(g, u, l, activeDegree)) {
                cEdges.emplace_back(u, l);
            }
        }
    }

    vector<int> supports;
    supports.reserve(cEdges.size());
    for (const auto& [u, l] : cEdges) {
        int support = 0;
        for (int u2 : cU) {
            if (u2 == u) continue;
            if (!HasActiveAdj(g, u2, l, activeDegree)) continue;
            for (int l2 : cL) {
                if (l2 == l) continue;
                if (HasActiveAdj(g, u, l2, activeDegree) &&
                    HasActiveAdj(g, u2, l2, activeDegree)) {
                    ++support;
                }
            }
        }
        supports.push_back(support);
    }

    std::sort(supports.begin(), supports.end(), std::greater<int>());
    return supports;
}

Rule6CandidateUpperBounds ComputeRule6CandidateUpperBounds(const unordered_set<int>& Nodes,
                                                           const vector<int>& R,
                                                           int needU,
                                                           int needL,
                                                           const BipartiteGraph& g,
                                                           const ExactSubgraphResult& exact,
                                                           const vector<int>& activeDegree) {
    struct CandidateInfo {
        int node{-1};
        int side{-1};
        int dC{0};
        int dR{0};
        long long typeI{0};
        vector<int> cOppositeNeighbors;
        vector<long long> typeIIByOpposite;
    };

    Rule6CandidateUpperBounds out;
    const int N = g.numberOfNodes + 1;
    const int stride = g.numberOfNodes + 1;

    vector<int> cid(N, 0);
    for (const auto& [orig, compressed] : exact.nodeToIndex) {
        if (orig >= 0 && orig < N) cid[orig] = compressed;
    }

    vector<char> inRU(N, 0);
    vector<char> inRL(N, 0);
    for (int node : R) {
        if (node < 0 || node >= N) continue;
        if (g.nodeToType[node] == 0) inRU[node] = 1;
        else inRL[node] = 1;
    }

    vector<vector<int>> winC(Nodes.size() + 1, vector<int>(Nodes.size() + 1, 0));
    for (int node : Nodes) {
        const int nodeCid = cid[node];
        if (nodeCid <= 0) continue;
        for (int a = 0; a < activeDegree[node]; ++a) {
            const int x = g.adjList[node][a].first;
            if (x == -1 || cid[x] == 0) continue;
            for (int b = 0; b < activeDegree[x]; ++b) {
                const int y = g.adjList[x][b].first;
                if (y == -1 || y == node) continue;
                if (g.nodeToType[y] != g.nodeToType[node]) continue;
                const int yCid = cid[y];
                if (yCid > 0) ++winC[nodeCid][yCid];
            }
        }
    }

    vector<CandidateInfo> uInfos;
    vector<CandidateInfo> lInfos;
    vector<int> uIndexByNode(N, -1);
    vector<int> lIndexByNode(N, -1);

    for (int node : R) {
        if (node < 0 || node >= N) continue;
        CandidateInfo info;
        info.node = node;
        info.side = g.nodeToType[node];

        for (int a = 0; a < activeDegree[node]; ++a) {
            const int neigh = g.adjList[node][a].first;
            if (neigh == -1) continue;
            if (cid[neigh] > 0) {
                info.cOppositeNeighbors.push_back(neigh);
            }
            if (info.side == 0) {
                if (inRL[neigh]) ++info.dR;
            } else if (inRU[neigh]) {
                ++info.dR;
            }
        }
        info.dC = static_cast<int>(info.cOppositeNeighbors.size());

        for (int i = 0; i < static_cast<int>(info.cOppositeNeighbors.size()); ++i) {
            for (int j = i + 1; j < static_cast<int>(info.cOppositeNeighbors.size()); ++j) {
                const int a = info.cOppositeNeighbors[i];
                const int b = info.cOppositeNeighbors[j];
                info.typeI += winC[cid[a]][cid[b]];
            }
        }

        if (info.side == 0) {
            uIndexByNode[node] = static_cast<int>(uInfos.size());
            uInfos.push_back(std::move(info));
        } else {
            lIndexByNode[node] = static_cast<int>(lInfos.size());
            lInfos.push_back(std::move(info));
        }
    }

    if (static_cast<int>(uInfos.size()) < needU || static_cast<int>(lInfos.size()) < needL) {
        out.feasible = false;
        return out;
    }

    unordered_set<long long> cEdgeSet;
    cEdgeSet.reserve(Nodes.size() * Nodes.size());
    for (int u : Nodes) {
        if (g.nodeToType[u] != 0) continue;
        for (int a = 0; a < activeDegree[u]; ++a) {
            const int l = g.adjList[u][a].first;
            if (l == -1 || !Nodes.count(l)) continue;
            cEdgeSet.insert(EdgeKey(u, l, stride));
        }
    }

    for (int ui = 0; ui < static_cast<int>(uInfos.size()); ++ui) {
        CandidateInfo& uInfo = uInfos[ui];
        for (int a = 0; a < activeDegree[uInfo.node]; ++a) {
            const int l = g.adjList[uInfo.node][a].first;
            if (l == -1 || l < 0 || l >= N) continue;
            const int li = lIndexByNode[l];
            if (li < 0) continue;

            CandidateInfo& lInfo = lInfos[li];
            long long b = 0;
            for (int cL : uInfo.cOppositeNeighbors) {
                for (int cU : lInfo.cOppositeNeighbors) {
                    if (cEdgeSet.count(EdgeKey(cU, cL, stride))) {
                        ++b;
                    }
                }
            }
            if (b > 0) {
                uInfo.typeIIByOpposite.push_back(b);
                lInfo.typeIIByOpposite.push_back(b);
            }
        }
    }

    vector<long long> uToC;
    vector<long long> lToC;
    vector<long long> uMRScore;
    vector<long long> lMRScore;
    vector<long long> uTypeI;
    vector<long long> lTypeI;
    vector<long long> uBudgetScore;
    vector<long long> lBudgetScore;

    uToC.reserve(uInfos.size());
    uMRScore.reserve(uInfos.size());
    uTypeI.reserve(uInfos.size());
    uBudgetScore.reserve(uInfos.size());
    for (CandidateInfo& info : uInfos) {
        const long long c = info.typeI;
        const long long t = TopKSum(info.typeIIByOpposite, needL);
        uToC.push_back(info.dC);
        uMRScore.push_back(static_cast<long long>(info.dC) + min(needL, info.dR));
        uTypeI.push_back(c);
        uBudgetScore.push_back(2 * c + t);
    }

    lToC.reserve(lInfos.size());
    lMRScore.reserve(lInfos.size());
    lTypeI.reserve(lInfos.size());
    lBudgetScore.reserve(lInfos.size());
    for (CandidateInfo& info : lInfos) {
        const long long c = info.typeI;
        const long long t = TopKSum(info.typeIIByOpposite, needU);
        lToC.push_back(info.dC);
        lMRScore.push_back(static_cast<long long>(info.dC) + min(needU, info.dR));
        lTypeI.push_back(c);
        lBudgetScore.push_back(2 * c + t);
    }

    const long long mRPlusU = TopKSum(uMRScore, needU) + TopKSum(lToC, needL);
    const long long mRPlusL = TopKSum(uToC, needU) + TopKSum(lMRScore, needL);
    out.mRPlus = min(mRPlusU, mRPlusL);

    const long long budgetU = TopKSum(uBudgetScore, needU) + 2 * TopKSum(lTypeI, needL);
    const long long budgetL = 2 * TopKSum(uTypeI, needU) + TopKSum(lBudgetScore, needL);
    out.supportBudget = min(budgetU, budgetL);
    return out;
}

bool Prun2(const unordered_set<int>& Nodes,
           const vector<int>& R,
           int Cu,
           int Cl,
           const BipartiteGraph& g,
           const ExactSubgraphResult& exact,
           const vector<int>& activeDegree,
           const SearchConfig& cfg,
           SearchState& st) {
    const int needU = cfg.Su - Cu;
    const int needL = cfg.Sl - Cl;
    Rule6CandidateUpperBounds bounds =
        ComputeRule6CandidateUpperBounds(Nodes, R, needU, needL, g, exact, activeDegree);
    if (!bounds.feasible) return false;

    vector<int> supportC = ComputeExistingEdgeSupportsInC(Nodes, g, activeDegree);
    const int tauC = ComputeCurrentTauFromExact(Nodes, exact);
    const int maxTargetK = (cfg.Su - 1) * (cfg.Sl - 1);
    int upper = min(tauC, maxTargetK);

    for (int targetK = tauC + 1; targetK <= maxTargetK; ++targetK) {
        const int requiredEdges = compute_expr(cfg.Su, cfg.Sl, targetK);
        const long long rho = max(0LL, static_cast<long long>(requiredEdges) - bounds.mRPlus);
        if (rho > static_cast<long long>(supportC.size())) {
            if (cfg.verboseOutput) {
                cout << "UB3: " << targetK - 1 << endl;
            }
            return targetK - 1 > st.ck;
        }

        long long deficit = 0;
        for (int i = 0; i < static_cast<int>(rho); ++i) {
            if (supportC[i] < targetK) {
                deficit += targetK - supportC[i];
                if (deficit > bounds.supportBudget) break;
            }
        }
        if (deficit > bounds.supportBudget) {
            if (cfg.verboseOutput) {
                cout << "UB3: " << targetK - 1 << endl;
            }
            return targetK - 1 > st.ck;
        }
        upper = targetK;
    }

    if (cfg.verboseOutput) {
        cout << "UB3: " << upper << endl;
    }
    return upper > st.ck;
}

static void EnumImpl(unordered_set<int>& C,
                     const vector<int>& R,
                     unordered_set<int>& X,
                     BipartiteGraph& g,
                     EnumActiveState activeState,
                     IncrementalBitrussIndex& incBit,
                     IncrementalNodeTauIndex& incNodeTau,
                     const SearchConfig& cfg,
                     SearchState& st,
                     EnumScratch& scratch) {
    ++st.enumCalls;
    if (st.stopSearch) return;

    int Cl = 0, Cu = 0;
    for (int node : C) {
        addToSelectedCount(g, node, Cu, Cl);
    }

    if (Cu > cfg.Su || Cl > cfg.Sl) return;
    if (Cu == cfg.Su && Cl == cfg.Sl) {
        const auto leafStart = chrono::steady_clock::now();
        ++st.leafCount;
        int tauC = Bitrussness(C, g, activeState.degree(), cfg);
        st.leafEvalMs += ElapsedMs(leafStart);
        if (tauC > st.ck) {
            ++st.leafCkImprovements;
            st.ck = tauC;
            st.bestC = C;
        }
        if (cfg.verboseOutput) {
            cout << tauC << " " << st.ck << endl;
        }
        return;
    }

    for (int node : C) {
        const int tauV = incNodeTau.nodeTau(node);
        if (tauV <= st.ck) {
            ++st.prunedByRule1;
            if (cfg.verboseOutput) {
                cout << "Rule 1" << endl;
            }
            return;
        }
    }

    PendingDeletedState pendingDeleted(g.numberOfNodes);
    vector<int> workR = R;

    const size_t capacityFilterBefore = workR.size();
    FilterCapacityBlockedCandidates(workR, Cu, Cl, g, activeState, cfg, pendingDeleted);
    if (cfg.traceOrdering) {
        cout << "[capacity-filter] before=" << capacityFilterBefore
             << " after=" << workR.size() << '\n';
    }

    const auto tauFilterStart = chrono::steady_clock::now();
    const vector<int> tauFilteredR =
        FilterCandidatesByNodeTau(workR, activeState.nodes(), activeState.degree(), incNodeTau, st.ck);
    st.tauFilterMs += ElapsedMs(tauFilterStart);
    if (cfg.traceOrdering) {
        cout << "[tau-filter] before=" << workR.size()
             << " after=" << tauFilteredR.size() << '\n';
    }
    DeleteNodesFromActiveGraphDeferred(CollectRemovedNodes(workR, tauFilteredR, g.numberOfNodes),
                                       g,
                                       activeState,
                                       pendingDeleted);
    workR = tauFilteredR;

    const auto pairStart = chrono::steady_clock::now();
    const vector<int> pairFilteredR =
        FilterCandidatesByPairFeasibilityImpl(C,
                                              workR,
                                              g,
                                              activeState.nodes(),
                                              activeState.degree(),
                                              cfg,
                                              st.ck,
                                              scratch);
    st.pairMs += ElapsedMs(pairStart);
    if (cfg.traceOrdering) {
        cout << "[pair-filter] before=" << workR.size()
             << " after=" << pairFilteredR.size() << '\n';
    }
    DeleteNodesFromActiveGraphDeferred(CollectRemovedNodes(workR, pairFilteredR, g.numberOfNodes),
                                       g,
                                       activeState,
                                       pendingDeleted);
    workR = pairFilteredR;

    int Ru = 0;
    int Rl = 0;
    for (int node : workR) {
        addToCandidateCount(g, node, Ru, Rl);
    }
    if (Ru + Cu < cfg.Su || Rl + Cl < cfg.Sl) {
        ++st.prunedByRule2;
        if (cfg.verboseOutput) {
            cout << "Rule 2" << endl;
        }
        return;
    }

    const auto ckqStart = chrono::steady_clock::now();
    if (!ApplyConnectedKLevelQuotaReduction(C,
                                            workR,
                                            g,
                                            activeState,
                                            incBit,
                                            incNodeTau,
                                            cfg,
                                            st,
                                            scratch,
                                            pendingDeleted)) {
        st.ckqMs += ElapsedMs(ckqStart);
        ++st.prunedByCkq;
        if (cfg.verboseOutput) {
            cout << "CKQ" << endl;
        }
        return;
    }
    st.ckqMs += ElapsedMs(ckqStart);

    const auto reachabilityStart = chrono::steady_clock::now();
    const vector<int> distanceReducedR =
        ApplyDistanceReduction(C, workR, g, activeState, cfg, st, pendingDeleted, scratch);
    st.reachabilityMs += ElapsedMs(reachabilityStart);
    if (cfg.traceOrdering) {
        cout << "[distance-filter] before=" << workR.size()
             << " after=" << distanceReducedR.size() << '\n';
    }
    workR = distanceReducedR;

    Ru = 0;
    Rl = 0;
    for (int node : workR) {
        addToCandidateCount(g, node, Ru, Rl);
    }
    if (Ru + Cu < cfg.Su || Rl + Cl < cfg.Sl) {
        ++st.prunedByRule2;
        if (cfg.verboseOutput) {
            cout << "Rule 2" << endl;
        }
        return;
    }

    const int sizeAwareCeiling =
        ComputeSizeAwareBitrussnessCeiling(C, workR, g, activeState.nodes(), activeState.degree(), cfg);
    if (sizeAwareCeiling <= st.ck) {
        ++st.prunedByRule4;
        if (cfg.verboseOutput) {
            cout << "Size-aware ceiling" << endl;
        }
        return;
    }

    const auto ub4Start = chrono::steady_clock::now();
    if (!PrunWitnessUpperBound(C, workR, g, activeState.degree(), cfg, st, scratch)) {
        st.ub4Ms += ElapsedMs(ub4Start);
        return;
    }
    st.ub4Ms += ElapsedMs(ub4Start);

    const auto ub5Start = chrono::steady_clock::now();
    if (!PrunIterativeWitnessPeel(C,
                                  workR,
                                  g,
                                  activeState.nodes(),
                                  activeState.degree(),
                                  incBit,
                                  cfg,
                                  st,
                                  scratch)) {
        st.ub5Ms += ElapsedMs(ub5Start);
        return;
    }
    st.ub5Ms += ElapsedMs(ub5Start);

    const auto exactBuildStart = chrono::steady_clock::now();
    ExactSubgraphResult exact = BuildExactSubgraphResult(C, g, activeState.degree());
    st.exactBuildMs += ElapsedMs(exactBuildStart);
    const auto prun1Start = chrono::steady_clock::now();
    if (!Prun1(C, Cu, Cl, g, exact.bitrussness, exact.nodeToIndex, activeState.degree(), workR, cfg, st)) {
        st.prun1Ms += ElapsedMs(prun1Start);
        ++st.prunedByRule3;
        if (cfg.verboseOutput) {
            cout << "Rule 3" << endl;
        }
        return;
    }
    st.prun1Ms += ElapsedMs(prun1Start);

    const auto rule6Start = chrono::steady_clock::now();
    if (Cu >= 2 && Cl >= 2 &&
        !Prun2(C, workR, Cu, Cl, g, exact, activeState.degree(), cfg, st)) {
        st.rule6Ms += ElapsedMs(rule6Start);
        ++st.prunedByRule6;
        if (cfg.verboseOutput) {
            cout << "Rule 6" << endl;
        }
        return;
    }
    st.rule6Ms += ElapsedMs(rule6Start);

    const int needU = cfg.Su - Cu;
    const int needL = cfg.Sl - Cl;
    auto applyForcedBatch = [&](const vector<int>& forcedNodes, const char* label) {
        vector<int> cleanForced;
        cleanForced.reserve(forcedNodes.size());
        vector<char> forcedMark(g.numberOfNodes + 1, 0);
        int forcedU = 0;
        int forcedL = 0;
        for (int node : forcedNodes) {
            if (node < 0 || node > g.numberOfNodes) continue;
            if (C.count(node) || forcedMark[node]) continue;
            forcedMark[node] = 1;
            cleanForced.push_back(node);
            if (isUSide(g, node)) ++forcedU;
            else ++forcedL;
        }
        if (cleanForced.empty()) return false;
        if (forcedU > needU || forcedL > needL) {
            ++st.prunedByRule2;
            if (cfg.verboseOutput) {
                cout << label << " quota overflow" << endl;
            }
            return true;
        }

        for (int node : cleanForced) {
            C.insert(node);
        }
        const vector<int> forcedR = RemoveForcedNodesFromCandidates(workR, cleanForced, g.numberOfNodes);
        if (cfg.traceOrdering) {
            cout << "[" << label << "] forced=" << cleanForced.size()
                 << " before=" << workR.size()
                 << " after=" << forcedR.size() << '\n';
        }
        FlushPendingDeleted(pendingDeleted, incBit, incNodeTau);
        EnumImpl(C, forcedR, X, g, activeState, incBit, incNodeTau, cfg, st, scratch);
        for (int node : cleanForced) {
            C.erase(node);
        }
        return true;
    };

    const vector<int> quotaForced = CollectQuotaForcedNodes(workR, needU, needL, Ru, Rl, g);
    if (applyForcedBatch(quotaForced, "quota-forced")) {
        return;
    }

    vector<int> closureForced;
    if (!CollectTargetFeasibleClosureForcedNodes(C,
                                                 workR,
                                                 g,
                                                 activeState.nodes(),
                                                 activeState.degree(),
                                                 cfg,
                                                 st.ck + 1,
                                                 needU,
                                                 needL,
                                                 scratch,
                                                 closureForced)) {
        ++st.prunedByRule5;
        if (cfg.verboseOutput) {
            cout << "Target-feasible closure" << endl;
        }
        return;
    }
    if (applyForcedBatch(closureForced, "target-closure")) {
        return;
    }

    const auto orderingStart = chrono::steady_clock::now();
    const CandidateOrderingSnapshot ordering =
        BuildCandidateOrdering(C, workR, exact, g, activeState.nodes(), activeState.degree(), incNodeTau);
    st.orderingMs += ElapsedMs(orderingStart);
    vector<int> orderedR = ordering.orderedR;
    const int prioritySide = ChooseQuotaAwarePrioritySide(needU, needL, Ru, Rl);
    ApplyQuotaAwareOrdering(orderedR, prioritySide, g);

    if (cfg.traceOrdering) {
        cout << "[ordering] C.size=" << C.size()
             << " R.size=" << orderedR.size()
             << " prioritySide=" << prioritySide
             << " top=" << min<int>(8, orderedR.size()) << '\n';
        for (int idx = 0; idx < static_cast<int>(orderedR.size()) && idx < 8; ++idx) {
            const int node = orderedR[idx];
            const int gain = ordering.bottleneckGainByNode.contains(node) ? ordering.bottleneckGainByNode.at(node) : 0;
            const int support = ordering.supportByNode.contains(node) ? ordering.supportByNode.at(node) : 0;
            const int tau = ordering.tauByNode.contains(node) ? ordering.tauByNode.at(node) : 0;
            cout << "[ordering] idx=" << idx
                 << " node=" << node
                 << " gain=" << gain
                 << " support=" << support
                 << " tau=" << tau
                 << " side=" << (isUSide(g, node) ? 'U' : 'L')
                 << '\n';
        }
    }

    if (cfg.verboseOutput) {
        for (int node : C) {
            cout << node << " ";
        }
          cout << C.size() << " " << orderedR.size() << " " << Cu << " " << Cl << endl;
      }

    unordered_set<int> savedX;
    for (int i = 0; i < static_cast<int>(orderedR.size()); ++i) {
        const int node = orderedR[i];
        if (X.count(node)) continue;
        if (C.count(node)) continue;
        if (node < 0 || node >= static_cast<int>(activeState.nodes().size())) continue;
        if (!activeState.nodes()[node]) continue;
        if ((ordering.supportByNode.contains(node) ? ordering.supportByNode.at(node) : 0) == 0) continue;

        C.insert(node);
        savedX = X;
        FlushPendingDeleted(pendingDeleted, incBit, incNodeTau);
        auto bitSnapshot = incBit.checkpoint();
        auto nodeTauSnapshot = incNodeTau.checkpoint();

        vector<int> newR;
        newR.reserve(orderedR.size() - i - 1);
        for (int j = i + 1; j < static_cast<int>(orderedR.size()); ++j) {
            newR.push_back(orderedR[j]);
        }
        const auto childStart = chrono::steady_clock::now();
        EnumImpl(C, newR, X, g, activeState, incBit, incNodeTau, cfg, st, scratch);
        st.childEnumMs += ElapsedMs(childStart);
        incNodeTau.rollback(nodeTauSnapshot);
        incBit.rollback(bitSnapshot);
        X.swap(savedX);
        if (st.stopSearch) return;
        ApplyDominationReduction(node, i, orderedR, X, g, activeState, scratch, pendingDeleted);
        DeleteNodesFromActiveGraphDeferred({node}, g, activeState, pendingDeleted);
        C.erase(node);
    }
}

void Enum(unordered_set<int>& C,
          const vector<int>& R,
          unordered_set<int>& X,
          BipartiteGraph& g,
          vector<bool> activeNodes,
          vector<int> activeDegree,
          IncrementalBitrussIndex& incBit,
          IncrementalNodeTauIndex& incNodeTau,
          const SearchConfig& cfg,
          SearchState& st) {
    EnumScratch scratch(g.numberOfNodes);
    EnumActiveState activeState(std::move(activeNodes), std::move(activeDegree));
    EnumImpl(C, R, X, g, std::move(activeState), incBit, incNodeTau, cfg, st, scratch);
}
