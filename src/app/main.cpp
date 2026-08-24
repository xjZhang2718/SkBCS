#ifndef NOGDI
#define NOGDI
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#undef byte

#include "BipartiteGraph.h"
#include "current_time.h"
#include "graph.h"
#include "incremental_bitruss.h"
#include "incremental_node_tau.h"
#include "output_summary.h"
#include "search_common.h"
#include "search_config_state.h"
#include "search_engine.h"
#include "search_heuristic.h"

#include <cmath>
#include <exception>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>

using namespace std;

namespace {

int RunDistanceSelfTest() {
    struct OmegaCase {
        int D;
        int k;
        int gamma;
        double expected;
    };

    const vector<OmegaCase> cases = {
        {4, 5, 5, 6.0},
        {5, 7, 4, 10.0},
    };

    for (const auto& tc : cases) {
        const double actual = omega(tc.D, tc.k, tc.gamma);
        if (std::fabs(actual - tc.expected) > 1e-9) {
            cerr << "distance self-test failed: D=" << tc.D
                 << " k=" << tc.k
                 << " gamma=" << tc.gamma
                 << " expected=" << tc.expected
                 << " actual=" << actual << '\n';
            return 1;
        }
    }

    cout << "distance self-test passed\n";
    return 0;
}

int RunDirectMain(int argc, char* argv[]) {
    const double startTime = get_current_time();

    SearchConfig cfg;
    if (argc != 5) {
        throw runtime_error("usage: <dataname> <Su> <Sl> <q>");
    }
    cfg.dataname = argv[1];
    cfg.Su = stoi(argv[2]);
    cfg.Sl = stoi(argv[3]);
    cfg.q = stoi(argv[4]);
    cfg.verboseOutput = false;

    SearchState st;
    BipartiteGraph g = readBipartiteGraph(cfg.dataname);
    vector<bool> activeNodes(g.numberOfNodes + 1, true);
    vector<int> activeDegree(g.numberOfNodes + 1, 0);
    for (int node = 1; node <= g.numberOfNodes; ++node) {
        activeDegree[node] = static_cast<int>(g.adjList[node].size());
    }

    unordered_set<int> initialC;
    initialC.insert(cfg.q);
    IncrementalBitrussIndex incBit(g, activeNodes, activeDegree);

    const HeuristicRunResult hr = Heuristic(g, incBit, initialC, cfg);
    st.heuristicCk = hr.ck;
    st.heuristicC = hr.solution;
    st.ck = hr.ck;
    st.bestC = hr.solution;

    IncrementalNodeTauIndex incNodeTau(g, incBit, cfg.Su, cfg.Sl);
    st.khat = min(incNodeTau.nodeTau(cfg.q), (cfg.Su - 1) * (cfg.Sl - 1));

    if (st.ck != st.khat) {
        unordered_set<int> C;
        C.insert(cfg.q);

        vector<int> preferredCandidates;
        vector<int> otherCandidates;
        preferredCandidates.reserve(g.adjList[cfg.q].size());
        unordered_set<int> inPreferred;
        inPreferred.insert(cfg.q);

        for (const auto& [node, _] : g.adjList[cfg.q]) {
            const int nodeTau = incNodeTau.nodeTau(node);
            if (nodeTau <= st.ck) continue;
            preferredCandidates.push_back(node);
            inPreferred.insert(node);
        }

        vector<int> initiallyPrunedNodes;
        initiallyPrunedNodes.reserve(g.numberOfNodes);
        for (int node = 1; node <= g.numberOfNodes; ++node) {
            const int nodeTau = incNodeTau.nodeTau(node);
            if (nodeTau <= st.ck) {
                g.removeActiveNode(node, activeDegree);
                activeDegree[node] = 0;
                activeNodes[node] = false;
                initiallyPrunedNodes.push_back(node);
                continue;
            }
            if (inPreferred.count(node)) continue;
            otherCandidates.push_back(node);
        }

        if (!initiallyPrunedNodes.empty()) {
            const auto summary = incBit.deleteNodes(initiallyPrunedNodes);
            incNodeTau.applyDeleteSummary(incBit, summary);
        }

        vector<int> R;
        R.reserve(preferredCandidates.size() + otherCandidates.size());
        R.insert(R.end(), preferredCandidates.begin(), preferredCandidates.end());
        R.insert(R.end(), otherCandidates.begin(), otherCandidates.end());

        unordered_set<int> X;
        Enum(C, R, X, g, activeNodes, activeDegree, incBit, incNodeTau, cfg, st);
    }

    cout << BuildSearchSummary(cfg, st, g, get_current_time() - startTime);
    return 0;
}

}  // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc == 2 && string(argv[1]) == "--self-test-distance") {
            return RunDistanceSelfTest();
        }
        if (argc == 2 && string(argv[1]) == "--self-test-ckq") {
            return RunCkqSelfTest();
        }
        if (argc == 2 && string(argv[1]) == "--self-test-rule6-maxnedge") {
            return RunRule6MaxnedgeSelfTest();
        }
        if (argc == 2 && string(argv[1]) == "--self-test-deferred-ckq-local-active") {
            return RunDeferredCkqLocalActiveSelfTest();
        }
        if (argc == 2 && string(argv[1]) == "--self-test-capacity-filtered-candidates") {
            return RunCapacityFilteredCandidatesSelfTest();
        }
        if (argc == 2 && string(argv[1]) == "--self-test-size-aware-ceiling") {
            return RunSizeAwareCeilingSelfTest();
        }
        if (argc == 2 && string(argv[1]) == "--self-test-connected-bitrussness") {
            return RunConnectedBitrussnessSelfTest();
        }
        if (argc == 2 && string(argv[1]) == "--self-test-batch-optimizations") {
            return RunBatchOptimizationsSelfTest();
        }
        if (argc == 2 && string(argv[1]) == "--self-test-incremental-delete-scratch") {
            return RunIncrementalDeleteScratchSelfTest();
        }
        if (argc == 2 && string(argv[1]) == "--self-test-distance-reduction-scratch") {
            return RunDistanceReductionScratchSelfTest();
        }
        if (argc == 2 && string(argv[1]) == "--self-test-recursive-active-state") {
            return RunRecursiveActiveStateSelfTest();
        }
        return RunDirectMain(argc, argv);
    } catch (const exception& ex) {
        cerr << "fatal: " << ex.what() << '\n';
        return 1;
    }
}
