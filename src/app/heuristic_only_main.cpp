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
#include "incremental_bitruss.h"
#include "search_common.h"
#include "search_config_state.h"
#include "search_heuristic.h"

#include <algorithm>
#include <exception>
#include <iomanip>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>

using namespace std;

namespace {

vector<int> CollectAndSortNodesBySide(const unordered_set<int>& nodes,
                                      const BipartiteGraph& g,
                                      int side) {
    vector<int> result;
    result.reserve(nodes.size());
    for (int node : nodes) {
        if (g.nodeToType[node] == side) {
            result.push_back(node);
        }
    }
    sort(result.begin(), result.end());
    return result;
}

void PrintNodeLine(const string& label, const vector<int>& nodes) {
    cout << label << " (" << nodes.size() << "):";
    for (int node : nodes) {
        cout << " " << node;
    }
    cout << '\n';
}

int RunHeuristicOnly(int argc, char* argv[]) {
    if (argc != 5) {
        throw runtime_error("usage: <dataname> <Su> <Sl> <q>");
    }

    const double startTime = get_current_time();

    SearchConfig cfg;
    cfg.dataname = argv[1];
    cfg.Su = stoi(argv[2]);
    cfg.Sl = stoi(argv[3]);
    cfg.q = stoi(argv[4]);
    cfg.verboseOutput = false;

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

    cout << fixed << setprecision(6);
    cout << "Query node q: " << cfg.q << '\n';
    cout << "Su: " << cfg.Su << '\n';
    cout << "Sl: " << cfg.Sl << '\n';
    cout << "Heuristic-only running time: " << get_current_time() - startTime << " s\n";
    cout << "Heuristic ck: " << hr.ck << '\n';
    PrintNodeLine("Heuristic C U side", CollectAndSortNodesBySide(hr.solution, g, 0));
    PrintNodeLine("Heuristic C L side", CollectAndSortNodesBySide(hr.solution, g, 1));
    return 0;
}

}  // namespace

int main(int argc, char* argv[]) {
    try {
        return RunHeuristicOnly(argc, argv);
    } catch (const exception& ex) {
        cerr << "fatal: " << ex.what() << '\n';
        return 1;
    }
}
