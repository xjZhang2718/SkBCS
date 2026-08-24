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

#include <algorithm>
#include <exception>
#include <iomanip>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

using namespace std;

namespace {

void PrintNodeLine(const string& label, const vector<int>& nodes) {
    cout << label << " (" << nodes.size() << "):";
    for (int node : nodes) {
        cout << " " << node;
    }
    cout << '\n';
}

int RunBitrussComponent(int argc, char* argv[]) {
    if (argc != 4) {
        throw runtime_error("usage: <dataname> <k> <q>");
    }

    const double startTime = get_current_time();
    const string dataname = argv[1];
    const int k = stoi(argv[2]);
    const int q = stoi(argv[3]);

    BipartiteGraph g = readBipartiteGraph(dataname);
    if (q <= 0 || q > g.numberOfNodes) {
        throw out_of_range("q is outside graph node range");
    }

    vector<bool> activeNodes(g.numberOfNodes + 1, true);
    vector<int> activeDegree(g.numberOfNodes + 1, 0);
    for (int node = 1; node <= g.numberOfNodes; ++node) {
        activeDegree[node] = static_cast<int>(g.adjList[node].size());
    }

    IncrementalBitrussIndex incBit(g, activeNodes, activeDegree);
    const auto& idx = incBit.staticIndex();
    const auto& st = incBit.currentState();

    vector<vector<pair<int, int>>> kAdj(g.numberOfNodes + 1);
    int keptEdges = 0;
    for (int edgeId = 0; edgeId < static_cast<int>(idx.edges.size()); ++edgeId) {
        if (!st.activeEdge[edgeId] || st.tau[edgeId] < k) {
            continue;
        }
        const auto& edge = idx.edges[edgeId];
        kAdj[edge.u].push_back({edge.v, edgeId});
        kAdj[edge.v].push_back({edge.u, edgeId});
        ++keptEdges;
    }

    if (kAdj[q].empty()) {
        cout << fixed << setprecision(6);
        cout << "Dataset: " << dataname << '\n';
        cout << "k: " << k << '\n';
        cout << "Query node q: " << q << '\n';
        cout << "Running time: " << get_current_time() - startTime << " s\n";
        cout << "Total k-bitruss edges: " << keptEdges << '\n';
        cout << "Component exists: 0\n";
        cout << "Component nodes: 0\n";
        cout << "Component U side: 0\n";
        cout << "Component L side: 0\n";
        cout << "Component edges: 0\n";
        cout << "Query degree in component: 0\n";
        return 0;
    }

    vector<unsigned char> seenNode(g.numberOfNodes + 1, 0);
    vector<unsigned char> seenEdge(idx.edges.size(), 0);
    queue<int> pending;
    vector<int> componentNodes;

    seenNode[q] = 1;
    pending.push(q);
    while (!pending.empty()) {
        const int node = pending.front();
        pending.pop();
        componentNodes.push_back(node);

        for (const auto& [nbr, edgeId] : kAdj[node]) {
            seenEdge[edgeId] = 1;
            if (!seenNode[nbr]) {
                seenNode[nbr] = 1;
                pending.push(nbr);
            }
        }
    }

    vector<int> uNodes;
    vector<int> lNodes;
    for (int node : componentNodes) {
        if (g.nodeToType[node] == 0) {
            uNodes.push_back(node);
        } else {
            lNodes.push_back(node);
        }
    }
    sort(uNodes.begin(), uNodes.end());
    sort(lNodes.begin(), lNodes.end());

    int componentEdges = 0;
    for (unsigned char seen : seenEdge) {
        if (seen) {
            ++componentEdges;
        }
    }

    cout << fixed << setprecision(6);
    cout << "Dataset: " << dataname << '\n';
    cout << "k: " << k << '\n';
    cout << "Query node q: " << q << '\n';
    cout << "Running time: " << get_current_time() - startTime << " s\n";
    cout << "Total k-bitruss edges: " << keptEdges << '\n';
    cout << "Component exists: 1\n";
    cout << "Component nodes: " << componentNodes.size() << '\n';
    cout << "Component U side: " << uNodes.size() << '\n';
    cout << "Component L side: " << lNodes.size() << '\n';
    cout << "Component edges: " << componentEdges << '\n';
    cout << "Query degree in component: " << kAdj[q].size() << '\n';
    PrintNodeLine("Component U nodes", uNodes);
    PrintNodeLine("Component L nodes", lNodes);
    return 0;
}

}  // namespace

int main(int argc, char* argv[]) {
    try {
        return RunBitrussComponent(argc, argv);
    } catch (const exception& ex) {
        cerr << "fatal: " << ex.what() << '\n';
        return 1;
    }
}
