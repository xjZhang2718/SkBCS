#include "output_summary.h"

#include "BipartiteGraph.h"
#include "search_config_state.h"

#include <algorithm>
#include <iomanip>
#include <sstream>
#include <vector>

using namespace std;

namespace {

vector<int> collectAndSortNodesBySide(const unordered_set<int>& nodes,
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

void appendNodeLine(ostringstream& out,
                    const string& label,
                    const vector<int>& nodes) {
    out << label << " (" << nodes.size() << "):";
    for (int node : nodes) {
        out << " " << node;
    }
    out << '\n';
}

}  // namespace

string BuildSearchSummary(const SearchConfig& cfg,
                          const SearchState& st,
                          const BipartiteGraph& g,
                          double totalSeconds) {
    ostringstream out;
    out << fixed << setprecision(6);
    out << "Query node q: " << cfg.q << '\n';
    out << "Su: " << cfg.Su << '\n';
    out << "Sl: " << cfg.Sl << '\n';
    out << "Overall running time: " << totalSeconds << " s\n";
    out << "Heuristic ck: " << st.heuristicCk << '\n';
    appendNodeLine(out, "Heuristic C U side", collectAndSortNodesBySide(st.heuristicC, g, 0));
    appendNodeLine(out, "Heuristic C L side", collectAndSortNodesBySide(st.heuristicC, g, 1));
    out << "Optimal ck: " << st.ck << '\n';
    appendNodeLine(out, "Optimal C U side", collectAndSortNodesBySide(st.bestC, g, 0));
    appendNodeLine(out, "Optimal C L side", collectAndSortNodesBySide(st.bestC, g, 1));
    return out.str();
}
