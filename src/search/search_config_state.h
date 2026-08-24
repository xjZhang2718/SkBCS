#pragma once

#include <string>
#include <unordered_set>

enum class HeuristicMode {
    Old
};

struct SearchConfig {
    std::string dataname{"test1"};
    int Su{10};
    int Sl{10};
    int q{2};
    HeuristicMode heuristicMode{HeuristicMode::Old};
    bool verboseOutput{false};
    bool traceOrdering{false};
};

struct SearchState {
    int khat{0};
    int ck{0};
    int heuristicCk{0};
    std::unordered_set<int> heuristicC;
    std::unordered_set<int> bestC;
    bool stopSearch{false};
    long long enumCalls{0};
    long long leafCount{0};
    long long leafCkImprovements{0};
    long long prunedByRule1{0};
    long long prunedByRule2{0};
    long long prunedByRule3{0};
    long long prunedByRule4{0};
    long long prunedByRule5{0};
    long long prunedByRule6{0};
    long long prunedByCkq{0};
    long long ckqDeletedCandidates{0};
    double reachabilityMs{0.0};
    double tauFilterMs{0.0};
    double pairMs{0.0};
    double exactBuildMs{0.0};
    double prun1Ms{0.0};
    double ckqMs{0.0};
    double ub4Ms{0.0};
    double ub5Ms{0.0};
    double rule6Ms{0.0};
    double orderingMs{0.0};
    double leafEvalMs{0.0};
    double childEnumMs{0.0};
};
