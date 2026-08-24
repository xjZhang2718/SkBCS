#pragma once

#include "BipartiteGraph.h"
#include "search_config_state.h"

#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

class IncrementalBitrussIndex;

struct CandidateEval {
    int node = -1;
    int side = -1;
    int degToC = 0;
    int butterflyGain = 0;
    int weakGain = 0;
    int localTruss = 0;
    int globalTruss = 0;
    int exactTau = -1;
};

struct HeuristicRunResult {
    int ck{0};
    std::unordered_set<int> solution;
    int exactEvalCount{0};
    int thresholdCount{0};
    int seedCount{0};
    long long localGraphMs{0};
    long long oombeaEnumMs{0};
    long long seedFilterMs{0};
    long long exactEvalMs{0};
    long long elapsedMs{0};
};

struct ExactSubgraphResult {
    BipartiteGraph subgraph;
    std::vector<bool> activeNodes;
    std::vector<int> activeDegree;
    std::unordered_map<int, int> nodeToIndex;
    std::vector<int> indexToNode;
    std::unordered_map<int, std::unordered_map<int, int>> bitrussness;
};

ExactSubgraphResult BuildExactSubgraphResult(const std::unordered_set<int>& Nodes,
                                             const BipartiteGraph& g,
                                             const std::vector<int>& activeDegree);

int ComputeExactBitrussness(const std::unordered_set<int>& Nodes,
                            const BipartiteGraph& g,
                            const std::vector<int>& activeDegree,
                            std::unordered_map<int, int>* nodeTauOut = nullptr);

HeuristicRunResult Heuristic(BipartiteGraph& g,
                             const IncrementalBitrussIndex& incBit,
                             const std::unordered_set<int>& initialC,
                             const SearchConfig& cfg);

std::string DescribeEnumeratedBicliques(const BipartiteGraph& g,
                                        const SearchConfig& cfg,
                                        int maxPrinted);

int Bitrussness(const std::unordered_set<int>& Nodes,
                const BipartiteGraph& g,
                const std::vector<int>& activeDegree,
                const SearchConfig& cfg);

int RunConnectedBitrussnessSelfTest();
