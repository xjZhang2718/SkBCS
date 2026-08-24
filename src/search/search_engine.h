#pragma once

#include "search_config_state.h"

#include <unordered_map>
#include <unordered_set>
#include <vector>

class BipartiteGraph;
struct ExactSubgraphResult;
class Graph;
class IncrementalBitrussIndex;
class IncrementalNodeTauIndex;

double omega(int D, int k, double gamma);

void bfs_single(const BipartiteGraph& g,
                int source,
                const std::vector<int>& activeDegree,
                std::vector<int>& dist,
                std::vector<int>& visited,
                std::vector<int>& bfsQ);

std::unordered_map<int, int> bfs_distance(const BipartiteGraph& g,
                                            const int& node,
                                            const std::vector<int>& activeDegree);

int compute_expr(int S_U, int S_L, int k);

bool Prun1(std::unordered_set<int>& Nodes,
           int Cu,
           int Cl,
           const BipartiteGraph& g,
           Graph& g1,
           std::unordered_map<int, int>& nodeToIndex,
           std::vector<int>& activeDegree,
           const SearchConfig& cfg,
           SearchState& st);

bool Prun2(const std::unordered_set<int>& Nodes,
           const std::vector<int>& R,
           int Cu,
           int Cl,
           const BipartiteGraph& g,
           const ExactSubgraphResult& exact,
           const std::vector<int>& activeDegree,
           const SearchConfig& cfg,
           SearchState& st);

std::vector<int> SortCandidatesByBottleneckSupportTau(const std::vector<int>& candidateR,
                                                      const std::unordered_map<int, int>& bottleneckGainByNode,
                                                      const std::unordered_map<int, int>& supportByNode,
                                                      const std::unordered_map<int, int>& tauByNode);

std::unordered_map<int, int> ComputeCriticalVertexGainByNode(const std::unordered_set<int>& C,
                                                             const std::vector<int>& candidateR,
                                                             const ExactSubgraphResult& exact,
                                                             const BipartiteGraph& g,
                                                             const std::vector<bool>& activeNodes,
                                                             const std::vector<int>& activeDegree);

std::vector<int> FilterReachableFromQ(const std::vector<int>& candidateR,
                                      const BipartiteGraph& g,
                                      int q,
                                      const std::vector<bool>& activeNodes,
                                      const std::vector<int>& activeDegree);

std::vector<int> FilterCandidatesByNodeTau(const std::vector<int>& candidateR,
                                           const std::vector<bool>& activeNodes,
                                           const std::vector<int>& activeDegree,
                                           const IncrementalNodeTauIndex& incNodeTau,
                                           int ck);

std::vector<int> FilterCandidatesByPairFeasibility(const std::unordered_set<int>& C,
                                                   const std::vector<int>& candidateR,
                                                   const BipartiteGraph& g,
                                                   const std::vector<bool>& activeNodes,
                                                   const std::vector<int>& activeDegree,
                                                   const SearchConfig& cfg,
                                                   int ck);

void Enum(std::unordered_set<int>& C,
          const std::vector<int>& R,
          std::unordered_set<int>& X,
          BipartiteGraph& g,
          std::vector<bool> activeNodes,
          std::vector<int> activeDegree,
          IncrementalBitrussIndex& incBit,
          IncrementalNodeTauIndex& incNodeTau,
          const SearchConfig& cfg,
          SearchState& st);

int RunCkqSelfTest();
int RunRule6MaxnedgeSelfTest();
int RunDeferredCkqLocalActiveSelfTest();
int RunCapacityFilteredCandidatesSelfTest();
int RunSizeAwareCeilingSelfTest();
int RunBatchOptimizationsSelfTest();
int RunIncrementalDeleteScratchSelfTest();
int RunDistanceReductionScratchSelfTest();
int RunRecursiveActiveStateSelfTest();
