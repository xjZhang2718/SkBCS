#pragma once

#include "BipartiteGraph.h"

#include <cstddef>
#include <string>
#include <unordered_map>
#include <vector>

class Graph;

bool isUSide(const BipartiteGraph& g, int node);
bool isLSide(const BipartiteGraph& g, int node);
void addToSelectedCount(const BipartiteGraph& g, int node, int& Cu, int& Cl);
void addToCandidateCount(const BipartiteGraph& g, int node, int& Ru, int& Rl);

BipartiteGraph readBipartiteGraph(const std::string& dataname);

inline int comb2(int x) {
    return (x >= 2) ? (x * (x - 1) / 2) : 0;
}

bool hasBitEdge(const Graph& bit, int u, int v);
int getBitEdgeValue(const Graph& bit, int u, int v);
int getNodeIncidentMaxEdgeTau(const Graph& bit, int node);
int getNodeGlobalMaxTruss(const Graph& bit, int node);
std::vector<int> buildFullDegree(const BipartiteGraph& g);

std::size_t calc_bitrussness_memory(const std::unordered_map<int, std::unordered_map<int, int>>& gBitrussness);
