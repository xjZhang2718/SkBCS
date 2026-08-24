#include "search_common.h"

#include "graph.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

std::filesystem::path resolveDatasetFile(const std::string& dataname,
                                         const std::string& filename) {
    namespace fs = std::filesystem;
    const fs::path cwd = fs::current_path();
    const std::vector<fs::path> candidates = {
        cwd / "datasets" / dataname / filename,
        cwd / ".." / "datasets" / dataname / filename,
        cwd / ".." / ".." / "datasets" / dataname / filename
    };
    for (const auto& path : candidates) {
        if (fs::exists(path)) {
            return fs::weakly_canonical(path);
        }
    }
    return candidates.front();
}

std::string resolveVertexPath(const std::string& dataname) {
    return resolveDatasetFile(dataname, "vertex.txt").string();
}

std::string resolveEdgePath(const std::string& dataname) {
    return resolveDatasetFile(dataname, "edge.txt").string();
}

} // namespace

bool isUSide(const BipartiteGraph& g, int node) {
    return g.nodeToType[node] == 0;
}

bool isLSide(const BipartiteGraph& g, int node) {
    return g.nodeToType[node] == 1;
}

void addToSelectedCount(const BipartiteGraph& g, int node, int& Cu, int& Cl) {
    if (isUSide(g, node)) {
        ++Cu;
    } else {
        ++Cl;
    }
}

void addToCandidateCount(const BipartiteGraph& g, int node, int& Ru, int& Rl) {
    if (isUSide(g, node)) {
        ++Ru;
    } else {
        ++Rl;
    }
}

BipartiteGraph readBipartiteGraph(const std::string& dataname) {
    const std::string edgePath = resolveEdgePath(dataname);
    std::ifstream edgeFile(edgePath);
    if (!edgeFile) {
        throw std::runtime_error("failed to open edge file: " + edgePath);
    }

    int headerA = 0;
    int headerB = 0;
    edgeFile >> headerA >> headerB;
    edgeFile >> headerA >> headerB;
    if (!edgeFile) {
        throw std::runtime_error("failed to read edge header from: " + edgePath);
    }

    BipartiteGraph graph(headerA, headerB);

    const std::string vertexPath = resolveVertexPath(dataname);
    std::ifstream vertexFile(vertexPath);
    if (!vertexFile) {
        throw std::runtime_error("failed to open vertex file: " + vertexPath);
    }

    int node = 0;
    int side = 0;
    while (vertexFile >> node >> side) {
        graph.nodeToType[node] = side;
        if (side == 0) {
            graph.leftNodes.push_back(node);
        } else {
            graph.rightNodes.push_back(node);
        }
    }

    int u = 0;
    int v = 0;
    while (edgeFile >> u >> v) {
        graph.addEdge(u, v);
    }

    return graph;
}

bool hasBitEdge(const Graph& bit, int u, int v) {
    auto it = bit.bitrussness.find(u);
    if (it == bit.bitrussness.end()) return false;
    return it->second.find(v) != it->second.end();
}

int getBitEdgeValue(const Graph& bit, int u, int v) {
    auto it = bit.bitrussness.find(u);
    if (it == bit.bitrussness.end()) return 0;
    auto jt = it->second.find(v);
    if (jt == it->second.end()) return 0;
    return jt->second;
}

int getNodeIncidentMaxEdgeTau(const Graph& bit, int node) {
    int ret = 0;
    auto it = bit.bitrussness.find(node);
    if (it == bit.bitrussness.end()) return 0;
    for (const auto& [nbr, val] : it->second) {
        ret = std::max(ret, val);
    }
    return ret;
}

int getNodeGlobalMaxTruss(const Graph& bit, int node) {
    return getNodeIncidentMaxEdgeTau(bit, node);
}

std::vector<int> buildFullDegree(const BipartiteGraph& g) {
    std::vector<int> fullDegree(g.numberOfNodes + 1, 0);
    for (int i = 1; i <= g.numberOfNodes; ++i) {
        fullDegree[i] = static_cast<int>(g.adjList[i].size());
    }
    return fullDegree;
}

std::size_t calc_bitrussness_memory(const std::unordered_map<int, std::unordered_map<int, int>>& gBitrussness) {
    std::size_t total = 0;
    total += gBitrussness.bucket_count() * sizeof(void*);
    for (const auto& outer : gBitrussness) {
        total += sizeof(int);
        total += sizeof(std::unordered_map<int, int>);
        const auto& inner = outer.second;
        total += inner.bucket_count() * sizeof(void*);
        total += inner.size() * (sizeof(int) + sizeof(int) + sizeof(void*));
    }
    total += gBitrussness.size() * sizeof(void*);
    return total;
}
