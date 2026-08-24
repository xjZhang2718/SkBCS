#include "search_heuristic.h"

#include "search_common.h"

#include "BipartiteGraph.h"
#include "graph.h"
#include "incremental_bitruss.h"
#include "ooMBE.h"
#include <algorithm>
#include <chrono>
#include <climits>
#include <iostream>
#include <sstream>
#include <string>

using namespace std;

namespace {

using Clock = std::chrono::steady_clock;

struct BicliqueSeed {
    vector<int> upperNodes;
    vector<int> lowerNodes;
    int seedTau = 0;
};

struct HeuristicProfile {
    int exactEvalCount{0};
    int seedCount{0};
    long long localGraphMs{0};
    long long oombeaEnumMs{0};
    long long seedFilterMs{0};
    long long exactEvalMs{0};
};

struct OoMBEALocalGraph {
    bgraph bg;
    vector<int> localLeftToOrig;
    vector<int> localRightToOrig;
};

void PrintHeuristicResult(const HeuristicRunResult& hr, const SearchConfig& cfg) {
    if (!cfg.verboseOutput) return;
    cout << "[heuristic] ck=" << hr.ck << endl;
    cout << "[heuristic] exact_eval=" << hr.exactEvalCount << endl;
    cout << "[heuristic] thresholds=" << hr.thresholdCount << endl;
    cout << "[heuristic] seeds=" << hr.seedCount << endl;
    cout << "[heuristic] local_graph_ms=" << hr.localGraphMs << endl;
    cout << "[heuristic] oombea_enum_ms=" << hr.oombeaEnumMs << endl;
    cout << "[heuristic] seed_filter_ms=" << hr.seedFilterMs << endl;
    cout << "[heuristic] exact_eval_ms=" << hr.exactEvalMs << endl;
    cout << "[heuristic] elapsed_ms=" << hr.elapsedMs << endl;
}

long long elapsedMsSince(const Clock::time_point& start) {
    return std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now() - start).count();
}

OoMBEALocalGraph BuildLocalOoMBEAGraph(const BipartiteGraph& g, int q) {
    OoMBEALocalGraph local;
    unordered_set<int> oppositeSeen;
    unordered_set<int> sameSeen;

    for (const auto& [opp, _] : g.adjList[q]) {
        if (oppositeSeen.insert(opp).second) {
            local.localRightToOrig.push_back(opp);
        }
    }
    sort(local.localRightToOrig.begin(), local.localRightToOrig.end());

    for (int opp : local.localRightToOrig) {
        for (const auto& [sameSide, _] : g.adjList[opp]) {
            if (g.nodeToType[sameSide] == g.nodeToType[q] && sameSeen.insert(sameSide).second) {
                local.localLeftToOrig.push_back(sameSide);
            }
        }
    }
    if (!sameSeen.count(q)) {
        local.localLeftToOrig.push_back(q);
    }
    sort(local.localLeftToOrig.begin(), local.localLeftToOrig.end());

    unordered_map<int, int> rightIndex;
    rightIndex.reserve(local.localRightToOrig.size());
    for (int i = 0; i < static_cast<int>(local.localRightToOrig.size()); ++i) {
        rightIndex[local.localRightToOrig[i]] = i;
    }

    local.bg.adjL.assign(local.localLeftToOrig.size(), {});
    local.bg.adjR.assign(local.localRightToOrig.size(), {});
    for (int li = 0; li < static_cast<int>(local.localLeftToOrig.size()); ++li) {
        int origLeft = local.localLeftToOrig[li];
        vector<int>& adj = local.bg.adjL[li];
        for (const auto& [origRight, _] : g.adjList[origLeft]) {
            auto it = rightIndex.find(origRight);
            if (it != rightIndex.end()) {
                adj.push_back(it->second);
            }
        }
        sort(adj.begin(), adj.end());
        adj.erase(unique(adj.begin(), adj.end()), adj.end());
        for (int rj : adj) {
            local.bg.adjR[rj].push_back(li);
        }
    }
    for (vector<int>& adj : local.bg.adjR) {
        sort(adj.begin(), adj.end());
        adj.erase(unique(adj.begin(), adj.end()), adj.end());
    }

    local.bg.novL = static_cast<int>(local.bg.adjL.size());
    local.bg.novR = static_cast<int>(local.bg.adjR.size());
    local.bg.noE = 0;
    local.bg.calculate_number_of_edges();
    local.bg.max_degree_L = local.bg.maxDegree(local.bg.adjL);
    local.bg.max_degree_R = local.bg.maxDegree(local.bg.adjR);
    return local;
}

string EncodeSeed(const vector<int>& upperNodes, const vector<int>& lowerNodes) {
    ostringstream out;
    out << "U:";
    for (int node : upperNodes) out << node << ',';
    out << "|L:";
    for (int node : lowerNodes) out << node << ',';
    return out.str();
}

long long CheapBicliqueSeedScore(const BicliqueSeed& seed, const vector<int>& fullDegree) {
    long long score = 0;
    for (int node : seed.upperNodes) {
        if (node >= 0 && node < static_cast<int>(fullDegree.size())) score += fullDegree[node];
    }
    for (int node : seed.lowerNodes) {
        if (node >= 0 && node < static_cast<int>(fullDegree.size())) score += fullDegree[node];
    }
    return score;
}

bool BetterCheapRawSeed(const BicliqueSeed& a, const BicliqueSeed& b, const vector<int>& fullDegree) {
    const long long scoreA = CheapBicliqueSeedScore(a, fullDegree);
    const long long scoreB = CheapBicliqueSeedScore(b, fullDegree);
    if (scoreA != scoreB) return scoreA > scoreB;
    const int areaA = static_cast<int>(a.upperNodes.size() * a.lowerNodes.size());
    const int areaB = static_cast<int>(b.upperNodes.size() * b.lowerNodes.size());
    if (areaA != areaB) return areaA > areaB;
    if (a.upperNodes != b.upperNodes) return a.upperNodes < b.upperNodes;
    return a.lowerNodes < b.lowerNodes;
}

static BicliqueSeed NormalizeSeedToBounds(BicliqueSeed seed,
                                          const BipartiteGraph& g,
                                          const IncrementalBitrussIndex& incBit,
                                          const vector<int>& fullDegree,
                                          const SearchConfig& cfg);

vector<BicliqueSeed> EnumerateBicliqueSeeds(const BipartiteGraph& g,
                                            const IncrementalBitrussIndex& incBit,
                                            const vector<int>& fullDegree,
                                            const SearchConfig& cfg,
                                            HeuristicProfile& profile) {
    static const int BICLIQUE_BUCKET_CAP = 5;
    static const int MIN_BICLIQUE_SEED_SIDE = 3;

    const auto localGraphStart = Clock::now();
    OoMBEALocalGraph local = BuildLocalOoMBEAGraph(g, cfg.q);
    profile.localGraphMs += elapsedMsSince(localGraphStart);
    vector<BicliqueSeed> seeds;
    if (local.bg.adjL.empty() || local.bg.adjR.empty()) {
        return seeds;
    }

    const auto enumStart = Clock::now();
    ooMBE enumerator(local.bg);
    enumerator.resetCollectedBicliques();
    enumerator.adv_mbeStart_reuse_full();
    profile.oombeaEnumMs += elapsedMsSince(enumStart);

    unordered_map<long long, vector<BicliqueSeed>> rawSizeBuckets;
    unordered_set<string> seen;
    for (const auto& biclique : enumerator.collectedBicliques) {
        const auto filterStart = Clock::now();
        const auto finishFilter = [&profile, &filterStart]() {
            profile.seedFilterMs += elapsedMsSince(filterStart);
        };
        BicliqueSeed seed;
        vector<int> sameSideNodes;
        vector<int> oppositeNodes;
        sameSideNodes.reserve(biclique.left.size());
        oppositeNodes.reserve(biclique.right.size());
        for (int localId : biclique.left) {
            if (localId >= 0 && localId < static_cast<int>(local.localLeftToOrig.size())) {
                sameSideNodes.push_back(local.localLeftToOrig[localId]);
            }
        }
        for (int localId : biclique.right) {
            if (localId >= 0 && localId < static_cast<int>(local.localRightToOrig.size())) {
                oppositeNodes.push_back(local.localRightToOrig[localId]);
            }
        }
        sort(sameSideNodes.begin(), sameSideNodes.end());
        sort(oppositeNodes.begin(), oppositeNodes.end());
        sameSideNodes.erase(unique(sameSideNodes.begin(), sameSideNodes.end()), sameSideNodes.end());
        oppositeNodes.erase(unique(oppositeNodes.begin(), oppositeNodes.end()), oppositeNodes.end());
        if (sameSideNodes.empty() || oppositeNodes.empty()) {
            finishFilter();
            continue;
        }

        if (g.nodeToType[cfg.q] == 0) {
            seed.upperNodes = sameSideNodes;
            seed.lowerNodes = oppositeNodes;
        } else {
            seed.upperNodes = oppositeNodes;
            seed.lowerNodes = sameSideNodes;
        }

        const int rawUSize = static_cast<int>(seed.upperNodes.size());
        const int rawLSize = static_cast<int>(seed.lowerNodes.size());
        if (rawUSize < MIN_BICLIQUE_SEED_SIDE || rawLSize < MIN_BICLIQUE_SEED_SIDE) {
            finishFilter();
            continue;
        }
        const long long bucketKey = (static_cast<long long>(rawUSize) << 32) |
                                    static_cast<unsigned int>(rawLSize);

        unordered_set<int> nodes;
        for (int node : seed.upperNodes) nodes.insert(node);
        for (int node : seed.lowerNodes) nodes.insert(node);
        if (!nodes.count(cfg.q)) {
            finishFilter();
            continue;
        }

        rawSizeBuckets[bucketKey].push_back(std::move(seed));
        finishFilter();
    }

    for (auto& [_, bucket] : rawSizeBuckets) {
        const auto filterStart = Clock::now();
        sort(bucket.begin(), bucket.end(), [&fullDegree](const BicliqueSeed& a, const BicliqueSeed& b) {
            return BetterCheapRawSeed(a, b, fullDegree);
        });
        const int limit = std::min(BICLIQUE_BUCKET_CAP, static_cast<int>(bucket.size()));
        profile.seedFilterMs += elapsedMsSince(filterStart);

        for (int i = 0; i < limit; ++i) {
            const auto seedFilterStart = Clock::now();
            const auto finishSeedFilter = [&profile, &seedFilterStart]() {
                profile.seedFilterMs += elapsedMsSince(seedFilterStart);
            };
            BicliqueSeed seed = bucket[i];
        seed = NormalizeSeedToBounds(std::move(seed), g, incBit, fullDegree, cfg);
        if (static_cast<int>(seed.upperNodes.size()) > cfg.Su) {
            finishSeedFilter();
            continue;
        }
        if (static_cast<int>(seed.lowerNodes.size()) > cfg.Sl) {
            finishSeedFilter();
            continue;
        }
        unordered_set<int> nodes;
        for (int node : seed.upperNodes) nodes.insert(node);
        for (int node : seed.lowerNodes) nodes.insert(node);
        if (!nodes.count(cfg.q)) {
            finishSeedFilter();
            continue;
        }
        if (!seen.insert(EncodeSeed(seed.upperNodes, seed.lowerNodes)).second) {
            finishSeedFilter();
            continue;
        }

        finishSeedFilter();
        const auto exactEvalStart = Clock::now();
        seed.seedTau = ComputeExactBitrussness(nodes, g, fullDegree, nullptr);
        profile.exactEvalMs += elapsedMsSince(exactEvalStart);
        ++profile.exactEvalCount;
        seeds.push_back(std::move(seed));
        }
    }

    const auto sortStart = Clock::now();
    sort(seeds.begin(), seeds.end(), [](const BicliqueSeed& a, const BicliqueSeed& b) {
        if (a.seedTau != b.seedTau) return a.seedTau > b.seedTau;
        const int areaA = static_cast<int>(a.upperNodes.size() * a.lowerNodes.size());
        const int areaB = static_cast<int>(b.upperNodes.size() * b.lowerNodes.size());
        if (areaA != areaB) return areaA > areaB;
        if (a.upperNodes.size() != b.upperNodes.size()) return a.upperNodes.size() > b.upperNodes.size();
        if (a.lowerNodes.size() != b.lowerNodes.size()) return a.lowerNodes.size() > b.lowerNodes.size();
        return a.upperNodes < b.upperNodes;
    });
    profile.seedFilterMs += elapsedMsSince(sortStart);
    profile.seedCount = static_cast<int>(seeds.size());
    return seeds;
}

long long makeIncEdgeKey(int u, int v) {
    if (u > v) {
        std::swap(u, v);
    }
    return (static_cast<long long>(u) << 32) | static_cast<unsigned int>(v);
}

bool hasIncBitEdge(const IncrementalBitrussIndex& incBit, int u, int v) {
    const auto& endpointToEdgeId = incBit.staticIndex().endpointToEdgeId;
    return endpointToEdgeId.find(makeIncEdgeKey(u, v)) != endpointToEdgeId.end();
}

int getIncBitEdgeValue(const IncrementalBitrussIndex& incBit, int u, int v) {
    const auto& idx = incBit.staticIndex();
    const auto& tau = incBit.currentState().tau;
    auto it = idx.endpointToEdgeId.find(makeIncEdgeKey(u, v));
    if (it == idx.endpointToEdgeId.end()) return 0;
    return tau[it->second];
}

int getIncNodeGlobalMaxTruss(const IncrementalBitrussIndex& incBit, int node) {
    return incBit.nodeMaxTau(node);
}

static bool BetterNodeByStrength(int a,
                                 int b,
                                 const IncrementalBitrussIndex& incBit,
                                 const vector<int>& fullDegree) {
    const int tauA = getIncNodeGlobalMaxTruss(incBit, a);
    const int tauB = getIncNodeGlobalMaxTruss(incBit, b);
    if (tauA != tauB) return tauA > tauB;
    if (fullDegree[a] != fullDegree[b]) return fullDegree[a] > fullDegree[b];
    return a < b;
}

static int CountEdgesToTargets(const BipartiteGraph& g,
                               int node,
                               const unordered_set<int>& targets) {
    int count = 0;
    for (const auto& [nbr, _] : g.adjList[node]) {
        if (targets.count(nbr)) {
            ++count;
        }
    }
    return count;
}

static vector<int> TrimNodesByStrength(vector<int> nodes,
                                       int keepCount,
                                       int mandatoryNode,
                                       const IncrementalBitrussIndex& incBit,
                                       const vector<int>& fullDegree) {
    sort(nodes.begin(), nodes.end());
    nodes.erase(unique(nodes.begin(), nodes.end()), nodes.end());
    if (static_cast<int>(nodes.size()) <= keepCount) {
        return nodes;
    }

    vector<int> chosen;
    chosen.reserve(keepCount);
    vector<int> others;
    others.reserve(nodes.size());
    for (int node : nodes) {
        if (node == mandatoryNode) {
            chosen.push_back(node);
        } else {
            others.push_back(node);
        }
    }

    sort(others.begin(), others.end(), [&](int a, int b) {
        return BetterNodeByStrength(a, b, incBit, fullDegree);
    });
    for (int node : others) {
        if (static_cast<int>(chosen.size()) >= keepCount) break;
        chosen.push_back(node);
    }
    sort(chosen.begin(), chosen.end());
    return chosen;
}

static vector<int> ExpandDeficientSide(const BipartiteGraph& g,
                                       const IncrementalBitrussIndex& incBit,
                                       const vector<int>& existingNodes,
                                       const vector<int>& supportPool,
                                       int targetCount,
                                       const vector<int>& fullDegree) {
    vector<int> selected = existingNodes;
    sort(selected.begin(), selected.end());
    selected.erase(unique(selected.begin(), selected.end()), selected.end());
    if (static_cast<int>(selected.size()) >= targetCount) {
        if (static_cast<int>(selected.size()) > targetCount) {
            selected.resize(targetCount);
        }
        return selected;
    }

    unordered_set<int> selectedSet(selected.begin(), selected.end());
    unordered_set<int> supportSet(supportPool.begin(), supportPool.end());
    unordered_set<int> candidateSeen;
    vector<int> candidates;
    for (int support : supportPool) {
        for (const auto& [cand, _] : g.adjList[support]) {
            if (selectedSet.count(cand) || supportSet.count(cand)) continue;
            if (candidateSeen.insert(cand).second) {
                candidates.push_back(cand);
            }
        }
    }

    sort(candidates.begin(), candidates.end(), [&](int a, int b) {
        const int degA = CountEdgesToTargets(g, a, supportSet);
        const int degB = CountEdgesToTargets(g, b, supportSet);
        if (degA != degB) return degA > degB;
        return BetterNodeByStrength(a, b, incBit, fullDegree);
    });

    for (int cand : candidates) {
        if (static_cast<int>(selected.size()) >= targetCount) break;
        selected.push_back(cand);
    }
    sort(selected.begin(), selected.end());
    return selected;
}

static vector<int> TrimOverflowSideWithCompletedOpposite(const BipartiteGraph& g,
                                                         const IncrementalBitrussIndex& incBit,
                                                         vector<int> overflowNodes,
                                                         const vector<int>& completedOpposite,
                                                         int targetCount,
                                                         int mandatoryNode,
                                                         const vector<int>& fullDegree) {
    sort(overflowNodes.begin(), overflowNodes.end());
    overflowNodes.erase(unique(overflowNodes.begin(), overflowNodes.end()), overflowNodes.end());
    if (static_cast<int>(overflowNodes.size()) <= targetCount) {
        return overflowNodes;
    }

    unordered_set<int> oppositeSet(completedOpposite.begin(), completedOpposite.end());
    vector<int> chosen;
    chosen.reserve(targetCount);
    vector<int> others;
    others.reserve(overflowNodes.size());
    for (int node : overflowNodes) {
        if (node == mandatoryNode) {
            chosen.push_back(node);
        } else {
            others.push_back(node);
        }
    }

    sort(others.begin(), others.end(), [&](int a, int b) {
        const int degA = CountEdgesToTargets(g, a, oppositeSet);
        const int degB = CountEdgesToTargets(g, b, oppositeSet);
        if (degA != degB) return degA > degB;
        return BetterNodeByStrength(a, b, incBit, fullDegree);
    });
    for (int node : others) {
        if (static_cast<int>(chosen.size()) >= targetCount) break;
        chosen.push_back(node);
    }
    sort(chosen.begin(), chosen.end());
    return chosen;
}

static BicliqueSeed NormalizeSeedToBounds(BicliqueSeed seed,
                                          const BipartiteGraph& g,
                                          const IncrementalBitrussIndex& incBit,
                                          const vector<int>& fullDegree,
                                          const SearchConfig& cfg) {
    const bool qOnUpper = seed.upperNodes.end() != find(seed.upperNodes.begin(), seed.upperNodes.end(), cfg.q);
    const bool qOnLower = !qOnUpper;
    const int mandatoryUpper = qOnUpper ? cfg.q : -1;
    const int mandatoryLower = qOnLower ? cfg.q : -1;

    const bool upperOverflow = static_cast<int>(seed.upperNodes.size()) > cfg.Su;
    const bool lowerOverflow = static_cast<int>(seed.lowerNodes.size()) > cfg.Sl;

    if (upperOverflow && lowerOverflow) {
        seed.upperNodes = TrimNodesByStrength(seed.upperNodes, cfg.Su, mandatoryUpper, incBit, fullDegree);
        seed.lowerNodes = TrimNodesByStrength(seed.lowerNodes, cfg.Sl, mandatoryLower, incBit, fullDegree);
        return seed;
    }

    if (upperOverflow) {
        vector<int> completedLower = ExpandDeficientSide(g, incBit, seed.lowerNodes, seed.upperNodes, cfg.Sl, fullDegree);
        seed.upperNodes = TrimOverflowSideWithCompletedOpposite(
            g, incBit, std::move(seed.upperNodes), completedLower, cfg.Su, mandatoryUpper, fullDegree);
        seed.lowerNodes = std::move(completedLower);
        return seed;
    }

    if (lowerOverflow) {
        vector<int> completedUpper = ExpandDeficientSide(g, incBit, seed.upperNodes, seed.lowerNodes, cfg.Su, fullDegree);
        seed.lowerNodes = TrimOverflowSideWithCompletedOpposite(
            g, incBit, std::move(seed.lowerNodes), completedUpper, cfg.Sl, mandatoryLower, fullDegree);
        seed.upperNodes = std::move(completedUpper);
        return seed;
    }

    return seed;
}

}  // namespace

static unordered_set<int> ExpandSeedCheap(const BipartiteGraph& g,
                                          const IncrementalBitrussIndex& incBit,
                                          unordered_set<int> C,
                                          const SearchConfig& cfg);

std::string DescribeEnumeratedBicliques(const BipartiteGraph& g,
                                        const SearchConfig& cfg,
                                        int maxPrinted) {
    const int q = cfg.q;
    OoMBEALocalGraph local = BuildLocalOoMBEAGraph(g, q);
    ostringstream out;
    out << "enum.local.left=" << local.bg.novL << '\n';
    out << "enum.local.right=" << local.bg.novR << '\n';
    out << "enum.local.edges=" << local.bg.noE << '\n';
    out << "enum.bucket_policy=cheap_score_topk\n";
    if (local.bg.adjL.empty() || local.bg.adjR.empty()) {
        out << "enum.count=0\n";
        return out.str();
    }

    ooMBE enumerator(local.bg);
    enumerator.resetCollectedBicliques();
    enumerator.adv_mbeStart_reuse_full();

    struct PrintedBiclique {
        std::vector<int> upperNodes;
        std::vector<int> lowerNodes;
    };

    std::vector<PrintedBiclique> filtered;
    std::vector<PrintedBiclique> bucket7x7;
    filtered.reserve(enumerator.collectedBicliques.size());
    bucket7x7.reserve(128);
    int projectedAreaGe30 = 0;
    int projectedAreaGe40 = 0;
    int notExtremeSkewCount = 0;
    int finalCountArea30 = 0;
    int finalCountArea40 = 0;
    int notSkewRuleACount = 0;
    int notSkewRuleBCount = 0;
    int finalArea30RuleA = 0;
    int finalArea40RuleA = 0;
    int finalArea30RuleB = 0;
    int finalArea40RuleB = 0;
    const int targetU = 10;
    const int targetL = 10;
    const int targetSide = std::max(targetU, targetL);
    for (const auto& biclique : enumerator.collectedBicliques) {
        vector<int> sameSideNodes;
        vector<int> oppositeNodes;
        sameSideNodes.reserve(biclique.left.size());
        oppositeNodes.reserve(biclique.right.size());
        for (int localId : biclique.left) {
            if (localId >= 0 && localId < static_cast<int>(local.localLeftToOrig.size())) {
                sameSideNodes.push_back(local.localLeftToOrig[localId]);
            }
        }
        for (int localId : biclique.right) {
            if (localId >= 0 && localId < static_cast<int>(local.localRightToOrig.size())) {
                oppositeNodes.push_back(local.localRightToOrig[localId]);
            }
        }
        sort(sameSideNodes.begin(), sameSideNodes.end());
        sort(oppositeNodes.begin(), oppositeNodes.end());
        sameSideNodes.erase(unique(sameSideNodes.begin(), sameSideNodes.end()), sameSideNodes.end());
        oppositeNodes.erase(unique(oppositeNodes.begin(), oppositeNodes.end()), oppositeNodes.end());

        PrintedBiclique printed;
        if (g.nodeToType[q] == 0) {
            printed.upperNodes = std::move(sameSideNodes);
            printed.lowerNodes = std::move(oppositeNodes);
        } else {
            printed.upperNodes = std::move(oppositeNodes);
            printed.lowerNodes = std::move(sameSideNodes);
        }

        if (printed.upperNodes.size() < 3 || printed.lowerNodes.size() < 3) {
            continue;
        }

        const int u = static_cast<int>(printed.upperNodes.size());
        const int l = static_cast<int>(printed.lowerNodes.size());
        const int projectedArea = std::min(u, targetU) * std::min(l, targetL);
        const bool areaGe30 = projectedArea >= 30;
        const bool areaGe40 = projectedArea >= 40;
        const bool extremeSkew = std::min(u, l) <= 2 && std::max(u, l) >= 5 * std::max(targetU, targetL);
        const bool skewRuleA = std::min(u, l) <= 3 && std::max(u, l) >= 3 * targetSide;
        const bool skewRuleB = std::min(u, l) <= 4 && std::max(u, l) >= 4 * targetSide;
        if (areaGe30) {
            ++projectedAreaGe30;
        }
        if (areaGe40) {
            ++projectedAreaGe40;
        }
        if (!extremeSkew) {
            ++notExtremeSkewCount;
        }
        if (areaGe30 && !extremeSkew) {
            ++finalCountArea30;
        }
        if (areaGe40 && !extremeSkew) {
            ++finalCountArea40;
        }
        if (!skewRuleA) {
            ++notSkewRuleACount;
        }
        if (!skewRuleB) {
            ++notSkewRuleBCount;
        }
        if (areaGe30 && !skewRuleA) {
            ++finalArea30RuleA;
        }
        if (areaGe40 && !skewRuleA) {
            ++finalArea40RuleA;
        }
        if (areaGe30 && !skewRuleB) {
            ++finalArea30RuleB;
        }
        if (areaGe40 && !skewRuleB) {
            ++finalArea40RuleB;
        }
        if (u == 7 && l == 7) {
            bucket7x7.push_back(printed);
        }
        filtered.push_back(std::move(printed));
    }

    out << "enum.raw_count=" << enumerator.collectedBicliques.size() << '\n';
    out << "enum.count=" << filtered.size() << '\n';
    out << "enum.filter.projected_area_ge_30=" << projectedAreaGe30 << '\n';
    out << "enum.filter.projected_area_ge_40=" << projectedAreaGe40 << '\n';
    out << "enum.filter.not_extreme_skew=" << notExtremeSkewCount << '\n';
    out << "enum.filter.final_ge_30=" << finalCountArea30 << '\n';
    out << "enum.filter.final_ge_40=" << finalCountArea40 << '\n';
    out << "enum.filter.not_skew_rule_a=" << notSkewRuleACount << '\n';
    out << "enum.filter.final_ge_30_rule_a=" << finalArea30RuleA << '\n';
    out << "enum.filter.final_ge_40_rule_a=" << finalArea40RuleA << '\n';
    out << "enum.filter.not_skew_rule_b=" << notSkewRuleBCount << '\n';
    out << "enum.filter.final_ge_30_rule_b=" << finalArea30RuleB << '\n';
    out << "enum.filter.final_ge_40_rule_b=" << finalArea40RuleB << '\n';

    std::vector<std::pair<std::pair<int, int>, int>> sizeFrequency;
    {
        std::map<std::pair<int, int>, int> freq;
        for (const auto& printed : filtered) {
            ++freq[{static_cast<int>(printed.upperNodes.size()),
                    static_cast<int>(printed.lowerNodes.size())}];
        }
        sizeFrequency.assign(freq.begin(), freq.end());
        sort(sizeFrequency.begin(), sizeFrequency.end(), [](const auto& a, const auto& b) {
            if (a.second != b.second) return a.second > b.second;
            if (a.first.first != b.first.first) return a.first.first > b.first.first;
            return a.first.second > b.first.second;
        });
    }
    int bucketCap10 = 0;
    int bucketCap20 = 0;
    int bucketCap30 = 0;
    int bucketCap40 = 0;
    int bucketCap50 = 0;
    for (const auto& entry : sizeFrequency) {
        bucketCap10 += std::min(entry.second, 10);
        bucketCap20 += std::min(entry.second, 20);
        bucketCap30 += std::min(entry.second, 30);
        bucketCap40 += std::min(entry.second, 40);
        bucketCap50 += std::min(entry.second, 50);
    }
    out << "enum.bucket_cap.k10=" << bucketCap10 << '\n';
    out << "enum.bucket_cap.k20=" << bucketCap20 << '\n';
    out << "enum.bucket_cap.k30=" << bucketCap30 << '\n';
    out << "enum.bucket_cap.k40=" << bucketCap40 << '\n';
    out << "enum.bucket_cap.k50=" << bucketCap50 << '\n';
    out << "enum.bucket.7x7.count=" << bucket7x7.size() << '\n';

    auto countIntersection = [](const std::vector<int>& a, const std::vector<int>& b) {
        int count = 0;
        size_t i = 0;
        size_t j = 0;
        while (i < a.size() && j < b.size()) {
            if (a[i] == b[j]) {
                ++count;
                ++i;
                ++j;
            } else if (a[i] < b[j]) {
                ++i;
            } else {
                ++j;
            }
        }
        return count;
    };

    const int bucket7x7Limit = std::min(maxPrinted, static_cast<int>(bucket7x7.size()));
    for (int i = 0; i < bucket7x7Limit; ++i) {
        const auto& printed = bucket7x7[i];
        out << "[bucket 7x7 " << (i + 1) << "]\n";
        out << "  U:";
        for (int node : printed.upperNodes) out << ' ' << node;
        out << '\n';
        out << "  L:";
        for (int node : printed.lowerNodes) out << ' ' << node;
        out << '\n';
        if (i > 0) {
            const auto& prev = bucket7x7[i - 1];
            out << "  overlap.prev.U=" << countIntersection(prev.upperNodes, printed.upperNodes)
                << "/7"
                << " overlap.prev.L=" << countIntersection(prev.lowerNodes, printed.lowerNodes)
                << "/7\n";
        }
    }

    if (!bucket7x7.empty()) {
        std::vector<bool> activeNodes(g.numberOfNodes + 1, true);
        std::vector<int> activeDegree = buildFullDegree(g);
        IncrementalBitrussIndex incBit(g, activeNodes, activeDegree);
        const std::vector<int> fullDegree = buildFullDegree(g);
        auto splitBySide = [&g](const std::unordered_set<int>& nodes) {
            BicliqueSeed seed;
            for (int node : nodes) {
                if (isUSide(g, node)) seed.upperNodes.push_back(node);
                else seed.lowerNodes.push_back(node);
            }
            sort(seed.upperNodes.begin(), seed.upperNodes.end());
            sort(seed.lowerNodes.begin(), seed.lowerNodes.end());
            return seed;
        };

        auto describeNormalizedCollapse = [&](int limit) {
            const int actualLimit = std::min(limit, static_cast<int>(bucket7x7.size()));
            std::unordered_map<std::string, int> frequency;

            for (int i = 0; i < actualLimit; ++i) {
                BicliqueSeed seed;
                seed.upperNodes = bucket7x7[i].upperNodes;
                seed.lowerNodes = bucket7x7[i].lowerNodes;
                seed = NormalizeSeedToBounds(std::move(seed), g, incBit, fullDegree, cfg);
                ++frequency[EncodeSeed(seed.upperNodes, seed.lowerNodes)];
            }

            std::vector<int> order(frequency.size());
            std::vector<std::pair<std::string, int>> entries(frequency.begin(), frequency.end());
            for (int i = 0; i < static_cast<int>(entries.size()); ++i) {
                order[i] = i;
            }
            sort(order.begin(), order.end(), [&entries](int lhs, int rhs) {
                if (entries[lhs].second != entries[rhs].second) return entries[lhs].second > entries[rhs].second;
                return entries[lhs].first < entries[rhs].first;
            });

            out << "enum.bucket.7x7.normalize.first" << actualLimit
                << ".unique=" << frequency.size() << '\n';
            out << "enum.bucket.7x7.normalize.first" << actualLimit
                << ".collapsed=" << (actualLimit - static_cast<int>(frequency.size())) << '\n';

            const int topLimit = std::min(5, static_cast<int>(order.size()));
            for (int rank = 0; rank < topLimit; ++rank) {
                const auto& entry = entries[order[rank]];
                out << "[bucket 7x7 normalized first" << actualLimit << ' '
                    << (rank + 1) << "] hits=" << entry.second << ' ' << entry.first << '\n';
            }
        };

        auto describeExpandedCollapse = [&](int limit) {
            const int actualLimit = std::min(limit, static_cast<int>(bucket7x7.size()));
            std::unordered_map<std::string, int> frequency;
            std::vector<BicliqueSeed> expanded;
            expanded.reserve(actualLimit);
            std::unordered_map<int, int> ckFrequency;
            int bestCk = 0;

            for (int i = 0; i < actualLimit; ++i) {
                std::unordered_set<int> start;
                for (int node : bucket7x7[i].upperNodes) start.insert(node);
                for (int node : bucket7x7[i].lowerNodes) start.insert(node);
                auto expandedNodes = ExpandSeedCheap(g, incBit, std::move(start), cfg);
                BicliqueSeed expandedSeed = splitBySide(expandedNodes);
                ++frequency[EncodeSeed(expandedSeed.upperNodes, expandedSeed.lowerNodes)];
                const int ck = ComputeExactBitrussness(expandedNodes, g, fullDegree, nullptr);
                ++ckFrequency[ck];
                bestCk = std::max(bestCk, ck);
                expanded.push_back(std::move(expandedSeed));
            }

            double avgPrevU = 0.0;
            double avgPrevL = 0.0;
            double avgFirstU = 0.0;
            double avgFirstL = 0.0;
            for (int i = 1; i < actualLimit; ++i) {
                avgPrevU += countIntersection(expanded[i - 1].upperNodes, expanded[i].upperNodes);
                avgPrevL += countIntersection(expanded[i - 1].lowerNodes, expanded[i].lowerNodes);
                avgFirstU += countIntersection(expanded[0].upperNodes, expanded[i].upperNodes);
                avgFirstL += countIntersection(expanded[0].lowerNodes, expanded[i].lowerNodes);
            }
            if (actualLimit > 1) {
                const double denom = static_cast<double>(actualLimit - 1);
                avgPrevU /= denom;
                avgPrevL /= denom;
                avgFirstU /= denom;
                avgFirstL /= denom;
            }

            std::vector<int> order(frequency.size());
            std::vector<std::pair<std::string, int>> entries(frequency.begin(), frequency.end());
            for (int i = 0; i < static_cast<int>(entries.size()); ++i) {
                order[i] = i;
            }
            sort(order.begin(), order.end(), [&entries](int lhs, int rhs) {
                if (entries[lhs].second != entries[rhs].second) return entries[lhs].second > entries[rhs].second;
                return entries[lhs].first < entries[rhs].first;
            });

            out << "enum.bucket.7x7.expand.first" << actualLimit
                << ".unique=" << frequency.size() << '\n';
            out << "enum.bucket.7x7.expand.first" << actualLimit
                << ".collapsed=" << (actualLimit - static_cast<int>(frequency.size())) << '\n';
            out << "enum.bucket.7x7.expand.first" << actualLimit
                << ".avg_overlap_prev.U=" << avgPrevU << "/10\n";
            out << "enum.bucket.7x7.expand.first" << actualLimit
                << ".avg_overlap_prev.L=" << avgPrevL << "/10\n";
            out << "enum.bucket.7x7.expand.first" << actualLimit
                << ".avg_overlap_first.U=" << avgFirstU << "/10\n";
            out << "enum.bucket.7x7.expand.first" << actualLimit
                << ".avg_overlap_first.L=" << avgFirstL << "/10\n";
            out << "enum.bucket.7x7.expand_ck.first" << actualLimit
                << ".best=" << bestCk << '\n';
            out << "enum.bucket.7x7.expand_ck.first" << actualLimit
                << ".unique=" << ckFrequency.size() << '\n';

            std::vector<std::pair<int, int>> ckEntries(ckFrequency.begin(), ckFrequency.end());
            sort(ckEntries.begin(), ckEntries.end(), [](const auto& a, const auto& b) {
                if (a.second != b.second) return a.second > b.second;
                return a.first > b.first;
            });
            const int ckTopLimit = std::min(5, static_cast<int>(ckEntries.size()));
            for (int rank = 0; rank < ckTopLimit; ++rank) {
                out << "[bucket 7x7 expand_ck first" << actualLimit << ' '
                    << (rank + 1) << "] ck=" << ckEntries[rank].first
                    << " count=" << ckEntries[rank].second << '\n';
            }

            const int topLimit = std::min(5, static_cast<int>(order.size()));
            for (int rank = 0; rank < topLimit; ++rank) {
                const auto& entry = entries[order[rank]];
                out << "[bucket 7x7 expanded first" << actualLimit << ' '
                    << (rank + 1) << "] hits=" << entry.second << ' ' << entry.first << '\n';
            }
        };

        describeNormalizedCollapse(10);
        describeNormalizedCollapse(20);
        describeExpandedCollapse(10);
        describeExpandedCollapse(20);
    }

    const int sizeLimit = std::min(maxPrinted, static_cast<int>(sizeFrequency.size()));
    out << "enum.size_frequency.top=" << sizeLimit << '\n';
    for (int i = 0; i < sizeLimit; ++i) {
        const auto& entry = sizeFrequency[i];
        out << "[size " << (i + 1) << "] "
            << "|U|=" << entry.first.first
            << " |L|=" << entry.first.second
            << " count=" << entry.second
            << " area=" << (entry.first.first * entry.first.second) << '\n';
    }

    std::vector<int> areaOrder(filtered.size());
    for (int i = 0; i < static_cast<int>(filtered.size()); ++i) {
        areaOrder[i] = i;
    }
    sort(areaOrder.begin(), areaOrder.end(), [&filtered](int lhs, int rhs) {
        const auto& a = filtered[lhs];
        const auto& b = filtered[rhs];
        const int areaA = static_cast<int>(a.upperNodes.size() * a.lowerNodes.size());
        const int areaB = static_cast<int>(b.upperNodes.size() * b.lowerNodes.size());
        if (areaA != areaB) return areaA > areaB;
        if (a.upperNodes.size() != b.upperNodes.size()) return a.upperNodes.size() > b.upperNodes.size();
        if (a.lowerNodes.size() != b.lowerNodes.size()) return a.lowerNodes.size() > b.lowerNodes.size();
        if (a.upperNodes != b.upperNodes) return a.upperNodes < b.upperNodes;
        return a.lowerNodes < b.lowerNodes;
    });

    const int areaLimit = std::min(maxPrinted, static_cast<int>(areaOrder.size()));
    out << "enum.area_top=" << areaLimit << '\n';
    for (int i = 0; i < areaLimit; ++i) {
        const auto& printed = filtered[areaOrder[i]];
        out << "[area " << (i + 1) << "] "
            << "|U|=" << printed.upperNodes.size()
            << " |L|=" << printed.lowerNodes.size()
            << " area=" << (printed.upperNodes.size() * printed.lowerNodes.size()) << '\n';
        out << "  U:";
        for (int node : printed.upperNodes) out << ' ' << node;
        out << '\n';
        out << "  L:";
        for (int node : printed.lowerNodes) out << ' ' << node;
        out << '\n';
    }

    return out.str();
}

static unordered_map<int, int> ComputeProxyTauInCurrentC(const unordered_set<int>& C,
                                                         const BipartiteGraph& g,
                                                         const IncrementalBitrussIndex& incBit) {
    unordered_map<int, int> tau;
    for (int node : C) {
        int tauv = 0;
        for (const auto& [nbr, _] : g.adjList[node]) {
            if (C.count(nbr)) {
                tauv = max(tauv, getIncBitEdgeValue(incBit, node, nbr));
            }
        }
        tau[node] = tauv;
    }
    return tau;
}

static CandidateEval EvaluateCandidateNode(int cand,
                                           const BipartiteGraph& g,
                                           const IncrementalBitrussIndex& incBit,
                                           const unordered_set<int>& C,
                                           const unordered_set<int>& weakNodes) {
    CandidateEval ev;
    ev.node = cand;
    ev.side = g.nodeToType[cand];
    ev.globalTruss = getIncNodeGlobalMaxTruss(incBit, cand);

    vector<int> oppositeNeighborsInC;
    oppositeNeighborsInC.reserve(C.size());
    for (auto& pair : g.adjList[cand]) {
        int neigh = pair.first;
        if (!C.count(neigh)) continue;
        ev.degToC += 1;
        oppositeNeighborsInC.push_back(neigh);
        int edgeVal = getIncBitEdgeValue(incBit, cand, neigh);
        ev.localTruss = max(ev.localTruss, edgeVal);
        if (weakNodes.count(neigh)) {
            ev.weakGain += 2 + edgeVal;
        }
    }

    for (int sameSideNode : C) {
        if (g.nodeToType[sameSideNode] != ev.side) continue;
        int commonOpp = 0;
        for (int opp : oppositeNeighborsInC) {
            if (hasIncBitEdge(incBit, sameSideNode, opp)) {
                ++commonOpp;
            }
        }
        int bf = comb2(commonOpp);
        ev.butterflyGain += bf;
        if (weakNodes.count(sameSideNode)) {
            ev.weakGain += 3 * bf + commonOpp;
        }
    }

    return ev;
}

static bool BetterCheapCandidate(const CandidateEval& a, const CandidateEval& b) {
    if (a.weakGain != b.weakGain) return a.weakGain > b.weakGain;
    if (a.butterflyGain != b.butterflyGain) return a.butterflyGain > b.butterflyGain;
    if (a.degToC != b.degToC) return a.degToC > b.degToC;
    if (a.localTruss != b.localTruss) return a.localTruss > b.localTruss;
    if (a.globalTruss != b.globalTruss) return a.globalTruss > b.globalTruss;
    return a.node < b.node;
}

static bool BetterFinalCandidate(const CandidateEval& a, const CandidateEval& b) {
    if (a.exactTau != b.exactTau) return a.exactTau > b.exactTau;
    return BetterCheapCandidate(a, b);
}

static vector<CandidateEval> CollectCandidatePool(const BipartiteGraph& g,
                                                  const IncrementalBitrussIndex& incBit,
                                                  const unordered_set<int>& C,
                                                  bool useGlobalFallback) {
    unordered_map<int, int> proxyTau = ComputeProxyTauInCurrentC(C, g, incBit);
    int minProxyTau = INT_MAX;
    for (const auto& [node, tauv] : proxyTau) {
        minProxyTau = min(minProxyTau, tauv);
    }
    if (minProxyTau == INT_MAX) minProxyTau = 0;

    unordered_set<int> weakNodes;
    for (const auto& [node, tauv] : proxyTau) {
        if (tauv <= minProxyTau + 1) {
            weakNodes.insert(node);
        }
    }

    vector<int> rawCandidates;
    if (!useGlobalFallback) {
        unordered_set<int> seen;
        for (int node : C) {
            for (auto& pair : g.adjList[node]) {
                int neigh = pair.first;
                if (C.count(neigh)) continue;
                if (seen.insert(neigh).second) {
                    rawCandidates.push_back(neigh);
                }
            }
        }
    } else {
        rawCandidates.reserve(g.numberOfNodes);
        for (int node = 1; node <= g.numberOfNodes; ++node) {
            if (!C.count(node)) rawCandidates.push_back(node);
        }
    }

    vector<CandidateEval> pool;
    pool.reserve(rawCandidates.size());
    for (int cand : rawCandidates) {
        CandidateEval ev = EvaluateCandidateNode(cand, g, incBit, C, weakNodes);
        if (!useGlobalFallback && ev.degToC == 0) continue;
        pool.push_back(std::move(ev));
    }

    std::sort(pool.begin(), pool.end(), BetterCheapCandidate);
    return pool;
}

ExactSubgraphResult BuildExactSubgraphResult(const unordered_set<int>& Nodes,
                                             const BipartiteGraph& g,
                                             const vector<int>& activeDegree) {
    const int n = static_cast<int>(Nodes.size());
    BipartiteGraph subgraph(n, 0);
    vector<int> indexToNode(n + 1, 0);
    unordered_map<int, int> nodeToIndex;
    int idx = 1;
    for (int node : Nodes) {
        indexToNode[idx] = node;
        nodeToIndex[node] = idx;
        if (g.nodeToType[node] == 1) {
            subgraph.nodeToType[idx] = 1;
            subgraph.rightNodes.push_back(idx);
        } else {
            subgraph.nodeToType[idx] = 0;
            subgraph.leftNodes.push_back(idx);
        }
        ++idx;
    }

    int edgeCount = 0;
    for (int u : Nodes) {
        if (g.nodeToType[u] != 0) continue;
        for (int w = 0; w < activeDegree[u]; ++w) {
            int v = g.adjList[u][w].first;
            if (Nodes.count(v)) {
                subgraph.addEdge(nodeToIndex[u], nodeToIndex[v]);
                ++edgeCount;
            }
        }
    }
    subgraph.numberOfEdges = edgeCount;

    vector<bool> subActiveNodes(subgraph.numberOfNodes + 1, true);
    vector<int> subActiveDegree(subgraph.numberOfNodes + 1, 0);
    for (int i = 1; i <= subgraph.numberOfNodes; ++i) {
        subActiveDegree[i] = static_cast<int>(subgraph.adjList[i].size());
    }

    Graph bitGraph(subgraph, subActiveNodes, subActiveDegree);
    bitGraph.construct_index();
    bitGraph.bitruss_decomposition();

    ExactSubgraphResult result{
        std::move(subgraph),
        std::move(subActiveNodes),
        std::move(subActiveDegree),
        std::move(nodeToIndex),
        std::move(indexToNode),
        std::move(bitGraph.bitrussness)
    };
    return result;
}

namespace {

struct TauEdge {
    int u{0};
    int v{0};
    int tau{0};
};

int ComputeConnectedNodeSetBitrussness(const ExactSubgraphResult& exact) {
    const int nodeCount = exact.subgraph.numberOfNodes;
    if (nodeCount <= 1) return 0;

    vector<TauEdge> edges;
    vector<int> thresholds;
    for (const auto& [u, adj] : exact.bitrussness) {
        for (const auto& [v, tau] : adj) {
            if (u >= v || tau <= 0) continue;
            edges.push_back(TauEdge{u, v, tau});
            thresholds.push_back(tau);
        }
    }
    if (edges.empty()) return 0;

    sort(thresholds.begin(), thresholds.end(), greater<int>());
    thresholds.erase(unique(thresholds.begin(), thresholds.end()), thresholds.end());

    vector<vector<int>> thresholdAdj(nodeCount + 1);
    vector<int> pending;
    vector<char> visited(nodeCount + 1, 0);
    pending.reserve(nodeCount);

    for (int threshold : thresholds) {
        for (auto& adj : thresholdAdj) {
            adj.clear();
        }
        for (const TauEdge& edge : edges) {
            if (edge.tau < threshold) continue;
            thresholdAdj[edge.u].push_back(edge.v);
            thresholdAdj[edge.v].push_back(edge.u);
        }

        fill(visited.begin(), visited.end(), 0);
        pending.clear();
        visited[1] = 1;
        pending.push_back(1);
        for (size_t head = 0; head < pending.size(); ++head) {
            const int node = pending[head];
            for (int next : thresholdAdj[node]) {
                if (visited[next]) continue;
                visited[next] = 1;
                pending.push_back(next);
            }
        }

        if (static_cast<int>(pending.size()) == nodeCount) {
            return threshold;
        }
    }

    return 0;
}

}  // namespace

int ComputeExactBitrussness(const unordered_set<int>& Nodes,
                            const BipartiteGraph& g,
                            const vector<int>& activeDegree,
                            unordered_map<int, int>* nodeTauOut) {
    if (nodeTauOut) nodeTauOut->clear();
    if (Nodes.empty()) return 0;
    ExactSubgraphResult exact = BuildExactSubgraphResult(Nodes, g, activeDegree);

    int bestTau = INT_MAX;
    for (int node : Nodes) {
        int tauv = 0;
        auto it = exact.bitrussness.find(exact.nodeToIndex[node]);
        if (it != exact.bitrussness.end()) {
            for (const auto& [inner_key, value] : it->second) {
                tauv = max(tauv, value);
            }
        }
        if (nodeTauOut) {
            (*nodeTauOut)[node] = tauv;
        }
        bestTau = min(bestTau, tauv);
    }
    if (bestTau == INT_MAX) bestTau = 0;
    return ComputeConnectedNodeSetBitrussness(exact);
}

static unordered_set<int> ConstructOneHeuristicSolution(const BipartiteGraph& g,
                                                        const IncrementalBitrussIndex& incBit,
                                                        unordered_set<int> C,
                                                        const vector<int>& fullDegree,
                                                        const SearchConfig& cfg) {
    static const int SHORTLIST_K = 6;

    int Cu = 0, Cl = 0;
    for (int node : C) {
        addToSelectedCount(g, node, Cu, Cl);
    }

    while (Cu < cfg.Su || Cl < cfg.Sl) {
        vector<CandidateEval> pool = CollectCandidatePool(g, incBit, C, false);
        vector<CandidateEval> feasible;
        feasible.reserve(pool.size());
        for (const auto& cand : pool) {
            if (cand.side == 0 && Cu >= cfg.Su) continue;
            if (cand.side == 1 && Cl >= cfg.Sl) continue;
            feasible.push_back(cand);
        }

        if (feasible.empty()) {
            pool = CollectCandidatePool(g, incBit, C, true);
            for (const auto& cand : pool) {
                if (cand.side == 0 && Cu >= cfg.Su) continue;
                if (cand.side == 1 && Cl >= cfg.Sl) continue;
                feasible.push_back(cand);
            }
        }

        if (feasible.empty()) break;

        vector<CandidateEval> shortlist;
        shortlist.reserve(2 * SHORTLIST_K);
        int takenU = 0, takenL = 0;
        for (const auto& cand : feasible) {
            if (cand.side == 0 && takenU < SHORTLIST_K) {
                shortlist.push_back(cand);
                ++takenU;
            } else if (cand.side == 1 && takenL < SHORTLIST_K) {
                shortlist.push_back(cand);
                ++takenL;
            }
            if ((Cu >= cfg.Su || takenU >= SHORTLIST_K) && (Cl >= cfg.Sl || takenL >= SHORTLIST_K)) break;
        }

        for (auto& cand : shortlist) {
            unordered_set<int> trial = C;
            trial.insert(cand.node);
            cand.exactTau = ComputeExactBitrussness(trial, g, fullDegree, nullptr);
        }
        std::sort(shortlist.begin(), shortlist.end(), BetterFinalCandidate);
        if (shortlist.empty()) break;

        int chosen = shortlist.front().node;
        C.insert(chosen);
        if (isUSide(g, chosen)) ++Cu;
        else ++Cl;
    }

    return C;
}

static unordered_set<int> ExpandSeedCheap(const BipartiteGraph& g,
                                          const IncrementalBitrussIndex& incBit,
                                          unordered_set<int> C,
                                          const SearchConfig& cfg) {
    int Cu = 0, Cl = 0;
    for (int node : C) {
        addToSelectedCount(g, node, Cu, Cl);
    }

    while (Cu < cfg.Su || Cl < cfg.Sl) {
        vector<CandidateEval> pool = CollectCandidatePool(g, incBit, C, false);
        vector<CandidateEval> feasible;
        feasible.reserve(pool.size());
        for (const auto& cand : pool) {
            if (cand.side == 0 && Cu >= cfg.Su) continue;
            if (cand.side == 1 && Cl >= cfg.Sl) continue;
            feasible.push_back(cand);
        }

        if (feasible.empty()) {
            pool = CollectCandidatePool(g, incBit, C, true);
            for (const auto& cand : pool) {
                if (cand.side == 0 && Cu >= cfg.Su) continue;
                if (cand.side == 1 && Cl >= cfg.Sl) continue;
                feasible.push_back(cand);
            }
        }

        if (feasible.empty()) break;

        const int chosen = feasible.front().node;
        C.insert(chosen);
        if (isUSide(g, chosen)) ++Cu;
        else ++Cl;
    }

    return C;
}

struct BottleneckEdge {
    int u{-1};
    int l{-1};
    int tau{0};
};

struct BottleneckInfo {
    int tau{0};
    unordered_map<int, int> nodeTau;
    vector<BottleneckEdge> edges;
    vector<int> weakNodes;
    unordered_set<int> weakNodeSet;
};

struct LocalSupportStats {
    int minSupport{0};
    int edgeCount{0};
};

static LocalSupportStats ComputeLocalSupportStats(const unordered_set<int>& C,
                                                  const BipartiteGraph& g,
                                                  const vector<int>& fullDegree) {
    vector<int> upperNodes;
    vector<int> lowerNodes;
    upperNodes.reserve(C.size());
    lowerNodes.reserve(C.size());
    for (int node : C) {
        if (isUSide(g, node)) upperNodes.push_back(node);
        else lowerNodes.push_back(node);
    }

    unordered_map<int, int> lowerIndex;
    lowerIndex.reserve(lowerNodes.size() * 2 + 1);
    for (int i = 0; i < static_cast<int>(lowerNodes.size()); ++i) {
        lowerIndex[lowerNodes[i]] = i;
    }

    vector<vector<unsigned char>> hasEdge(upperNodes.size(), vector<unsigned char>(lowerNodes.size(), 0));
    for (int i = 0; i < static_cast<int>(upperNodes.size()); ++i) {
        const int u = upperNodes[i];
        for (int k = 0; k < fullDegree[u]; ++k) {
            const int l = g.adjList[u][k].first;
            auto it = lowerIndex.find(l);
            if (it != lowerIndex.end()) {
                hasEdge[i][it->second] = 1;
            }
        }
    }

    LocalSupportStats stats;
    stats.minSupport = INT_MAX;
    const int nu = static_cast<int>(upperNodes.size());
    const int nl = static_cast<int>(lowerNodes.size());
    for (int i = 0; i < nu; ++i) {
        for (int j = 0; j < nl; ++j) {
            if (!hasEdge[i][j]) continue;
            int support = 0;
            for (int i2 = 0; i2 < nu; ++i2) {
                if (i2 == i || !hasEdge[i2][j]) continue;
                for (int j2 = 0; j2 < nl; ++j2) {
                    if (j2 == j || !hasEdge[i][j2]) continue;
                    if (hasEdge[i2][j2]) {
                        ++support;
                    }
                }
            }
            ++stats.edgeCount;
            stats.minSupport = min(stats.minSupport, support);
        }
    }

    if (stats.minSupport == INT_MAX) stats.minSupport = 0;
    return stats;
}

static BottleneckInfo ComputeBottleneckInfo(const unordered_set<int>& C,
                                            const BipartiteGraph& g,
                                            const vector<int>& fullDegree) {
    BottleneckInfo info;
    if (C.empty()) return info;

    ExactSubgraphResult exact = BuildExactSubgraphResult(C, g, fullDegree);

    bool firstNode = true;
    for (int node : C) {
        int tauv = 0;
        const int compressed = exact.nodeToIndex[node];
        auto it = exact.bitrussness.find(compressed);
        if (it != exact.bitrussness.end()) {
            for (const auto& [inner, value] : it->second) {
                tauv = max(tauv, value);
            }
        }
        info.nodeTau[node] = tauv;
        info.tau = firstNode ? tauv : min(info.tau, tauv);
        firstNode = false;
    }

    if (info.nodeTau.empty()) {
        info.tau = 0;
        return info;
    }

    for (const auto& [node, tauv] : info.nodeTau) {
        if (tauv == info.tau) {
            info.weakNodes.push_back(node);
            info.weakNodeSet.insert(node);
        }
    }

    sort(info.weakNodes.begin(), info.weakNodes.end());

    for (const auto& [compressedU, nbrs] : exact.bitrussness) {
        for (const auto& [compressedV, value] : nbrs) {
            if (compressedU >= compressedV || value > info.tau + 1) continue;
            const int origA = exact.indexToNode[compressedU];
            const int origB = exact.indexToNode[compressedV];
            if (!info.weakNodeSet.count(origA) && !info.weakNodeSet.count(origB)) continue;

            BottleneckEdge edge;
            if (isUSide(g, origA)) {
                edge.u = origA;
                edge.l = origB;
            } else {
                edge.u = origB;
                edge.l = origA;
            }
            edge.tau = value;
            info.edges.push_back(edge);
        }
    }

    sort(info.edges.begin(), info.edges.end(), [](const BottleneckEdge& lhs, const BottleneckEdge& rhs) {
        if (lhs.u != rhs.u) return lhs.u < rhs.u;
        return lhs.l < rhs.l;
    });
    static const int BOTTLENECK_EDGE_LIMIT = 16;
    if (static_cast<int>(info.edges.size()) > BOTTLENECK_EDGE_LIMIT) {
        info.edges.resize(BOTTLENECK_EDGE_LIMIT);
    }
    return info;
}

static int DegreeToCurrentOpposite(int node,
                                   const unordered_set<int>& C,
                                   const BipartiteGraph& g,
                                   const vector<int>& fullDegree) {
    int degree = 0;
    for (int i = 0; i < fullDegree[node]; ++i) {
        if (C.count(g.adjList[node][i].first)) {
            ++degree;
        }
    }
    return degree;
}

static vector<int> CollectBottleneckVictims(const BottleneckInfo& info,
                                            const unordered_set<int>& C,
                                            const BipartiteGraph& g,
                                            const vector<int>& fullDegree,
                                            const IncrementalBitrussIndex& incBit,
                                            int side,
                                            int mandatoryNode,
                                            int limit) {
    vector<pair<long long, int>> scored;
    for (int node : C) {
        if (node == mandatoryNode || g.nodeToType[node] != side) continue;

        int weakDegree = 0;
        int strongWeakEdges = 0;
        long long weakTauSum = 0;
        for (int i = 0; i < fullDegree[node]; ++i) {
            const int opp = g.adjList[node][i].first;
            if (!C.count(opp) || !info.weakNodeSet.count(opp)) continue;
            const int edgeTau = getIncBitEdgeValue(incBit, node, opp);
            ++weakDegree;
            weakTauSum += edgeTau;
            if (edgeTau >= info.tau + 1) ++strongWeakEdges;
        }

        const int tauv = info.nodeTau.count(node) ? info.nodeTau.at(node) : INT_MAX;
        const int isWeak = info.weakNodeSet.count(node) ? 1 : 0;
        const int degreeToC = DegreeToCurrentOpposite(node, C, g, fullDegree);

        long long score = static_cast<long long>(isWeak) * 1000000000000LL +
                          static_cast<long long>(weakDegree) * 1000000000LL +
                          static_cast<long long>(strongWeakEdges) * 1000000LL +
                          weakTauSum * 1000LL +
                          static_cast<long long>(tauv) * 10LL +
                          degreeToC;
        scored.push_back({score, node});
    }

    sort(scored.begin(), scored.end(), [](const pair<long long, int>& lhs, const pair<long long, int>& rhs) {
        if (lhs.first != rhs.first) return lhs.first < rhs.first;
        return lhs.second < rhs.second;
    });

    vector<int> victims;
    victims.reserve(min<int>(limit, scored.size()));
    for (int i = 0; i < static_cast<int>(scored.size()) && i < limit; ++i) {
        victims.push_back(scored[i].second);
    }
    if (static_cast<int>(victims.size()) > limit) {
        victims.resize(limit);
    }
    return victims;
}

static long long RepairCandidateScore(int node,
                                      const unordered_set<int>& C,
                                      const BipartiteGraph& g,
                                      const vector<int>& fullDegree,
                                      const IncrementalBitrussIndex& incBit) {
    int degree = 0;
    int minEdgeTau = INT_MAX;
    long long sumEdgeTau = 0;
    long long shared = 0;
    for (int i = 0; i < fullDegree[node]; ++i) {
        const int opp = g.adjList[node][i].first;
        if (!C.count(opp)) continue;
        const int edgeTau = getIncBitEdgeValue(incBit, node, opp);
        ++degree;
        sumEdgeTau += edgeTau;
        minEdgeTau = min(minEdgeTau, edgeTau);
        for (int j = 0; j < fullDegree[opp]; ++j) {
            const int sameSide = g.adjList[opp][j].first;
            if (C.count(sameSide)) {
                ++shared;
            }
        }
    }
    if (minEdgeTau == INT_MAX) minEdgeTau = 0;
    return static_cast<long long>(minEdgeTau) * 1000000000LL +
           sumEdgeTau * 100000LL +
           static_cast<long long>(degree) * 1000LL +
           shared;
}

static vector<int> CollectSupportRepairCandidates(const unordered_set<int>& C,
                                                  const BottleneckInfo& info,
                                                  const BipartiteGraph& g,
                                                  const vector<int>& fullDegree,
                                                  const IncrementalBitrussIndex& incBit,
                                                  int side,
                                                  int limit,
                                                  int minDegreeToC) {
    unordered_set<int> rawCandidates;
    for (int weak : info.weakNodes) {
        if (g.nodeToType[weak] == side) continue;
        for (int i = 0; i < fullDegree[weak]; ++i) {
            const int cand = g.adjList[weak][i].first;
            if (C.count(cand)) continue;
            if (g.nodeToType[cand] != side) continue;
            rawCandidates.insert(cand);
        }
    }

    if (rawCandidates.empty()) {
        for (const auto& edge : info.edges) {
            int opposite = -1;
            if (side == 0) opposite = edge.l;
            if (side == 1) opposite = edge.u;
            if (opposite == -1) continue;
            for (int i = 0; i < fullDegree[opposite]; ++i) {
                const int cand = g.adjList[opposite][i].first;
                if (C.count(cand)) continue;
                if (g.nodeToType[cand] != side) continue;
                rawCandidates.insert(cand);
            }
        }
    }

    vector<pair<long long, int>> scored;
    scored.reserve(rawCandidates.size());
    for (int node : rawCandidates) {
        const int degree = DegreeToCurrentOpposite(node, C, g, fullDegree);
        if (degree < minDegreeToC) continue;
        scored.push_back({RepairCandidateScore(node, C, g, fullDegree, incBit), node});
    }

    sort(scored.begin(), scored.end(), [](const pair<long long, int>& lhs, const pair<long long, int>& rhs) {
        if (lhs.first != rhs.first) return lhs.first > rhs.first;
        return lhs.second < rhs.second;
    });

    vector<int> candidates;
    candidates.reserve(min<int>(limit, scored.size()));
    for (int i = 0; i < static_cast<int>(scored.size()) && i < limit; ++i) {
        candidates.push_back(scored[i].second);
    }
    return candidates;
}

struct SupportRepairTrial {
    int victim{-1};
    int replacement{-1};
    int minSupport{0};
    int edgeCount{0};
    long long candidateScore{0};
    int weakGain{0};
};

static void RepairHeuristicSolutionBySupportSwap(unordered_set<int>& C,
                                                 const BipartiteGraph& g,
                                                 const IncrementalBitrussIndex& incBit,
                                                 const vector<int>& fullDegree,
                                                 const SearchConfig& cfg) {
    static const int MAX_SUPPORT_REPAIR_ROUNDS = 4;
    static const int VICTIM_LIMIT = 4;
    static const int CANDIDATE_LIMIT = 60;
    static const int EXACT_VERIFY_LIMIT = 5;
    static const int MIN_DEGREE_TO_C = 5;

    for (int round = 0; round < MAX_SUPPORT_REPAIR_ROUNDS; ++round) {
        const BottleneckInfo bottleneck = ComputeBottleneckInfo(C, g, fullDegree);
        if (bottleneck.weakNodes.empty()) break;

        const LocalSupportStats current = ComputeLocalSupportStats(C, g, fullDegree);
        vector<SupportRepairTrial> trials;

        for (int side = 0; side <= 1; ++side) {
            const vector<int> victims = CollectBottleneckVictims(bottleneck, C, g, fullDegree, incBit, side, cfg.q, VICTIM_LIMIT);

            for (int victim : victims) {
                const vector<int> candidates = CollectSupportRepairCandidates(C,
                                                                               bottleneck,
                                                                               g,
                                                                               fullDegree,
                                                                               incBit,
                                                                               side,
                                                                               CANDIDATE_LIMIT,
                                                                               MIN_DEGREE_TO_C);
                for (int cand : candidates) {
                    if (C.count(cand)) continue;
                    int victimWeakDegree = 0;
                    int candWeakDegree = 0;
                    for (int i = 0; i < fullDegree[victim]; ++i) {
                        const int opp = g.adjList[victim][i].first;
                        if (C.count(opp) && bottleneck.weakNodeSet.count(opp)) ++victimWeakDegree;
                    }
                    for (int i = 0; i < fullDegree[cand]; ++i) {
                        const int opp = g.adjList[cand][i].first;
                        if (C.count(opp) && bottleneck.weakNodeSet.count(opp)) ++candWeakDegree;
                    }
                    unordered_set<int> trial = C;
                    trial.erase(victim);
                    trial.insert(cand);
                    const LocalSupportStats trialStats = ComputeLocalSupportStats(trial, g, fullDegree);
                    const int weakGain = candWeakDegree - victimWeakDegree;
                    if (trialStats.minSupport < current.minSupport) continue;
                    if (trialStats.minSupport == current.minSupport && weakGain <= 0) continue;
                    trials.push_back(SupportRepairTrial{
                        victim,
                        cand,
                        trialStats.minSupport,
                        trialStats.edgeCount,
                        RepairCandidateScore(cand, C, g, fullDegree, incBit),
                        weakGain
                    });
                }
            }
        }

        if (trials.empty()) {
            break;
        }

        sort(trials.begin(), trials.end(), [](const SupportRepairTrial& lhs, const SupportRepairTrial& rhs) {
            if (lhs.minSupport != rhs.minSupport) return lhs.minSupport > rhs.minSupport;
            if (lhs.weakGain != rhs.weakGain) return lhs.weakGain > rhs.weakGain;
            if (lhs.edgeCount != rhs.edgeCount) return lhs.edgeCount > rhs.edgeCount;
            if (lhs.candidateScore != rhs.candidateScore) return lhs.candidateScore > rhs.candidateScore;
            if (lhs.victim != rhs.victim) return lhs.victim < rhs.victim;
            return lhs.replacement < rhs.replacement;
        });

        int bestTau = bottleneck.tau;
        int bestWeakCount = static_cast<int>(bottleneck.weakNodes.size());
        int bestMinSupport = current.minSupport;
        int bestVictim = -1;
        int bestReplacement = -1;
        const int verifyCount = min<int>(EXACT_VERIFY_LIMIT, trials.size());
        for (int i = 0; i < verifyCount; ++i) {
            unordered_set<int> trial = C;
            trial.erase(trials[i].victim);
            trial.insert(trials[i].replacement);
            const BottleneckInfo trialInfo = ComputeBottleneckInfo(trial, g, fullDegree);
            const int tauTrial = trialInfo.tau;
            const int weakCountTrial = static_cast<int>(trialInfo.weakNodes.size());
            if (tauTrial > bestTau ||
                (tauTrial == bestTau && weakCountTrial < bestWeakCount) ||
                (tauTrial == bestTau && weakCountTrial == bestWeakCount && trials[i].minSupport > bestMinSupport)) {
                bestTau = tauTrial;
                bestWeakCount = weakCountTrial;
                bestMinSupport = trials[i].minSupport;
                bestVictim = trials[i].victim;
                bestReplacement = trials[i].replacement;
            }
        }

        if (bestVictim == -1) break;
        C.erase(bestVictim);
        C.insert(bestReplacement);
    }
}

static void RepairHeuristicSolution(unordered_set<int>& C,
                                    const BipartiteGraph& g,
                                    const IncrementalBitrussIndex& incBit,
                                    const vector<int>& fullDegree,
                                    const SearchConfig& cfg) {
    static const int REPAIR_K = 8;
    static const int MAX_REPAIR_ROUNDS = 4;

    for (int round = 0; round < MAX_REPAIR_ROUNDS; ++round) {
        unordered_map<int, int> nodeTau;
        int currentTau = ComputeExactBitrussness(C, g, fullDegree, &nodeTau);

        vector<int> bottlenecks;
        for (const auto& [node, tauv] : nodeTau) {
            if (tauv == currentTau && node != cfg.q) {
                bottlenecks.push_back(node);
            }
        }
        if (bottlenecks.empty()) break;

        vector<CandidateEval> pool = CollectCandidatePool(g, incBit, C, true);
        CandidateEval bestCand;
        int bestVictim = -1;
        int bestTau = currentTau;

        for (int victim : bottlenecks) {
            int victimSide = g.nodeToType[victim];
            int tried = 0;
            for (const auto& cand : pool) {
                if (cand.side != victimSide) continue;
                if (C.count(cand.node)) continue;

                unordered_set<int> trial = C;
                trial.erase(victim);
                trial.insert(cand.node);
                int tauTrial = ComputeExactBitrussness(trial, g, fullDegree, nullptr);
                if (tauTrial > bestTau ||
                    (tauTrial == bestTau && bestVictim != -1 && BetterCheapCandidate(cand, bestCand))) {
                    bestTau = tauTrial;
                    bestVictim = victim;
                    bestCand = cand;
                }
                ++tried;
                if (tried >= REPAIR_K) break;
            }
        }

        if (bestVictim == -1 || bestTau <= currentTau) break;
        C.erase(bestVictim);
        C.insert(bestCand.node);
    }

}

static int RunHeuristicCore(BipartiteGraph& g,
                            const IncrementalBitrussIndex& incBit,
                            unordered_set<int>& C,
                            const SearchConfig& cfg,
                            HeuristicProfile& profile) {
    vector<int> fullDegree = buildFullDegree(g);

    vector<unordered_set<int>> startSets;
    startSets.push_back(C);

    const vector<BicliqueSeed> bicliqueSeeds = EnumerateBicliqueSeeds(g, incBit, fullDegree, cfg, profile);
    static const int MAX_BICLIQUE_STARTS = 12;
    for (int i = 0; i < static_cast<int>(bicliqueSeeds.size()) && i < MAX_BICLIQUE_STARTS; ++i) {
        unordered_set<int> seed;
        for (int node : bicliqueSeeds[i].upperNodes) seed.insert(node);
        for (int node : bicliqueSeeds[i].lowerNodes) seed.insert(node);
        if (seed.count(cfg.q)) {
            startSets.push_back(std::move(seed));
        }
    }

    vector<pair<int, int>> qNeighbors;
    for (auto& pair : g.adjList[cfg.q]) {
        int neigh = pair.first;
        int edgeVal = getIncBitEdgeValue(incBit, cfg.q, neigh);
        int nodeVal = getIncNodeGlobalMaxTruss(incBit, neigh);
        qNeighbors.emplace_back(neigh, edgeVal * 100000 + nodeVal);
    }
    std::sort(qNeighbors.begin(), qNeighbors.end(),
              [](const pair<int, int>& a, const pair<int, int>& b) {
                  if (a.second != b.second) return a.second > b.second;
                  return a.first < b.first;
              });

    const int MAX_STARTS = 6;
    for (int i = 0; i < static_cast<int>(qNeighbors.size()) && i < MAX_STARTS; ++i) {
        unordered_set<int> seed = C;
        int node = qNeighbors[i].first;
        int seedCu = 0, seedCl = 0;
        for (int v : seed) addToSelectedCount(g, v, seedCu, seedCl);
        if (isUSide(g, node) && seedCu < cfg.Su) seed.insert(node);
        if (isLSide(g, node) && seedCl < cfg.Sl) seed.insert(node);
        if (seed.size() > C.size()) {
            startSets.push_back(std::move(seed));
        }
    }

    int bestTau = -1;
    unordered_set<int> bestC = C;
    for (auto seed : startSets) {
        unordered_set<int> trial = ConstructOneHeuristicSolution(g, incBit, seed, fullDegree, cfg);
        int Cu = 0, Cl = 0;
        for (int node : trial) addToSelectedCount(g, node, Cu, Cl);
        if (Cu != cfg.Su || Cl != cfg.Sl) continue;

        RepairHeuristicSolution(trial, g, incBit, fullDegree, cfg);
        const auto exactEvalStart = Clock::now();
        int tauTrial = ComputeExactBitrussness(trial, g, fullDegree, nullptr);
        profile.exactEvalMs += elapsedMsSince(exactEvalStart);
        ++profile.exactEvalCount;
        if (tauTrial > bestTau) {
            bestTau = tauTrial;
            bestC = std::move(trial);
        }
    }

    if (bestTau < 0) {
        const auto exactEvalStart = Clock::now();
        bestTau = ComputeExactBitrussness(C, g, fullDegree, nullptr);
        profile.exactEvalMs += elapsedMsSince(exactEvalStart);
        ++profile.exactEvalCount;
    } else {
        unordered_set<int> supportTrial = bestC;
        RepairHeuristicSolutionBySupportSwap(supportTrial, g, incBit, fullDegree, cfg);

        const auto exactEvalStart = Clock::now();
        int tauTrial = ComputeExactBitrussness(supportTrial, g, fullDegree, nullptr);
        profile.exactEvalMs += elapsedMsSince(exactEvalStart);
        ++profile.exactEvalCount;
        if (tauTrial >= bestTau) {
            bestTau = tauTrial;
            bestC = std::move(supportTrial);
        }
    }
    C = std::move(bestC);
    if (cfg.verboseOutput) {
        cout << "Final heuristic C (" << C.size() << " nodes):" << endl;

        vector<int> upperNodes, lowerNodes;
        for (int node : C) {
            if (g.nodeToType[node] == 0) upperNodes.push_back(node);
            else lowerNodes.push_back(node);
        }

        sort(upperNodes.begin(), upperNodes.end());
        sort(lowerNodes.begin(), lowerNodes.end());

        cout << "Upper/U side nodes (" << upperNodes.size() << "): ";
        for (int x : upperNodes) cout << x << " ";
        cout << endl;

        cout << "Lower/L side nodes (" << lowerNodes.size() << "): ";
        for (int x : lowerNodes) cout << x << " ";
        cout << endl;
    }
    return bestTau;
}

HeuristicRunResult Heuristic(BipartiteGraph& g,
                             const IncrementalBitrussIndex& incBit,
                             const unordered_set<int>& initialC,
                             const SearchConfig& cfg) {
    auto start = Clock::now();
    unordered_set<int> working = initialC;
    HeuristicProfile profile;
    int ck = RunHeuristicCore(g, incBit, working, cfg, profile);

    HeuristicRunResult hr;
    hr.ck = ck;
    hr.solution = std::move(working);
    hr.exactEvalCount = profile.exactEvalCount;
    hr.seedCount = profile.seedCount;
    hr.localGraphMs = profile.localGraphMs;
    hr.oombeaEnumMs = profile.oombeaEnumMs;
    hr.seedFilterMs = profile.seedFilterMs;
    hr.exactEvalMs = profile.exactEvalMs;
    hr.elapsedMs = std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now() - start).count();
    PrintHeuristicResult(hr, cfg);
    return hr;
}

int Bitrussness(const unordered_set<int>& Nodes, const BipartiteGraph& g, const vector<int>& activeDegree, const SearchConfig& cfg) {
    int n = static_cast<int>(Nodes.size());
    BipartiteGraph G(n, n);
    vector<int> indexToNode;
    indexToNode.resize(n + 1);
    unordered_map<int, int> nodeToIndex;
    int i = 1;
    for (int node : Nodes) {
        indexToNode[i] = node;
        nodeToIndex[node] = i;
        if (g.nodeToType[node] == 1) {
            G.nodeToType[i] = 1;
            G.rightNodes.push_back(i);
        } else {
            G.nodeToType[i] = 0;
            G.leftNodes.push_back(i);
        }
        i++;
    }
    vector<int> leftNodesSub, rightNodesSub;
    for (int node : Nodes) {
        if (g.nodeToType[node] == 0) {
            leftNodesSub.push_back(node);
        } else {
            rightNodesSub.push_back(node);
        }
    }
    int m = 0;
    for (int u : leftNodesSub) {
        for (int w = 0; w < activeDegree[u]; w++) {
            int v = g.adjList[u][w].first;
            if (Nodes.count(v)) {
                G.addEdge(nodeToIndex[u], nodeToIndex[v]);
                m += 1;
            }
        }
    }
    if (cfg.verboseOutput) {
        cout << "Edge: " << m << endl;
    }
    G.numberOfEdges = m;
    std::vector<bool> GactiveNodes(G.numberOfNodes + 1, true);
    std::vector<int> GactiveDegree(G.numberOfNodes + 1);
    for (int a = 1; a < G.numberOfNodes + 1; a++) GactiveDegree[a] = G.adjList[a].size();
    Graph g1(G, GactiveNodes, GactiveDegree);
    g1.construct_index();
    g1.bitruss_decomposition();

    int maxT = (cfg.Sl - 1) * (cfg.Su - 1);
    if (cfg.verboseOutput) {
        cout << "Tauv: ";
    }
    for (int node : Nodes) {
        int tauv = 0;
        for (const auto& [inner_key, value] : g1.bitrussness[nodeToIndex[node]]) {
            tauv = max(tauv, value);
        }
        if (cfg.verboseOutput) {
            cout << tauv << " ";
        }
        maxT = min(maxT, tauv);
    }
    if (cfg.verboseOutput) {
        cout << endl;
    }
    return ComputeConnectedNodeSetBitrussness(ExactSubgraphResult{
        std::move(G),
        std::move(GactiveNodes),
        std::move(GactiveDegree),
        std::move(nodeToIndex),
        std::move(indexToNode),
        std::move(g1.bitrussness)
    });
}

int RunConnectedBitrussnessSelfTest() {
    SearchConfig cfg;
    cfg.Su = 6;
    cfg.Sl = 6;

    BipartiteGraph g(12, 0);
    for (int node = 1; node <= 3; ++node) {
        g.nodeToType[node] = 0;
        g.leftNodes.push_back(node);
    }
    for (int node = 4; node <= 6; ++node) {
        g.nodeToType[node] = 1;
        g.rightNodes.push_back(node);
    }
    for (int node = 7; node <= 9; ++node) {
        g.nodeToType[node] = 0;
        g.leftNodes.push_back(node);
    }
    for (int node = 10; node <= 12; ++node) {
        g.nodeToType[node] = 1;
        g.rightNodes.push_back(node);
    }

    for (int u = 1; u <= 3; ++u) {
        for (int v = 4; v <= 6; ++v) {
            g.addEdge(u, v);
        }
    }
    for (int u = 7; u <= 9; ++u) {
        for (int v = 10; v <= 12; ++v) {
            g.addEdge(u, v);
        }
    }
    g.rebuildEdgeCount();

    const vector<int> activeDegree = buildFullDegree(g);
    unordered_set<int> nodes;
    for (int node = 1; node <= 12; ++node) {
        nodes.insert(node);
    }

    const int actual = Bitrussness(nodes, g, activeDegree, cfg);
    if (actual != 0) {
        cerr << "connected bitrussness self-test failed: expected disconnected union to have tau 0, actual "
             << actual << '\n';
        return 1;
    }

    cout << "connected bitrussness self-test passed\n";
    return 0;
}
