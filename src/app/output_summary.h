#pragma once

#include <string>

class BipartiteGraph;
struct SearchConfig;
struct SearchState;

std::string BuildSearchSummary(const SearchConfig& cfg,
                               const SearchState& st,
                               const BipartiteGraph& g,
                               double totalSeconds);
