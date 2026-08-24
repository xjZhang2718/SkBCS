//
// Created by xinjianzhang on 13/03/2026.
//

#ifndef SKBCSV3_GRAPH_H
#define SKBCSV3_GRAPH_H

#include <algorithm>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <unordered_map>

#include "bloom.h"
#include "edge.h"
#include "current_time.h"
#include "BipartiteGraph.h"
#include "vec_queue.h"   // 加上

class Graph {
protected:
    long long m;
    int n, n1;
    unsigned int edgeToPeel{0};
    int bloomCount{0};
    int *degree{nullptr};
    int *nbrAll{nullptr};
    int **nbr{nullptr};

    unordered_map<ui,pair<int,int>> indexToEdge;
    unordered_map<int,int> nodeToIndex;
    vector<int> indexToNode;

    int *bitrussNumber{nullptr};
    //char *isInPeelList{nullptr};

    Edge *edge{nullptr};
    Bloom *bloom{nullptr};
    Bloom extraBloom;

public:

    unordered_map<int,unordered_map<int,int>> bitrussness;
    Graph(const BipartiteGraph& g,const vector<bool>& activeNodes,const vector<int>& activeDegree);

    ~Graph();

    virtual void construct_index();

    void release_index_memory_keep_bitrussness();

    void remove_edge_from_bloom_by_index(int bloomID, pair_t index);

    void remove_edge_from_extra_bloom_by_index(pair_t index);

    void remove_bloom_from_edge_by_index(unsigned int edgeID, ui index);

    virtual void bitruss_decomposition();

    // void peel_edge(unsigned int edgeID, std::queue<ui> &peelList);

    // peel_edge 签名改为
    void peel_edge(unsigned int edgeID, VecQueue &peelList);

    // check_mature_edge 签名改为
    void check_mature_edge(unsigned int edgeID, VecQueue &peelList);
    int collect_counter(unsigned int edgeID);

    void compute_and_restart(unsigned int edgeID, const int trackValue);

    // void check_mature_edge(unsigned int edgeID, std::queue<ui> &peelList);

    void output_bitruss_number(std::string outputDir);
};
#endif //SKBCSV3_GRAPH_H
