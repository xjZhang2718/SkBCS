//
// Created by xinjianzhang on 13/03/2026.
//

// #include <windows.h>  // 必须放在最前面

#include "graph.h"
#include <queue>
#include <fstream>
#include <unistd.h>
// #include <psapi.h>

Graph::Graph(const BipartiteGraph& g, const vector<bool>& activeNodes, const vector<int>& activeDegree) {
    n = 0;
    m = 0;
    int N = (int)g.adjList.size();

    // ── 第一遍（也是唯一一遍）：建 nodeToIndex / indexToNode，同时统计 n ──
    // 原来：第一遍只统计 n/m，第二遍才建映射，第三遍才填邻接表。
    // 现在合并为一遍，m 的统计也放进来一起做。
    indexToNode.reserve(N);   // 最多 N-1 个有效节点，预分配避免扩容
    indexToNode.push_back(0); // index 0 占位，实际节点编号从 1 开始

    for (int i = 1; i < N; i++) {
        if (activeNodes[i] && activeDegree[i] > 0) {
            nodeToIndex[i] = ++n;         // 从 1 开始编号
            indexToNode.push_back(i);     // indexToNode[n] = i
            m += activeDegree[i];
        }
    }
    m /= 2;  // 无向图，每条边被计了两次

    // ── 分配 CSR 所需的连续内存 ──
    // 原来：先建 vector<vector<int>> adjList 作为中间结构，再拆散成 CSR。
    // 现在：直接算出每个节点的 degree，一步到位填进 nbrAll。
    degree  = new int[n];
    nbrAll  = new int[m * 2];  // 无向图总度数 = 2m
    nbr     = new int*[n];

    // 第一步：统计每个新编号节点的度数（activeDegree 里存的是原始节点编号下的度数）
    for (int i = 1; i < N; i++) {
        if (activeNodes[i] && activeDegree[i] > 0) {
            int u = nodeToIndex[i];       // 新编号，1-based
            degree[u - 1] = activeDegree[i];
        }
    }

    // 第二步：建 nbr 指针数组（CSR 的行指针）
    {
        long long p = 0;
        for (int i = 0; i < n; i++) {
            nbr[i] = nbrAll + p;
            p += degree[i];
        }
    }

    // 第三步：填邻居，同时把原始节点编号翻译成新编号，并转成 0-based
    // 用一个临时计数数组记录每个节点已填了几个邻居，避免再建 vector<vector<int>>
    vector<int> fillCount(n, 0);

    for (int i = 1; i < N; i++) {
        if (!activeNodes[i] || activeDegree[i] <= 0) continue;
        int u = nodeToIndex[i] - 1;   // 0-based 新编号
        for (int j = 0; j < activeDegree[i]; j++) {
            int origV = g.adjList[i][j].first;
            int v = nodeToIndex[origV] - 1;   // 0-based 新编号
            nbr[u][fillCount[u]++] = v;
        }
    }

    // 第四步：对每个节点的邻居排序（construct_index 里的二分查找依赖有序性）
    for (int i = 0; i < n; i++) {
        std::sort(nbr[i], nbr[i] + degree[i]);
    }

    // ── 初始化边数组和辅助数组 ──
    edge          = new Edge[m];
    bitrussNumber = new int[m];
    edgeToPeel    = m;

    for (ui i = 0; i < m; i++) {
        edge[i].id = i;
    }
    std::memset(bitrussNumber, 0, sizeof(int) * m);
}

// Graph::Graph(const BipartiteGraph& g,const vector<bool>& activeNodes,const vector<int>& activeDegree) {
//     n=0;
//     m=0;
//     for (int i=1;i<g.adjList.size();i++) {
//         if (activeNodes[i] && activeDegree[i]>0) n+=1;
//         m+=activeDegree[i];
//     }
//     m/=2;
//     degree = new int[n];
//     nbrAll = new int[m*2];
//     nbr = new int *[n];
//     vector<vector<int>> adjList;
//
//     indexToNode.resize(n+1);
//     int I = 1;
//     for (int i = 1;i<g.adjList.size();i++) {
//         if (activeNodes[i] && activeDegree[i]>0) {
//             nodeToIndex[i] = I;
//             indexToNode[I] = i;
//             I++;
//         }
//     }
//     adjList.resize(n+1);
//     for (int i=1; i<g.adjList.size(); i++) {
//         if  (activeNodes[i] && activeDegree[i]>0) {
//             for (int j=0; j<activeDegree[i]; j++) {
//                 adjList[nodeToIndex[i]].push_back(nodeToIndex[g.adjList[i][j]]);
//             }
//         }
//     }
//     for (int i = 1; i < adjList.size(); i++) {
//         std::sort(adjList[i].begin(), adjList[i].end());
//     }
//     int index = 0;
//     for (int i = 0; i < n; i++) {
//         degree[i] = adjList[i+1].size();
//         for (int j = 0; j < adjList[i+1].size(); j++) {
//             nbrAll[index] = adjList[i+1][j]-1;
//             index++;
//         }
//     }
//     long long p = 0;
//     for (int i = 0; i < n; i++) {
//         nbr[i] = nbrAll + p;
//         p += degree[i];
//     }
//     edge = new Edge[m];
//     bitrussNumber = new int[m];
//     //isInPeelList = new char[m];
//     edgeToPeel = m;
//     for (ui i = 0; i < m; i++) {
//         edge[i].id = i;
//     }
//     std::memset(bitrussNumber, 0, sizeof(int) * m);
//     //std::memset(isInPeelList, 0, sizeof(char) * m);
// }

// Graph::~Graph() {
//     // 1. edge 数组
//     //    delete[] 会调用每个 Edge::~Edge()
//     //    Edge::~Edge() 修正后会正确 release_space() 四个 MyVector 成员
//     delete[] edge;
//     edge = nullptr;
//
//     // 2. bloom 数组
//     //    Bloom::~Bloom() 是空体，delete[] 不会释放任何 MyVector 堆内存
//     //    必须在 delete[] 之前手动逐层 release_space()
//     if (bloom != nullptr) {
//         for (int i = 0; i < bloomCount; i++) {
//             // 内层：每个桶本身是 MyVector<ui>，先释放其 elementList
//             for (ui j = 0; j < bloom[i].memberEdge.size(); j++)
//                 bloom[i].memberEdge[j].release_space();
//             for (ui j = 0; j < bloom[i].cnt.size(); j++)
//                 bloom[i].cnt[j].release_space();
//             for (ui j = 0; j < bloom[i].reverseIndexInMemberEdge.size(); j++)
//                 bloom[i].reverseIndexInMemberEdge[j].release_space();
//             // 外层：释放存放内层 MyVector 对象的数组本身
//             bloom[i].memberEdge.release_space();
//             bloom[i].cnt.release_space();
//             bloom[i].reverseIndexInMemberEdge.release_space();
//         }
//         delete[] bloom;
//         bloom = nullptr;
//         bloomCount = 0;
//     }
//
//     // 3. extraBloom 是栈上 Bloom 对象，析构同样不会自动释放，手动清理
//     for (ui j = 0; j < extraBloom.memberEdge.size(); j++)
//         extraBloom.memberEdge[j].release_space();
//     for (ui j = 0; j < extraBloom.cnt.size(); j++)
//         extraBloom.cnt[j].release_space();
//     for (ui j = 0; j < extraBloom.reverseIndexInMemberEdge.size(); j++)
//         extraBloom.reverseIndexInMemberEdge[j].release_space();
//     extraBloom.memberEdge.release_space();
//     extraBloom.cnt.release_space();
//     extraBloom.reverseIndexInMemberEdge.release_space();
//
//     // 4. 普通 new[] 数组
//     //    construct_index() 执行后 nbrAll/nbr/degree 已被释放并置 nullptr
//     //    delete[] nullptr 是合法无操作，无 double free 风险
//     delete[] degree;        degree        = nullptr;
//     delete[] nbrAll;        nbrAll        = nullptr;
//     delete[] nbr;           nbr           = nullptr;
//     delete[] bitrussNumber; bitrussNumber = nullptr;
//
//     // 5. STL 容器自动析构，显式 clear 可立即归还内存
//     indexToEdge.clear();
//     nodeToIndex.clear();
//     indexToNode.clear();
//     bitrussness.clear();
// }

Graph::~Graph() {
    delete[] edge;
    edge = nullptr;

    // printf("before delete bloom: bloomCount=%d, bloom=%p\n", bloomCount, bloom);
    delete[] bloom;
    bloom = nullptr;
    // printf("after delete bloom\n");
    bloomCount = 0;

    delete[] degree;        degree        = nullptr;
    delete[] nbrAll;        nbrAll        = nullptr;
    delete[] nbr;           nbr           = nullptr;
    delete[] bitrussNumber; bitrussNumber = nullptr;

    indexToEdge.clear();
    nodeToIndex.clear();
    indexToNode.clear();
    bitrussness.clear();
}

void Graph::release_index_memory_keep_bitrussness() {

    // 1. 释放 bloom 数组
    delete[] bloom;
    bloom = nullptr;
    bloomCount = 0;

    // 2. 释放图结构数组（construct_index末尾已经释放了degree/nbrAll/nbr，
    //    但防御性地判断一下）
    if (degree) {
        delete[] degree;
        degree = nullptr;
    }
    if (nbrAll) {
        delete[] nbrAll;
        nbrAll = nullptr;
    }
    nbr = nullptr;  // nbr 是指针数组，指向 nbrAll 内部，无需单独 delete

    // 3. 释放 edge 数组（每个 Edge 的析构会清理其 MyVector 成员）
    delete[] edge;
    edge = nullptr;
    edgeToPeel = 0;

    // 4. 释放 bitrussNumber（已写入 bitrussness map，不再需要）
    delete[] bitrussNumber;
    bitrussNumber = nullptr;

    // 5. 释放 extraBloom 内部容器
    extraBloom.memberEdge.clear();
    extraBloom.memberEdge.shrink_to_fit();
    extraBloom.cnt.clear();
    extraBloom.cnt.shrink_to_fit();
    extraBloom.reverseIndexInMemberEdge.clear();
    extraBloom.reverseIndexInMemberEdge.shrink_to_fit();

    // 6. 释放索引映射表
    indexToEdge.clear();
    indexToEdge.rehash(0);
    nodeToIndex.clear();
    nodeToIndex.rehash(0);
    indexToNode.clear();
    indexToNode.shrink_to_fit();
}

void Graph::construct_index() {
    double start = get_current_time();
    ui **e = new ui *[n];
    for (int u = 0; u < n; u++) {
        e[u] = new ui[degree[u]];
    }

    ui edgeIdx = 0;
    for (int u = 0; u < n; u++) {
        for (int i = 0; i < degree[u]; i++) {
            int v = nbr[u][i];
            if (u < v) {
                indexToEdge[edgeIdx] = pair<int,int>(indexToNode[u+1],indexToNode[v+1]);
                e[u][i] = edgeIdx++;

            } else {
                int l = 0, r = degree[v] - 1, mid = 0;
                while (l < r) {
                    mid = l + (r - l) / 2;
                    if (nbr[v][mid] < u) {
                        l = mid + 1;
                    } else {
                        r = mid;
                    }
                }
                e[u][i] = e[v][l];
            }
        }
    }
    /*
    std::cout << std::fixed << std::setprecision(6)
              << "Edge ID assignment time:\t" << get_current_time() - start
              << "sec\n";
    */
    std::vector<int> bloomNumber;
    int u, v, w;
    int *lastUseVertex = new int[n], *lastCount = new int[n],
            *visitedStatusForW = new int[n];
    std::memset(lastCount, 0, sizeof(int) * n);
    std::memset(visitedStatusForW, -1, sizeof(int) * n);

    int **butterflyCount = new int *[n];
    for (int i = 0; i < n; i++) {
        butterflyCount[i] = new int[degree[i]]();
    }

    int lastUseIdx = 0;
    for (u = 0; u < n; u++) {
        for (int j = 0; j < lastUseIdx; j++) {
            lastCount[lastUseVertex[j]] = 0;
            visitedStatusForW[lastUseVertex[j]] = -1;
        }
        lastUseIdx = 0;

        for (int i = 0; i < degree[u]; i++) {
            v = nbr[u][i];
            //if (degree[v] > degree[u]) continue;
            for (int j = 0; j < degree[v]; j++) {
                w = nbr[v][j];
                if (w >= u || w >= v)
                    break;
                lastCount[w]++;
                if (lastCount[w] == 1)
                    lastUseVertex[lastUseIdx++] = w;
            }
        }
        for (int i = 0; i < degree[u]; i++) {
            v = nbr[u][i];
            for (int j = 0; j < degree[v]; j++) {
                w = nbr[v][j];
                if (w >= u || w >= v)
                    break;
                int lastCountNumber = lastCount[w];
                if (lastCountNumber > 1) {
                    butterflyCount[u][i] += lastCountNumber - 1;
                    butterflyCount[v][j] += lastCountNumber - 1;
                } else
                    continue;
                if (visitedStatusForW[w] == -1) {
                    ui indexV = edge[e[u][i]].add_host_bloom_and_twin_edge(
                            bloomCount, e[v][j]);
                    ui indexU = edge[e[v][j]].add_host_bloom_and_twin_edge(
                            bloomCount, e[u][i]);
                    edge[e[u][i]].add_host_bloom_index_of_twin_edge(indexU);
                    edge[e[v][j]].add_host_bloom_index_of_twin_edge(indexV);
                    bloomNumber.emplace_back(lastCountNumber);
                    visitedStatusForW[w] = bloomCount++;
                } else {

                    ui indexV = edge[e[u][i]].add_host_bloom_and_twin_edge(
                            visitedStatusForW[w], e[v][j]);
                    ui indexU = edge[e[v][j]].add_host_bloom_and_twin_edge(
                            visitedStatusForW[w], e[u][i]);
                    edge[e[u][i]].add_host_bloom_index_of_twin_edge(indexU);
                    edge[e[v][j]].add_host_bloom_index_of_twin_edge(indexV);
                }
            }
            //edge[e[u][i]].add_butterfly_support(butterflyCount[u][i]);

        }
    }
    /*
    std::cout << std::fixed << std::setprecision(6)
              << "Butterfly counting time:\t" << get_current_time() - start
              << "sec\n";
    */
    delete[] lastUseVertex;
    lastUseVertex = nullptr;
    delete[] lastCount;
    lastCount = nullptr;
    delete[] visitedStatusForW;
    visitedStatusForW = nullptr;


    bloom = new Bloom[bloomCount];
    for (int i = 0; i < bloomCount; i++) {
        bloom[i].id = i;
        bloom[i].bloomNumber = bloomNumber[i];
        bloom[i].initialize_space();
    }



    for (u = 0; u < n; u++) {
        for (int i = 0; i < degree[u]; i++) {
            edge[e[u][i]].add_butterfly_support(butterflyCount[u][i]);
        }
    }
    // std::cout << std::fixed << std::setprecision(6)
              // << " bloom construction time:\t" << get_current_time() - start
              // << "sec\n";
    int start1 = get_current_time();


    //int maxButterflySupport = 0;



    extraBloom.id = bloomCount;
    extraBloom.bloomNumber = m;
    //std::cout << "maxButterflySupport:" << maxButterflySupport << std::endl;
    extraBloom.initialize_space_member_edge_only();
    for (ui i = 0; i < m; i++) {
        auto& currentEdge = edge[i];
        int butterflySupport = currentEdge.get_butterfly_support();
        if (butterflySupport == 0) {
            edgeToPeel--;
            continue;
        }


        currentEdge.compute_slack_value();


        for (int j = 0; j < currentEdge.get_host_bloom_number(); j++) {
            int bloomID = currentEdge.get_host_bloom_id_by_index(j);
            pair_t index = bloom[bloomID].add_member_edge(i, j, edge);

            currentEdge.add_reverse_index_in_host_bloom(index);
        }


        pair_t index = extraBloom.add_member_edge(i, edge);
        currentEdge.set_reverse_index_in_extra_bloom(index);
    }


    for (u = 0; u < n; u++) {
        delete[] e[u];
        delete[] butterflyCount[u];
    }
    delete[] e;
    delete[] butterflyCount;
    delete[] nbrAll;
    nbrAll = nullptr;

    delete[] nbr;
    nbr = nullptr;

    delete[] degree;
    degree = nullptr;
    bloomNumber.clear();
    bloomNumber.shrink_to_fit();

    // printf("bloomCount=%d  edgeCount=%d\n", bloomCount, m);  // ← 加这行
    e = nullptr;
    butterflyCount = nullptr;
    // std::cout << std::fixed << std::setprecision(6)
              // << "Index construction time:\t" << get_current_time() - start1
              // << "sec\n";
}

void Graph::remove_edge_from_bloom_by_index(int bloomID, pair_t index) {
    affect_edge_t affectEdgeInfo = bloom[bloomID].remove_member_by_index(index);
    if (affectEdgeInfo.first == -1) {
        return;
    } else {
        ui affectEdgeID = affectEdgeInfo.first;
        ui affectIndex = affectEdgeInfo.second;
        edge[affectEdgeID].set_reverse_index_by_index(affectIndex, index);
    }
}

void Graph::remove_edge_from_extra_bloom_by_index(pair_t index) {
    ui affectEdgeID = extraBloom.remove_member_by_index_id_only(index);
    if (affectEdgeID == -1) {
        return;
    } else {
        edge[affectEdgeID].set_reverse_index_in_extra_bloom(index);
    }
}

void Graph::remove_bloom_from_edge_by_index(ui edgeID, ui index) {
    affect_bloom_t affectBloomInfo =
            edge[edgeID].remove_host_bloom_by_index(index);
    if (std::get<0>(affectBloomInfo) == -1) {
        return;
    } else {
        if (std::get<1>(affectBloomInfo).first != -1)
            bloom[std::get<0>(affectBloomInfo)].set_reverse_index_by_index(
                    std::get<1>(affectBloomInfo), index);
        edge[std::get<2>(affectBloomInfo)].set_twin_index_by_index(
                std::get<3>(affectBloomInfo), index);
    }
}
// void Graph::bitruss_decomposition() {
//     // std::ifstream statm_file("/proc/self/statm");
//     // if (statm_file) {
//     //     size_t size, resident, share, text, lib, data, dt;
//     //     statm_file >> size >> resident >> share >> text >> lib >> data >> dt;
//     //     std::cout << "Memory usage: " << resident * sysconf(_SC_PAGESIZE) / 1024 << " KB" << std::endl;
//     // } else {
//     //     std::cerr << "Failed to open /proc/self/statm" << std::endl;
//     // }
//     // PROCESS_MEMORY_COUNTERS_EX pmc;
//     // HANDLE hProcess = GetCurrentProcess();
//     // if (GetProcessMemoryInfo(hProcess, (PROCESS_MEMORY_COUNTERS*)&pmc, sizeof(pmc))) {
//     //     SIZE_T memUsedKB = pmc.WorkingSetSize / 1024/1024;
//     //     std::cout << "Memory usage: " << memUsedKB << " MB" << std::endl;
//     // } else {
//     //     std::cerr << "Failed to get memory usage info" << std::endl;
//     // }
//     ui visitedEdge = 0;
//     std::queue<ui> peelList;
//     //std::vector<ui> peelListTmp;
//     std::vector<ui> matureList;
//
//     double start = get_current_time();
//     // std::cout << "bitruss decomposing..." << std::endl;
//     while (visitedEdge < edgeToPeel) {
//         if (peelList.empty()) {
//             extraBloom.send_value_to_member( matureList, peelList,edge);
//             //extraBloom.increse_counter(1);
//             for (ui i = 0; i < matureList.size(); i++) {
//                 ui edgeID = matureList[i];
//                 check_mature_edge(edgeID, peelList);
//             }
//             matureList.clear();
//         } else {
//             while (!peelList.empty()) {
//                 ui edgeID = peelList.front();
//                 peelList.pop();
//
//                 if (bitrussNumber[edgeID] != 0)
//                     continue;
//
//                 bitrussNumber[edgeID] = extraBloom.get_counter();
//                 int u = indexToEdge[edgeID].first;
//                 int v = indexToEdge[edgeID].second;
//                 // cout<<u<<" "<<v<<endl;
//                 bitrussness[u][v] = bitrussNumber[edgeID];
//                 bitrussness[v][u] = bitrussNumber[edgeID];
//
//                 // bitrussNumber[edgeID] = extraBloom.get_counter();
//                 peel_edge(edgeID, peelList);
//                 visitedEdge++;
//             }
//         }
//     }
//     // release_index_memory_keep_bitrussness();
//     // SetProcessWorkingSetSize(GetCurrentProcess(), -1, -1);
//
//     // std::cout << std::fixed << std::setprecision(6)
//               // << "Bitruss decomposition time:\t" << get_current_time() - start
//               // << "sec\n";
//     // for (int i = 0;i< m ;i++) {
//     //     cout<<bitrussNumber[i]<<" ";
//     // }
// }

void Graph::bitruss_decomposition() {
    ui visitedEdge = 0;

    VecQueue peelList(m);          // 一次 reserve(m)，整个分解不再 malloc
    std::vector<ui> matureList;
    matureList.reserve(m);

    while (visitedEdge < edgeToPeel) {
        if (peelList.empty()) {
            peelList.reset();      // 复用内存，clear + head=0

            extraBloom.send_value_to_member(matureList, peelList, edge);
            for (ui i = 0; i < matureList.size(); i++) {
                check_mature_edge(matureList[i], peelList);
            }
            matureList.clear();
        } else {
            while (!peelList.empty()) {
                ui edgeID = peelList.front();
                peelList.pop();

                if (bitrussNumber[edgeID] != 0)
                    continue;

                bitrussNumber[edgeID] = extraBloom.get_counter();
                peel_edge(edgeID, peelList);
                visitedEdge++;
            }
        }
    }

    // bitrussness 写入从热路径移出，统一在此构建
    for (ui i = 0; i < (ui)m; i++) {
        int u = indexToEdge[i].first;
        int v = indexToEdge[i].second;
        bitrussness[u][v] = bitrussness[v][u] = bitrussNumber[i];
    }
}
void Graph::peel_edge(ui edgeID, VecQueue &peelList) {
// void Graph::peel_edge(ui edgeID, std::queue<ui> &peelList) {
    auto *peelEdge = &edge[edgeID];
    pair_t index = peelEdge->get_reverse_index_in_extra_bloom();

    // remove peel edge from extra bloom
    remove_edge_from_extra_bloom_by_index(index);
    for (ui i = 0; i < peelEdge->get_host_bloom_number(); i++) {
        int bloomID = peelEdge->get_host_bloom_id_by_index(i);
        TwinInfo twinEdgeInfo = peelEdge->get_twin_edge_info_by_index(i);
        pair_t reverseIndex =
                peelEdge->get_reverse_index_in_host_bloom_by_index(i);
        auto *currentBloom = &bloom[bloomID];
        int bloomNumber = currentBloom->bloomNumber;
        ui twinEdgeID = twinEdgeInfo.twinEdgeID;
        // remove peel edge from current bloom

        remove_edge_from_bloom_by_index(bloomID, reverseIndex);

        ui indexInTwinEdge = twinEdgeInfo.hostBloomIndex;
        pair_t indexInHostBloom =
                edge[twinEdgeID].get_reverse_index_in_host_bloom_by_index(
                        indexInTwinEdge);

        if (bloomNumber <= 1) {
            remove_edge_from_bloom_by_index(bloomID, indexInHostBloom);
            remove_bloom_from_edge_by_index(twinEdgeID, indexInTwinEdge);
            edge[twinEdgeID].decrease_butterfly_support(
                    currentBloom->get_counter());
            currentBloom->bloomNumber--;
            continue;
        }

        // deal with twin edge
        currentBloom->send_value_to_member( bloomNumber - 1, indexInHostBloom,
                                           edge);
        remove_edge_from_bloom_by_index(bloomID, indexInHostBloom);
        remove_bloom_from_edge_by_index(twinEdgeID, indexInTwinEdge);
        edge[twinEdgeID].decrease_butterfly_support(
                currentBloom->get_counter() + bloomNumber - 1);
        if (edge[twinEdgeID].check_maturity()) {
            check_mature_edge(twinEdgeID, peelList);
        }

        currentBloom->bloomNumber--;
        std::vector<ui> matureList;
        currentBloom->send_value_to_member(matureList, peelList, edge);
        //currentBloom->increse_counter(1);
        for (ui j = 0; j < matureList.size(); j++) {
            ui currentEdgeID = matureList[j];
            check_mature_edge(currentEdgeID, peelList);
        }
    }
}

int Graph::collect_counter(ui edgeID) {
    int counter = 0;
    for (ui i = 0; i < edge[edgeID].get_host_bloom_number(); i++) {
        counter +=
                bloom[edge[edgeID].get_host_bloom_id_by_index(i)].get_counter();
    }
    return counter;
}
void Graph::check_mature_edge(ui edgeID, VecQueue &peelList) {
// void Graph::check_mature_edge(ui edgeID,std::queue<ui> &peelList) {
    if (edge[edgeID].isPeel)
        return;

    int counterSum = collect_counter(edgeID);
    int requiredSupport = edge[edgeID].get_butterfly_support();
    int extraCounter = extraBloom.get_counter();

    if (counterSum + extraCounter >= requiredSupport) {
        edge[edgeID].isPeel = true;
        peelList.push(edgeID);
    } else {
        int trackValue = requiredSupport - counterSum - extraCounter;
        int temp = edge[edgeID].get_slack_value();
        edge[edgeID].compute_slack_value(trackValue);
        if(temp != edge[edgeID].get_slack_value()){

        // Process host bloom edges
        for (ui i = 0; i < edge[edgeID].get_host_bloom_number(); i++) {
            int bloomID = edge[edgeID].get_host_bloom_id_by_index(i);
            pair_t reverseIndex = edge[edgeID].get_reverse_index_in_host_bloom_by_index(i);
            remove_edge_from_bloom_by_index(bloomID, reverseIndex);
            pair_t index = bloom[bloomID].add_member_edge(edgeID, i, edge);
            edge[edgeID].set_reverse_index_by_index(i, index);
        }

        // Process extra bloom edges
        pair_t reverseIndex = edge[edgeID].get_reverse_index_in_extra_bloom();
        remove_edge_from_extra_bloom_by_index(reverseIndex);
        pair_t index = extraBloom.add_member_edge(edgeID, edge);
        edge[edgeID].set_reverse_index_in_extra_bloom(index);
        }
    }
}

void Graph::output_bitruss_number(std::string outputDir) {
    std::ofstream fout;
    fout.open(outputDir + "/bn.txt", std::ios::out);
    for (ui i = 0; i < m; i++) {
        fout << i << "\t" << bitrussNumber[i] << std::endl;
    }
    fout.close();
}
