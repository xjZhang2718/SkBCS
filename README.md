# SkBCS

SkBCS is a C++20 implementation for size-constrained bipartite community search on bipartite graphs. The main executable reads a dataset from `datasets/<name>/`, computes a heuristic initial solution, and then runs the exact search with the current pruning and reduction pipeline.

## Repository Layout

```text
src/app/       Command-line entry points and output formatting
src/core/      Bipartite graph container
src/search/    Search, pruning, reductions, heuristics, and self-tests
BTD/           Bitruss decomposition and incremental index code
ooMBEA/        Biclique enumeration dependency
datasets/test1 Minimal dataset used for smoke tests
docs/          Dataset and reproduction notes
```

Large datasets, logs, experiment result folders, and compiled binaries are intentionally not kept in the GitHub-ready tree. See `docs/datasets.md`.

## Related Code

This implementation includes and builds on two related codebases:

- `BTD/` contains bitruss decomposition code from [BIT-DT](https://github.com/HenryLimHongni/BIT-DT).
- `ooMBEA/` contains biclique enumeration code from [cohesive_subgraph_bipartite](https://github.com/S1mpleCod/cohesive_subgraph_bipartite).

## Requirements

- C++20 compiler
- CMake 3.20 or newer

The code has been tested with MinGW `g++` on Windows. It should also build with recent GCC/Clang on Linux with the same CMake target.

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
```

On Windows with MinGW, specify the generator explicitly:

```powershell
cmake -S . -B build-mingw -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build-mingw --config Release
```

Direct `g++` build, matching the current local experiments:

```bash
g++ -std=c++20 -O3 -DNDEBUG -Wall -Wextra \
  -I src/core -I src/search -I BTD -I ooMBEA \
  src/app/main.cpp src/app/output_summary.cpp \
  src/core/BipartiteGraph.cpp \
  src/search/search_common.cpp src/search/search_engine.cpp src/search/search_heuristic.cpp \
  BTD/bloom.cpp BTD/current_time.cpp BTD/edge.cpp BTD/graph.cpp \
  BTD/incremental_bitruss.cpp BTD/incremental_node_tau.cpp BTD/node_tau_decomposition.cpp \
  ooMBEA/bgraph.cpp ooMBEA/BiCore.cpp ooMBEA/ooMBE.cpp \
  -o sk_bcs
```

On Windows PowerShell, the same command can be written as one line and output to `sk_bcs.exe`.

## Run

```bash
./build/sk_bcs <dataname> <Su> <Sl> <q>
```

Example with the bundled smoke-test dataset:

```bash
./build/sk_bcs test1 2 2 1
```

The executable resolves datasets from:

```text
datasets/<dataname>/vertex.txt
datasets/<dataname>/edge.txt
```

relative to the current directory, `..`, or `../..`.

## Current Default Search Pipeline

The default executable enables the current pruning and reduction path in code. There are no command-line feature toggles yet. The pipeline includes candidate filtering, Rule2 feasibility, CKQ and distance reductions, size-aware ceiling, UB4/UB5 witness upper bounds, Rule3/Prun1, the support-based Rule6/Prun2, quota-forced batch adding, target-feasible closure batch adding, quota-aware ordering, and branching.

## Dataset Format

`vertex.txt` contains one node per line:

```text
<node_id> <side>
```

where `side` is `0` for U-side and `1` for L-side.

`edge.txt` starts with two header pairs and then one edge per line:

```text
<ignored> <ignored>
<number_of_nodes> <number_of_edges>
<u> <v>
...
```

The loader uses the second header pair to initialize graph size and edge count.
