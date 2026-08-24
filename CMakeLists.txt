cmake_minimum_required(VERSION 3.20)

project(SkBCS LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_executable(sk_bcs
    src/app/main.cpp
    src/app/output_summary.cpp
    src/core/BipartiteGraph.cpp
    src/search/search_common.cpp
    src/search/search_engine.cpp
    src/search/search_heuristic.cpp
    BTD/bloom.cpp
    BTD/current_time.cpp
    BTD/edge.cpp
    BTD/graph.cpp
    BTD/incremental_bitruss.cpp
    BTD/incremental_node_tau.cpp
    BTD/node_tau_decomposition.cpp
    ooMBEA/bgraph.cpp
    ooMBEA/BiCore.cpp
    ooMBEA/ooMBE.cpp
)

target_include_directories(sk_bcs PRIVATE
    src/core
    src/search
    BTD
    ooMBEA
)

if(MSVC)
    target_compile_definitions(sk_bcs PRIVATE NOMINMAX WIN32_LEAN_AND_MEAN)
    target_compile_options(sk_bcs PRIVATE /W4)
else()
    target_compile_options(sk_bcs PRIVATE -Wall -Wextra)
endif()
