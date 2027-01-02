cmake_minimum_required(VERSION 3.16)
project(delaunay_fortune LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Enforce -O2 -ffp-contract=off globally so Shewchuk's error bounds remain valid (Spec 01 R10).
set(DF_STRICT_FLAGS -O2 -ffp-contract=off -Wall -Wextra -Wpedantic)

add_library(geo
    src/geo/predicates.cpp
    src/geo/degeneracy.cpp
)
target_include_directories(geo PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_compile_options(geo PUBLIC ${DF_STRICT_FLAGS})
target_compile_definitions(geo PRIVATE DF_REQUIRE_NO_FP_CONTRACT=1)

add_library(oracle
    src/oracle/bowyer_watson.cpp
    src/oracle/checks.cpp
)
target_link_libraries(oracle PUBLIC geo)
target_include_directories(oracle PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_compile_options(oracle PUBLIC ${DF_STRICT_FLAGS})

add_library(dcel
    src/dcel/dcel.cpp
    src/dcel/validate.cpp
    src/dcel/to_triangulation.cpp
)
target_link_libraries(dcel PUBLIC geo oracle)
target_include_directories(dcel PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_compile_options(dcel PUBLIC ${DF_STRICT_FLAGS})

add_library(fortune
    src/fortune/breakpoint.cpp
    src/fortune/event_queue.cpp
    src/fortune/beachline.cpp
    src/fortune/legalize.cpp
    src/fortune/fortune.cpp
    src/fortune/clip.cpp
)
target_link_libraries(fortune PUBLIC geo dcel)
target_include_directories(fortune PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_compile_options(fortune PUBLIC ${DF_STRICT_FLAGS})

add_library(viz
    src/viz/svg_writer.cpp
    src/viz/render.cpp
    src/viz/json_export.cpp
)
target_link_libraries(viz PUBLIC geo oracle dcel fortune)
target_include_directories(viz PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_compile_options(viz PUBLIC ${DF_STRICT_FLAGS})

add_executable(render_main tools/render_main.cpp)
target_link_libraries(render_main PRIVATE viz fortune oracle)

# Tests (test/exact/exact_reference.hpp is NEVER linked into `geo`).
enable_testing()

add_executable(predicates_test test/predicates_test.cpp)
target_link_libraries(predicates_test PRIVATE geo)
target_include_directories(predicates_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/test")
add_test(NAME predicates_test COMMAND predicates_test)

add_executable(degeneracy_test test/degeneracy_test.cpp)
target_link_libraries(degeneracy_test PRIVATE geo)
add_test(NAME degeneracy_test COMMAND degeneracy_test)

add_executable(bowyer_watson_test test/bowyer_watson_test.cpp)
target_link_libraries(bowyer_watson_test PRIVATE oracle)
add_test(NAME bowyer_watson_test COMMAND bowyer_watson_test)

add_executable(dcel_test test/dcel_test.cpp)
target_link_libraries(dcel_test PRIVATE dcel oracle)
add_test(NAME dcel_test COMMAND dcel_test)

add_executable(fortune_core_test test/fortune_core_test.cpp)
target_link_libraries(fortune_core_test PRIVATE fortune dcel oracle)
add_test(NAME fortune_core_test COMMAND fortune_core_test)

add_executable(fortune_degeneracy_test test/fortune_degeneracy_test.cpp)
target_link_libraries(fortune_degeneracy_test PRIVATE fortune dcel oracle)
target_include_directories(fortune_degeneracy_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/test")
add_test(NAME fortune_degeneracy_test COMMAND fortune_degeneracy_test)

add_executable(fortune_epsilon_test test/fortune_epsilon_test.cpp)
target_link_libraries(fortune_epsilon_test PRIVATE fortune dcel oracle)
add_test(NAME fortune_epsilon_test COMMAND fortune_epsilon_test)

add_executable(differential_test test/differential_test.cpp)
target_link_libraries(differential_test PRIVATE fortune dcel oracle)
target_include_directories(differential_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/test")
add_test(NAME differential_test COMMAND differential_test)

add_executable(clip_test test/clip_test.cpp)
target_link_libraries(clip_test PRIVATE fortune dcel oracle)
target_include_directories(clip_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/test")
add_test(NAME clip_test COMMAND clip_test)

add_executable(viz_test test/viz_test.cpp)
target_link_libraries(viz_test PRIVATE viz fortune dcel oracle)
add_test(NAME viz_test COMMAND viz_test)

add_executable(predicate_fuzz test/fuzz/predicate_fuzz.cpp)
target_link_libraries(predicate_fuzz PRIVATE geo)
target_include_directories(predicate_fuzz PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/test")
add_test(NAME predicate_fuzz COMMAND predicate_fuzz)

add_library(evidence_lib
    bench/benchmark.cpp
    test/evidence/fuzz_campaign.cpp
    test/evidence/degeneracy_matrix.cpp
    test/evidence/robust_vs_fast.cpp
    tools/report_gen.cpp
)
target_link_libraries(evidence_lib PUBLIC fortune dcel oracle geo)
target_include_directories(evidence_lib PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/src"
    "${CMAKE_CURRENT_SOURCE_DIR}/test"
)
target_compile_options(evidence_lib PUBLIC ${DF_STRICT_FLAGS})
target_compile_definitions(evidence_lib PRIVATE EVIDENCE_REPORT_GEN_LIB_ONLY=1)

add_executable(evidence_test test/evidence/evidence_test.cpp)
target_link_libraries(evidence_test PRIVATE evidence_lib)
add_test(NAME evidence_test COMMAND evidence_test)

add_executable(report_gen tools/report_gen.cpp)
target_link_libraries(report_gen PRIVATE evidence_lib)
target_compile_definitions(report_gen PRIVATE EVIDENCE_REPORT_GEN_CLI_ONLY=1)
