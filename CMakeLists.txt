cmake_minimum_required(VERSION 3.16)
project(CompacTile LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(COMPACTILE_NATIVE "Enable -march=native optimizations" ON)
if(COMPACTILE_NATIVE AND NOT MSVC)
    add_compile_options(-O3 -DNDEBUG -march=native)
elseif(NOT MSVC)
    add_compile_options(-O3 -DNDEBUG)
endif()

set(PF2_LIB "" CACHE FILEPATH "Optional path to native libpufferfish_fair_u64.a")
set(MOVE_SRC "" CACHE PATH "Optional path to Move-r source checkout")
set(VLBT_SRC "" CACHE PATH "Optional path to VLBT source checkout (with built liblibsais.a)")

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/src)

# Always-available standalone CompacTile core targets (zero external dependencies)
add_executable(test_clmt src/test_clmt.cpp)
add_executable(test_index_v2 src/test_index_v2.cpp)
add_executable(build_panel src/build_panel.cpp)
add_executable(build_maf_control src/build_maf_control.cpp)
add_executable(k_decomp src/k_decomp.cpp)
add_executable(gate_clade_origins src/gate_clade_origins.cpp)
if(NOT MSVC)
    add_executable(measure src/measure.c)
endif()

add_executable(bench_clade src/bench_clade.cpp)
add_executable(bench_v2 src/bench_v2.cpp)
if(NOT MSVC)
    add_executable(hla_vote_genotype src/hla_vote_genotype.cpp)
    target_link_libraries(bench_clade PRIVATE dl pthread)
    target_link_libraries(bench_v2 PRIVATE dl pthread)
    target_link_libraries(hla_vote_genotype PRIVATE dl pthread)
endif()

if(PF2_LIB AND EXISTS "${PF2_LIB}")
    target_link_libraries(bench_clade PRIVATE "${PF2_LIB}")
    target_link_libraries(bench_v2 PRIVATE "${PF2_LIB}")
    if(NOT MSVC)
        target_link_libraries(hla_vote_genotype PRIVATE "${PF2_LIB}")
    endif()

    add_executable(bench_multicore_clade src/bench_multicore_clade.cpp)
    target_link_libraries(bench_multicore_clade PRIVATE "${PF2_LIB}" dl pthread)

    add_executable(ablate_cdbg_claderuns src/ablate_cdbg_claderuns.cpp)
    target_link_libraries(ablate_cdbg_claderuns PRIVATE "${PF2_LIB}" dl pthread)

    add_executable(pigeonhole_audit src/pigeonhole_audit.cpp)
    target_link_libraries(pigeonhole_audit PRIVATE "${PF2_LIB}" dl pthread)
else()
    target_compile_definitions(bench_clade PRIVATE NO_PF2)
    target_compile_definitions(bench_v2 PRIVATE NO_PF2)
    if(NOT MSVC)
        target_compile_definitions(hla_vote_genotype PRIVATE NO_PF2)
    endif()
endif()

if(MOVE_SRC AND EXISTS "${MOVE_SRC}/CMakeLists.txt")
    add_subdirectory("${MOVE_SRC}" move-build EXCLUDE_FROM_ALL)
    add_library(move_backend STATIC src/move.cpp)
    target_link_libraries(move_backend PRIVATE move_r)
    target_link_libraries(hla_vote_genotype PRIVATE move_backend)

    add_executable(bench_mover_64 src/bench_mover_64.cpp)
    target_link_libraries(bench_mover_64 PRIVATE move_r pthread)

    add_executable(bench_mover_64_rlzsa src/bench_mover_64.cpp)
    target_compile_definitions(bench_mover_64_rlzsa PRIVATE MOVER_LOCATE_MODE=_locate_rlzsa)
    target_link_libraries(bench_mover_64_rlzsa PRIVATE move_r pthread)
else()
    target_compile_definitions(hla_vote_genotype PRIVATE NO_MOVE)
endif()

if(VLBT_SRC AND EXISTS "${VLBT_SRC}/include")
    add_executable(bench_vlbt src/bench_vlbt.cpp)
    target_include_directories(bench_vlbt PRIVATE
        "${VLBT_SRC}/include"
        "${VLBT_SRC}/build/include"
        "${VLBT_SRC}/third-party/libsais/include"
    )
    target_compile_options(bench_vlbt PRIVATE -msse4.2 -mbmi2)
    find_library(VLBT_LIBSAIS NAMES libsais HINTS "${VLBT_SRC}/build" "${VLBT_SRC}/build/lib" "${VLBT_SRC}/build/third-party/libsais")
    if(VLBT_LIBSAIS)
        target_link_libraries(bench_vlbt PRIVATE "${VLBT_LIBSAIS}" pthread)
    else()
        target_link_libraries(bench_vlbt PRIVATE pthread)
    endif()
endif()

enable_testing()
add_test(NAME theorem1_self_test COMMAND test_clmt)
add_test(NAME index_v2_and_clade_exhaustive_oracles COMMAND test_index_v2)
