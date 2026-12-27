cmake_minimum_required(VERSION 3.16)
project(CompacTile LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(COMPACTILE_NATIVE "Enable -march=native optimizations" ON)
option(COMPACTILE_OPENMP "Enable OpenMP parallel builds" ON)

if(COMPACTILE_NATIVE AND NOT MSVC)
    add_compile_options(-O3 -DNDEBUG -march=native)
elseif(NOT MSVC)
    add_compile_options(-O3 -DNDEBUG)
endif()

set(MOVE_SRC "" CACHE PATH "Optional path to Move-r source checkout")
set(VLBT_SRC "" CACHE PATH "Optional path to VLBT source checkout (with optional liblibsais.a)")
set(PF2_LIB "" CACHE FILEPATH "Optional path to libpufferfish_fair_u64.a built by scripts/build_fair_pf2.sh")

# Add Move-r before find_package(OpenMP) so Move-r's bundled string-utils can promote OpenMP targets cleanly
if(MOVE_SRC AND EXISTS "${MOVE_SRC}/CMakeLists.txt")
    add_subdirectory("${MOVE_SRC}" move-build EXCLUDE_FROM_ALL)
endif()

if(COMPACTILE_OPENMP)
    find_package(OpenMP)
endif()

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/src)

# Always-available standalone CompacTile core targets (zero external dependencies)
add_executable(compactile_bench src/compactile_bench.cpp)
add_executable(read_place_ct src/read_place_ct.cpp)
add_executable(l3_landmark_ablate src/l3_landmark_ablate.cpp)
add_executable(test_compactile src/test_compactile.cpp)
add_executable(test_scale src/test_scale.cpp)
add_executable(make_stratified_chr19 src/make_stratified_chr19.cpp)

if(OpenMP_CXX_FOUND)
    target_link_libraries(compactile_bench PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(read_place_ct PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(l3_landmark_ablate PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(test_compactile PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(test_scale PRIVATE OpenMP::OpenMP_CXX)
    add_executable(unitig_ablate src/unitig_ablate.cpp)  # cut-rule ablation (Supplementary Table S4A)
    target_link_libraries(unitig_ablate PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(make_stratified_chr19 PRIVATE OpenMP::OpenMP_CXX)
endif()

if(NOT MSVC)
    add_executable(hla_genotype src/hla_genotype.cpp)
    add_executable(measure src/measure.c)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(hla_genotype PRIVATE OpenMP::OpenMP_CXX)
    endif()
    target_link_libraries(compactile_bench PRIVATE pthread)
    target_link_libraries(test_compactile PRIVATE pthread)
    target_link_libraries(hla_genotype PRIVATE pthread)
endif()

# Optional Move-r PFP benchmark harnesses (L2-page-mapped + raw zero-translation)
if(MOVE_SRC AND EXISTS "${MOVE_SRC}/CMakeLists.txt")
    add_executable(bench_mover_pfp src/bench_mover_pfp.cpp)
    target_link_libraries(bench_mover_pfp PRIVATE move_r pthread)

    add_executable(bench_mover_pfp_rlzsa src/bench_mover_pfp.cpp)
    target_compile_definitions(bench_mover_pfp_rlzsa PRIVATE MOVER_SUPPORT_MODE=_locate_rlzsa)
    target_link_libraries(bench_mover_pfp_rlzsa PRIVATE move_r pthread)

    add_executable(read_place_mover src/read_place_mover.cpp)
    target_link_libraries(read_place_mover PRIVATE move_r pthread)

    add_executable(read_place_mover_rlzsa src/read_place_mover.cpp)
    target_compile_definitions(read_place_mover_rlzsa PRIVATE MOVER_SUPPORT_MODE=_locate_rlzsa)
    target_link_libraries(read_place_mover_rlzsa PRIVATE move_r pthread)
endif()

# Optional VLBT sr-index harness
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
        target_compile_definitions(bench_vlbt PRIVATE VLBT_NO_LIBSAIS)
        target_link_libraries(bench_vlbt PRIVATE pthread)
    endif()
endif()

# Optional Pufferfish2 dense query & HLA genotyper baselines
if(PF2_LIB AND EXISTS "${PF2_LIB}" AND NOT MSVC)
    add_executable(bench_pf2 src/bench_pf2.cpp)
    target_link_libraries(bench_pf2 PRIVATE "${PF2_LIB}" pthread dl m)

    add_executable(hla_genotype_pf2 src/hla_genotype_pf2.cpp)
    target_link_libraries(hla_genotype_pf2 PRIVATE "${PF2_LIB}" pthread dl m)
endif()

enable_testing()
add_test(NAME compactile_verification_suite COMMAND test_compactile)
