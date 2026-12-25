cmake_minimum_required(VERSION 3.16)

# The version is written once, in include/celladmix/version.hpp.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/include/celladmix/version.hpp" _celladmix_version_line
  REGEX "^#define CELLADMIX_VERSION \"[0-9]+\\.[0-9]+\\.[0-9]+\"$")
string(REGEX REPLACE "^#define CELLADMIX_VERSION \"([0-9.]+)\"$" "\\1" CELLADMIX_VERSION "${_celladmix_version_line}")
if(NOT CELLADMIX_VERSION)
  message(FATAL_ERROR "CELLADMIX_VERSION was not found in include/celladmix/version.hpp")
endif()

project(celladmix_core VERSION ${CELLADMIX_VERSION} LANGUAGES CXX)

# The R package and the vcpkg manifest repeat the version; they must agree.
function(celladmix_check_version_copy file regex)
  if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${file}")
    return()
  endif()
  file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/${file}" _line REGEX "${regex}")
  string(REGEX MATCH "${regex}" _match "${_line}")
  if(NOT CMAKE_MATCH_1 STREQUAL CELLADMIX_VERSION)
    message(FATAL_ERROR
      "${file} gives version '${CMAKE_MATCH_1}', include/celladmix/version.hpp gives '${CELLADMIX_VERSION}'")
  endif()
endfunction()
celladmix_check_version_copy(r/DESCRIPTION "^Version: *([0-9.]+)")
celladmix_check_version_copy(vcpkg.json "\"version-string\": *\"([0-9.]+)\"")

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(CELLADMIX_BUILD_TESTS "Build C++ tests" ON)
option(CELLADMIX_BUILD_BENCHMARKS "Build local development benchmarks" OFF)
option(CELLADMIX_BUILD_PYTHON "Build Python extension module" OFF)
# Install rules for the library, its headers and the CMake package
# (find_package(celladmix CONFIG)). Off for the Python build, whose install
# step fills the wheel, and when the project is added as a subdirectory.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR AND NOT CELLADMIX_BUILD_PYTHON)
  set(_celladmix_install_default ON)
else()
  set(_celladmix_install_default OFF)
endif()
option(CELLADMIX_INSTALL "Install the core library, its headers and the celladmix CMake package"
  ${_celladmix_install_default})

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  set(CMAKE_INSTALL_PREFIX "${CMAKE_CURRENT_SOURCE_DIR}/install" CACHE PATH "Default cellAdmix install prefix." FORCE)
endif()

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

if(APPLE)
  foreach(_homebrew_prefix /opt/homebrew /usr/local)
    if(EXISTS "${_homebrew_prefix}")
      list(APPEND CMAKE_PREFIX_PATH "${_homebrew_prefix}")
    endif()
  endforeach()
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(CellAdmixDependencies)
include(GNUInstallDirs)

find_package(Threads REQUIRED)
find_package(ZLIB REQUIRED)

celladmix_find_dependency(nlohmann_json
  TARGETS nlohmann_json::nlohmann_json
  PKG_CONFIG_NAME nlohmann_json
  OUT_TARGET CELLADMIX_NLOHMANN_JSON_TARGET
  INSTALL_HINT "Ubuntu: sudo apt-get install nlohmann-json3-dev\nmacOS: brew install nlohmann-json\nvcpkg: vcpkg install nlohmann-json")
celladmix_find_dependency(Eigen3
  TARGETS Eigen3::Eigen
  PKG_CONFIG_NAME eigen3
  OUT_TARGET CELLADMIX_EIGEN_TARGET
  INSTALL_HINT "Ubuntu: sudo apt-get install libeigen3-dev\nmacOS: brew install eigen\nvcpkg: vcpkg install eigen3")
celladmix_find_dependency(Parquet
  TARGETS Parquet::parquet_shared Parquet::parquet_static Parquet::parquet
  PKG_CONFIG_NAME parquet
  OUT_TARGET CELLADMIX_PARQUET_TARGET
  INSTALL_HINT "Ubuntu: install libparquet-dev from the Apache Arrow apt repository\nmacOS: brew install apache-arrow\nvcpkg: vcpkg install 'arrow[parquet]'")
celladmix_find_dependency(Arrow
  TARGETS Arrow::arrow_shared Arrow::arrow_static Arrow::arrow
  PKG_CONFIG_NAME arrow
  OUT_TARGET CELLADMIX_ARROW_TARGET
  INSTALL_HINT "Ubuntu: install libarrow-dev from the Apache Arrow apt repository\nmacOS: brew install apache-arrow\nvcpkg: vcpkg install 'arrow[compute,csv,parquet]'")
celladmix_find_dependency(TIFF
  TARGETS TIFF::TIFF
  PKG_CONFIG_NAME libtiff-4
  OUT_TARGET CELLADMIX_TIFF_TARGET
  INSTALL_HINT "Ubuntu: sudo apt-get install libtiff-dev\nmacOS: brew install libtiff\nvcpkg: vcpkg install tiff")
celladmix_find_dependency(OpenJPEG
  TARGETS OpenJPEG::OpenJPEG OpenJPEG::openjp2 openjp2
  PKG_CONFIG_NAME libopenjp2
  PREFER_PKG_CONFIG
  OUT_TARGET CELLADMIX_OPENJPEG_TARGET
  INSTALL_HINT "Ubuntu: sudo apt-get install libopenjp2-7-dev\nmacOS: brew install openjpeg\nvcpkg: vcpkg install openjpeg")

add_library(celladmix_core
  src/clustering.cpp
  src/association.cpp
  src/generative.cpp
  src/bridge.cpp
  src/coherence.cpp
  src/count_removal.cpp
  src/domains.cpp
  src/graph.cpp
  src/input_store.cpp
  src/interface.cpp
  src/membrane.cpp
  src/ncv.cpp
  src/nmf_euclidean.cpp
  src/nmf_kl.cpp
  src/nmf_stability.cpp
  src/pipeline.cpp
  src/pipeline_common.cpp
  src/pipeline_store.cpp
  src/report_embedding.cpp
  src/cell_gene_counts.cpp
  src/run_scoring.cpp
  src/run_store.cpp
  src/run_stream.cpp
  src/simulation.cpp
  src/tabular.cpp
  src/tabular_mask.cpp
  src/workflow.cpp
  src/xenium.cpp
)

add_library(celladmix::core ALIAS celladmix_core)

# Position-independent code, so that the static library can be linked into
# shared modules (the Python extension, or another tool's).
set_target_properties(celladmix_core PROPERTIES
  POSITION_INDEPENDENT_CODE ON
  EXPORT_NAME core)

# Installed headers: the library's own under include/celladmix, the vendored
# header-only libraries under include/celladmix/vendor.
target_include_directories(celladmix_core PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/celladmix/vendor>)
target_link_libraries(celladmix_core PUBLIC
  ${CELLADMIX_ARROW_TARGET}
  ${CELLADMIX_PARQUET_TARGET}
  ${CELLADMIX_EIGEN_TARGET}
  ${CELLADMIX_NLOHMANN_JSON_TARGET}
  ${CELLADMIX_OPENJPEG_TARGET}
  ${CELLADMIX_TIFF_TARGET}
  ZLIB::ZLIB
  Threads::Threads)

if (CELLADMIX_INSTALL)
  include(CMakePackageConfigHelpers)
  set(CELLADMIX_INSTALL_CMAKEDIR "${CMAKE_INSTALL_LIBDIR}/cmake/celladmix")

  install(TARGETS celladmix_core
    EXPORT celladmixTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(DIRECTORY include/celladmix DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(DIRECTORY
      include/aarand include/irlba include/kmeans include/knncolle
      include/subpar include/umappp include/third_party
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/celladmix/vendor)
  install(FILES LICENSE THIRD_PARTY.md DESTINATION ${CMAKE_INSTALL_DATADIR}/doc/celladmix)

  install(EXPORT celladmixTargets
    NAMESPACE celladmix::
    FILE celladmixTargets.cmake
    DESTINATION ${CELLADMIX_INSTALL_CMAKEDIR})
  configure_package_config_file(
    cmake/celladmixConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/celladmixConfig.cmake"
    INSTALL_DESTINATION ${CELLADMIX_INSTALL_CMAKEDIR})
  # 0.x versions: a request for 0.1 accepts 0.1.y only.
  write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/celladmixConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMinorVersion)
  install(FILES
      "${CMAKE_CURRENT_BINARY_DIR}/celladmixConfig.cmake"
      "${CMAKE_CURRENT_BINARY_DIR}/celladmixConfigVersion.cmake"
      cmake/CellAdmixDependencies.cmake
    DESTINATION ${CELLADMIX_INSTALL_CMAKEDIR})
endif()

if (CELLADMIX_BUILD_PYTHON)
  find_package(pybind11 CONFIG REQUIRED)
  pybind11_add_module(_core python/src/celladmix/_core_bindings.cpp)
  target_link_libraries(_core PRIVATE celladmix_core)
  install(TARGETS _core LIBRARY DESTINATION celladmix)
endif()

if (CELLADMIX_BUILD_TESTS)
  add_executable(celladmix_core_tests
    tests/test_association.cpp
    tests/test_clustering.cpp
    tests/test_correction.cpp
    tests/test_count_removal.cpp
    tests/test_generative.cpp
    tests/test_generative_correction.cpp
    tests/test_generative_identity.cpp
    tests/test_generative_tally.cpp
    tests/test_main.cpp
    tests/test_position_stats.cpp
    tests/test_bridge.cpp
    tests/test_graph.cpp
    tests/test_membrane.cpp
    tests/test_ncv.cpp
    tests/test_parallel.cpp
    tests/test_nmf.cpp
    tests/test_nmf_stability.cpp
    tests/test_run_store.cpp
    tests/test_run_stream.cpp
    tests/test_simulation.cpp
    tests/test_source_rows.cpp
    tests/test_tabular.cpp
    tests/test_workflow.cpp
    tests/test_xenium.cpp
  )

  target_link_libraries(celladmix_core_tests PRIVATE celladmix_core)

  enable_testing()
  add_test(NAME celladmix_core_tests COMMAND celladmix_core_tests)

  # Install into a prefix inside the build tree, then configure, build and
  # run the consumer project tests/install_consumer against it.
  if (CELLADMIX_INSTALL)
    add_test(NAME celladmix_install_consumer
      COMMAND ${CMAKE_COMMAND}
        -DCELLADMIX_BINARY_DIR=${CMAKE_BINARY_DIR}
        -DCELLADMIX_CONSUMER_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/tests/install_consumer
        -DCELLADMIX_TEST_DIR=${CMAKE_BINARY_DIR}/install_consumer_test
        -DCELLADMIX_GENERATOR=${CMAKE_GENERATOR}
        -DCELLADMIX_BUILD_TYPE=$<CONFIG>
        "-DCELLADMIX_DEPENDENCY_PREFIX_PATH=${CMAKE_PREFIX_PATH}"
        -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/install_consumer/run_consumer_test.cmake)
  endif()
endif()

if (CELLADMIX_BUILD_BENCHMARKS)
  add_executable(xenium_load_bench
    benchmarks/xenium_load_bench.cpp
  )
  target_link_libraries(xenium_load_bench PRIVATE celladmix_core)
endif()
