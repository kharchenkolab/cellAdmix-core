# CTest driver (test celladmix_install_consumer): install the core from the
# build tree into a prefix inside the build tree, then configure, build and
# run tests/install_consumer against that prefix.
#
# Variables: CELLADMIX_BINARY_DIR, CELLADMIX_CONSUMER_SOURCE_DIR,
# CELLADMIX_TEST_DIR, CELLADMIX_GENERATOR, CELLADMIX_BUILD_TYPE,
# CELLADMIX_DEPENDENCY_PREFIX_PATH (the CMAKE_PREFIX_PATH of the core build).

function(run_step)
  execute_process(COMMAND ${ARGV} RESULT_VARIABLE result)
  if(NOT result EQUAL 0)
    string(REPLACE ";" " " command "${ARGV}")
    message(FATAL_ERROR "failed (${result}): ${command}")
  endif()
endfunction()

if(NOT CELLADMIX_BUILD_TYPE)
  set(CELLADMIX_BUILD_TYPE Release)
endif()
set(prefix "${CELLADMIX_TEST_DIR}/prefix")
set(build "${CELLADMIX_TEST_DIR}/build")
file(REMOVE_RECURSE "${prefix}" "${build}")

run_step("${CMAKE_COMMAND}" --install "${CELLADMIX_BINARY_DIR}" --prefix "${prefix}"
  --config "${CELLADMIX_BUILD_TYPE}")
set(prefix_path "${prefix}")
if(CELLADMIX_DEPENDENCY_PREFIX_PATH)
  list(APPEND prefix_path ${CELLADMIX_DEPENDENCY_PREFIX_PATH})
endif()
string(REPLACE ";" "\;" prefix_path "${prefix_path}")
run_step("${CMAKE_COMMAND}" -S "${CELLADMIX_CONSUMER_SOURCE_DIR}" -B "${build}"
  -G "${CELLADMIX_GENERATOR}" "-DCMAKE_PREFIX_PATH=${prefix_path}"
  "-DCMAKE_BUILD_TYPE=${CELLADMIX_BUILD_TYPE}")
run_step("${CMAKE_COMMAND}" --build "${build}" --config "${CELLADMIX_BUILD_TYPE}")
find_program(consumer celladmix_install_consumer
  PATHS "${build}" "${build}/${CELLADMIX_BUILD_TYPE}" NO_DEFAULT_PATH)
if(NOT consumer)
  message(FATAL_ERROR "the consumer executable was not built in ${build}")
endif()
run_step("${consumer}")
