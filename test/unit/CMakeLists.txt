# self-checking unit tests, run with ctest
# keep test executables in the build tree (not in <source>/bin)
set(EXECUTABLE_OUTPUT_PATH ${CMAKE_CURRENT_BINARY_DIR})

set(UNIT_TESTS
  test_geocentric
  test_dispersion
  test_fmst
  test_lsmr
  test_smoothing
)

# targets are prefixed with unit_ (test_fmst etc. already exist as examples)
foreach(t ${UNIT_TESTS})
  add_executable(unit_${t} ${CMAKE_CURRENT_SOURCE_DIR}/${t}.cpp)
  target_link_libraries(unit_${t} SWD gravity share OpenMP::OpenMP_CXX)
  add_test(NAME ${t} COMMAND unit_${t} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(${t} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2" TIMEOUT 600)
endforeach()
