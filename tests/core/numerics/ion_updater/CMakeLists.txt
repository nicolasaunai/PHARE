cmake_minimum_required (VERSION 3.20.1)

project(test-updater)

set(SOURCES test_updater.cpp)

add_executable(${PROJECT_NAME} ${SOURCES})

target_include_directories(${PROJECT_NAME} PRIVATE
  ${GTEST_INCLUDE_DIRS}
  )

target_link_libraries(${PROJECT_NAME} PRIVATE
  phare_core
  phare_simulator
  ${GTEST_LIBS})

add_no_mpi_phare_test(${PROJECT_NAME} ${CMAKE_CURRENT_BINARY_DIR})


set(target test-updater-physical-seam)
add_executable(${target} test_updater_physical_seam.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS})
target_link_libraries(${target} PRIVATE phare_core phare_simulator ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-updater-inflow-flux)
add_executable(${target} test_updater_inflow_flux.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS})
target_link_libraries(${target} PRIVATE phare_core phare_simulator ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})


# the inflow and outflow faces with the real updater: 4 faces x orders 1, 2, 3; patch layout;
# clean ghosts. planet: the ions it absorbs. births: the ions created by a source
foreach(name inflow-faces inflow-layout outflow-faces outflow-layout planet births)
  string(REPLACE "-" "_" file ${name})
  set(target test-updater-${name})
  add_executable(${target} test_updater_${file}.cpp)
  target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
  target_link_libraries(${target} PRIVATE phare_core phare_simulator ${GTEST_LIBS})
  add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})
endforeach()

# known gaps of the inflow face: right physics, red today, apart from the tests that must pass
set(target test-updater-inflow-known-gaps)
add_executable(${target} test_updater_inflow_known_gaps.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core phare_simulator ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})
if(TEST ${target}) # not registered with -DtestMPI=ON
  set_tests_properties(${target} PROPERTIES LABELS "inflow_known_gaps")
endif()
