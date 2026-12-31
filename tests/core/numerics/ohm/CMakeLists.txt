cmake_minimum_required (VERSION 3.20.1)

project(test-ohm)

set(SOURCES test_main.cpp)

add_executable(${PROJECT_NAME} ${SOURCES})

target_include_directories(${PROJECT_NAME} PRIVATE
  ${GTEST_INCLUDE_DIRS}
  )

target_link_libraries(${PROJECT_NAME} PRIVATE
  phare_core
  phare_initializer
  ${GTEST_LIBS})

add_custom_command(TARGET test-ohm
                   PRE_BUILD
                   COMMAND "PYTHONPATH=${PHARE_PYTHONPATH}" ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_ohm.py ${CMAKE_CURRENT_BINARY_DIR})

add_no_mpi_phare_test(${PROJECT_NAME} ${CMAKE_CURRENT_BINARY_DIR})


foreach(test planet_ohm ideal_term ohm_shared_nodes)
  string(REPLACE "_" "-" target "test-${test}")

  add_executable(${target} test_${test}.cpp)

  target_include_directories(${target} PRIVATE
    ${GTEST_INCLUDE_DIRS}
    )

  target_link_libraries(${target} PRIVATE
    phare_core
    phare_initializer
    ${GTEST_LIBS})

  add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})
endforeach()

# what this test looks for exists with fused multiply-adds only: ARM has them by default, x86 on demand.
# Not -march=native: ccache does not see the processor in it, and CI machines share their cache
if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
  target_compile_options(test-ohm-shared-nodes PRIVATE -march=x86-64-v3)
endif()
