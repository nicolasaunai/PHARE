cmake_minimum_required (VERSION 3.20.1)

project(test-mercury)

if(NOT ${PHARE_PROJECT_DIR} STREQUAL ${CMAKE_BINARY_DIR})
  file(GLOB PYFILES "*.py")
  file(COPY ${PYFILES} DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
endif()

# the decks and their helpers, without any run: no compiled module is needed
foreach(name python 2d 3d reconnection exosphere)
  add_no_mpi_python3_test(mercury_${name} test_mercury_${name}.py ${CMAKE_CURRENT_BINARY_DIR})
endforeach()
