cmake_minimum_required (VERSION 3.20.1)

project(test-hybrid_outflow)

if(NOT ${PHARE_PROJECT_DIR} STREQUAL ${CMAKE_BINARY_DIR})
  file(GLOB PYFILES "*.py")
  file(COPY ${PYFILES} DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
endif()

if(HighFive AND testMPI)

  ## These test use dump diagnostics so require HighFive!
  set(dir ${CMAKE_CURRENT_BINARY_DIR})

  # a box at rest drains through 2 outflow faces: particle count and face nodes
  phare_mpi_python3_exec(11 4 hybrid_outflow_drain_2d outflow_drain_2d.py ${dir})
  # restart with outflow faces and a damping layer
  phare_mpi_python3_exec(11 4 hybrid_outflow_restart_2d outflow_restart_2d.py ${dir})
endif()
