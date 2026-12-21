cmake_minimum_required (VERSION 3.20.1)

project(test-hybrid_external_field)

if(NOT ${PHARE_PROJECT_DIR} STREQUAL ${CMAKE_BINARY_DIR})
  file(GLOB PYFILES "*.py")
  file(COPY ${PYFILES} DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
endif()

if(HighFive AND testMPI)

  ## These test use dump diagnostics so require HighFive!
  set(dir ${CMAKE_CURRENT_BINARY_DIR})

  # an inflow face in a non-uniform external field
  foreach(case cold refined mask restart)
    phare_mpi_python3_exec(11 2 hybrid_external_field_wind_2d_${case} inflow_wind_2d.py ${dir} --case ${case})
  endforeach()

  # particle noise around a dipole: two seeds, two numbers of particles per cell
  phare_mpi_python3_exec(11 4 hybrid_external_field_dipole_noise_2d dipole_noise_2d.py ${dir})
  phare_test_labels(hybrid_external_field_dipole_noise_2d nightly)
endif()
