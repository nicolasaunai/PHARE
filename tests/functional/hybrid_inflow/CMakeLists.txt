cmake_minimum_required (VERSION 3.20.1)

project(test-hybrid_inflow)

if(NOT ${PHARE_PROJECT_DIR} STREQUAL ${CMAKE_BINARY_DIR})
  file(GLOB PYFILES "*.py")
  file(COPY ${PYFILES} DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
endif()

add_no_mpi_python3_test(hybrid_inflow_common test_inflow_common.py ${CMAKE_CURRENT_BINARY_DIR})

if(HighFive AND testMPI)

  ## These test use dump diagnostics so require HighFive!
  set(dir ${CMAKE_CURRENT_BINARY_DIR})

  # steady wind next to the face: x-lower at order 1 (the reference), then the variants
  phare_mpi_python3_exec(11 4 hybrid_inflow_steady_2d inflow_steady_2d.py ${dir})
  phare_mpi_python3_exec(11 4 hybrid_inflow_steady_2d_o2 inflow_steady_2d.py ${dir} --order 2)
  phare_mpi_python3_exec(11 4 hybrid_inflow_steady_2d_o3 inflow_steady_2d.py ${dir} --order 3)
  phare_mpi_python3_exec(11 4 hybrid_inflow_steady_2d_ylower inflow_steady_2d.py ${dir} --face ylower)
  phare_mpi_python3_exec(11 4 hybrid_inflow_steady_2d_ylower_o2 inflow_steady_2d.py ${dir} --face ylower --order 2)
  phare_mpi_python3_exec(11 4 hybrid_inflow_steady_2d_ylower_o3 inflow_steady_2d.py ${dir} --face ylower --order 3)
  phare_mpi_python3_exec(11 4 hybrid_inflow_steady_2d_oblique inflow_steady_2d.py ${dir} --oblique --final-time 0.6)
  phare_mpi_python3_exec(11 4 hybrid_inflow_steady_2d_lb inflow_steady_2d.py ${dir} --lb)
  phare_mpi_python3_exec(11 4 hybrid_inflow_steady_2d_no_seed inflow_steady_2d.py ${dir} --no-seed)

  # particle budget of a closed box (2 thermal-source faces), long run, restart
  phare_mpi_python3_exec(11 4 hybrid_inflow_budget_2d inflow_budget_2d.py ${dir})
  phare_mpi_python3_exec(11 4 hybrid_inflow_long_2d inflow_budget_2d.py ${dir} --long)
  phare_mpi_python3_exec(11 4 hybrid_inflow_restart_2d inflow_restart_2d.py ${dir})
  phare_mpi_python3_exec(11 4 hybrid_inflow_restart_2d_periodic inflow_restart_2d.py ${dir} --periodic)
  phare_mpi_python3_exec(11 4 hybrid_inflow_restart_2d_functions inflow_restart_2d.py ${dir} --functions)
  phare_mpi_python3_exec(11 4 hybrid_inflow_restart_2d_functions_o2 inflow_restart_2d.py ${dir} --functions --order 2)
  phare_mpi_python3_exec(11 4 hybrid_inflow_restart_2d_functions_o3 inflow_restart_2d.py ${dir} --functions --order 3)

  # a refined level (level 1) touching the face: tagging, then a static box
  phare_mpi_python3_exec(11 4 hybrid_inflow_amr_2d inflow_amr_2d.py ${dir})
  phare_mpi_python3_exec(11 4 hybrid_inflow_amr_2d_static inflow_amr_2d.py ${dir} --static)

  # a face given as functions: n(y), Bz(y) along the face, a density pulse in time, with level 1
  # and with the mask layer
  foreach(case yprofile pulse amr mask mask_amr)
    phare_mpi_python3_exec(11 4 hybrid_inflow_profile_2d_${case} inflow_profile_2d.py ${dir} --case ${case})
  endforeach()
  phare_mpi_python3_exec(11 4 hybrid_inflow_profile_2d_yprofile_o2 inflow_profile_2d.py ${dir} --case yprofile --order 2)
  phare_mpi_python3_exec(11 4 hybrid_inflow_profile_2d_yprofile_o3 inflow_profile_2d.py ${dir} --case yprofile --order 3)

  # known gaps: right physics, red today
  phare_mpi_python3_exec(11 4 hybrid_inflow_known_gaps_corner inflow_known_gaps_2d.py ${dir} --case corner)
  phare_test_labels(hybrid_inflow_known_gaps_corner inflow_known_gaps)
endif()
