cmake_minimum_required (VERSION 3.20.1)

project(test-boundary_condition)

set(SOURCES test_main.cpp)

add_executable(${PROJECT_NAME} ${SOURCES})

target_include_directories(${PROJECT_NAME} PRIVATE
  ${GTEST_INCLUDE_DIRS}
  )

target_link_libraries(${PROJECT_NAME} PRIVATE
  phare_core
  cppdict
  ${GTEST_LIBS})

add_no_mpi_phare_test(${PROJECT_NAME} ${CMAKE_CURRENT_BINARY_DIR})


foreach(suffix none neumann dirichlet symmetric antisymmetric
               div_free_transverse_neumann
               div_free_transverse_dirichlet
               boundary_factory)
  set(target test-field-bc-${suffix})
  add_executable(${target} test_field_boundary_conditions_${suffix}.cpp)
  target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
  target_link_libraries(${target} PRIVATE phare_core cppdict ${GTEST_LIBS})
  add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})
endforeach()


set(target test-particle-bc-inflow)
add_executable(${target} test_particle_boundary_conditions_inflow.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core cppdict ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-daughton-injection)
add_executable(${target} test_daughton_injection.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-particle-bc-daughton)
add_executable(${target} test_particle_boundary_conditions_daughton.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core cppdict ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-boundary-factory-hybrid-inflow)
add_executable(${target} test_boundary_factory_hybrid_inflow.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core cppdict ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-ballistic-advance)
add_executable(${target} test_ballistic_advance.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-open-face-ghost-state)
add_executable(${target} test_open_face_ghost_state.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-field-bc-open-face)
add_executable(${target} test_field_boundary_conditions_open_face.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core cppdict ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-particle-bc-open)
add_executable(${target} test_particle_boundary_conditions_open.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core cppdict ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-open-face-fit)
add_executable(${target} test_open_face_fit.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core cppdict ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-boundary-ramp)
add_executable(${target} test_ramp.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-open-face-domain)
add_executable(${target} test_open_face_domain.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core cppdict ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})




set(target test-open-face-alfven)
add_executable(${target} test_open_face_alfven.cpp)
target_include_directories(${target} PRIVATE ${GTEST_INCLUDE_DIRS} ${PHARE_PROJECT_DIR})
target_link_libraries(${target} PRIVATE phare_core cppdict ${GTEST_LIBS})
add_no_mpi_phare_test(${target} ${CMAKE_CURRENT_BINARY_DIR})
