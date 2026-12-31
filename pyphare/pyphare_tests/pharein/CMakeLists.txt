cmake_minimum_required (VERSION 3.20.1)

project(test-pharein)


add_python3_test(test-pharein-simulation simulation_test.py ${PROJECT_SOURCE_DIR})
add_python3_test(test-pharein-boundary boundary_test.py ${PROJECT_SOURCE_DIR})
add_python3_test(test-pharein-boundary-checks boundary_checks_test.py ${PROJECT_SOURCE_DIR})
add_python3_test(test-pharein-boundary-layers boundary_layers_test.py ${PROJECT_SOURCE_DIR})
add_python3_test(test-pharein-external-field external_field_test.py ${PROJECT_SOURCE_DIR})
add_python3_test(test-pharein-planet planet_test.py ${PROJECT_SOURCE_DIR})
add_python3_test(test-pharein-ion-source ion_source_test.py ${PROJECT_SOURCE_DIR})
add_python3_test(test-pharein-hybrid-time-step hybrid_time_step_test.py ${PROJECT_SOURCE_DIR})

