if(NOT DEFINED Python3_EXECUTABLE AND "$ENV{VIRTUAL_ENV}" STREQUAL "" AND
   EXISTS "${PROJECT_SOURCE_DIR}/.venv/bin/python")
    set(Python3_EXECUTABLE "${PROJECT_SOURCE_DIR}/.venv/bin/python")
endif()
find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)

add_executable(test_riemann "${PROJECT_SOURCE_DIR}/src/tasks/test_riemann.cpp")
target_link_libraries(test_riemann PRIVATE gd_headers "${CMAKE_DL_LIBS}")
add_dependencies(test_riemann exact ideal_gas)
set_target_properties(test_riemann PROPERTIES BUILD_RPATH "$ORIGIN/../modules")
add_test(NAME riemann.flux COMMAND test_riemann)

function(add_series_test name program output timeout)
    add_test(NAME "${name}"
        COMMAND "${Python3_EXECUTABLE}" -B -u -c
            "import sys; from run_tests import run; sys.exit(run(sys.argv[3:], bin_dir=sys.argv[1], output=sys.argv[2]))"
            "$<TARGET_FILE_DIR:${program}>" "${output}" ${ARGN}
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
    )
    set_tests_properties("${name}" PROPERTIES
        TIMEOUT "${timeout}"
        ENVIRONMENT "PYTHONPATH=${PROJECT_SOURCE_DIR}/python:${PROJECT_SOURCE_DIR}/python/test"
    )
endfunction()

add_series_test(riemann.cli riemann_problem "${CMAKE_CURRENT_BINARY_DIR}/results" 30 1)
add_series_test(gas_dynamics.series gd1d "${PROJECT_SOURCE_DIR}/results" 1200)

add_custom_target(godunov_tests
    COMMAND "${CMAKE_CTEST_COMMAND}" --output-on-failure -R "^riemann[.]"
    WORKING_DIRECTORY "${CMAKE_BINARY_DIR}"
    DEPENDS riemann_problem test_riemann
    USES_TERMINAL VERBATIM
)
