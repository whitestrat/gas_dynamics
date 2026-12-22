if(NOT DEFINED Python3_EXECUTABLE AND "$ENV{VIRTUAL_ENV}" STREQUAL "" AND
   EXISTS "${PROJECT_SOURCE_DIR}/.venv/bin/python")
    set(Python3_EXECUTABLE "${PROJECT_SOURCE_DIR}/.venv/bin/python")
endif()
find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)

function(add_series_test name program output timeout)
    add_test(NAME "${name}"
        COMMAND "${Python3_EXECUTABLE}" -B -u "${CMAKE_CURRENT_SOURCE_DIR}/run_tests.py"
            --bin-dir "$<TARGET_FILE_DIR:${program}>" --output "${output}" ${ARGN}
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
    )
    set_tests_properties("${name}" PROPERTIES
        TIMEOUT "${timeout}"
    )
endfunction()

add_series_test(riemann.cli riemann_problem "${CMAKE_CURRENT_BINARY_DIR}/results" 30 1)
add_series_test(gas_dynamics.series gd1d "${PROJECT_SOURCE_DIR}/results" 1200)
