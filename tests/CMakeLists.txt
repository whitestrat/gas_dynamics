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

add_test(NAME riemann.cli
    COMMAND "${Python3_EXECUTABLE}" -B "${PROJECT_SOURCE_DIR}/python/run_tests.py"
        1 --bin-dir "$<TARGET_FILE_DIR:riemann_problem>"
          --results-dir "${CMAKE_CURRENT_BINARY_DIR}/results"
)
set_tests_properties(riemann.cli PROPERTIES TIMEOUT 30)

add_custom_target(godunov_tests
    COMMAND "${CMAKE_CTEST_COMMAND}" --output-on-failure -R "^riemann[.]"
    WORKING_DIRECTORY "${CMAKE_BINARY_DIR}"
    DEPENDS riemann_problem test_riemann
    USES_TERMINAL VERBATIM
)
