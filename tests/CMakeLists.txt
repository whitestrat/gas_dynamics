add_executable(test_riemann "${PROJECT_SOURCE_DIR}/src/tasks/test_riemann.cpp")
target_link_libraries(test_riemann PRIVATE gd_headers ${CMAKE_DL_LIBS})
set_target_properties(test_riemann PROPERTIES BUILD_RPATH "$ORIGIN/../modules")
add_dependencies(test_riemann ideal_gas exact)
add_test(NAME riemann.flux COMMAND test_riemann)

add_executable(godunov_reference godunov/exact_reference.cpp)
target_include_directories(godunov_reference PRIVATE godunov/reference)

find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
add_custom_target(godunov_tests
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/python/run_godunov_tests.py"
        all --bin-dir "$<TARGET_FILE_DIR:gd1d>"
    DEPENDS gd1d godunov_reference
    USES_TERMINAL VERBATIM
)
