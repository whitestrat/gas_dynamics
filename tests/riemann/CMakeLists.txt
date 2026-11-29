add_test(NAME riemann.toro
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/python/run_toro.py"
        exact --bin-dir "$<TARGET_FILE_DIR:riemann_problem>"
)
set_tests_properties(riemann.toro PROPERTIES TIMEOUT 120)
