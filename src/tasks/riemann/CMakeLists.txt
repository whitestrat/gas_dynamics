add_executable(riemann_problem main.cpp)
target_link_libraries(riemann_problem PRIVATE gd::riemann_exact gd_json)
set_target_properties(riemann_problem PROPERTIES
    CXX_EXTENSIONS OFF
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(riemann_problem PRIVATE -Wall -Wextra -Wpedantic)
endif()
