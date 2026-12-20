add_executable(riemann_problem riemann_problem.cpp)

add_executable(gd1d gd1d.cpp)
target_link_libraries(gd1d PRIVATE gd_headers "${CMAKE_DL_LIBS}")
add_dependencies(gd1d gd_modules)
set_target_properties(gd1d PROPERTIES BUILD_RPATH "$ORIGIN/../modules")

add_executable(godunov_reference reference/exact_reference.cpp)
