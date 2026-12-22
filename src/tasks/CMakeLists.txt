add_executable(riemann_problem riemann_problem.cpp)
target_link_libraries(riemann_problem PRIVATE gd_headers "${CMAKE_DL_LIBS}")
add_dependencies(riemann_problem ideal_gas exact write_csv)
set_target_properties(riemann_problem PROPERTIES BUILD_RPATH "$ORIGIN/../modules")

add_executable(gd1d gd1d.cpp)
target_link_libraries(gd1d PRIVATE gd_headers "${CMAKE_DL_LIBS}")
add_dependencies(gd1d gd_modules)
set_target_properties(gd1d PROPERTIES BUILD_RPATH "$ORIGIN/../modules")

add_executable(transfer transfer.cpp)
target_link_libraries(transfer PRIVATE gd_headers "${CMAKE_DL_LIBS}")
add_dependencies(transfer ugoloc lax_friedrichs lax_wendroff beam_warming tvd zero_gradient periodic wall write_csv)
set_target_properties(transfer PROPERTIES BUILD_RPATH "$ORIGIN/../modules")

add_executable(cross_test cross_test.cpp)
target_link_libraries(cross_test PRIVATE gd_headers "${CMAKE_DL_LIBS}")
add_dependencies(cross_test cross ideal_gas write_csv)
set_target_properties(cross_test PROPERTIES BUILD_RPATH "$ORIGIN/../modules")
