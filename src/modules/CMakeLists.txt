add_custom_target(gd_modules)

function(add_gd_module name source)
    add_library(${name} SHARED ${source})
    target_link_libraries(${name} PRIVATE gd_headers)
    set_target_properties(${name} PROPERTIES PREFIX "")
    add_dependencies(gd_modules ${name})
endfunction()

add_gd_module(ideal_gas eos/ideal_gas.cpp)
add_gd_module(exact riemann/exact.cpp)
add_gd_module(zero_gradient bc1d/zero_gradient.cpp)
add_gd_module(periodic bc1d/pereodic.cpp)
add_gd_module(wall bc1d/wall.cpp)
add_gd_module(write_csv writers/write_csv.cpp)

add_gd_module(godunov schemes1d/godunov.cpp)
add_gd_module(godunov_kolgan schemes1d/godunov_kolgan.cpp)
add_gd_module(gkr schemes1d/GKR.cpp)
add_gd_module(eno schemes1d/ENO.cpp)

add_gd_module(roe riemann/roe.cpp)
add_gd_module(osher riemann/osher.cpp)
add_gd_module(hll riemann/hll.cpp)
add_gd_module(hllc riemann/hllc.cpp)

# add_gd_module(maccormack schemes1d/MacCormack.cpp)
# add_gd_module(ugoloc transfer_schemes/ugoloc.cpp)
