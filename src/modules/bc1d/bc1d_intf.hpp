#pragma once
#include "../../lib/data_struct.hpp"

namespace bc1d_intf{
    using boundary = int (*)(double*, W*, int, const double*, size_t);
    //Первый аргумент - узлы ячеек (вместе с фиктивными)
    constexpr const char* lb_func_name = "boundary_left";
    constexpr const char* rb_func_name = "boundary_right";
    
}