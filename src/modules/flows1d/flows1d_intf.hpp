#pragma once
#include "../../lib/data_struct.hpp"
#include "../eos/eos_intf.hpp"
#include "../riemann/riemann_intf.hpp"

namespace flows1d_intf{
    using flows_func = int (*)(const double*, const W*, F*, RiemannSolver*, EOS*, double dt);
    //Первый аргумент - узлы ячеек (вместе с фиктивными)
    constexpr const char* flows_func_name = "flows";

    using order_func = int (*)();
    constexpr const char* order = "order";
}