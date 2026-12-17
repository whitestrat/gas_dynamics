#pragma once
#include <cstddef>
#include "lib/data_struct.hpp"   // W, F

class EOS;   // в modules/eos/eos_intf.hpp

// Возвращает только потоки F на гранях при S=0
class RiemannSolver {
public:
    virtual ~RiemannSolver() = default;

    virtual int flux_S0(W wL, W wR, F result) const = 0;
};

namespace riemann_intf {
    using Class = RiemannSolver;
    using create_f = RiemannSolver* (*)(const EOS*, const double*, std::size_t);
    using delete_f = void (*)(RiemannSolver*);
    constexpr const char* create_f_name = "create_riemann_solver";
    constexpr const char* delete_f_name = "destroy_riemann_solver";
}