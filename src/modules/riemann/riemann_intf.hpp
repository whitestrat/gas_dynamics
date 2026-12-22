#pragma once
#include <cstddef>
#include <stdexcept>
#include "lib/data_struct.hpp"   // W, F

class EOS;   // в modules/eos/eos_intf.hpp

// CHECK: RIEMANN_FACTORY
// Записывает только потоки F на гранях при S=0
class RiemannSolver {
public:
    virtual ~RiemannSolver() = default;

    virtual void init(const EOS* eos, const double* params = nullptr, std::size_t n = 0) = 0;

    // Возвращает количество граней, на которых есть разрыв
    virtual std::size_t flux_S0(W wL, W wR, F result) const = 0;

    // Для каждого элемента берём своё значение S.
    virtual void primitive_S(W, W, const double*, W) const {
        throw std::logic_error("Решатель не вычисляет точное решение при заданном S");
    }
};

using create_solver_f = RiemannSolver* (*)();
using delete_solver_f = void (*)(RiemannSolver*);

namespace riemann_interface {
    using Class = RiemannSolver;
    constexpr const char* create_f_name = "create_riemann_solver";
    constexpr const char* delete_f_name = "destroy_riemann_solver";
}