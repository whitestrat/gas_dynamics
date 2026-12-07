#pragma once
#include <cstddef>
#include "lib/data_struct.hpp"   // W, F

class EOS;   // forward — реализация в modules/eos/eos_intf.hpp

// Интерфейс решателя Римана.
// Возвращает ТОЛЬКО потоки F на гранях при S=0 (фиксированная сетка).
class RiemannSolver {
public:
    virtual ~RiemannSolver() = default;

    // Обобщённая версия: wL[i] и wR[i] — левое/правое состояние
    // на грани i (после реконструкции или напрямую из ячеек).
    // result — потоки на тех же гранях при S=0.
    //
    // Все три структуры имеют ОДИНАКОВЫЙ N (= число граней).
    //  0 — успех
    //  1 — некоторые F[i] = NaN
    // -1 — некорректные аргументы (null, N==0, N не совпадают)
    virtual int flux_S0(const W* wL, const W* wR, F* result) const = 0;
};

namespace riemann_intf {
    using Class = RiemannSolver;
    using create_f = RiemannSolver* (*)(const EOS*, const double*, std::size_t);
    using delete_f = void (*)(RiemannSolver*);
    constexpr const char* create_f_name = "create_riemann_solver";
    constexpr const char* delete_f_name = "destroy_riemann_solver";
}