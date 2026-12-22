#pragma once

#include <string>

#include "../../lib/time_manager.hpp"
#include "../eos/eos_intf.hpp"
#include "../writers/writer_intf.hpp"

struct LagrangeBoundary {
    std::string type = "fixed_pressure";
    double pressure = 0.0;
};

struct LagrangeOptions {
    std::string energy = "nondivergent";
    double alpha = 0.5;
    std::string viscosity = "nothing";
    double nu1 = 0.3;
    double nu2 = 2.0;
};

class LagrangeSolver {
public:
    virtual ~LagrangeSolver() = default;

    // x и u заданы в узлах, rho и P заданы в ячейках
    virtual void init(vec x_0, vec rho_0, vec u_0, vec P_0, double CFL,
                      const EOS* eos, const LagrangeBoundary& bc_left,
                      const LagrangeBoundary& bc_right, Writer* writer,
                      TimeManager* tm, const LagrangeOptions& options) = 0;
    virtual void advance() = 0; //Заполняет значения на n+1 слое
    virtual void write_last() = 0;
};

namespace lagrange_schemes_intf {
    using Class = LagrangeSolver;
    constexpr const char* create_f_name = "create_lagrange_solver";
    constexpr const char* delete_f_name = "destroy_lagrange_solver";
}
