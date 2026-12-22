#include <string>
#include <unordered_map>

#pragma once

#include "../../lib/time_manager.hpp"
#include "../bc1d/bc1d_intf.hpp"
#include "../writers/writer_intf.hpp"


class Solver{
    size_t order;
protected:
    explicit Solver(std::size_t order) : order(order) {}
public:
    virtual ~Solver() = default;

    size_t get_order() const {
        return order;
    }

    virtual void init(vec x_0, vec u_0, double a, double CFL,
        BC1d* _bc_left, BC1d* _bc_right, Writer* _writer, TimeManager* _tm,
        std::unordered_map<std::string, std::string>& options) = 0;
    virtual const vec& values() const = 0;
    virtual void advance() = 0; //Заполняет значения на n+1 слое
};

namespace solver_intf{
    using Class = Solver;
    constexpr const char* create_f_name = "create_transfer_solver";
    constexpr const char* delete_f_name = "destroy_transfer_solver";    
};