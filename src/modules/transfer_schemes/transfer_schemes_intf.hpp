#pragma once

#include <algorithm>
#include <cmath>
#include <ctime>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "../../lib/time_manager.hpp"
#include "../bc1d/bc1d_intf.hpp"
#include "../writers/writer_intf.hpp"

class Solver{
    size_t order;

    size_t steps = 0;
    std::clock_t ticks = 0;

    double previous_tv = 0.0;
    double tv_growth = 0.0;

protected:
    explicit Solver(size_t order) : order(order) {}

    // Периодическое замыкание. Фиктивные ячейки в сумму не входят.
    double total_variation(const vec& u) const {

        size_t last = u.size() - order - 1;

        double tv = std::abs(u[order] - u[last]);

        for(size_t i = order; i < last; i++){
            tv += std::abs(u[i+1] - u[i]);
        }

        return tv;
    }

    void init_statistics(const vec& u){

        steps = 0;
        ticks = 0;

        previous_tv = total_variation(u);
        tv_growth = -std::numeric_limits<double>::infinity();
    }

    void update_statistics(const vec& u, std::clock_t step_ticks){

        ticks += step_ticks;
        steps++;

        double tv = total_variation(u);

        tv_growth = std::max(tv_growth, tv - previous_tv);

        previous_tv = tv;
    }

public:
    virtual ~Solver() = default;

    size_t get_order() const {
        return order;
    }

    virtual void init(
        vec x_0, vec u_0, double a, double CFL,
        BC1d* _bc_left, BC1d* _bc_right,
        Writer* _writer, TimeManager* _tm,
        std::unordered_map<std::string, std::string>& options
    ) = 0;

    virtual void advance() = 0;

    void write_statistics(Writer* writer) const {

        writer->write_constants({
            {"cpu_s", (double)ticks / CLOCKS_PER_SEC},
            {"steps", (double)steps},
            {"TV_growth", steps == 0 ? 0.0 : tv_growth}
        });
    }
};

namespace solver_intf{
    using Class = Solver;
    constexpr const char* create_f_name = "create_solver";
    constexpr const char* delete_f_name = "destroy_solver";
}