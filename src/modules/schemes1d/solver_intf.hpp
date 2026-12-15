#pragma once
#include "../../lib/data_struct.hpp"
#include "../../lib/time_manager.hpp"
#include "../bc1d/bc1d_intf.hpp"
#include "../eos/eos_intf.hpp"
#include "../riemann/riemann_intf.hpp"
#include "../writers/writer_intf.hpp"

struct StepTimes {
    double setup = 0.0;
    double reconstruction = 0.0;
    double predictor = 0.0;
    double riemann = 0.0;
    double update = 0.0;
};

class Solver {
public:
    std::size_t order = 0;
    std::size_t steps = 0;
    std::size_t fallbacks = 0;
    StepTimes total_ms;
    virtual ~Solver() = default;
    virtual void init(Mesh mesh, W state, EOS* eos, RiemannSolver* riemann,
                      BC1d* left, BC1d* right, Writer* writer, TimeManager* time) = 0;
    virtual void advance(double CFL) = 0;

protected:
    void record_step(Writer* writer, TimeManager* tm, std::size_t cells,
                     const std::vector<WriterColumn>& layer, const StepTimes& times) {
        ++steps;
        total_ms.setup += times.setup;
        total_ms.reconstruction += times.reconstruction;
        total_ms.predictor += times.predictor;
        total_ms.riemann += times.riemann;
        total_ms.update += times.update;
        if (tm->should_write()) {
            writer->remember(tm->time(), {
                {"step_setup_time", times.setup},
                {"reconstruct_time", times.reconstruction},
                {"predictor_time", times.predictor},
                {"riem_time", times.riemann},
                {"update_time", times.update},
            });
            writer->write_layer(cells, layer);
        }
    }
};

namespace solver_intf {
    using Class = Solver;
    constexpr const char* create_f_name = "create_solver";
    constexpr const char* delete_f_name = "destroy_solver";
}
