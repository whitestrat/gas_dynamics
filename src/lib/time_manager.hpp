#pragma once
#include "data_struct.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>

class NumericalBreakdown : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

class TimeManager {
    double t = 0.0;
    double t_end = 0.0;
    bool _should_write = false;
    bool out_by_time = false;
    std::size_t step_interval = 1;
    std::size_t step_counter = 0;
    double time_interval = 0.0;
    double next_output = 0.0;

public:
    void init(double end, double interval) {
        if (!std::isfinite(end) || end <= 0.0 || !std::isfinite(interval) || interval <= 0.0) {
            throw std::invalid_argument("Время расчёта и интервал записи должны быть положительными.");
        }
        t_end = end;
        time_interval = interval;
        next_output = interval;
        out_by_time = true;
    }

    void init(double end, std::size_t interval) {
        if (!std::isfinite(end) || end <= 0.0 || interval == 0) {
            throw std::invalid_argument("Время расчёта и интервал записи должны быть положительными.");
        }
        t_end = end;
        step_interval = interval;
        out_by_time = false;
    }

    double dt(W w, const vec& a, Mesh mesh, double CFL) {
        double cfl_dt = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < w.N; ++i) {
            const double speed = std::abs(w.u[i]) + a[i];
            const double cell_dt = (mesh.x[i + 1] - mesh.x[i]) / speed;
            cfl_dt = std::min(cfl_dt, cell_dt);
        }
        cfl_dt *= CFL;

        double next = t_end;
        if (out_by_time) {
            next = std::min(next, next_output);
        }

        const bool reached_output = cfl_dt >= next - t || t + cfl_dt >= next;
        double advance = cfl_dt;
        if (reached_output) {
            advance = next - t;
        }
        if (!std::isfinite(advance) || advance <= 0.0 || t + advance <= t) {
            throw NumericalBreakdown("Недопустимый шаг по времени.");
        }

        if (reached_output) {
            t = next;
            _should_write = true;
            if (out_by_time && t == next_output) {
                next_output += time_interval;
            }
        } else {
            t += advance;
        }
        if (!out_by_time && ++step_counter == step_interval) {
            step_counter = 0;
            _should_write = true;
        }
        return advance;
    }

    bool continue_calc() const { return t < t_end; }
    double time() const { return t; }

    bool should_write() {
        const bool write = _should_write;
        _should_write = false;
        return write;
    }

    auto now() const { return std::chrono::steady_clock::now(); }

    template<typename D>
    double to_ms(D diff) const {
        return std::chrono::duration<double, std::milli>(diff).count();
    }
};
