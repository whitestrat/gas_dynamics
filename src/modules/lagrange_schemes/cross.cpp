#include "lagrange_schemes_intf.hpp"
#include "lib/data_init.hpp"
#include "lib/latter_viscosity.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace {

class CrossSolver : public LagrangeSolver {
    const EOS* eos = nullptr;
    Writer* writer = nullptr;
    TimeManager* tm = nullptr;
    LagrangeBoundary bc_left, bc_right;
    LagrangeOptions options;

    std::size_t N = 0;
    double gamma = 0.0, CFL = 0.0, tau = 0.0;
    double P_left = 0.0, P_right = 0.0;
    double initial_energy = 0.0, boundary_work = 0.0;
    double written_time = -1.0, step_time = 0.0;

    vec x, u, V, rho, e, P, a, omega;
    vec x_new, u_new, V_new, rho_new, e_new, P_new, a_new, omega_new;
    vec mass, node_mass, u_move, P_eff, P_iter, energy_flux;
    vec centers, u_cell, rho_u, rho_E;

public:
    void init(vec x_0, vec rho_0, vec u_0, vec P_0, double _CFL,
              const EOS* _eos, const LagrangeBoundary& _bc_left,
              const LagrangeBoundary& _bc_right, Writer* _writer,
              TimeManager* _tm, const LagrangeOptions& _options) override {
        if (!_eos || !_writer || !_tm) {
            throw std::invalid_argument("CrossSolver:: empty eos/writer/time manager");
        }
        if (rho_0.empty() || P_0.size() != rho_0.size() ||
            x_0.size() != rho_0.size() + 1 || u_0.size() != x_0.size()) {
            throw std::invalid_argument("CrossSolver:: mesh and states different size");
        }
        if (!std::isfinite(_CFL) || _CFL <= 0.0 || _CFL > 1.0) {
            throw std::invalid_argument("CrossSolver:: invalid CFL");
        }
        check_boundary(_bc_left);
        check_boundary(_bc_right);
        check_options(_options);

        eos = _eos;
        writer = _writer;
        tm = _tm;
        bc_left = _bc_left;
        bc_right = _bc_right;
        options = _options;
        CFL = _CFL;
        gamma = eos->gamma();
        if (!std::isfinite(gamma) || gamma <= 1.0) {
            throw std::invalid_argument("CrossSolver:: invalid gamma");
        }

        const auto start = tm->now();
        N = rho_0.size();
        x = std::move(x_0);
        u = std::move(u_0);
        rho = std::move(rho_0);
        P = std::move(P_0);
        init_mass(x, rho, mass, node_mass);

        for (std::size_t i = 0; i <= N; ++i) {
            if (!std::isfinite(u[i])) {
                calc_error("invalid initial u", i);
            }
        }
        if (bc_left.type == "wall") {
            u.front() = 0.0;
        }
        if (bc_right.type == "wall") {
            u.back() = 0.0;
        }

        x_new.resize(N + 1);
        u_new.resize(N + 1);
        V_new.resize(N);
        rho_new.resize(N);
        e_new.resize(N);
        P_new.resize(N);
        a_new.resize(N);
        omega_new.resize(N);
        u_move.resize(N + 1);
        P_eff.resize(N);
        P_iter.resize(N);
        energy_flux.resize(N + 1);
        centers.resize(N);
        u_cell.resize(N);
        rho_u.assign(N, 0.0);
        rho_E.resize(N);

        V.resize(N);
        e.resize(N);
        a.resize(N);
        omega.assign(N, 0.0);
        for (std::size_t i = 0; i < N; ++i) {
            V[i] = 1.0 / rho[i];
        }

        fill_cell_velocity(u);
        W w{rho.data(), u_cell.data(), P.data(), N};
        eos->internal_energy(w, e.data());
        eos->sound_speed(w, a.data());
        tau = tau_n_plus1(x, a);

        initial_energy = total_energy();
        boundary_work = 0.0;
        written_time = -1.0;
        writer->write_constants({{"gamma", gamma}, {"CFL", CFL},
                                 {"mass", std::accumulate(mass.begin(), mass.end(), 0.0)}});
        fill_centers();
        writer->write_space(N, {{"x_initial", centers.data(), N}, {"cell_mass", mass.data(), N}});
        step_time = tm->to_ms(tm->now() - start);
        write_last();
    }

    void advance() override {
        if (!tm) {
            throw std::logic_error("CrossSolver:: advance before init");
        }

        const auto start = tm->now();
        TimeManager time_new;
        double dt = tau;
        bool accepted = false;

        // При пересечении узлов или несходимости повторяем шаг с половиной dt
        for (int attempt = 0; attempt <= 20; ++attempt) {
            time_new = *tm;
            dt = time_new.choose_dt(dt);
            if (!std::isfinite(dt) || dt <= 0.0 || time_new.time() <= tm->time()) {
                throw std::runtime_error("CrossSolver:: invalid time step");
            }
            if (options.energy == "weighted") {
                accepted = weighted_step(dt);
            } else {
                accepted = cross_step(dt);
            }
            if (accepted) {
                break;
            }
            dt *= 0.5;
        }

        if (!accepted) {
            throw std::runtime_error("CrossSolver:: no valid layer after step reduction, t = " +
                                     std::to_string(tm->time()));
        }

        // Шаг 6 — шаг Куранта для следующего слоя
        const double tau_new = tau_n_plus1(x_new, a_new);
        add_boundary_work(dt);

        x.swap(x_new);
        u.swap(u_new);
        V.swap(V_new);
        rho.swap(rho_new);
        e.swap(e_new);
        P.swap(P_new);
        a.swap(a_new);
        omega.swap(omega_new);
        tau = tau_new;
        *tm = time_new;

        step_time = tm->to_ms(tm->now() - start);
        if (tm->should_write()) {
            write_last();
        }
    }

    void write_last() override {
        if (!tm) {
            throw std::logic_error("CrossSolver:: write before init");
        }
        if (tm->time() == written_time) {
            return;
        }

        fill_centers();
        fill_cell_velocity(u);
        const double energy = total_energy();

        writer->remember(tm->time(), {{"step_time", step_time}, {"total_energy", energy},
                                      {"boundary_work", boundary_work},
                                      {"energy_balance", energy - initial_energy - boundary_work}});
        writer->write_layer(N, {{"x", centers.data(), N},
                                {"x_left", x.data(), N}, {"x_right", x.data() + 1, N},
                                {"density", rho.data(), N}, {"velocity", u_cell.data(), N},
                                {"velocity_left", u.data(), N}, {"velocity_right", u.data() + 1, N},
                                {"pressure", P.data(), N}, {"internal_energy", e.data(), N},
                                {"viscosity", omega.data(), N}, {"sound_speed", a.data(), N}});
        written_time = tm->time();
    }

private:
    // CHECK: CROSS_STEP
    bool cross_step(double dt) {
        const bool weighted = options.energy == "weighted";

        // Шаг 1 — скорость узлов
        set_effective_pressure();
        u_n_plus1(dt);

        // Шаг 2 — координаты узлов
        x_n_plus1(dt, weighted);

        // Шаг 3 — удельный объем и плотность
        if (!V_n_plus1()) {
            return false;
        }
        rho_n_plus1();

        // Шаг 4 — внутренняя энергия и давление
        if (weighted) {
            epsilon_weighted(dt);
        } else if (options.energy == "divergent") {
            epsilon_divergent(dt);
        } else {
            epsilon_n_plus1();
        }
        p_n_plus1();

        // Шаг 5 — скорость звука и вязкость нового слоя
        c_n_plus1();
        omega_n_plus1();
        return true;
    }

    void set_effective_pressure() {
        for (std::size_t i = 0; i < N; ++i) {
            P_eff[i] = P[i] + omega[i];
            if (options.energy == "weighted") {
                P_eff[i] = (1.0 - options.alpha) * P_eff[i] + options.alpha * P_iter[i];
            }
        }
        P_left = P_eff.front();
        P_right = P_eff.back();
        if (bc_left.type == "fixed_pressure") {
            P_left = bc_left.pressure;
        }
        if (bc_right.type == "fixed_pressure") {
            P_right = bc_right.pressure;
        }
    }

    void u_n_plus1(double dt) {
        u_new.front() = 0.0;
        if (bc_left.type != "wall") {
            u_new.front() = u.front() - dt * (P_eff.front() - P_left) / node_mass.front();
        }
        for (std::size_t i = 1; i < N; ++i) {
            u_new[i] = u[i] - dt * (P_eff[i] - P_eff[i - 1]) / node_mass[i];
        }
        u_new.back() = 0.0;
        if (bc_right.type != "wall") {
            u_new.back() = u.back() - dt * (P_right - P_eff.back()) / node_mass.back();
        }
    }

    void x_n_plus1(double dt, bool average_u) {
        for (std::size_t i = 0; i <= N; ++i) {
            u_move[i] = u_new[i];
            if (average_u) {
                u_move[i] = 0.5 * (u[i] + u_new[i]);
            }
            x_new[i] = x[i] + dt * u_move[i];
            if (!std::isfinite(x_new[i]) || !std::isfinite(u_new[i])) {
                calc_error("destruction x/u", i);
            }
        }
    }

    bool V_n_plus1() {
        for (std::size_t i = 0; i < N; ++i) {
            V_new[i] = (x_new[i + 1] - x_new[i]) / mass[i];
            if (!std::isfinite(V_new[i])) {
                calc_error("destruction V", i);
            }
            if (V_new[i] <= 0.0) {
                return false;
            }
        }
        return true;
    }

    void rho_n_plus1() {
        for (std::size_t i = 0; i < N; ++i) {
            rho_new[i] = 1.0 / V_new[i];
            if (!std::isfinite(rho_new[i]) || rho_new[i] <= 0.0) {
                calc_error("destruction rho", i);
            }
        }
    }

    // CHECK: CROSS_ENERGY
    // Недивергентная форма из расчета на Python
    void epsilon_n_plus1() {
        for (std::size_t i = 0; i < N; ++i) {
            const double dV = V_new[i] - V[i];
            const double denominator = 1.0 + 0.5 * (gamma - 1.0) * dV / V_new[i];
            if (!std::isfinite(denominator) || denominator <= 0.0) {
                calc_error("destruction energy denominator", i);
            }
            e_new[i] = (e[i] - (0.5 * P[i] + omega[i]) * dV) / denominator;
        }
    }

    // Дивергентная форма через поток полной энергии
    void epsilon_divergent(double dt) {
        energy_flux.front() = P_left * u_new.front();
        for (std::size_t i = 1; i < N; ++i) {
            energy_flux[i] = 0.5 * (P_eff[i - 1] + P_eff[i]) * u_new[i];
        }
        energy_flux.back() = P_right * u_new.back();

        for (std::size_t i = 0; i < N; ++i) {
            const double E = e[i] + kinetic_energy(u, i);
            const double E_new = E - dt * (energy_flux[i + 1] - energy_flux[i]) / mass[i];
            e_new[i] = E_new - kinetic_energy(u_new, i);
        }
    }

    // В уравнениях движения и энергии используется один и тот же P_eff
    void epsilon_weighted(double dt) {
        for (std::size_t i = 0; i < N; ++i) {
            const double dV = dt * (u_move[i + 1] - u_move[i]) / mass[i];
            e_new[i] = e[i] - P_eff[i] * dV;
        }
    }

    bool weighted_step(double dt) {
        for (std::size_t i = 0; i < N; ++i) {
            P_iter[i] = P[i] + omega[i];
        }

        for (int it = 0; it < 160; ++it) {
            if (!cross_step(dt)) {
                return false;
            }
            if (options.alpha == 0.0) {
                return true;
            }

            bool converged = true;
            for (std::size_t i = 0; i < N; ++i) {
                const double P_next = P_new[i] + omega_new[i];
                const double change = P_next - P_iter[i];
                if (std::abs(change) > 1e-10 * std::max(P_next, P_iter[i])) {
                    converged = false;
                }
                P_iter[i] += 0.3 * change;
            }
            if (converged) {
                return true;
            }
        }

        return false;
    }

    double kinetic_energy(const vec& velocity, std::size_t cell) const {
        return 0.25 * (velocity[cell] * velocity[cell] + velocity[cell + 1] * velocity[cell + 1]);
    }

    double total_energy() const {
        double energy = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            energy += mass[i] * (e[i] + kinetic_energy(u, i));
        }
        if (!std::isfinite(energy)) {
            throw std::runtime_error("CrossSolver:: destruction total energy");
        }
        return energy;
    }

    void add_boundary_work(double dt) {
        double left = u_move.front();
        double right = u_move.back();
        if (options.energy == "nondivergent") {
            left = 0.5 * (u.front() + u_new.front());
            right = 0.5 * (u.back() + u_new.back());
        }
        const double work = boundary_work + dt * (P_left * left - P_right * right);
        if (!std::isfinite(work)) {
            throw std::runtime_error("CrossSolver:: destruction boundary work");
        }
        boundary_work = work;
    }

    void p_n_plus1() {
        for (std::size_t i = 0; i < N; ++i) {
            if (!std::isfinite(e_new[i]) || e_new[i] <= 0.0) {
                calc_error("destruction e", i);
            }
            rho_E[i] = rho_new[i] * e_new[i];
        }

        // УрС получает состояние в системе отсчета ячейки
        Q q{rho_new.data(), rho_u.data(), rho_E.data(), N};
        eos->pressure_by_conservative(q, P_new.data());
    }

    void c_n_plus1() {
        fill_cell_velocity(u_new);
        W w{rho_new.data(), u_cell.data(), P_new.data(), N};
        eos->sound_speed(w, a_new.data());
    }

    void omega_n_plus1() {
        latter_viscosity(rho_new.data(), u_new.data(), a_new.data(),
                         options.viscosity.c_str(), options.nu1, options.nu2, omega_new.data(), N);
        for (std::size_t i = 0; i < N; ++i) {
            if (!std::isfinite(P_new[i] + omega_new[i])) {
                calc_error("destruction p + viscosity", i);
            }
        }
    }

    double tau_n_plus1(const vec& nodes, const vec& sound_speed) const {
        double dt = (nodes[1] - nodes[0]) / sound_speed[0];
        for (std::size_t i = 1; i < N; ++i) {
            dt = std::min(dt, (nodes[i + 1] - nodes[i]) / sound_speed[i]);
        }
        return CFL * dt;
    }

    void fill_centers() {
        for (std::size_t i = 0; i < N; ++i) {
            centers[i] = x[i] + 0.5 * (x[i + 1] - x[i]);
        }
    }

    void fill_cell_velocity(const vec& velocity) {
        for (std::size_t i = 0; i < N; ++i) {
            u_cell[i] = 0.5 * (velocity[i] + velocity[i + 1]);
        }
    }

    void check_boundary(const LagrangeBoundary& bc) const {
        if (bc.type == "wall" || bc.type == "zero_gradient") {
            return;
        }
        if (bc.type != "fixed_pressure" || !std::isfinite(bc.pressure) || bc.pressure < 0.0) {
            throw std::invalid_argument("CrossSolver:: invalid boundary type/pressure");
        }
    }

    void check_options(const LagrangeOptions& opts) const {
        if (opts.energy != "nondivergent" && opts.energy != "divergent" && opts.energy != "weighted") {
            throw std::invalid_argument("CrossSolver:: invalid energy form");
        }
        if (!std::isfinite(opts.alpha) || opts.alpha < 0.0 || opts.alpha > 1.0) {
            throw std::invalid_argument("CrossSolver:: invalid alpha");
        }
        if (opts.viscosity == "nothing") {
            return;
        }
        if (opts.viscosity != "linear" && opts.viscosity != "quadratic" && opts.viscosity != "total") {
            throw std::invalid_argument("CrossSolver:: invalid viscosity type");
        }
        if (!std::isfinite(opts.nu1) || opts.nu1 < 0.0 ||
            !std::isfinite(opts.nu2) || opts.nu2 < 0.0) {
            throw std::invalid_argument("CrossSolver:: invalid nu1/nu2");
        }
    }

    void calc_error(const char* message, std::size_t i) const {
        throw std::runtime_error(std::string("CrossSolver:: ") + message +
                                 " at index " + std::to_string(i) + ", t = " + std::to_string(tm->time()));
    }
};

}

extern "C" {

LagrangeSolver* create_lagrange_solver() noexcept {
    try {
        return new CrossSolver();
    } catch (...) {
        return nullptr;
    }
}

void destroy_lagrange_solver(LagrangeSolver* solver) noexcept {
    delete solver;
}

}
