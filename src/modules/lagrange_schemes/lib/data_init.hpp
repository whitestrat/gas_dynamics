#pragma once

#include <cmath>
#include <stdexcept>
#include <string>

#include "../../../lib/data_struct.hpp"

struct LagrangeState {
    double rho;
    double u; 
    double P;
};

// Начальные состояния слева и справа от разрыва
inline void init_state(const vec& x, double x0,
                       const LagrangeState& left, const LagrangeState& right,
                       vec& rho, vec& u, vec& P) {
    if (x.size() < 2 || !std::isfinite(x0) || x0 < x.front() || x0 > x.back()) {
        throw std::invalid_argument("init_state: invalid mesh");
    }

    const std::size_t N = x.size() - 1;
    rho.resize(N);
    P.resize(N);
    u.resize(N + 1);

    for (std::size_t i = 0; i < N; ++i) {
        const double center = x[i] + 0.5 * (x[i + 1] - x[i]);
        if (center < x0) {
            rho[i] = left.rho;
            P[i] = left.P;
        } else {
            rho[i] = right.rho;
            P[i] = right.P;
        }
    }
    for (std::size_t i = 0; i <= N; ++i) {
        if (x[i] < x0) {
            u[i] = left.u;
        } else if (x[i] > x0) {
            u[i] = right.u;
        } else {
            u[i] = 0.5 * (left.u + right.u);
        }
    }
}

// Масса каждой ячейки постоянна, масса внутреннего узла складывается из двух половин
inline void init_mass(const vec& x, const vec& rho, vec& mass, vec& node_mass) {
    const std::size_t N = rho.size();
    mass.resize(N);
    node_mass.resize(N + 1);

    for (std::size_t i = 0; i < N; ++i) {
        const double dx = x[i + 1] - x[i];
        const double m = rho[i] * dx;
        if (!std::isfinite(dx) || dx <= 0.0 || !std::isfinite(rho[i]) ||
            rho[i] <= 0.0 || !std::isfinite(m) || m <= 0.0) {
            throw std::invalid_argument("init_mass: invalid x/rho at index " + std::to_string(i));
        }
        mass[i] = m;
    }
    node_mass.front() = 0.5 * mass.front();
    node_mass.back() = 0.5 * mass.back();
    for (std::size_t i = 1; i < N; ++i) {
        node_mass[i] = 0.5 * mass[i - 1] + 0.5 * mass[i];
    }
}
